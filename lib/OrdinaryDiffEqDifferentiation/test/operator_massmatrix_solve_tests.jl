using OrdinaryDiffEqCore
using OrdinaryDiffEqDifferentiation
using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqSDIRK
using OrdinaryDiffEqDefault
using SciMLBase
using SciMLOperators
using SparseArrays
using StaticArrays
using LinearAlgebra
using Random
using Test
import ArrayInterface

# A mass operator that supports only indexing and multiplication, which is all a dense
# W build needs. `IndexedMass{true}` can also be converted to a matrix.
struct IndexedMass{C} <: SciMLOperators.AbstractSciMLOperator{Float64}
    λ::Float64
    n::Int
end
IndexedMass(λ, n; convertible = false) = IndexedMass{convertible}(λ, n)
Base.size(M::IndexedMass) = (M.n, M.n)
Base.getindex(M::IndexedMass, i::Int, j::Int) = i == j ? M.λ : 0.0
Base.getindex(M::IndexedMass, i::Int) = M[mod1(i, M.n), cld(i, M.n)]
Base.iterate(M::IndexedMass, i = 1) = i > length(M) ? nothing : (M[i], i + 1)
LinearAlgebra.mul!(w::AbstractVector, M::IndexedMass, v::AbstractVector) = (w .= M.λ .* v)
Base.:*(M::IndexedMass, v::AbstractVector) = M.λ .* v
SciMLOperators.isconstant(::IndexedMass) = true
ArrayInterface.issingular(::IndexedMass) = false
Base.convert(::Type{AbstractMatrix}, M::IndexedMass{true}) = Matrix(M.λ * I, M.n, M.n)

@testset "MatrixOperator mass matrix with a sparse jac_prototype" begin
    N = 30
    A = sprand(MersenneTwister(12), N, N, 0.5) - 5I
    f!(du, u, p, t) = mul!(du, A, u)
    jac!(J, u, p, t) = (J .= A; nothing)
    u0 = ones(N)
    tspan = (0.0, 0.1)

    diagonal = sparse(Diagonal(1 .+ rand(MersenneTwister(1), N)))
    full = sparse(I, N, N) + 0.1 * sprand(MersenneTwister(123), N, N, 0.2)
    cases = (
        (diagonal, (Rosenbrock23(), Rodas5P(), ImplicitEuler(), Trapezoid())),
        (full, (ImplicitEuler(), Trapezoid())),
    )
    for (M, algs) in cases, alg in algs
        ref_f = ODEFunction(f!; jac_prototype = A, jac = jac!, mass_matrix = M)
        op_f = ODEFunction(f!; jac_prototype = A, jac = jac!, mass_matrix = MatrixOperator(M))
        ref = solve(ODEProblem(ref_f, u0, tspan), alg; reltol = 1.0e-8, abstol = 1.0e-8)
        sol = solve(ODEProblem(op_f, u0, tspan), alg; reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-6
    end
end

# The operator's stored array starts as the identity, so W is only right if it is built
# from the mass matrix after `update_coefficients!`.
@testset "MatrixOperator mass matrix refreshed before building W" begin
    M = sparse(Diagonal([1.0, 2.0]))
    A = sparse([-1.0 0.0; 0.0 -1.0])
    f!(du, u, p, t) = mul!(du, A, u)
    jac!(J, u, p, t) = (J .= A; nothing)
    # A fresh operator each time, since a solve leaves `M` in the stored array.
    function problem()
        mm = MatrixOperator(sparse(1.0I, 2, 2); update_func = (A, u, p, t) -> M)
        f = ODEFunction(f!; jac_prototype = A, jac = jac!, mass_matrix = mm)
        return ODEProblem(f, ones(2), (0.0, 1.0)), mm
    end
    for alg in (Rosenbrock23(), ImplicitEuler())
        prob, mm = problem()
        @test diag(mm.A) == [1.0, 1.0]
        sol = solve(prob, alg; reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        # M u' = -u, so u1 = exp(-t) and u2 = exp(-t / 2)
        @test sol.u[end] ≈ [exp(-1.0), exp(-0.5)] rtol = 1.0e-4
    end

    # Newton still converges with a W built from the stale identity, so check
    # ImplicitEuler's first W directly.
    integrator = init(first(problem()), ImplicitEuler(); dt = 0.1, adaptive = false)
    nlsolver = integrator.cache.nlsolver
    W = OrdinaryDiffEqCore.get_W(nlsolver)
    OrdinaryDiffEqDifferentiation.calc_W!(
        W, integrator, nlsolver, integrator.cache, 0.1, false, (true, true)
    )
    @test W ≈ A - M / 0.1
end

# `ScalarOperator(λ)` is λI, which `jacobian2W!` handles directly and which has no
# matrix to unwrap. 2u' = -u, so u = exp(-t / 2).
@testset "ScalarOperator mass matrix with a concrete W" begin
    f!(du, u, p, t) = (du .= -u; nothing)
    jac!(J, u, p, t) = (J .= -I(2); nothing)
    # `()` is the default algorithm.
    cases = (
        (zeros(2, 2), (TRBDF2(),)),
        (sparse(1.0I, 2, 2), (TRBDF2(),)),
        (zeros(2, 2), ()),
    )
    for (jac_prototype, alg) in cases
        f = ODEFunction(f!; jac = jac!, jac_prototype, mass_matrix = ScalarOperator(2.0))
        prob = ODEProblem(f, [1.0, 1.0], (0.0, 0.1))
        sol = solve(prob, alg...; reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ [exp(-0.05), exp(-0.05)] rtol = 1.0e-6
    end
end

# A dense W reads a mass operator by index, so it must not need a conversion to a matrix
# or allocate one on every rebuild.
f_decay!(du, u, p, t) = (du .= -u; nothing)
jac_decay!(J, u, p, t) = (J .= -I(size(J, 1)); nothing)
function decay_problem(mm, p = SciMLBase.NullParameters())
    n = size(mm, 1)
    f = ODEFunction(f_decay!; jac = jac_decay!, jac_prototype = zeros(n, n), mass_matrix = mm)
    return ODEProblem(f, ones(n), (0.0, 1.0), p)
end

@testset "Indexed mass operator with a dense W" begin
    # 3u' = -u, so u = exp(-t / 3)
    sol = solve(decay_problem(IndexedMass(3.0, 4)), Rodas5P(); reltol = 1.0e-8, abstol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ fill(exp(-1 / 3), 4) rtol = 1.0e-6
end

# An out-of-place `update_func` cannot refresh immutable storage in place. The stages
# use the stored array, so a dense W must use it too.
@testset "MatrixOperator mass matrix over immutable storage with a dense W" begin
    seed = @SMatrix [2.0 0.0; 0.0 3.0]
    for alg in (Rodas5P(), Rosenbrock23())
        mm = MatrixOperator(seed; update_func = (A, u, p, t) -> p * seed)
        sol = solve(decay_problem(mm, 2.0), alg; reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test sol.u[end] ≈ exp.(-1 ./ [2.0, 3.0]) rtol = 1.0e-6
    end
end

# A dense W reads a `MatrixOperator` by index, so storage that rejects writes, like a
# `Symmetric` wrapper, must still work. P u' = -u, so u = exp(-inv(P) t) u0.
@testset "MatrixOperator mass matrix over structured storage with a dense W" begin
    P = [2.0 0.25; 0.25 3.0]
    exact = exp(-inv(P)) * ones(2)
    for wrap in (Symmetric, Hermitian), alg in (Rodas5P(),)
        mm = MatrixOperator(wrap(P); update_func = (A, u, p, t) -> copy(p))
        sol = solve(decay_problem(mm, P), alg; reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test maximum(abs, sol.u[end] - exact) < 1.0e-6
    end
end

# Rosenbrock23 supports only diagonal mass matrices, so it must check the matrix a
# `MatrixOperator` holds the same way it checks a plain matrix.
@testset "Rosenbrock23 diagonal mass check with a MatrixOperator" begin
    N = 30
    A = sprand(MersenneTwister(12), N, N, 0.5) - 5I
    f!(du, u, p, t) = mul!(du, A, u)
    jac!(J, u, p, t) = (J .= A; nothing)
    function problem(mm)
        f = ODEFunction(f!; jac_prototype = A, jac = jac!, mass_matrix = mm)
        return ODEProblem(f, ones(N), (0.0, 0.1))
    end
    d = 1 .+ rand(MersenneTwister(1), N)
    for M in (Diagonal(d), Matrix(Diagonal(d)), sparse(Diagonal(d)))
        ref = solve(problem(M), Rosenbrock23(); reltol = 1.0e-8, abstol = 1.0e-8)
        sol = solve(problem(MatrixOperator(M)), Rosenbrock23(); reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-6
    end
    full = sparse(I, N, N) + 0.1 * sprand(MersenneTwister(123), N, N, 0.2)
    @test_throws ArgumentError solve(problem(full), Rosenbrock23())
    @test_throws ArgumentError solve(problem(MatrixOperator(full)), Rosenbrock23())
end

@testset "Dense W rebuild does not materialize a convertible mass operator" begin
    integrator = init(decay_problem(IndexedMass(3.0, 64; convertible = true)), Rodas5P())
    (; W) = integrator.cache
    rebuild_W!(dtgamma, newJW) = OrdinaryDiffEqDifferentiation.calc_W!(
        W, integrator, nothing, integrator.cache, dtgamma, false, newJW
    )
    rebuild_W!(0.5, (true, true))
    rebuild_W!(0.5, (false, true))
    @test (@allocated rebuild_W!(0.25, (false, true))) < sizeof(W)
    @test W ≈ -I - 3I / 0.25
end
