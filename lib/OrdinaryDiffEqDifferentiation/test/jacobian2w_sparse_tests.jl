using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqCore
using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqBDF
using OrdinaryDiffEqNonlinearSolve: NLNewton
import LinearSolve
import ForwardDiff
using LinearSolve: GenericFactorization, KLUFactorization, LUFactorization, UMFPACKFactorization
using LinearAlgebra
using SparseArrays
using SciMLBase: successful_retcode, LinearProblem, LinearAliasSpecifier, init, step!
using Test

# `jacobian2W!` forms W = J - M/dtgamma. With a scalar mass matrix it writes the
# diagonal, which a sparse GPU `W` supports neither by scalar indexing nor by
# broadcasting into a diagonal view, so that case takes the allocating path instead.
# The allocating path is only selected for GPU storage, so the equivalence of the two
# formulas is what can be checked on CPU; the GPU dispatch itself is covered by
# test/gpu/sparse_jac_prototype.jl.

J = sparse([3.0 1.0; 0.5 2.0])
dtgamma = 0.25
invdtgamma = inv(dtgamma)

for mm in (I, 2.0 * I)
    λ = -OrdinaryDiffEqDifferentiation._scalar_massmatrix_λ(mm)

    W = similar(J)
    fill!(nonzeros(W), 0)
    OrdinaryDiffEqDifferentiation.jacobian2W!(W, mm, dtgamma, J)

    # The formula the sparse-GPU branch uses must agree with the diagonal write.
    allocating = J + (λ * invdtgamma) * I
    @test Matrix(W) ≈ Matrix(allocating)
    @test Matrix(W) ≈ Matrix(J) - OrdinaryDiffEqDifferentiation._scalar_massmatrix_λ(mm) *
        invdtgamma * Matrix(I, 2, 2)
end

W = copy(J)
@test OrdinaryDiffEqDifferentiation._update_sparse_diagonal!(
    W, -1.0, invdtgamma, J
)
@test Matrix(W) ≈ Matrix(J) - invdtgamma * Matrix(I, 2, 2)

# Bitwise check: the pattern-stable fill must produce exactly the values the
# broadcast / copyto! paths produced, including a stored -0.0 in J.
function bits(A)
    return map(bitstring, Matrix(A))
end

Jzero = sparse([1, 1, 2, 2], [1, 2, 1, 2], [3.0, -0.0, 0.5, 2.0])
for mm in (I, 3.5 * I, Diagonal([1.0, 0.0]))
    W = similar(Jzero)
    OrdinaryDiffEqDifferentiation.jacobian2W!(W, mm, dtgamma, Jzero)
    # Reference semantics: scalar `M` copies `J` bitwise and shifts the
    # diagonal; `Diagonal` `M` broadcasts `muladd(-M, invdtgamma, J)` with
    # `(-M)[i,j] = +0.0` off-diagonal.
    Wref = if mm isa UniformScaling
        R = Matrix(Jzero)
        λ = -mm.λ
        for i in 1:2
            R[i, i] = muladd(λ, invdtgamma, Jzero[i, i])
        end
        R
    else
        muladd.(Matrix(-mm), invdtgamma, Matrix(Jzero))
    end
    @test bits(W) == bits(Wref)
end

# Widening: W is grown once to `W ∪ J ∪ nz(M)`, then the pattern stays fixed.
Jmissing = sparse([1, 2], [2, 1], [2.0, 3.0], 2, 2)
Wmissing = copy(Jmissing)
OrdinaryDiffEqDifferentiation.jacobian2W!(Wmissing, I, dtgamma, Jmissing)
@test Matrix(Wmissing) ≈ Matrix(Jmissing) - invdtgamma * Matrix(I, 2, 2)
@test nnz(Wmissing) == nnz(Jmissing) + 2

# Partial diagonal: the single missing diagonal slot is inserted.
Jpartial = sparse([1, 1, 2], [1, 2, 1], [3.0, 1.0, 0.5], 2, 2)
Wpartial = copy(Jpartial)
OrdinaryDiffEqDifferentiation.jacobian2W!(Wpartial, I, dtgamma, Jpartial)
@test Matrix(Wpartial) ≈ Matrix(Jpartial) - invdtgamma * Matrix(I, 2, 2)
@test nnz(Wpartial) == nnz(Jpartial) + 1

@testset "Aliased sparse Jacobian with missing diagonal entries" begin
    for mm in (I, 3.5I, Diagonal([2.0, 1.0]))
        for (rows, cols) in (
                ([1, 1, 2], [1, 2, 1]),
                ([1, 2, 2], [2, 1, 2]),
                ([1, 2], [2, 1]),
            )
            Jalias = sparse(rows, cols, collect(1.0:length(rows)), 2, 2)
            expected = Matrix(Jalias) - mm / dtgamma
            OrdinaryDiffEqDifferentiation.jacobian2W!(Jalias, mm, dtgamma, Jalias)
            @test Matrix(Jalias) == expected

            mm isa Diagonal || continue
            Jshared = sparse(rows, cols, collect(1.0:length(rows)), 2, 2)
            original = copy(Jshared)
            Wowned = copy(Jshared)
            OrdinaryDiffEqDifferentiation.jacobian2W!(Wowned, mm, dtgamma, Jshared)
            @test Matrix(Wowned) == expected
            @test SparseArrays.getcolptr(Jshared) == SparseArrays.getcolptr(original)
            @test rowvals(Jshared) == rowvals(original)
            @test nonzeros(Jshared) == nonzeros(original)
            Wshared = SparseMatrixCSC(
                2, 2, copy(SparseArrays.getcolptr(Jshared)), copy(rowvals(Jshared)),
                nonzeros(Jshared)
            )
            expected = Matrix(Jshared) - mm / dtgamma
            OrdinaryDiffEqDifferentiation.jacobian2W!(Wshared, mm, dtgamma, Jshared)
            @test Matrix(Wshared) == expected
            @test all(j -> j in rowvals(Wshared)[nzrange(Wshared, j)], 1:2)
        end
    end
end

# A `Diagonal` mass matrix only needs its nonzero diagonal slots (nz(M)).
Jdiag = sparse([1, 2, 1, 2], [1, 1, 2, 2], [1.0, 2.0, 0.5, 0.5], 2, 2)
Wdiag = copy(Jdiag)
OrdinaryDiffEqDifferentiation.jacobian2W!(
    Wdiag, Diagonal([2.0, 0.0]), dtgamma, Jdiag
)
@test Matrix(Wdiag) ≈ Matrix(Jdiag) - invdtgamma * Diagonal([2.0, 0.0])
@test nnz(Wdiag) == nnz(Jdiag)

# A mass matrix that is neither scalar nor Diagonal keeps the broadcast path.
Mfull = sparse([1.0 0.1; 0.0 1.0])
Wfull = similar(J)
fill!(nonzeros(Wfull), 0)
OrdinaryDiffEqDifferentiation.jacobian2W!(Wfull, Mfull, dtgamma, J)
@test Matrix(Wfull) ≈ Matrix(J) - invdtgamma * Matrix(Mfull)

# Pattern stability: with a Jacobian entry that is exactly 0.0 in some calls,
# the broadcast path would drop the slot and `nnz(W)` would oscillate. The
# pattern-stable path keeps every stored slot.
Jvarying = sparse([1, 1, 2, 2], [1, 2, 1, 2], [1.0, 1.0, 0.5, -1.0])
Wstable = similar(Jvarying)
nnz_hist = Int[]
for val in (0.0, 1.0, 0.0, -2.0)
    Jvarying[1, 2] = val
    OrdinaryDiffEqDifferentiation.jacobian2W!(
        Wstable, Diagonal([1.0, 0.0]), dtgamma, Jvarying
    )
    push!(nnz_hist, nnz(Wstable))
end
@test allequal(nnz_hist)
@test Matrix(Wstable) ≈ Matrix(Jvarying) - invdtgamma * Diagonal([1.0, 0.0])

# CPU sparse storage is scalar-indexable, so it keeps the in-place path; a
# dense matrix is not sparse at all. Only GPU storage takes the allocating branch.
W = similar(J)
@test !OrdinaryDiffEqDifferentiation._use_allocating_sparse_W_path(W)
@test !OrdinaryDiffEqDifferentiation._use_allocating_sparse_W_path(ones(2, 2))

# The dense `Matrix` method must be unaffected by the sparse guard.
Jd = Matrix(J)
Wd = similar(Jd)
OrdinaryDiffEqDifferentiation.jacobian2W!(Wd, I, dtgamma, Jd)
@test Wd ≈ Jd - invdtgamma * Matrix(I, 2, 2)

@testset "nnz(W) constant across steps of a mass-matrix DAE" begin
    # Mass-matrix DAE: du1 = u2, du2 = -u1 + c(t) u3, 0 = u1 + u2 - u3.
    # The (2,3) Jacobian entry c(t) is exactly 0.0 for t < 0.5, so the
    # broadcast path drops it from W's pattern for part of the solve.
    function dae_rhs!(du, u, p, t)
        du[1] = u[2]
        du[2] = -u[1] + (t < 0.5 ? zero(t) : one(t)) * u[3]
        du[3] = u[1] + u[2] - u[3]
        return nothing
    end
    function dae_jac!(J, u, p, t)
        J[1, 2] = 1.0
        J[2, 1] = -1.0
        J[2, 3] = t < 0.5 ? 0.0 : 1.0
        J[3, 1] = 1.0
        J[3, 2] = 1.0
        J[3, 3] = -1.0
        return nothing
    end
    jac_prototype = sparse(
        [1, 2, 2, 3, 3, 3], [2, 1, 3, 1, 2, 3], ones(6), 3, 3
    )
    f = ODEFunction(
        dae_rhs!; jac = dae_jac!, jac_prototype = jac_prototype,
        mass_matrix = Diagonal([1.0, 1.0, 0.0])
    )
    prob = ODEProblem(f, [1.0, 0.0, 1.0], (0.0, 1.0))

    function nnz_over_steps(alg, get_cache)
        integrator = init(prob, alg; abstol = 1.0e-8, reltol = 1.0e-8)
        nnzs = Int[]
        compact = nothing
        compact_patterns_ok = true
        for _ in integrator
            cache = get_cache(integrator)
            push!(nnzs, nnz(cache.W))
            if alg.linsolve isa LUFactorization
                active = cache.linsolve.A
                compact_patterns_ok &= active !== cache.W &&
                    (compact === nothing || active === compact) &&
                    Matrix(active) == Matrix(cache.W) &&
                    nnz(active) == count(!iszero, nonzeros(cache.W))
                compact = active
            end
        end
        return nnzs, integrator.sol, compact_patterns_ok
    end

    # `always_new` forces FBDF to rebuild W on every nonlinear solve so its
    # sparse broadcast (or lack of one) is actually exercised.
    for linsolve in (nothing, LUFactorization())
        for (name, alg, get_cache) in (
                ("Rodas5P", Rodas5P(; linsolve), integ -> integ.cache),
                (
                    "FBDF", FBDF(; linsolve, nlsolve = NLNewton(always_new = true)),
                    integ -> integ.cache.nlsolver.cache,
                ),
            )
            nnzs, sol, compact_patterns_ok = nnz_over_steps(alg, get_cache)
            @testset "$name ($(typeof(linsolve)))" begin
                @test successful_retcode(sol)
                @test sol.t[end] == last(prob.tspan)
                u2 = -sin(0.5) * exp(0.5)
                u1 = cos(0.5) - sin(0.5) * (exp(0.5) - 1)
                @test sol.u[end] ≈ [u1, u2, u1 + u2] rtol = 1.0e-6
                @test length(nnzs) > 1
                @test allequal(nnzs)
                if linsolve !== nothing
                    @test compact_patterns_ok
                end
            end
        end
    end
end

@testset "Sparse index and value types" begin
    Jbig = sparse([1, 2], [2, 1], BigFloat[4, 5], 2, 2)
    for mm in (I, Diagonal(BigFloat[1, 0]))
        Wbig = similar(Jbig)
        OrdinaryDiffEqDifferentiation.jacobian2W!(Wbig, mm, big"0.5", Jbig)
        @test Matrix(Wbig) == Matrix(Jbig) - 2 * mm
        Wbig = copy(Jbig)
        OrdinaryDiffEqDifferentiation.jacobian2W!(Wbig, mm, big"0.5", Wbig)
        @test Matrix(Wbig) == Matrix(Jbig) - 2 * mm
    end
    Jindex = sparse(BigInt[1, 2], BigInt[2, 1], [4.0, 5.0], 2, 2)
    Windex = copy(Jindex)
    OrdinaryDiffEqDifferentiation.jacobian2W!(Windex, I, 0.5, Jindex)
    @test Matrix(Windex) == [-2.0 4.0; 5.0 -2.0]
    @test nnz(Windex) == 4
    Mboxed = Diagonal(Any[1.0, 0.0])
    Wboxed = copy(Jindex)
    OrdinaryDiffEqDifferentiation.jacobian2W!(Wboxed, Mboxed, 0.5, Jindex)
    @test Matrix(Wboxed) == [-2.0 4.0; 5.0 0.0]
end

@testset "Nonfinite mass shift can populate implicit zeros" begin
    J = spdiagm([2.0, 3.0])
    M = Diagonal([0.0, 1.0])
    W = copy(J)
    OrdinaryDiffEqDifferentiation.jacobian2W!(W, M, 0.0, J)
    @test isequal(Matrix(W), muladd.(-Matrix(M), Inf, Matrix(J)))
    @test nnz(W) == 4
end

function generic_sparse_lu_test_backends()
    # LinearSolve 5.19.1 provides a working GenericFactorization(lu) on sparse inputs.
    return pkgversion(LinearSolve) >= v"5.19.1" ? (GenericFactorization(lu),) : ()
end

@testset "Explicit zero policy retains the assembled input" begin
    W = spdiagm(0 => fill(4.0, 5), 1 => zeros(4))
    mass_matrix = Diagonal(ones(5))
    b = collect(1.0:5.0)
    for mode in (LinearSolve.NonstructuralZeros.None, LinearSolve.NonstructuralZeros.Persistent, LinearSolve.NonstructuralZeros.Present)
        assumptions = LinearSolve.OperatorAssumptions(true; nonstructural_zeros = mode)
        cache = init(LinearProblem(copy(W), b), KLUFactorization(); assumptions)
        for coupling in (0.0, 1.0, 0.0)
            W[1, 2] = coupling
            result = OrdinaryDiffEqDifferentiation.dolinsolve(
                nothing, cache; A = W, b, mass_matrix, factorization_workspace = cache.A
            )
            @test result.u ≈ Matrix(W) \ b
            @test rowvals(cache.A) == rowvals(W)
            @test all(j -> nzrange(cache.A, j) == nzrange(W, j), axes(W, 2))
        end
    end
end

@testset "Compact sparse LU input" begin
    for alg in (
                generic_sparse_lu_test_backends()..., LUFactorization(), LUFactorization(; check_pattern = false),
                UMFPACKFactorization(), UMFPACKFactorization(; check_pattern = false),
            ),
            couplings in ((0.0, 0.0, 1.0, 2.0, 0.0), (1.0, 0.0, 0.0, 2.0, 0.0))

        unchecked = !(alg isa GenericFactorization) && !alg.check_pattern
        n = 5
        J = spzeros(n, n)
        for i in 1:n
            J[i, i] = -2.0
            i < n && (J[i, i + 1] = 1.0; J[i + 1, i] = 1.0)
        end
        W = copy(J)
        mass_matrix = Diagonal(ones(n))
        b = collect(1.0:n)
        cache = init(
            LinearProblem(W, b), alg;
            alias = LinearAliasSpecifier(alias_A = true)
        )
        full_rows = copy(rowvals(W))
        full_ranges = [collect(nzrange(W, j)) for j in 1:n]
        compact = nothing
        compact_rows = nothing
        compact_values = nothing
        last_coupling = nothing
        symbolic = nothing
        active_nnz = 0
        for coupling in couplings
            for i in 1:(n - 1)
                J[i, i + 1] = coupling
            end
            OrdinaryDiffEqDifferentiation.jacobian2W!(W, mass_matrix, 0.5, J)
            result = OrdinaryDiffEqDifferentiation.dolinsolve(
                nothing, cache; A = W, b, mass_matrix, factorization_workspace = compact
            )
            @test rowvals(W) == full_rows
            @test [collect(nzrange(W, j)) for j in 1:n] == full_ranges
            @test cache.A !== W
            @test Matrix(cache.A) == Matrix(W)
            nonzero_count = count(!iszero, nonzeros(W))
            expected = unchecked ? max(active_nnz, nonzero_count) : nonzero_count
            @test nnz(cache.A) == expected
            if unchecked
                @test (cache.cacheval === symbolic) == (expected == active_nnz)
                symbolic = cache.cacheval
            end
            active_nnz = expected
            @test result.u ≈ Matrix(W) \ b
            if compact !== nothing
                @test cache.A === compact
                if unchecked || iszero(coupling) == iszero(last_coupling)
                    @test rowvals(cache.A) === compact_rows
                    @test nonzeros(cache.A) === compact_values
                end
            end
            compact = cache.A
            compact_rows = rowvals(compact)
            compact_values = nonzeros(compact)
            last_coupling = coupling
        end
    end
end

@testset "Sparse LU matrix replacement" begin
    for alg in (generic_sparse_lu_test_backends()..., LUFactorization(), UMFPACKFactorization())
        @testset "$(typeof(alg))" begin
            A0 = sparse([2.0 1.0; 0.0 3.0])
            cache = init(
                LinearProblem(A0, ones(2)), alg;
                alias = LinearAliasSpecifier(alias_A = true)
            )
            for coupling in (0.0, 2.0)
                A = sparse([1, 1, 2], [1, 2, 2], [5.0, coupling, 7.0], 2, 2)
                original = copy(A)
                result = OrdinaryDiffEqDifferentiation.dolinsolve(
                    nothing, cache; A, b = ones(2), mass_matrix = Diagonal(ones(2))
                )
                @test A0 == [2.0 1.0; 0.0 3.0]
                @test nnz(A0) == 3
                @test A == original
                @test rowvals(A) == rowvals(original)
                @test nnz(cache.A) == count(!iszero, nonzeros(A))
                @test result.u ≈ Matrix(A) \ ones(2)
            end
        end
        @testset "$(typeof(alg)) $n×$n replacement" for n in (1, 3)
            A0 = spdiagm([2.0, 3.0])
            cache = init(
                LinearProblem(A0, ones(2)), alg;
                alias = LinearAliasSpecifier(alias_A = true)
            )
            A = spdiagm(fill(4.0, n))
            result = OrdinaryDiffEqDifferentiation.dolinsolve(
                nothing, cache; A, b = ones(n), linu = zeros(n), mass_matrix = Diagonal(ones(n))
            )
            @test size(cache.A) == (n, n)
            @test result.u == fill(0.25, n)
            @test A0 == Diagonal([2.0, 3.0])
            @test nnz(A0) == 2
        end
    end
end

@testset "Unchecked LU receives the assembled matrix during sparse reduction" begin
    mass_matrix = Diagonal(ones(6))
    b = collect(1.0:6.0)
    for alg in (
            KLUFactorization(; check_pattern = false),
            UMFPACKFactorization(; check_pattern = false),
        )
        @testset "$(typeof(alg))" begin
            W = sparse(triu(ones(6, 6)))
            fill!(nonzeros(W), 0.0)
            W[diagind(W)] .= 4.0
            W[1, 3] = 2.0
            cache = init(LinearProblem(copy(W), b), alg)
            workspace = nothing
            for (a, c) in ((2.0, 0.0), (2.0, 3.0), (0.0, 3.0), (2.0, 0.0))
                W[1, 3], W[2, 3] = a, c
                result = OrdinaryDiffEqDifferentiation.dolinsolve(
                    nothing, cache; A = W, b, mass_matrix, factorization_workspace = workspace
                )
                workspace = cache.A
                @test successful_retcode(result)
                @test result.u ≈ Matrix(W) \ b
                @test W * result.u ≈ b
                @test nnz(cache.A) == nnz(W) == 21
            end
        end
    end
end

@testset "Unchecked LU keeps the pattern through a dual RHS update" begin
    function switched_solve(s)
        W = spdiagm(0 => [2.0, 4.0, 8.0])
        W[1, 3] = 7.0
        W[1, 2] = 1.0
        W[1, 2] = 0.0
        b = s .* [0.75, 4.0, 1.0]
        mass_matrix = Diagonal(ones(3))
        cache = init(LinearProblem(copy(W), b), LUFactorization(; check_pattern = false))
        values = similar(b, 3, 2)
        workspace = nothing
        for i in 1:2
            W[1, 2] = i - 1
            result = OrdinaryDiffEqDifferentiation.dolinsolve(
                nothing, cache; A = W, b, mass_matrix, factorization_workspace = workspace
            )
            workspace = cache.A
            @test successful_retcode(result)
            values[:, i] .= result.u
        end
        return values
    end
    reference = [-0.0625 -0.5625; 1.0 1.0; 0.125 0.125]
    @test switched_solve(2.0) ≈ 2reference
    @test ForwardDiff.derivative(switched_solve, 2.0) ≈ reference
end

@testset "Unchecked sparse LU with diagonal mass matrices" begin
    function gated_problem(n)
        mass = collect(1.0:n)
        coupling(t) = max(t - 0.5, 0.0)
        function rhs!(du, u, p, t)
            @. du = -mass * u
            du[1] += coupling(t) * u[2]
            return nothing
        end
        function jac!(J, u, p, t)
            J[1, 2] = coupling(t)
            return nothing
        end
        prototype = spdiagm(-mass)
        prototype[1, 2] = 1.0
        prototype[n, 1] = 1.0
        prototype[n, 1] = 0.0
        f = ODEFunction(rhs!; jac = jac!, jac_prototype = prototype, mass_matrix = Diagonal(mass))
        return ODEProblem(f, ones(n), (0.0, 1.0))
    end

    for linsolve in (
                LUFactorization(; reuse_symbolic = true, check_pattern = false),
                UMFPACKFactorization(; reuse_symbolic = true, check_pattern = false),
            ),
            (alg, solver_cache) in (
                (Rodas5P(; linsolve), integ -> integ.cache),
                (FBDF(; linsolve, nlsolve = NLNewton(always_new = true)), integ -> integ.cache.nlsolver.cache),
            )

        @testset "$(nameof(typeof(alg))) $(nameof(typeof(linsolve)))" begin
            adaptive = alg isa FBDF
            integrators = map((3, 4)) do n
                init(gated_problem(n), alg; dt = 1 / 512, adaptive, abstol = 1.0e-9, reltol = 1.0e-9)
            end
            for (t, expected_extra) in ((0.25, 0), (0.75, 1), (1.0, 1))
                for integ in integrators
                    step!(integ, t - integ.t, true)
                    cache = solver_cache(integ)
                    n = length(integ.u)
                    W, A = cache.W, cache.linsolve.A
                    @test nnz(W) == n + 2
                    @test A !== W
                    @test Matrix(A) == Matrix(W)
                    @test nnz(A) == n + expected_extra
                    @test !cache.linsolve.alg.check_pattern
                    if alg isa Rodas5P
                        OrdinaryDiffEqCore.ode_addsteps!(integ, integ.f, true)
                        mid = (integ.tprev + integ.t) / 2
                        reference = fill(exp(-mid), n)
                        reference[1] *= 1 + max(mid - 0.5, 0.0)^2 / 2
                        @test integ(mid) ≈ reference rtol = 1.0e-7
                    end
                end
            end
            for integ in integrators
                reference = fill(exp(-1.0), length(integ.u))
                reference[1] *= 1 + 0.5^2 / 2
                @test integ.t == 1.0
                @test integ.u ≈ reference rtol = 1.0e-4
            end
        end
    end
end

@testset "Checked UMFPACK input drops a coupling that turns off" begin
    # u1' = -u1 + c(t) u2 with c(t) = max(0.5 - t, 0); u2 = u3 = exp(-t).
    coupling(t) = max(0.5 - t, 0.0)
    function rhs!(du, u, p, t)
        @. du = -u
        du[1] += coupling(t) * u[2]
        return nothing
    end
    function jac!(J, u, p, t)
        foreach(i -> J[i, i] = -1.0, 1:3)
        J[1, 2] = coupling(t)
        return nothing
    end
    prototype = spdiagm(fill(-1.0, 3))
    prototype[1, 2] = 1.0
    f = ODEFunction(rhs!; jac = jac!, jac_prototype = prototype, mass_matrix = Diagonal(ones(3)))
    integ = init(
        ODEProblem(f, ones(3), (0.0, 1.0)), Rodas5P(; linsolve = UMFPACKFactorization());
        dt = 1 / 512, adaptive = false
    )
    rows = nothing
    for (t, operand_nnz) in ((0.25, 4), (0.75, 3), (1.0, 3))
        step!(integ, t - integ.t, true)
        W, A = integ.cache.W, integ.cache.linsolve.A
        rows === nothing && (rows = copy(rowvals(W)))
        @test rowvals(W) == rows
        @test nnz(W) == 4
        @test A !== W
        @test Matrix(A) == Matrix(W)
        @test nnz(A) == operand_nnz
    end
    @test integ.t == 1.0
    @test integ.u ≈ exp(-1.0) * [1.125, 1.0, 1.0] rtol = 1.0e-7
end

function switched_diffusion_problem(n; disable_at = 1 / 32, reactivate_at = 1 / 16)
    grid = CartesianIndices((n, n, n))
    indices = LinearIndices(grid)
    function diffusion(directions)
        rows, cols, values = Int[], Int[], Float64[]
        for point in grid
            j = indices[point]
            diagonal = -1.0
            for direction in directions, sign in (-1, 1)
                neighbor = point + sign * direction
                if checkbounds(Bool, grid, neighbor)
                    push!(rows, indices[neighbor])
                    push!(cols, j)
                    push!(values, 1.0)
                    diagonal -= 1.0
                end
            end
            push!(rows, j)
            push!(cols, j)
            push!(values, diagonal)
        end
        return sparse(rows, cols, values, length(grid), length(grid))
    end
    x = CartesianIndex(1, 0, 0)
    full = diffusion((x, CartesianIndex(0, 1, 0), CartesianIndex(0, 0, 1)))
    lines = diffusion((x,))
    matrix(t) = disable_at <= t < reactivate_at ? lines : full
    rhs!(du, u, p, t) = mul!(du, matrix(t), u)
    function jac!(J, u, p, t)
        A = matrix(t)
        rows, values = rowvals(J), nonzeros(J)
        for j in axes(J, 2), k in nzrange(J, j)
            values[k] = A[rows[k], j]
        end
        return nothing
    end
    tgrad!(dT, u, p, t) = fill!(dT, 0)
    u0 = ones(length(grid))
    f = ODEFunction(rhs!; jac = jac!, tgrad = tgrad!, jac_prototype = full, mass_matrix = Diagonal(u0))
    return ODEProblem(f, u0, (0.0, 1.0))
end

@testset "Compact sparse stencil factorization with fixed W indices" begin
    for (solver, linsolve, n) in (
            ("checked KLU", KLUFactorization(; check_pattern = true), 6),
            ("unchecked non-reusing KLU", KLUFactorization(; reuse_symbolic = false, check_pattern = false), 6),
            ("default PureKLU", nothing, 6),
            ("default Supernodal", nothing, 12),
        )
        @testset "$solver" begin
            prob = switched_diffusion_problem(n)
            integ = init(prob, Rodas5P(; linsolve); dt = 1 / 128, adaptive = false)
            prototype = prob.f.jac_prototype
            full_nnz = n^3 + 6 * n^2 * (n - 1)
            line_nnz = n^3 + 2 * n^2 * (n - 1)
            for (t, operand_nnz) in ((1 / 64, full_nnz), (3 / 64, line_nnz), (5 / 64, full_nnz))
                step!(integ, t - integ.t, true)
                W, A = integ.cache.W, integ.cache.linsolve.A
                @test nnz(W) == full_nnz
                @test rowvals(W) == rowvals(prototype)
                @test all(j -> nzrange(W, j) == nzrange(prototype, j), axes(W, 2))
                @test nnz(A) == operand_nnz
                @test all(!iszero, nonzeros(A))
                @test A == W
                @test integ.t == t
                @test integ.u ≈ fill(exp(-t), n^3) rtol = 1.0e-12
            end
        end
    end

    @testset "unchecked KLU reuses compact symbolic analysis until activation" begin
        n = 6
        prob = switched_diffusion_problem(n; disable_at = 0.0, reactivate_at = 1 / 32)
        alg = Rodas5P(; linsolve = KLUFactorization(; reuse_symbolic = true, check_pattern = false))
        integ = init(prob, alg; dt = 1 / 128, adaptive = false)
        prototype = prob.f.jac_prototype
        full_nnz = n^3 + 6 * n^2 * (n - 1)
        line_nnz = n^3 + 2 * n^2 * (n - 1)
        symbolic = nothing
        for (t, operand_nnz, reuse_symbolic) in (
                (1 / 128, line_nnz, false), (1 / 64, line_nnz, true),
                (3 / 64, full_nnz, false), (5 / 64, full_nnz, true),
            )
            step!(integ, t - integ.t, true)
            W, lincache = integ.cache.W, integ.cache.linsolve
            A = lincache.A
            @test nnz(W) == full_nnz
            @test rowvals(W) == rowvals(prototype)
            @test all(j -> nzrange(W, j) == nzrange(prototype, j), axes(W, 2))
            @test A !== W
            @test A == W
            @test nnz(A) == operand_nnz
            @test (lincache.cacheval === symbolic) == reuse_symbolic
            symbolic = lincache.cacheval
            @test integ.t == t
            @test integ.u ≈ fill(exp(-t), n^3) rtol = 1.0e-12
        end
    end
end

@testset "Compact replacement allocates with active entries" begin
    function circular_band(n, half_width, shift)
        rows = Int[]
        cols = Int[]
        vals = Float64[]
        sizehint!(rows, n * (2 * half_width + 1))
        sizehint!(cols, n * (2 * half_width + 1))
        sizehint!(vals, n * (2 * half_width + 1))
        for j in 1:n
            for off in -half_width:half_width
                push!(rows, mod1(j + off, n))
                push!(cols, j)
                push!(vals, off == 0 ? -2.0 : (off == shift ? 1.0 : 0.0))
            end
        end
        return sparse(rows, cols, vals, n, n)
    end

    function alloc_fact_matrix(W, workspace, alg, M)
        OrdinaryDiffEqDifferentiation._factorization_matrix(W, workspace, alg, M)
        return @allocated OrdinaryDiffEqDifferentiation._factorization_matrix(W, workspace, alg, M)
    end

    n = 4096
    half_width = 40
    active_nnz = 2 * n
    W1 = circular_band(n, half_width, 1)
    W2 = circular_band(n, half_width, 2)
    M = Diagonal(ones(n))
    expected_bytes = (n + 1) * sizeof(Int) + active_nnz * (sizeof(Int) + sizeof(Float64))

    for alg in (
            KLUFactorization(; check_pattern = true),
            KLUFactorization(; reuse_symbolic = false, check_pattern = false),
            nothing,
        )
        @testset "$(typeof(alg))" begin
            prev, _ = OrdinaryDiffEqDifferentiation._factorization_matrix(W1, nothing, alg, M)
            prev_rows_snapshot = copy(rowvals(prev))
            prev_ranges_snapshot = [collect(nzrange(prev, j)) for j in 1:n]
            prev_vals_snapshot = copy(nonzeros(prev))

            next, _ = OrdinaryDiffEqDifferentiation._factorization_matrix(W2, prev, alg, M)
            @test next !== prev
            @test rowvals(next) !== rowvals(prev)
            @test nonzeros(next) !== nonzeros(prev)
            @test nnz(next) == active_nnz
            @test rowvals(prev) == prev_rows_snapshot
            @test [collect(nzrange(prev, j)) for j in 1:n] == prev_ranges_snapshot
            @test nonzeros(prev) == prev_vals_snapshot

            next_rows = rowvals(next)
            next_vals = nonzeros(next)
            for j in 1:n
                r = nzrange(next, j)
                @test length(r) == 2
                target = mod1(j + 2, n)
                expected_rows = j < target ? (j, target) : (target, j)
                expected_vals = j < target ? (-2.0, 1.0) : (1.0, -2.0)
                @test (next_rows[r[1]], next_rows[r[2]]) == expected_rows
                @test (next_vals[r[1]], next_vals[r[2]]) == expected_vals
            end

            absent_allocs = alloc_fact_matrix(W1, nothing, alg, M)
            switch_allocs = alloc_fact_matrix(W2, prev, alg, M)
            same_allocs = alloc_fact_matrix(W2, next, alg, M)
            @test absent_allocs < 4 * expected_bytes
            @test switch_allocs < 4 * expected_bytes
            @test same_allocs == 0
        end
    end

    alg = KLUFactorization(; check_pattern = true)
    cache = init(LinearProblem(W1, ones(n)), alg; alias = LinearAliasSpecifier(alias_A = true))
    r1 = OrdinaryDiffEqDifferentiation.dolinsolve(
        nothing, cache; A = W1, b = -(W1 * ones(n)), mass_matrix = M, factorization_workspace = cache.A
    )
    @test r1.u ≈ -ones(n) rtol = 1.0e-12
    prev_A = cache.A
    prev_rows = copy(rowvals(prev_A))
    prev_ranges = [collect(nzrange(prev_A, j)) for j in 1:n]

    r2 = OrdinaryDiffEqDifferentiation.dolinsolve(
        nothing, cache; A = W2, b = -(W2 * ones(n)), mass_matrix = M, factorization_workspace = prev_A
    )
    @test r2.u ≈ -ones(n) rtol = 1.0e-12
    @test cache.A !== prev_A
    @test nnz(cache.A) == active_nnz
    @test rowvals(prev_A) == prev_rows
    @test [collect(nzrange(prev_A, j)) for j in 1:n] == prev_ranges
end
