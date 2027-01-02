using ArrayInterface, LinearAlgebra, LinearSolve, OrdinaryDiffEqBDF
using OrdinaryDiffEqBDF: SciMLBase, NLNewton
using OrdinaryDiffEqDifferentiation
using SparseArrays
using Test

# Verify W = J_u + cj * J_du numerically.
J_u = sparse([1.0 0.0; 0.5 2.0])
J_du = sparse([0.0 1.0; 0.0 0.5])
cj = 3.0
W = similar(J_u)
fill!(nonzeros(W), 0)
OrdinaryDiffEqDifferentiation.dae_jacobian2W!(W, J_u, J_du, cj)
@test Matrix(W) ≈ Matrix(J_u) + cj * Matrix(J_du)

W_oop = OrdinaryDiffEqDifferentiation.dae_jacobian2W(J_u, J_du, cj)
@test Matrix(W_oop) ≈ Matrix(J_u) + cj * Matrix(J_du)

# Neither CPU representation requires the generic allocating GPU fallback.
@test !OrdinaryDiffEqDifferentiation._use_allocating_sparse_W_path(W)
@test !OrdinaryDiffEqDifferentiation._use_allocating_sparse_W_path(ones(2, 2))

@testset "Shared CSC pattern keeps stored zeros" begin
    pattern = sparse([1, 2, 2], [1, 1, 2], zeros(3), 2, 2)
    J_u, J_du, W = copy(pattern), copy(pattern), copy(pattern)
    nonzeros(J_u) .= [1.0, -3.0, 0.0]
    nonzeros(J_du) .= [0.0, 1.0, 0.0]
    OrdinaryDiffEqDifferentiation.dae_jacobian2W!(W, J_u, J_du, 3.0)
    @test Matrix(W) == [1.0 0.0; 0.0 0.0]
    @test nnz(W) == nnz(pattern)
    @test rowvals(W) == rowvals(pattern)
    OrdinaryDiffEqDifferentiation.dae_jacobian2W!(W, J_u, J_du, 1.0)
    @test nonzeros(W) == [1.0, -2.0, 0.0]
end

@testset "Equal row indices with different column layouts" begin
    J_u = sparse([1], [1], [2.0], 2, 2)
    J_du = sparse([1], [2], [3.0], 2, 2)
    W = copy(J_u)
    OrdinaryDiffEqDifferentiation.dae_jacobian2W!(W, J_u, J_du, 2.0)
    @test Matrix(W) == [2.0 6.0; 0.0 0.0]
end

@testset "Different partial patterns keep the union" begin
    u = sparse([1, 2, 3], [1, 1, 3], [2.0, 0.0, 3.0], 3, 3)
    d = sparse([1, 2], [1, 2], [-1.0, -1.0], 3, 3)
    dest = sparse([3], [1], [1.0], 3, 3)
    for shift in (2.0, 0.0, -3.0, 1.0)
        OrdinaryDiffEqDifferentiation.dae_jacobian2W!(dest, u, d, shift)
        @test Matrix(dest) == Matrix(u) + shift * Matrix(d)
        @test rowvals(dest) == [1, 2, 2, 3]
        @test length(nzrange(dest, 1)) == 2
    end
    rows, vals = rowvals(dest), nonzeros(dest)
    OrdinaryDiffEqDifferentiation.dae_jacobian2W!(dest, u, d, 2.0)
    @test rows === rowvals(dest) && vals === nonzeros(dest)
    # Moving one entry at fixed nnz must clear the old value.
    d = sparse([1, 2], [1, 3], [-1.0, -1.0], 3, 3)
    OrdinaryDiffEqDifferentiation.dae_jacobian2W!(dest, u, d, 2.0)
    @test Matrix(dest) == Matrix(u) + 2 * Matrix(d)
    @test nnz(dest) == 4

    # Combined Jacobian extraction writes back into the first operand.
    for out in (:u, :du)
        a, b = copy(u), copy(d)
        dest = out == :u ? a : b
        OrdinaryDiffEqDifferentiation.dae_jacobian2W!(dest, a, b, -1.0)
        @test Matrix(dest) == Matrix(u) - Matrix(d)
        @test nnz(dest) == 4
    end
    OrdinaryDiffEqDifferentiation.dae_jacobian2W!(dest, u, d, Inf)
    @test isequal(Matrix(dest), Matrix(u) + Inf * Matrix(d))
    @test_throws DimensionMismatch OrdinaryDiffEqDifferentiation.dae_jacobian2W!(dest, u, spzeros(2, 2), 1.0)
end

@testset "DNordsieckBDF with separate sparse partials" begin
    # The coupling is zero after the first refresh. Both rows always sum to -1.
    coupled = sparse([-2.0 1.0; 0.0 -1.0])
    uncoupled = spdiagm([-1.0, -1.0])
    function residual!(res, du, u, p, t)
        mul!(res, iszero(t) ? coupled : uncoupled, u)
        res .-= du
        return nothing
    end
    function ju!(J, du, u, p, t)
        copyto!(J, coupled)
        iszero(t) || (nonzeros(J) .= [-1.0, 0.0, -1.0])
        return nothing
    end
    jdu!(J, du, u, p, t) = copyto!(J, uncoupled)
    f = SciMLBase.DAEFunction{true}(
        residual!; jac_u = ju!, jac_du = jdu!, jac_prototype = copy(coupled)
    )
    prob = SciMLBase.DAEProblem(f, -ones(2), ones(2), (0.0, 0.25))
    alg = DNordsieckBDF(nlsolve = NLNewton(always_new = true))
    integ = init(
        prob, alg; dt = 1.0e-4, initializealg = SciMLBase.NoInit(),
        reltol = 1.0e-8, abstol = 1.0e-8
    )
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ fill(exp(-0.25), 2) rtol = 1.0e-6
    cache = integ.cache.nlsolver.cache
    @test nnz(cache.J) == 3 && nnz(cache.dae_jacobians.J_du) == 2
    @test nnz(cache.W) == 3 && iszero(cache.W[1, 2])
end


struct DiagonalCellState{T} <: AbstractVector{T}
    x::Vector{T}
end
Base.size(c::DiagonalCellState) = size(c.x)
Base.IndexStyle(::Type{<:DiagonalCellState}) = IndexLinear()
Base.getindex(c::DiagonalCellState, i::Int) = c.x[i]
Base.setindex!(c::DiagonalCellState, v, i::Int) = (c.x[i] = v)
Base.similar(::DiagonalCellState, ::Type{T}, d::Tuple{Int}) where {T} = DiagonalCellState(Vector{T}(undef, d))
ArrayInterface.zeromatrix(c::DiagonalCellState{T}) where {T} = spdiagm(zeros(T, length(c)))

@testset "LHL DAE preserves state-provided CSC without jac_prototype" begin
    f!(r, du, u, p, t) = (r .= du .+ u)
    jac!(J, du, u, p, cj, t) = (nonzeros(J) .= 1 + cj)
    for alg in (
            DNordsieckBDF(linsolve = LHLFactorization(), max_order = Val(1)),
            DImplicitEuler(linsolve = LHLFactorization()),
        )
        for proto in (spdiagm(zeros(3)), nothing)
            f = SciMLBase.DAEFunction(f!; jac = jac!, jac_prototype = proto)
            pr = SciMLBase.DAEProblem(
                f, DiagonalCellState([-1.0, -2.0, -3.0]),
                DiagonalCellState([1.0, 2.0, 3.0]), (0.0, 0.25)
            )
            sol = solve(pr, alg; dt = 0.25, adaptive = false, initializealg = SciMLBase.NoInit())
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] ≈ [0.8, 1.6, 2.4]
        end
    end
end
