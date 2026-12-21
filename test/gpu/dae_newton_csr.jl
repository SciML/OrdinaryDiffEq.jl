using CUDA, OrdinaryDiffEqDifferentiation, SparseArrays, Test
using CUDA.cuSPARSE: CuSparseMatrixCSR
using OrdinaryDiffEqDifferentiation: dae_jacobian2W!

CUDA.allowscalar(false)

@testset "CUDA CSR DAE Newton assembly" begin
    @testset "Fixed pattern and stored cancellation" begin
        pattern = sparse([1, 2, 2], [1, 1, 2], ones(Float32, 3), 2, 2)
        J_u, J_du, W = (CuSparseMatrixCSR(pattern) for _ in 1:3)
        nonzeros(J_u) .= CuArray(Float32[1, -3, 0])
        nonzeros(J_du) .= CuArray(Float32[0, 1, 0])
        rows, columns, vals = W.rowPtr, W.colVal, nonzeros(W)
        dae_jacobian2W!(W, J_u, J_du, 3.0)
        @test (W.rowPtr, W.colVal, nonzeros(W)) === (rows, columns, vals)
        @test Array(nonzeros(W)) == Float32[1, 0, 0]
        dae_jacobian2W!(W, J_u, J_du, 1.0)
        @test Array(nonzeros(W)) == Float32[1, -2, 0]
    end

    @testset "Fused update of stored values" begin
        # The allocating path rounds the scaled entry to 1 before the subtraction.
        J_u = CuSparseMatrixCSR(sparse([1], [1], [-1.0f0], 1, 1))
        δ = eps(Float32)
        J_du = CuSparseMatrixCSR(sparse([1], [1], [1.0f0 - δ], 1, 1))
        W = copy(J_u)
        dae_jacobian2W!(W, J_u, J_du, Float64(1.0f0 + δ))
        @test only(Array(nonzeros(W))) == -δ^2
    end

    @testset "Different layouts share a union" begin
        J_u = CuSparseMatrixCSR(sparse([1], [1], [2.0], 2, 2))
        for (row, column) in ((1, 2), (2, 1))
            # Keep the stored count equal while changing columns or row pointers.
            W = copy(J_u)
            J_du = CuSparseMatrixCSR(sparse([row], [column], [3.0], 2, 2))
            dae_jacobian2W!(W, J_u, J_du, 2.0)
            @test Array(W) == Array(J_u) + 2 * Array(J_du)
        end
    end

    @testset "Nonfinite coefficients materialize the full result" begin
        J = CuSparseMatrixCSR(sparse([1], [1], [1.0], 2, 2))
        W = copy(J)
        dae_jacobian2W!(W, J, J, Inf)
        @test nnz(W) == 4
        @test isequal(Array(W), Array(J + Inf * J))
    end
end

@testset "Retain the current union through DAE cancellation and relocation" begin
    U = CuSparseMatrixCSR(sparse([1, 1, 2], [1, 2, 2], [2.0, 0.0, 1.0], 3, 3))
    D = CuSparseMatrixCSR(sparse([1, 3], [1, 3], [-1.0, 1.0], 3, 3))
    W = copy(U)
    for cj in (2.0, 0.0, -1.0)
        dae_jacobian2W!(W, U, D, cj)
        @test Array(W) == Array(U) + cj * Array(D)
        @test Array(W.rowPtr) == [1, 3, 4, 5]
        @test Array(W.colVal) == [1, 2, 2, 3]
    end
    D = CuSparseMatrixCSR(sparse([1, 2], [1, 3], [-1.0, 1.0], 3, 3))
    dae_jacobian2W!(W, U, D, 1.0)
    @test Array(W) == Array(U) + Array(D)
    @test Array(W.rowPtr) == [1, 3, 5, 5]
    @test nnz(W) == 4
    expected = Array(U) - Array(D)
    dae_jacobian2W!(U, U, D, -1.0)
    @test Array(U) == expected
end

using OrdinaryDiffEqBDF, CUDSS, LinearAlgebra, LinearSolve
using OrdinaryDiffEqBDF: SciMLBase, NLNewton

@testset "DNordsieckBDF with distinct CSR partials" begin
    # u₁' = -2u₁ + u₂, u₂' = -u₂, with an explicit zero at (2,1).
    A = CuSparseMatrixCSR(sparse([1, 1, 2, 2], [1, 2, 1, 2], [-2.0, 1.0, 0.0, -1.0]))
    D = CuSparseMatrixCSR(spdiagm([-1.0, -1.0]))
    function residual!(res, du, u, p, t)
        mul!(res, A, u)
        res .-= du
        return nothing
    end
    ju!(J, du, u, p, t) = copyto!(J, A)
    jdu!(J, du, u, p, t) = copyto!(J, D)
    f = SciMLBase.DAEFunction{true}(
        residual!; jac_u = ju!, jac_du = jdu!, jac_prototype = copy(A)
    )
    prob = SciMLBase.DAEProblem(f, CuArray([-3.0, -1.0]), CuArray([2.0, 1.0]), (0.0, 0.25))
    alg = DNordsieckBDF(linsolve = LUFactorization(), nlsolve = NLNewton(always_new = true))
    integ = init(
        prob, alg; dt = 1.0e-4, initializealg = SciMLBase.NoInit(),
        reltol = 1.0e-8, abstol = 1.0e-8
    )
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test Array(sol.u[end]) ≈ [exp(-0.25) + exp(-0.5), exp(-0.25)] rtol = 1.0e-6
    cache = integ.cache.nlsolver.cache
    @test nnz(cache.dae_jacobians.J_du) == 2
    @test nnz(cache.W) == 4 && iszero(Array(cache.W)[2, 1])
end
