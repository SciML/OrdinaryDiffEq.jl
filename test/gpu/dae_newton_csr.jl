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

    @testset "Different layouts fall back to sparse addition" begin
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
