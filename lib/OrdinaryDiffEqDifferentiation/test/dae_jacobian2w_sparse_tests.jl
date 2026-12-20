using OrdinaryDiffEqDifferentiation
using SparseArrays
using Test

# CPU sparse path uses broadcast; verify W = J_u + cj * J_du numerically.
# GPU CSR (allocating path) is covered by monorepo test/gpu/dae_tests.jl.
J_u = sparse([1.0 0.0; 0.5 2.0])
J_du = sparse([0.0 1.0; 0.0 0.5])
cj = 3.0
W = similar(J_u)
fill!(nonzeros(W), 0)
OrdinaryDiffEqDifferentiation.dae_jacobian2W!(W, J_u, J_du, cj)
@test Matrix(W) ≈ Matrix(J_u) + cj * Matrix(J_du)

W_oop = OrdinaryDiffEqDifferentiation.dae_jacobian2W(J_u, J_du, cj)
@test Matrix(W_oop) ≈ Matrix(J_u) + cj * Matrix(J_du)

# CPU sparse takes the broadcast path (fast_scalar_indexing storage); a dense
# matrix is not sparse at all. Real cuSPARSE types subtype AbstractSparseMatrix
# with GPU nonzeros storage and take the allocating path (covered on GPU CI).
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
