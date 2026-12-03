using ADTypes: AutoFiniteDiff
using CUDA: CUDA, CuArray
using CUDA.cuSPARSE: CuSparseMatrixCSC, CuSparseMatrixCSR
using LinearAlgebra: Diagonal, I
using OrdinaryDiffEqDefault: ODEFunction, ODEProblem, DefaultImplicitODEAlgorithm,
    DefaultODEAlgorithm, solve, successful_retcode
using SparseArrays: sparse
using Test: @test, @testset

CUDA.allowscalar(false)
n = 501
rates = [isodd(i) ? 1.0 : 1000.0 for i in 1:n]
decay!(du, u, p, t) = (@. du = -p * u)
pattern = sparse(Diagonal(ones(n)))
csr = CuSparseMatrixCSR(pattern)
csc = CuSparseMatrixCSC(pattern)

function test_prototype(prototype, rates, slot)
    # A nonidentity mass matrix starts the automatic algorithms on the stiff branch.
    @testset "$(typeof(prototype)) / $route" for (route, algs, mass_matrix, tend) in (
            ("DefaultImplicitODEAlgorithm", (DefaultImplicitODEAlgorithm(autodiff = AutoFiniteDiff()),), I, 0.002),
            ("DefaultODEAlgorithm", (DefaultODEAlgorithm(),), 2I, 0.004),
            ("solve(prob)", (), 2I, 0.004),
        )
        f = ODEFunction(decay!; jac_prototype = prototype, mass_matrix)
        prob = ODEProblem(f, CuArray(ones(length(rates))), (0.0, tend), CuArray(rates))
        sol = solve(prob, algs...; abstol = 1.0e-9, reltol = 1.0e-7, maxiters = 1000)
        @test successful_retcode(sol)
        @test unique(sol.alg_choice) == [slot]
        @test (sol.stats.njacs > 0) == (slot == 5)
        @test maximum(abs, Array(sol.u[end]) .- exp.(-rates .* 0.002)) < 1.0e-5
    end
    return
end

@testset "cuSPARSE without CUDSS" begin
    test_prototype(csr, rates, 6)
end

using CUDSS: CUDSS

@testset "cuSPARSE with CUDSS" begin
    test_prototype(csr, rates, 5)
    test_prototype(csc, rates, 6)
    test_prototype(CuArray(ones(n, n)), rates, 6)
end
