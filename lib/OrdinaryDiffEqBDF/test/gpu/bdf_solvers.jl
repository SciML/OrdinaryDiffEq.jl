#fixing gpu tolerances
using OrdinaryDiffEqBDF, CUDA, CUDSS, LinearAlgebra, SparseArrays, Test
using CUDA.cuSPARSE: CuSparseMatrixCSR
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit
CUDA.allowscalar(false)

function f_gpu!(du, u, p, t)
    @. du = p * u
    return nothing
end

u0_cpu = [1.0, 2.0]
p_cpu = [-0.5, -1.5]
u0_gpu = CuArray(u0_cpu)
p_gpu = CuArray(p_cpu)
tspan = (0.0, 1.0)

prob_cpu = ODEProblem(f_gpu!, copy(u0_cpu), tspan, p_cpu)
prob_gpu = ODEProblem(f_gpu!, copy(u0_gpu), tspan, p_gpu)

@testset "QNDF GPU" begin
    sol_cpu = solve(prob_cpu, QNDF(), abstol = 1.0e-6, reltol = 1.0e-6)
    sol_gpu = solve(prob_gpu, QNDF(), abstol = 1.0e-6, reltol = 1.0e-6)
    @test sol_gpu.u[end] isa CuArray
    @test isapprox(Array(sol_gpu.u[end]), sol_cpu.u[end], rtol = 1.0e-3)
end

# FBDF GPU - scalar indexing in _bdf_active_order fixed via _is_all_zero helper
@testset "FBDF GPU" begin
    sol_cpu = solve(prob_cpu, FBDF(), abstol = 1.0e-6, reltol = 1.0e-6)
    sol_gpu = solve(prob_gpu, FBDF(), abstol = 1.0e-6, reltol = 1.0e-6)
    @test sol_gpu.u[end] isa CuArray
    @test isapprox(Array(sol_gpu.u[end]), sol_cpu.u[end], rtol = 1.0e-3)
end

# The separated DAE Jacobian J_du is allocated from the CuSparseMatrixCSR prototype,
# which has no `fill!`
@testset "DFBDF GPU sparse jac_prototype" begin
    dae!(res, du, u, p, t) = (res .= du .+ u; nothing)
    N = 8
    prob_gpu = DAEProblem(
        DAEFunction{true}(dae!; jac_prototype = CuSparseMatrixCSR(sparse(1.0I, N, N))),
        CUDA.fill(-1.0, N), CUDA.ones(Float64, N), (0.0, 1.0)
    )
    sol_gpu = solve(prob_gpu, DFBDF(), abstol = 1.0e-6, reltol = 1.0e-6)
    @test SciMLBase.successful_retcode(sol_gpu)
    @test sol_gpu.u[end] isa CuArray
    @test isapprox(Array(sol_gpu.u[end]), fill(exp(-1), N), rtol = 1.0e-3)
end

# x' = -x, 0 = x - y has x = y = exp(-t). The first step is too large to pass the error
# test, so its attempt to land on the tstop reaches the algebraic-jump check.
@testset "$(nameof(typeof(alg))) GPU mass-matrix dense output at a tstop" for alg in (FBDF(), QNDF())
    dae!(du, u, p, t) = (mul!(du, p, u); nothing)
    jac!(J, u, p, t) = (copyto!(J, p); nothing)
    matrix = CuArray([-1.0 0.0; 1.0 -1.0])
    prob = ODEProblem(
        ODEFunction{true, SciMLBase.FullSpecialize}(
            dae!; mass_matrix = Diagonal(CuArray([1.0, 0.0])),
            jac = jac!, jac_prototype = similar(matrix)
        ),
        CuArray([1.0, 1.0]), (0.0, 1.0), matrix
    )
    sol = solve(
        prob, alg; initializealg = BrownFullBasicInit(), dt = 0.5, tstops = [0.5],
        abstol = 1.0e-10, reltol = 1.0e-8
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.nreject > 0
    @test sol.u[end] isa CuArray
    i = findfirst(==(0.5), sol.t)
    @test i !== nothing
    @test Array(sol(0.5)) == Array(sol.u[i])
    for t in (0.25, prevfloat(0.5), 0.5, 0.75, 1.0)
        @test Array(sol(t)) ≈ fill(exp(-t), 2) rtol = 1.0e-5
    end
end
