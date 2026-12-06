#fixing gpu tolerances
using OrdinaryDiffEqBDF, CUDA, CUDSS, LinearAlgebra, SparseArrays, Test
using CUDA.cuSPARSE: CuSparseMatrixCSR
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

@testset "BDF GPU order reduction from 5 to 2" begin
    dae!(res, du, u, p, t) = (res .= du .+ u; nothing)
    dae_prob = DAEProblem(dae!, -u0_gpu, copy(u0_gpu), tspan)
    dt = 0.125
    abstol = 0.125
    stencil(t) = CuArray([1 + t + 2t^2, 2 - t - 3t^2])
    expected_norm = dt^2 * norm([4.0, -6.0]) / abstol

    for (prob, alg) in ((prob_gpu, FBDF()), (dae_prob, DFBDF()))
        @testset "$(nameof(typeof(alg)))" begin
            integ = init(prob, alg; dt, abstol, reltol = 0.0, internalnorm = (u, t) -> norm(u))
            @test integ.u isa CuArray
            cache = integ.cache
            copyto!(integ.u, stencil(integ.t + dt))
            cache.ts_tmp .= range(integ.t + dt; step = -dt, length = length(cache.ts_tmp))
            for i in 2:length(cache.ts_tmp)
                copyto!(cache.u_history[i - 1], stencil(cache.ts_tmp[i]))
            end

            cache.order = 5
            cache.terkm2, cache.terkm1, cache.terk, cache.terkp1 = 1.0, 2.0, 3.0, 4.0
            order, residual_norm = OrdinaryDiffEqBDF.choose_order!(alg, integ, cache, Val(5))
            @test order == 2
            @test residual_norm ≈ expected_norm rtol = 1.0e-12
        end
    end
end
