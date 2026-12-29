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

@testset "DFBDF GPU sparse jac_prototype with a combined jac" begin
    dae!(res, du, u, p, t) = (res .= du .+ u; nothing)
    N = 8
    prototype = CuSparseMatrixCSR(spdiagm(0 => ones(N), 1 => zeros(N - 1)))
    prototype_values = nonzeros(prototype)
    @test nnz(prototype) == 2N - 1
    function dae_jac!(J, du, u, p, cj, t)
        nonzeros(J) .= (1 + cj) .* prototype_values
        return nothing
    end
    prob_gpu = DAEProblem(
        DAEFunction{true}(dae!; jac = dae_jac!, jac_prototype = prototype),
        CUDA.fill(-1.0, N), CUDA.ones(Float64, N), (0.0, 1.0)
    )
    integ = init(prob_gpu, DFBDF(), abstol = 1.0e-6, reltol = 1.0e-6)
    J_du = integ.cache.nlsolver.cache.dae_jacobians.J_du
    row_ptr, col_val = J_du.rowPtr, J_du.colVal
    sol_gpu = solve!(integ)
    @test SciMLBase.successful_retcode(sol_gpu)
    @test sol_gpu.u[end] isa CuArray
    @test isapprox(Array(sol_gpu.u[end]), fill(exp(-1), N), rtol = 1.0e-3)
    @test J_du isa CuSparseMatrixCSR
    @test J_du.rowPtr === row_ptr
    @test J_du.colVal === col_val
    @test Array(J_du.rowPtr) == Array(prototype.rowPtr)
    @test Array(J_du.colVal) == Array(prototype.colVal)
    @test Array(nonzeros(J_du)) == Array(prototype_values)
end

@testset "DFBDF GPU mixed differential and algebraic variables" begin
    differential = CuArray([1.0, 0.0])
    offset = CuArray([0.0, 1.0])
    dae!(res, du, u, p, t) = (res .= du .* differential .+ u .- offset; nothing)
    prototype = CuSparseMatrixCSR(spdiagm(0 => ones(2), 1 => zeros(1)))
    prob_gpu = DAEProblem(
        DAEFunction{true}(dae!; jac_prototype = prototype),
        CuArray([-1.0, 0.0]), CuArray([1.0, 1.0]), (0.0, 0.25);
        differential_vars = [true, false],
    )
    sol_gpu = solve(prob_gpu, DFBDF(); abstol = 1.0e-6, reltol = 1.0e-6)
    @test SciMLBase.successful_retcode(sol_gpu)
    @test isapprox(Array(sol_gpu.u[end]), [exp(-0.25), 1.0], rtol = 1.0e-3)
end
