using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqCore, DiffEqBase, Test, LinearSolve, ADTypes
import ODEProblemLibrary: prob_ode_linear

# Device-linsolve remake support for Rodas5P (prerequisite for DiffEqGPU vector-time
# adaptive ensembles). DiffEqGPU configures the packed trajectory algorithm with
# `SciMLBase.remake(alg; linsolve = <device factorization>)` while OrdinaryDiffEq
# keeps its regular Rosenbrock cache and the default ForwardDiff autodiff.
@testset "Rodas5P device-linsolve remake" begin
    alg = Rodas5P()
    @test hasproperty(alg, :linsolve)
    @test isnothing(alg.linsolve)
    @test alg.autodiff isa AutoForwardDiff

    # Swap in a device/alternative linear solver algorithm via remake, keeping the
    # rest of the algorithm (cache shape, autodiff) unchanged.
    device_alg = SciMLBase.remake(alg; linsolve = LUFactorization())
    @test device_alg.linsolve isa LUFactorization
    @test device_alg.autodiff isa AutoForwardDiff
    @test device_alg.max_jac_age == alg.max_jac_age
    @test device_alg.step_limiter! === alg.step_limiter!
    @test device_alg.stage_limiter! === alg.stage_limiter!

    # init must build the regular Rosenbrock cache carrying the remade linsolve.
    prob = ODEProblem((du, u, p, t) -> (du .= -u), [1.0, 2.0], (0.0, 1.0))
    integrator = SciMLBase.init(
        prob, device_alg; dt = 0.1, abstol = 1.0e-6, reltol = 1.0e-6, save_everystep = false
    )
    cache = integrator.cache
    @test cache isa OrdinaryDiffEqRosenbrock.RosenbrockCache
    @test cache.alg.linsolve isa LUFactorization
    @test cache.alg.autodiff isa AutoForwardDiff

    # solve! must run to completion with the remade (device) linear solver.
    sol = SciMLBase.solve!(integrator)
    @test SciMLBase.successful_retcode(sol)
end
