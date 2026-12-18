using OrdinaryDiffEqFIRK, OrdinaryDiffEqCore, Test

# Take the first step and let the controller respond to its rejection.
function first_rejection(prob, cb, alg; kwargs...)
    controller = OrdinaryDiffEqCore.PredictiveController(alg; discontinuity_detection = true)
    integrator = init(prob, alg; callback = cb, controller, kwargs...)
    OrdinaryDiffEqCore.loopheader!(integrator)
    OrdinaryDiffEqCore.perform_step!(integrator, integrator.cache)
    OrdinaryDiffEqCore.loopfooter!(integrator)
    rejected = !integrator.accept_step
    OrdinaryDiffEqCore.loopheader!(integrator)
    return rejected, integrator
end

@testset "AdaptiveRadau searches the rejected step for a discontinuity" begin
    # The root of t - 0.3 lies at the midpoint of the rejected step [0, 0.6].
    prob = ODEProblem((du, u, p, t) -> (du[1] = cos(10t); nothing), [1.0], (0.0, 2.0))
    cb = ContinuousCallback((u, t, integrator) -> t - 0.3, integrator -> nothing)
    # u = exp(sin(t)) stays below 1.3 + t on the rejected step [0, 0.4]: no root.
    prob_noroot = ODEProblem((u, p, t) -> cos(t) .* u, [1.0], (0.0, 0.5))
    cb_noroot = ContinuousCallback((u, t, integrator) -> u[1] - (1.3 + t), terminate!)
    for alg in (RadauIIA5(), AdaptiveRadau())
        rejected, integrator = first_rejection(
            prob, cb, alg; dt = 0.6, abstol = 1.0e-10, reltol = 1.0e-10
        )
        @test rejected
        @test integrator.is_disco_step
        @test integrator.dt ≈ 0.3 atol = 1.0e-8

        rejected, integrator = first_rejection(
            prob_noroot, cb_noroot, alg; dt = 0.4, abstol = 1.0e-8, reltol = 1.0e-8
        )
        @test rejected
        @test !integrator.is_disco_step
    end
end
