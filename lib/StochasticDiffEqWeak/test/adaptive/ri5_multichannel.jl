using OrdinaryDiffEqCore
using SciMLBase: SDEAliasSpecifier, init, step!, successful_retcode
using StochasticDiffEqWeak, Test

function two_channel_drift(u, p, t)
    return [-6u[1], zero(u[2])]
end

function two_channel_diffusion(u, p, t)
    return [0.0 0.0; 0.2 0.3]
end

function two_channel_drift!(du, u, p, t)
    du .= two_channel_drift(u, p, t)
    return nothing
end

function two_channel_diffusion!(du, u, p, t)
    du .= two_channel_diffusion(u, p, t)
    return nothing
end

struct DriftEstimateController <: OrdinaryDiffEqCore.AbstractController
    abstol::Float64
    reltol::Float64
    qmin::Float64
    qmax::Float64
    gamma::Float64
end

mutable struct DriftEstimateControllerCache{E} <: OrdinaryDiffEqCore.AbstractControllerCache
    controller::DriftEstimateController
    dtreject::Float64
    EEst::E
end

function OrdinaryDiffEqCore.setup_controller_cache(
        alg, alg_cache, controller::DriftEstimateController, ::Type{E}, disco_probs
    ) where {E}
    return DriftEstimateControllerCache{E}(controller, 0.0, oneunit(E))
end

function OrdinaryDiffEqCore.stepsize_controller!(
        integrator, cache::DriftEstimateControllerCache, alg
    )
    (; abstol, reltol, qmin, qmax, gamma) = cache.controller
    err = abs(integrator.u[1] - integrator.uprev[1] * exp(-6 * integrator.dt)) /
        (abstol + reltol * abs(integrator.uprev[1]))
    OrdinaryDiffEqCore.set_EEst!(cache, err)
    q = iszero(err) ? inv(qmax) : clamp(err^(1 / 4) / gamma, inv(qmax), inv(qmin))
    cache.dtreject = integrator.dt / q
    return q
end

function OrdinaryDiffEqCore.step_accept_controller!(
        integrator, cache::DriftEstimateControllerCache, alg, q
    )
    return integrator.dt / q
end

function OrdinaryDiffEqCore.step_reject_controller!(
        integrator, cache::DriftEstimateControllerCache, alg
    )
    integrator.dt = cache.dtreject
    return nothing
end

const RI5_EXPECTED_ERROR = ArgumentError(
    "RI5 does not provide a solver error estimate for non-diagonal noise with more than one Wiener channel; built-in controllers require adaptive = false and an explicit dt."
)

@testset "RI5 matrix noise with two Wiener channels" begin
    custom_controller = DriftEstimateController(1.0e-10, 1.0e-6, 0.2, 2.0, 0.9)
    builtin_controllers = (
        OrdinaryDiffEqCore.IController(),
        OrdinaryDiffEqCore.PIController(RI5()),
        OrdinaryDiffEqCore.PIDController(RI5()),
        OrdinaryDiffEqCore.PredictiveController(),
    )

    for (f, g) in (
            (two_channel_drift, two_channel_diffusion),
            (two_channel_drift!, two_channel_diffusion!),
        )
        prob = SDEProblem(
            f, g, [1.0, 1.0], (0.0, 1.0);
            noise_rate_prototype = zeros(2, 2), seed = UInt(667)
        )
        composite = StochasticCompositeAlgorithm((RI3(), RI5()), integrator -> 2)
        for alg in (RI5(), composite)
            @test_throws RI5_EXPECTED_ERROR solve(prob, alg; adaptive = true, dt = 1.0)
            for controller in builtin_controllers
                @test_throws RI5_EXPECTED_ERROR solve(
                    prob, alg; adaptive = true, dt = 1.0, controller
                )
            end

            sol_custom = solve(
                prob, alg; adaptive = true, dt = 0.2, controller = custom_controller
            )
            @test successful_retcode(sol_custom)
            @test sol_custom.t[end] == 1.0
            @test sol_custom.stats.nreject > 0
            @test length(unique(round.(diff(sol_custom.t); sigdigits = 12))) > 1
            @test sol_custom.u[end][1] ≈ exp(-6) atol = 1.0e-6

            sol = solve(prob, alg; adaptive = false, dt = 1 / 128)
            @test successful_retcode(sol)
            @test sol.t[end] == 1.0
            @test sol.u[end][1] ≈ exp(-6) atol = 7.0e-8
        end
    end

    u0_aliased = [1.0, 1.0]
    prob_aliased = SDEProblem(
        two_channel_drift!, two_channel_diffusion!, u0_aliased, (0.0, 1.0);
        noise_rate_prototype = zeros(2, 2), seed = UInt(667),
        alias = SDEAliasSpecifier(alias_u0 = true)
    )
    for alg in (RI5(), StochasticCompositeAlgorithm((RI3(), RI5()), integrator -> 2))
        integ = init(prob_aliased, alg; adaptive = true, dt = 0.25)
        @test_throws RI5_EXPECTED_ERROR step!(integ)
        @test integ.t == 0.0
        @test integ.u == [1.0, 1.0]
        @test prob_aliased.u0 == [1.0, 1.0]
        @test u0_aliased == [1.0, 1.0]
    end
    sol_retry = solve(prob_aliased, RI5(); adaptive = false, dt = 1 / 128)
    @test successful_retcode(sol_retry)
    @test sol_retry.u[end][1] ≈ exp(-6) atol = 7.0e-8
end
