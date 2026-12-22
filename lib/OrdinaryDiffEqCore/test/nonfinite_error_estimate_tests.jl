using OrdinaryDiffEqCore, OrdinaryDiffEqBDF, OrdinaryDiffEqFIRK, OrdinaryDiffEqTsit5,
    SciMLBase, Test
using OrdinaryDiffEqCore: DEVerbosity, IController, PIController, PIDController,
    PredictiveController, accept_step_controller, set_EEst!, step_reject_controller!,
    stepsize_controller!
import OrdinaryDiffEqCore.SciMLLogging as SciMLLogging

# A step whose stage values overflow yields a NaN or infinite error estimate. The
# controllers must reject such a step and retry with a smaller, finite `dt`.

const standard_controllers = (
    "I" => IController(),
    "PI" => PIController(0.7, 0.4),
    "PID PI42" => PIDController(0.6, -0.2),
    "PID H211PI" => PIDController(1 // 6, 1 // 6),
    "PID H312PID" => PIDController(1 // 18, 1 // 9, 1 // 18),
    "PID retry_cap" => PIDController(0.6, -0.2; retry_cap = 0.1),
    "PID clamp limiter" => PIDController(0.6, -0.2; limiter = x -> clamp(x, 0.2, 2.0)),
)

# These accept steps with arbitrarily large finite error, so only the rejection
# of a non-finite error estimate keeps them from accepting NaN states.
const degenerate_controllers = (
    "PID accept_safety < limiter(0)" => PIDController(0.6, -0.2; accept_safety = 0.1),
    "PID beta1 = 0" => PIDController(0.0, 0.2),
    "PID beta1 < 0" => PIDController(-0.3, 0.2),
)

@testset "Rejection of a non-finite error estimate" begin
    prob = ODEProblem((du, u, p, t) -> (du .= -u; nothing), [1.0], (0.0, 1.0))
    @testset "$name, EEst = $EEst" for (name, controller) in
            (standard_controllers..., degenerate_controllers...), EEst in (NaN, Inf)
        integrator = init(prob, Tsit5(); dt = 0.1, controller)
        set_EEst!(integrator, EEst)
        stepsize_controller!(integrator, integrator.alg)
        @test !accept_step_controller(integrator, integrator.alg)
        step_reject_controller!(integrator, integrator.alg)
        @test isfinite(integrator.dt)
        @test 0 < integrator.dt < 0.1
        if controller isa PIDController
            factor = controller.limiter(0.0)
            if controller.retry_cap !== nothing
                factor = min(factor, controller.retry_cap)
            end
            @test integrator.dt ≈ 0.1 * factor
        end
    end
    @testset "$(nameof(typeof(alg))), $name, EEst = $EEst" for (alg, name, controller) in (
                (RadauIIA5(), "Predictive", PredictiveController()),
                (QNDF1(), "PID PI42", PIDController(0.6, -0.2)),
            ),
            EEst in (NaN, Inf)
        integrator = init(prob, alg; dt = 0.1, controller)
        set_EEst!(integrator, EEst)
        stepsize_controller!(integrator, integrator.alg)
        @test !accept_step_controller(integrator, integrator.alg)
        step_reject_controller!(integrator, integrator.alg)
        @test isfinite(integrator.dt)
        @test 0 < integrator.dt < 0.1
    end
end

@testset "Recovery from a NaN error estimate" begin
    # The first trial step with dt = 100 overflows and gives a NaN error estimate.
    # Exact solution: u(t) = 1 / sqrt(2t + 1/100).
    f!(du, u, p, t) = (du .= -u .^ 3; nothing)
    f(u, p, t) = -u .^ 3
    u_end = 1 / sqrt(2 + 1 / 100)
    @testset "$name, iip = $iip" for (name, controller) in standard_controllers,
            iip in (true, false)
        prob = ODEProblem{iip}(iip ? f! : f, [10.0], (0.0, 1.0))
        sol = solve(prob, Tsit5(); dt = 100.0, save_everystep = false, controller)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.nreject > 0
        @test sol.u[end][1] ≈ u_end rtol = 5.0e-2
    end
end

@testset "Limiter argument type with rational controller options" begin
    # The first trial step with dt = 0.25 gives an infinite error estimate. The
    # limiter receives a floating-point factor also with rational `qmin`.
    # Exact solution: u(t) = 1 / sqrt(2t + 1/100).
    limiter(x::Float64) = clamp(x, 1 / 128, 2.0)
    controller = PIDController(0.5, 0.0; qmin = 1 // 4, limiter)
    prob = ODEProblem((u, p, t) -> -u .^ 3, [10.0], (0.0, 1.0))
    sol = solve(prob, Tsit5(); controller, dt = 0.25, reltol = 1.0e-5, abstol = 1.0e-7)
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.nreject > 0
    @test sol.u[end][1] ≈ 10 / sqrt(201) rtol = 1.0e-4
end

@testset "Finite-time blow-up fails cleanly" begin
    # The solution 1 / (1 - t) blows up at t = 1.
    prob = ODEProblem((u, p, t) -> u^2, 1.0, (0.0, 2.0))
    verbose = DEVerbosity(SciMLLogging.None())
    @testset "$name" for (name, controller) in
        (standard_controllers..., degenerate_controllers...)
        sol = solve(prob, Tsit5(); controller, verbose)
        @test sol.retcode in (ReturnCode.Unstable, ReturnCode.DtLessThanMin)
    end
end
