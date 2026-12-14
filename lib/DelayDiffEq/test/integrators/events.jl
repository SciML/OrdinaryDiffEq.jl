using DelayDiffEq, DDEProblemLibrary, DiffEqDevTools, DiffEqCallbacks
using OrdinaryDiffEqTsit5
using OrdinaryDiffEqVerner
using Test

const prob = prob_dde_constant_1delay_scalar
const alg = MethodOfSteps(Tsit5(); constrained = false)

# continuous callback
@testset "continuous" begin
    cb = ContinuousCallback(
        (u, t, integrator) -> t - 2.6, # Event when event_f(t,u,k) == 0
        integrator -> (integrator.u = -integrator.u)
    )

    sol1 = solve(prob, alg, callback = cb)
    ts = findall(x -> x ≈ 2.6, sol1.t)
    @test length(ts) == 2
    @test sol1.u[ts[1]] == -sol1.u[ts[2]]
    @test sol1(
        2.6;
        continuity = :right
    ) ≈ -sol1(2.6; continuity = :left) atol = 2.0e-5

    # fails on 32bit?!
    # see https://github.com/SciML/DelayDiffEq.jl/pull/180
    if Int === Int64
        sol2 = solve(prob, alg, callback = cb, dtmax = 0.01)
        ts = findall(x -> x ≈ 2.6, sol2.t)
        @test length(ts) == 2
        @test sol2.u[ts[1]] == -sol2.u[ts[2]]
        @test sol2(2.6; continuity = :right) ≈
            -sol2(2.6; continuity = :left)

        sol3 = appxtrue(sol1, sol2)
        @test sol3.errors[:L2] < 1.5e-2
        @test sol3.errors[:L∞] < 3.5e-2
    end
end

# discrete callback
@testset "discrete" begin
    # Automatic absolute tolerances
    cb = AutoAbstol()

    sol1 = solve(prob, alg, callback = cb)
    sol2 = solve(prob, alg, callback = cb, dtmax = 0.01)
    sol3 = appxtrue(sol1, sol2)

    @test sol3.errors[:L2] < 1.4e-3
    @test sol3.errors[:L∞] < 4.1e-3

    # Terminate early
    cb = DiscreteCallback((u, t, integrator) -> t == 4, terminate!)
    sol = @test_logs solve(prob, alg; callback = cb, tstops = [4.0])
    @test sol.t[end] == 4
end

@testset "callback jump enters the history" begin
    function bolus_f(du, u, h, p, t)
        du[1] = -1.5 * u[1]
        du[2] = 1.5 * h(p, t - 10)[1] - u[2] / 30
        return nothing
    end
    bolus_h(p, t) = zeros(2)
    bolus_prob = DDEProblem(
        bolus_f, [10.0, 0.0], bolus_h, (0.0, 24.0); constant_lags = (10.0,)
    )
    bolus(save_positions) = DiscreteCallback(
        (u, t, integrator) -> t == 12.0,
        integrator -> (integrator.u[1] += 20.0);
        save_positions,
    )
    common = (; tstops = [12.0], abstol = 1.0e-12, reltol = 1.0e-12)

    reference = solve(bolus_prob, alg; common..., callback = bolus((true, true)))
    for save_positions in ((true, false), (false, true), (false, false))
        sol = solve(bolus_prob, alg; common..., callback = bolus(save_positions))
        @test maximum(
            abs(sol(t)[2] - reference(t)[2]) for t in range(22.0, 24.0; length = 201)
        ) < 1.0e-8
    end

    # the history keeps both sides of the jump whatever the output was asked for
    integrator = init(bolus_prob, alg; common..., callback = bolus((false, false)))
    solve!(integrator)
    history = integrator.integrator.sol
    @test count(isequal(12.0), history.t) == 2
    @test issorted(history.t)

    # the returned solution carries only what `save_positions` asked for
    @test solve(
        bolus_prob, alg; common..., callback = bolus((false, true))
    )(12.0 + 1.0e-8)[1] > 19.9
    unsaved = solve(bolus_prob, alg; common..., callback = bolus((false, false)))
    @test count(isequal(12.0), unsaved.t) == 1
    @test unsaved(12.0 + 1.0e-8)[1] < 0.1
    @test solve(
        bolus_prob, alg; common..., callback = bolus((true, false))
    )(12.0 + 1.0e-8)[1] < 0.1
end

@testset "manual derivative_discontinuity! enters the history" begin
    # Issue #5321: a change flagged between step! calls must land in the history
    # exactly like the same change applied by a callback.
    Ka, k, D, td, lag = 0.5, 0.2, 10.0, 2.0, 10.0
    function bolus_f!(du, u, h, p, t)
        du[1] = -Ka * u[1]
        du[2] = Ka * h(p, t - lag)[1] - k * u[2]
        return nothing
    end
    bolus_h(p, t) = zeros(2)
    function exact(t)
        s = t - td - lag
        return s < 0 ? 0.0 : Ka * D / (k - Ka) * (exp(-Ka * s) - exp(-k * s))
    end

    for constant_lags in ((), (lag,))
        prob = DDEProblem(bolus_f!, zeros(2), bolus_h, (0.0, 20.0); constant_lags)
        opts = (; abstol = 1.0e-10, reltol = 1.0e-10)

        integrator = init(prob, MethodOfSteps(Tsit5()); tstops = [td], opts...)
        while integrator.t < td
            step!(integrator)
        end
        integrator.u[1] += D
        derivative_discontinuity!(integrator, true)
        solve!(integrator)
        loop = integrator.sol.u[end][2]

        cb = PresetTimeCallback([td], integ -> (integ.u[1] += D))
        callback = solve(prob, MethodOfSteps(Tsit5()); callback = cb, opts...).u[end][2]

        @test loop ≈ callback rtol = 1.0e-8
        @test callback ≈ exact(20.0) rtol = 1.0e-6
    end
end

@testset "save discontinuity" begin
    f(du, u, h, p, t) = (du .= 0)
    prob = DDEProblem(f, [0.0], nothing, (0.0, 1.0))

    condition(u, t, integrator) = t == 0.5
    global iter
    function affect!(integrator)
        integrator.u[1] += 100
        global iter = integrator.iter
    end
    cb = DiscreteCallback(condition, affect!)
    sol = solve(prob, MethodOfSteps(Tsit5()), callback = cb, tstops = [0.5])
    @test sol.t[iter + 1] == sol.t[iter + 2]
    @test sol.u[iter + 1] == [0.0]
    @test sol.u[iter + 2] != [0.0]
end

# Issue #341: PeriodicCallback support for DDEIntegrator
@testset "periodic callback" begin
    # Simple DDE with constant delay
    function f(du, u, h, p, t)
        du[1] = -u[1] + h(p, t - 1.0)[1]
    end
    h(p, t) = [1.0]
    prob = DDEProblem(f, [1.0], h, (0.0, 10.0); constant_lags = [1.0])

    # Count how many times the callback is triggered
    counter = Ref(0)
    function affect!(integrator)
        counter[] += 1
    end
    cb = PeriodicCallback(affect!, 1.0)

    sol = solve(prob, MethodOfSteps(Tsit5()), callback = cb)
    @test sol.retcode == ReturnCode.Success
    # Should be triggered approximately 10 times (at t=1,2,3,...,10)
    @test counter[] >= 9
end

# Issue SciML/DifferentialEquations.jl#1124: PresetTimeCallback was skipped when
# a propagated-discontinuity tstop drifted (by float roundoff from compounded
# constant lags) to within 10*eps of the user tstop. The discontinuity-handling
# cleanup eagerly popped *any* nearby tstop, swallowing the user's preset tstop
# along with the propagated one. Vern9 is used because the order-7 path
# `5*0.2 + 2*4 = 9.0` is below Vern9's order-tracking limit but above Tsit5's,
# so propagation reaches the collision time on this trivial problem.
@testset "preset time callback near propagated discontinuity (#1124)" begin
    f(du, u, h, p, t) = (du .= 0)
    h(p, t) = [0.0]

    fired = Ref(0)
    preset = PresetTimeCallback([9.0], integ -> (fired[] += 1))

    prob = DDEProblem(
        f, [0.0], h, (0.0, 12.0);
        constant_lags = [0.2, 4.0], callback = preset
    )

    sol = solve(prob, MethodOfSteps(Vern9()))
    @test sol.retcode == ReturnCode.Success
    @test fired[] == 1
    @test 9.0 in sol.t
end
