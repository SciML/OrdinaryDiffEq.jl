using DelayDiffEq, DDEProblemLibrary
using OrdinaryDiffEqLowOrderRK
using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqTsit5
using OrdinaryDiffEqCore: OrdinaryDiffEqCore, PIController
using SciMLBase: ReturnCode, get_proposed_dt, CommonKwargError, KeywordArgError
using Test

const prob = prob_dde_constant_2delays_ip

# total order
@testset "total order" begin
    a = Discontinuity(1, 3)

    @test a > 0
    @test a < 2
    @test a == 1

    b = Discontinuity(2.0, 2)

    @test !(a > b)
    @test a < b
    @test a != b

    c = Discontinuity(1.0, 2)

    @test a > c
    @test !(a < c)
    @test a != c
end

# simple DDE example
@testset "DDE" begin
    integrator = init(prob, MethodOfSteps(BS3()))

    # initial discontinuities
    @testset "initial" begin
        @test integrator.tracked_discontinuities == [Discontinuity(0.0, 0)]
        @test length(integrator.d_discontinuities_propagated) == 2 &&
            issubset(
            [Discontinuity(1 / 5, 1), Discontinuity(1 / 3, 1)],
            integrator.d_discontinuities_propagated.valtree
        )
        @test isempty(integrator.opts.d_discontinuities)
        @test isempty(integrator.opts.d_discontinuities_cache)
    end

    # tracked discontinuities
    @testset "tracked" begin
        solve!(integrator)

        discs = [
            Discontinuity(t, order)
                for (t, order) in (
                    (0.0, 0), (1 / 5, 1), (1 / 3, 1), (2 / 5, 2),
                    (8 / 15, 2), (3 / 5, 3),
                    (2 / 3, 2), (11 / 15, 3), (13 / 15, 3),
                )
        ]

        for (tracked, disc) in zip(integrator.tracked_discontinuities, discs)
            @test tracked.t ≈ disc.t && tracked.order == disc.order
        end
    end
end

@testset "autonomous discontinuity controller state" begin
    alg = BS3()
    controller = PIController(alg; discontinuity_detection = true)
    integrator = init(prob, MethodOfSteps(alg); controller, dt = 0.01)

    @test !integrator.is_disco_step
    @test iszero(integrator.disco_checkpoint)
    @test typeof(integrator.disco_checkpoint) === typeof(integrator.t)

    sol = solve!(integrator)
    @test sol.retcode == ReturnCode.Success

    integrator.is_disco_step = true
    integrator.disco_checkpoint = integrator.t
    reinit!(integrator)
    @test !integrator.is_disco_step
    @test iszero(integrator.disco_checkpoint)
end

@testset "discontinuity detection with a continuous callback" begin
    # u(t) = 1 / (1 + t) on [0, 1]
    f(du, u, h, p, t) = (du[1] = -h(p, t - 1)[1] * u[1]^2; nothing)
    dde = DDEProblem(f, [1.0], (p, t) -> [1.0], (0.0, 2.0); constant_lags = [1.0])
    cb = ContinuousCallback((u, t, integrator) -> t - 0.3, integrator -> nothing)
    alg = BS3()
    controller = PIController(alg; discontinuity_detection = true)

    integrator = init(dde, MethodOfSteps(alg); callback = cb, controller, dt = 0.1)
    integrator.dt = 1.0
    @test OrdinaryDiffEqCore.find_discontinuity(integrator) ≈ 0.3
    @test integrator.is_disco_step
    @test integrator.disco_checkpoint == 1.0

    # a first step of dt = 1 is rejected, and the rejection searches for the root
    integrator = init(
        dde, MethodOfSteps(alg); callback = cb, controller, dt = 1.0,
        abstol = 1.0e-10, reltol = 1.0e-10
    )
    step!(integrator)
    @test integrator.stats.nreject > 0
    sol = solve!(integrator)
    @test sol.retcode == ReturnCode.Success
    @test sol(1.0)[1] ≈ 0.5 rtol = 1.0e-7
end

@testset "discontinuity detection with a crossing in the history" begin
    # u(t - 0.05) = 0.8 at t = 0.3, and only the rejected step's history reaches past t = 0.05
    f(du, u, h, p, t) = (du[1] = -h(p, t - 1)[1] * u[1]^2; nothing)
    dde = DDEProblem(f, [1.0], (p, t) -> [1.0], (0.0, 2.0); constant_lags = [1.0])
    cb = ContinuousCallback(
        (u, t, integrator) -> integrator.f.h(integrator.p, t - 0.05)[1] - 0.8,
        integrator -> nothing
    )
    alg = Tsit5()
    controller = PIController(alg; discontinuity_detection = true)
    integrator = init(
        dde, MethodOfSteps(alg); callback = cb, controller, dt = 0.6,
        abstol = 1.0e-10, reltol = 1.0e-10
    )
    OrdinaryDiffEqCore.loopheader!(integrator)
    OrdinaryDiffEqCore.perform_step!(integrator)
    OrdinaryDiffEqCore.loopfooter!(integrator)
    @test !integrator.accept_step

    # the rejection finds the root and shortens the step to about it
    OrdinaryDiffEqCore.loopheader!(integrator)
    @test integrator.is_disco_step
    @test integrator.disco_checkpoint == 0.6
    @test integrator.dt ≈ 0.3 rtol = 1.0e-2
end

# additional discontinuities
@testset "DDE with discontinuities" begin
    integrator = init(
        prob, MethodOfSteps(BS3());
        d_discontinuities = [Discontinuity(0.3, 4), Discontinuity(0.6, 5)]
    )

    @test integrator.tracked_discontinuities == [Discontinuity(0.0, 0)]
    @test length(integrator.d_discontinuities_propagated) == 2 &&
        issubset(
        [Discontinuity(1 / 5, 1), Discontinuity(1 / 3, 1)],
        integrator.d_discontinuities_propagated.valtree
    )
    @test length(integrator.opts.d_discontinuities) == 2 &&
        issubset(
        [Discontinuity(0.3, 4), Discontinuity(0.6, 5)],
        integrator.opts.d_discontinuities.valtree
    )
    @test integrator.opts.d_discontinuities_cache ==
        [Discontinuity(0.3, 4), Discontinuity(0.6, 5)]
end

@testset "discontinuity at tspan[1]" begin
    history(p, t) = zeros(1)
    function f(du, u, h, p, t)
        du[1] = t > 0.0 ? 1.0 : 0.0
        return nothing
    end
    prob = DDEProblem(f, [0.0], history, (0.0, 2.0); constant_lags = (1.0,))
    integrator = init(
        prob, MethodOfSteps(Tsit5()); d_discontinuities = [prob.tspan[1]]
    )

    @test integrator.t == nextfloat(prob.tspan[1])
    @test integrator.fsalfirst == [1.0]

    sol = solve!(integrator)
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == prob.tspan[2]
    @test sol.u[end] ≈ [2.0]
end

@testset "discontinuity before tspan[1]" begin
    history(p, t) = ones(1)
    function f(du, u, h, p, t)
        du[1] = -h(p, t - 10.0)[1]
        return nothing
    end
    prob = DDEProblem(f, [1.0], history, (0.0, 50.0); constant_lags = (10.0,))

    sol = solve(prob, MethodOfSteps(Tsit5()); d_discontinuities = [-3.0])

    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == prob.tspan[2]
end

# discontinuities induced by callbacks
@testset "#190" begin
    cb = ContinuousCallback((u, t, integrator) -> 1, integrator -> nothing)
    integrator = init(
        prob_dde_constant_1delay_ip, MethodOfSteps(Tsit5());
        callback = cb
    )
    sol = solve!(integrator)
    for t in 0:5
        @test t ∈ sol.t
        @test Discontinuity(Float64(t), t) ∈ integrator.tracked_discontinuities
    end
end

# Float32 tspan with Float64 constant_lags keeps discontinuity times in Float32.
@testset "Float32 tspan with Float64 constant_lags" begin
    function f!(du, u, h, p, t)
        du[1] = -h(p, t - 1)[1]
        return nothing
    end
    history(p, t) = ones(Float32, 1)
    prob = DDEProblem(
        f!, ones(Float32, 1), history, (0.0f0, 5.0f0); constant_lags = [1.0]
    )
    for alg in (Tsit5(), Rosenbrock23())
        sol = solve(prob, MethodOfSteps(alg))
        @test sol.retcode == ReturnCode.Success
        @test eltype(sol.t) === Float32
        @test sol.t[end] == 5.0f0
    end
end

# OrdinaryDiffEqCore's `shift_past_discontinuity!` (PR #3392) nudges
# `integrator.t` one ULP past each discontinuity. DDE propagates a discontinuity
# at every constant-lag step; without the DDE-side override and the relaxed
# DDE/ODE sync check, the next step throws "cannot advance ODE integrator" as
# soon as integration crosses `t = n * tau`. Regression test for
# SciML/OrdinaryDiffEq.jl#3426.
@testset "constant-lag shift past discontinuity (#3426)" begin
    function bc_model(du, u, h, p, t)
        tau = 1
        d = h(p, t - tau)[3]^2
        du[1] = (1 / (1 + d)) * (0.2 - 0.3) * u[1] - 5 * u[1]
        du[2] = (1 / (1 + d)) * (1 - 0.2 + 0.3) * u[1] +
            (1 / (1 + d)) * (0.2 - 0.3) * u[2] - u[2]
        du[3] = (1 / (1 + d)) * (1 - 0.2 + 0.3) * u[2] - u[3]
        return nothing
    end
    h_3426(p, t) = ones(3)
    prob_3426 = DDEProblem(
        bc_model, [1.0, 1.0, 1.0], h_3426, (0.0, 10.0); constant_lags = [1]
    )
    for alg in (BS3(), Tsit5())
        sol = solve(prob_3426, MethodOfSteps(alg); reltol = 1.0e-7, abstol = 1.0e-10)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 10.0
    end
end

@testset "zero and wrong-sign constant lags (#4831)" begin
    f(u, h, p, t) = -h(p, t) / 2 - h(p, t - 1) / 2
    h(p, t) = 1.0

    prob = DDEProblem(f, 1.0, h, (0.0, 5.0); constant_lags = [0.0, 1.0])
    sol = solve(prob, MethodOfSteps(Tsit5()))
    ref = solve(remake(prob; constant_lags = [1.0]), MethodOfSteps(Tsit5()))
    @test sol.retcode == ReturnCode.Success
    @test sol.t == ref.t
    @test sol.u == ref.u

    g(u, h, p, t) = -h(p, t - 1)
    prob = DDEProblem(g, 1.0, h, (0.0, 5.0); constant_lags = [0.0, 1.0])
    sol = solve(prob, MethodOfSteps(BS3(); constrained = true))
    ref = solve(remake(prob; constant_lags = [1.0]), MethodOfSteps(BS3(); constrained = true))
    @test sol.retcode == ReturnCode.Success
    @test sol.t == ref.t
    @test sol.u == ref.u

    for lags in ([-1.0], [1.0, -0.5])
        prob = DDEProblem(f, 1.0, h, (0.0, 5.0); constant_lags = lags)
        @test_throws ArgumentError init(prob, MethodOfSteps(Tsit5()))
    end
end

@testset "step after an interior tstop grows from the landing step" begin
    dde = DDEProblem((u, h, p, t) -> 1.0, 0.0, (p, t) -> 0.0, (0.0, 2.0))
    tstop = 0.125 + 2.0^-16
    integrator = init(dde, MethodOfSteps(Tsit5()); dt = 0.125, dtmax = 0.125, tstops = [tstop])
    while integrator.t < tstop
        step!(integrator)
    end
    @test integrator.t == tstop
    @test get_proposed_dt(integrator) > integrator.t - integrator.tprev
    solve!(integrator)
    @test integrator.sol.t[end] == 2.0
end

@testset "MethodOfSteps rejects resume_dt_after_tstop" begin
    dde = DDEProblem((u, h, p, t) -> 1.0, 0.0, (p, t) -> 0.0, (0.0, 2.0))
    kwargs = (; tstops = [0.125 + 2.0^-16], resume_dt_after_tstop = true, kwargshandle = KeywordArgError)
    @test_throws CommonKwargError init(dde, MethodOfSteps(Tsit5()); kwargs...)
    @test_throws CommonKwargError solve(dde, MethodOfSteps(Tsit5()); kwargs...)
end
