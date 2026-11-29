using OrdinaryDiffEq, Test, ForwardDiff

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/4989
@testset "Dual tstops with Float64 tspan" begin
    prob = ODEProblem((u, p, t) -> -p[1] * u, 1.0, (0.0, 2.0), [0.5])

    f(ts) = solve(prob, Tsit5(); tstops = [ts])(2.0)
    # reference: promote tspan to the Dual type by hand
    g(ts) = solve(remake(prob; tspan = (zero(ts), 2one(ts))), Tsit5(); tstops = [ts])(2.0)

    @test ForwardDiff.derivative(f, 1.0) ≈ ForwardDiff.derivative(g, 1.0)
    # the exact solution doesn't depend on tstops, so the derivative is ~0
    @test abs(ForwardDiff.derivative(f, 1.0)) < 1.0e-5
end

@testset "Dual tstops with a stopping callback" begin
    u0 = 1.0
    function h(tstop)
        cb = DiscreteCallback(
            (u, t, integrator) -> t == tstop,
            integrator -> (integrator.p = zero(integrator.p))
        )
        prob = ODEProblem((u, p, t) -> p * u, u0, (0.0, 1.0), 1.0)
        return solve(prob, Tsit5(); callback = cb, tstops = [tstop])(1.0)
    end
    # u' = u until tstop, then u' = 0, so u(1) = exp(tstop) * u0
    @test ForwardDiff.derivative(h, 0.5) ≈ exp(0.5) * u0
end

@testset "Dual tstops that never enter the queue keep the problem's time type" begin
    f32(u, p, t::Float32) = -u
    for tspan in ((0.0f0, 1.0f0), (1.0f0, 0.0f0))
        prob = ODEProblem(f32, 1.0f0, tspan)
        control = solve(prob, Tsit5())
        stops = (
            ForwardDiff.Dual{Nothing, Float64, 1}[],
            [ForwardDiff.Dual(2.0, 1.0)],
            [ForwardDiff.Dual(-1.0, 1.0)],
        )
        for ts in stops
            sol = solve(prob, Tsit5(); tstops = ts)
            @test sol.retcode == ReturnCode.Success
            @test eltype(sol.t) === Float32
            @test eltype(sol.u) === Float32
            @test sol.t == control.t
            @test sol.u == control.u
        end
    end
end

@testset "Dual tstops on a bound after `dt` promotion are inactive" begin
    rhs(u, p, t::Float64) = -u
    for (tspan, stop) in (((1 // 10, 1 // 1), 0.1), ((0 // 1, 1 // 3), 1 / 3))
        prob = ODEProblem(rhs, 1.0, tspan)
        control = solve(prob, Tsit5(); dt = 0.01)
        ts = [ForwardDiff.Dual(stop, 0.0)]
        integrator = init(prob, Tsit5(); dt = 0.01, tstops = ts)
        solve!(integrator)
        for sol in (solve(prob, Tsit5(); dt = 0.01, tstops = ts), integrator.sol)
            @test sol.retcode == ReturnCode.Success
            @test eltype(sol.t) === Float64
            @test eltype(sol.u) === Float64
            @test sol.t == control.t
            @test sol.u == control.u
        end
    end

    stopped(ts) = solve(
        ODEProblem((u, p, t) -> -u, 1.0, (1 // 10, 1 // 1)), Tsit5();
        dt = 0.01, abstol = 1.0e-10, reltol = 1.0e-10, tstops = [ts],
        callback = DiscreteCallback((u, t, i) -> t == ts, terminate!)
    )
    # u(ts) = exp(1/10 - ts), so d/dts u(ts) = -u(ts)
    @test stopped(ForwardDiff.Dual(0.5, 1.0)).retcode == ReturnCode.Terminated
    @test ForwardDiff.derivative(ts -> stopped(ts).u[end], 0.5) ≈ -exp(0.1 - 0.5) rtol = 1.0e-6
end

@testset "Constant out-of-place rate with a Dual tstop and automatic dt" begin
    function constant_rate(ts)
        cb = DiscreteCallback((u, t, integrator) -> t == ts, integrator -> (integrator.p = zero(integrator.p)))
        return solve(ODEProblem((u, p, t) -> p, 0.0, (0.0, 1.0), 2.0), Tsit5(); callback = cb, tstops = [ts])
    end
    sol = constant_rate(ForwardDiff.Dual(0.5, 1.0))
    @test sol.retcode == ReturnCode.Success
    @test ForwardDiff.value(sol(1.0)) ≈ 1
    @test ForwardDiff.derivative(ts -> constant_rate(ts)(1.0), 0.5) ≈ 2
end

@testset "Dual tstops from problem keywords and mixed collections" begin
    rhs(u, p, t) = p + zero(u)
    stop_at(ts) = DiscreteCallback((u, t, integrator) -> t == ts, integrator -> (integrator.p = zero(integrator.p)))
    # u' = 2 until the stop and 0 afterwards, so u(1) = 2ts
    prob(; kwargs...) = ODEProblem(rhs, 0.0, (0.0, 1.0), 2.0; kwargs...)

    collections = (ts -> ts, ts -> (ts,), ts -> [ts], ts -> (0.25, ts), ts -> Real[0.25, ts])
    for collect_stops in collections
        stopped(ts) = solve(prob(), Tsit5(); callback = stop_at(ts), tstops = collect_stops(ts))
        @test stopped(ForwardDiff.Dual(0.5, 1.0)).retcode == ReturnCode.Success
        @test ForwardDiff.derivative(ts -> stopped(ts)(1.0), 0.5) ≈ 2
    end
    reversed(ts) = solve(ODEProblem(rhs, 0.0, (1.0, 0.0), 2.0), Tsit5(); callback = stop_at(ts), tstops = (0.75, ts))
    @test ForwardDiff.derivative(ts -> reversed(ts)(0.0), 0.5) ≈ 2

    stored(ts) = solve(prob(; tstops = [ts]), Tsit5(); callback = stop_at(ts))
    @test ForwardDiff.derivative(ts -> stored(ts)(1.0), 0.5) ≈ 2
    function stored_init(ts)
        integrator = init(prob(; tstops = [ts]), Tsit5(); callback = stop_at(ts))
        solve!(integrator)
        return integrator.sol(1.0)
    end
    @test ForwardDiff.derivative(stored_init, 0.5) ≈ 2

    overridden(ts) = solve(prob(; tstops = [ts]), Tsit5(); callback = stop_at(ts), tstops = [0.5])
    @test eltype(overridden(ForwardDiff.Dual(0.5, 1.0)).t) === Float64
    @test ForwardDiff.derivative(ts -> overridden(ts)(1.0), 0.5) == 0
end
