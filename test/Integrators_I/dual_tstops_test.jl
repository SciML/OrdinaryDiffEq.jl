using OrdinaryDiffEq, Test, ForwardDiff, StaticArrays, SciMLBase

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
    function constant_rate(ts; kwargs...)
        cb = DiscreteCallback((u, t, integrator) -> t == ts, integrator -> (integrator.p = zero(integrator.p)))
        return solve(ODEProblem((u, p, t) -> p, 0.0, (0.0, 1.0), 2.0), Tsit5(); callback = cb, tstops = [ts], kwargs...)
    end
    sol = constant_rate(ForwardDiff.Dual(0.5, 1.0))
    @test sol.retcode == ReturnCode.Success
    @test ForwardDiff.value(sol(1.0)) ≈ 1
    @test ForwardDiff.derivative(ts -> constant_rate(ts)(1.0), 0.5) ≈ 2

    # second order in the tstop: u(1) = 2ts, so the second derivative is 0
    for kw in ((;), (; dt = 0.1))
        @test ForwardDiff.hessian(v -> constant_rate(v[1]; kw...)(1.0), [0.5]) ≈ [0.0;;] atol = 1.0e-12
        @test ForwardDiff.derivative(
            ts -> ForwardDiff.derivative(t2 -> constant_rate(t2; kw...)(1.0), ts), 0.5
        ) ≈ 0 atol = 1.0e-12
    end

    # u(1) = p0 * ts; nest the parameter and tstop tags in both orders
    function mixed(p0, ts)
        cb = DiscreteCallback((u, t, integrator) -> t == ts, integrator -> (integrator.p = zero(integrator.p)))
        return solve(ODEProblem((u, p, t) -> p, 0.0, (0.0, 1.0), p0), Tsit5(); callback = cb, tstops = [ts])(1.0)
    end
    @test ForwardDiff.derivative(p0 -> ForwardDiff.derivative(ts -> mixed(p0, ts), 0.5), 2.0) ≈ 1
    @test ForwardDiff.derivative(ts -> ForwardDiff.derivative(p0 -> mixed(p0, ts), 2.0), 0.5) ≈ 1

    for wrap in (x -> SA[x], x -> [x])
        function array_rate(ts)
            cb = DiscreteCallback((u, t, integrator) -> t == ts, integrator -> (integrator.p = zero(integrator.p)))
            prob = ODEProblem((u, p, t) -> wrap(p), wrap(0.0), (0.0, 1.0), 2.0)
            return solve(prob, Tsit5(); callback = cb, tstops = [ts])(1.0)[1]
        end
        @test ForwardDiff.derivative(array_rate, 0.5) ≈ 2
    end

    @test_throws OrdinaryDiffEq.OrdinaryDiffEqCore.TypeNotConstantError solve(
        ODEProblem((u, p, t) -> 2.0, 0.0f0, (0.0f0, 1.0f0)), Tsit5(); tstops = [ForwardDiff.Dual(0.5f0, 1.0f0)]
    )

    # abstract Dual or `Union{}` rate eltypes are type errors, not lifts
    d = ForwardDiff.Dual(1.0, 1.0)
    for prob in (
            ODEProblem((u, p, t) -> ForwardDiff.Dual[p], [0.0], (0.0, 1.0), d),
            ODEProblem((u, p, t) -> ForwardDiff.Dual[u[1]], [d], (0.0, 1.0)),
            ODEProblem((u, p, t) -> ForwardDiff.Dual{Nothing}[u[1]], [d], (0.0, 1.0)),
            ODEProblem((u, p, t) -> Union{}[], [d], (0.0, 1.0)),
        )
        @test_throws OrdinaryDiffEq.OrdinaryDiffEqCore.TypeNotConstantError solve(prob, Tsit5())
    end
end

struct WrappedNumber{T} <: Number
    x::T
end
SciMLBase.value(::Type{WrappedNumber{T}}) where {T} = T
Base.convert(::Type{WrappedNumber{T}}, x::Number) where {T} = WrappedNumber{T}(x)

@testset "Only Dual state types lift primal rates" begin
    (; _can_lift_dual, _lift_primal_rate) = OrdinaryDiffEq.OrdinaryDiffEqCore
    D = ForwardDiff.Dual{Nothing, Float64, 1}
    DD = ForwardDiff.Dual{Int, D, 1}
    @test _can_lift_dual(D, Float64)
    @test _can_lift_dual(DD, Float64)
    @test _can_lift_dual(DD, ForwardDiff.Dual{Int, Float64, 1})
    @test !_can_lift_dual(D, Float32)
    @test !_can_lift_dual(Float64, Float64)
    @test !_can_lift_dual(D, ForwardDiff.Dual)
    @test !_can_lift_dual(D, Union{})
    @test !_can_lift_dual(ForwardDiff.Dual, Float64)
    @test !_can_lift_dual(ForwardDiff.Dual{Nothing, ForwardDiff.Dual, 1}, Float64)
    @test _lift_primal_rate(DD, 2.0) === DD(2.0)
    @test _lift_primal_rate(SVector{1, D}, SA[2.0]) === SA[D(2.0)]

    # non-Dual numbers whose `value(::Type)` unwraps must not be lifted
    @test SciMLBase.value(WrappedNumber{Float64}) === Float64
    @test !_can_lift_dual(WrappedNumber{Float64}, Float64)
    @test _lift_primal_rate(WrappedNumber{Float64}, 2.0) === 2.0
    @test _lift_primal_rate(Vector{WrappedNumber{Float64}}, [2.0]) == [2.0]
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

struct CallableTstop{T}
    t::T
end
(c::CallableTstop)(p, tspan) = [c.t]

@testset "Callable dual tstops with Float64 tspan" begin
    prob = ODEProblem((u, p, t) -> -p[1] * u, 1.0, (0.0, 2.0), [0.5])

    f(ts) = solve(prob, Tsit5(); tstops = (p, tspan) -> [ts])(2.0)
    g(ts) = solve(remake(prob; tspan = (zero(ts), 2one(ts))), Tsit5(); tstops = [ts])(2.0)
    @test ForwardDiff.derivative(f, 1.0) ≈ ForwardDiff.derivative(g, 1.0)
    @test abs(ForwardDiff.derivative(f, 1.0)) < 1.0e-5

    rhs(u, p, t) = p + zero(u)
    stop_at(ts) = DiscreteCallback((u, t, integrator) -> t == ts, integrator -> (integrator.p = zero(integrator.p)))
    prob_stop(; kwargs...) = ODEProblem(rhs, 0.0, (0.0, 1.0), 2.0; kwargs...)
    for make_stops in (
            ts -> (p, tspan) -> ts,
            ts -> (p, tspan) -> (ts,),
            ts -> (p, tspan) -> [ts],
            ts -> (p, tspan) -> (0.25, ts),
            ts -> (p, tspan) -> Real[0.25, ts],
            ts -> (p, tspan) -> (x for x in (ts,)),
            ts -> CallableTstop(ts),
        )
        stopped(ts) = solve(prob_stop(), Tsit5(); callback = stop_at(ts), tstops = make_stops(ts))
        @test stopped(ForwardDiff.Dual(0.5, 1.0)).retcode == ReturnCode.Success
        @test ForwardDiff.derivative(ts -> stopped(ts)(1.0), 0.5) ≈ 2
    end

    # Reversed tspan
    reversed(ts) = solve(ODEProblem(rhs, 0.0, (1.0, 0.0), 2.0), Tsit5(); callback = stop_at(ts), tstops = (p, tspan) -> (0.75, ts))
    @test ForwardDiff.derivative(ts -> reversed(ts)(0.0), 0.5) ≈ 2

    # Parameter-dependent callable tstops (including zero-partial stop when differentiating w.r.t. another parameter)
    function param_stop(pvec)
        cb = DiscreteCallback(
            (u, t, integrator) -> t == pvec[2],
            integrator -> (integrator.p = (zero(integrator.p[1]), integrator.p[2]))
        )
        p_ode = ODEProblem((u, p, t) -> p[1] + zero(u), 0.0, (0.0, 1.0), (pvec[1], pvec[2]); tstops = (p, tspan) -> [p[2]])
        return solve(p_ode, Tsit5(); callback = cb)(1.0)
    end
    @test ForwardDiff.gradient(param_stop, [2.0, 0.5]) ≈ [0.5, 2.0]
    @test ForwardDiff.derivative(k -> param_stop([k, 0.5]), 2.0) ≈ 0.5
    @test ForwardDiff.derivative(ts -> param_stop([2.0, ts]), 0.5) ≈ 2.0

    # In-place ODE with callable Dual tstops
    function rhs!(du, u, p, t)
        du[1] = -p[1] * u[1]
    end
    prob_iip = ODEProblem(rhs!, [1.0], (0.0, 2.0), [0.5])
    f_iip(ts) = solve(prob_iip, Tsit5(); tstops = (p, tspan) -> [ts])(2.0)[1]
    g_iip(ts) = solve(remake(prob_iip; tspan = (zero(ts), 2one(ts))), Tsit5(); tstops = [ts])(2.0)[1]
    @test ForwardDiff.derivative(f_iip, 1.0) ≈ ForwardDiff.derivative(g_iip, 1.0)

    # Inactive callable Dual tstops keep Float32 time type
    f32(u, p, t::Float32) = -u
    for stops in (
            (p, tspan) -> ForwardDiff.Dual{Nothing, Float64, 1}[],
            (p, tspan) -> [ForwardDiff.Dual(2.0, 1.0)],
            (p, tspan) -> [ForwardDiff.Dual(-1.0, 1.0)],
        )
        sol = solve(ODEProblem(f32, 1.0f0, (0.0f0, 1.0f0)), Tsit5(); tstops = stops)
        @test sol.retcode == ReturnCode.Success
        @test eltype(sol.t) === Float32
        @test eltype(sol.u) === Float32
    end

    # Stored in prob.kwargs, init/solve!, and overridden by eager tstops
    stored(ts) = solve(prob_stop(; tstops = (p, tspan) -> [ts]), Tsit5(); callback = stop_at(ts))
    @test ForwardDiff.derivative(ts -> stored(ts)(1.0), 0.5) ≈ 2
    function stored_init(ts)
        integrator = init(prob_stop(; tstops = (p, tspan) -> [ts]), Tsit5(); callback = stop_at(ts))
        solve!(integrator)
        return integrator.sol(1.0)
    end
    @test ForwardDiff.derivative(stored_init, 0.5) ≈ 2
    overridden(ts) = solve(prob_stop(; tstops = (p, tspan) -> [ts]), Tsit5(); callback = stop_at(ts), tstops = [0.5])
    @test eltype(overridden(ForwardDiff.Dual(0.5, 1.0)).t) === Float64
    @test ForwardDiff.derivative(ts -> overridden(ts)(1.0), 0.5) == 0

    # Stop on a dt-promoted bound stays inactive
    rhs_f64(u, p, t::Float64) = -u
    sol_bd = solve(
        ODEProblem(rhs_f64, 1.0, (1 // 10, 1 // 1)), Tsit5();
        dt = 0.01, tstops = (p, tspan) -> [ForwardDiff.Dual(0.1, 0.0)]
    )
    @test sol_bd.retcode == ReturnCode.Success
    @test eltype(sol_bd.t) === Float64

    # Callable tstops object is preserved in integrator.opts.tstops_cache
    cb_cache = (p, tspan) -> [ForwardDiff.Dual(0.5, 1.0)]
    integ = init(prob, Tsit5(); tstops = cb_cache)
    @test integ.opts.tstops_cache === cb_cache
end
