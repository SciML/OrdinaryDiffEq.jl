using OrdinaryDiffEq, SciMLBase
# https://github.com/SciML/DiffEqBase.jl/issues/1231
@testset "Successive different callbacks in same integration step" begin
    cb = ContinuousCallback(
        (u, t, integrator) -> t - 0.0,
        (integrator) -> push!(record, 0);
        abstol = 0.0
    )

    vcb = VectorContinuousCallback(
        (out, u, t, integrator) -> out .= (t - 1.0e-8, t - 2.0e-8, t - 2.0e-7),
        (integrator, events) -> begin
            for (idx, dir) in enumerate(events)
                iszero(dir) && continue
                push!(record, idx)
            end
        end,
        3;
        abstol = 0.0
    )

    f(u, p, t) = 1.0
    u0 = 0.0

    # Forward propagation with successive events
    record = []
    tspan = (-1.0, 1.0)
    prob = ODEProblem(f, u0, tspan)
    sol = solve(prob, Tsit5(), dt = 2.0, callback = CallbackSet(cb, vcb))
    @test record == [0, 1, 2, 3]

    # Backward propagation with successive events
    record = []
    tspan = (1.0, -1.0)
    prob = ODEProblem(f, u0, tspan)
    sol = solve(prob, Tsit5(), dt = 2.0, callback = CallbackSet(cb, vcb))
    @test record == [3, 2, 1, 0]

    # https://github.com/SciML/DiffEqBase.jl/issues/1268
    # Test that callback order does not affect event detection
    function rhs!(du, u, p, t)
        du[1] = -3sin(3t)
        du[2] = -sin(t)
    end
    affect1 = (integ) -> push!(record, 1)
    affect2 = (integ) -> push!(record, 2)
    cb1 = ContinuousCallback((u, i, integ) -> u[2], affect1, affect1; rootfind = SciMLBase.LeftRootFind, abstol = 0.0)
    cb2 = ContinuousCallback((u, i, integ) -> u[1], affect2, affect2; rootfind = SciMLBase.RightRootFind, abstol = 0.0)

    record = []
    prob = ODEProblem(rhs!, ones(2), (0.0, 2π); callback = CallbackSet(cb2, cb1))
    sol = solve(prob, Tsit5())
    @test record == [2, 2, 1, 2, 2, 1, 2, 2]

    record = []
    prob = ODEProblem(rhs!, ones(2), (0.0, 2π); callback = CallbackSet(cb1, cb2))
    sol = solve(prob, Tsit5())
    @test record == [2, 2, 1, 2, 2, 1, 2, 2]
end

@testset "Discontinuity detection is opt-in" begin
    prob = ODEProblem((u, p, t) -> u, 1.0, (0.0, 2.0))

    function solve_with_callback(maybe_discontinuity)
        callback = ContinuousCallback(
            (u, t, integrator) -> t - 0.5,
            integrator -> nothing;
            maybe_discontinuity
        )
        return solve(prob, Tsit5(); callback)
    end

    sol_default = solve_with_callback(false)
    sol_discontinuity_candidate = solve_with_callback(true)
    @test sol_default.t == sol_discontinuity_candidate.t
end

@testset "Successive same event detection" begin
    @testset "affect_integrator: affect_integrator" for affect_integrator in [false, true]
        @testset "tdir: $tdir" for tdir in [1, -1]
            poly(t) = (t - 0.1) * (t - 0.4) * (t - 0.8)
            function affect!(integrator, index = 1)
                push!(record, tdir * integrator.t)
                if affect_integrator
                    # nudge t backward to see if integrator avoids repeat detection
                    integrator.t = integrator.t - tdir * 1.0e-14
                end
            end
            abstol = affect_integrator ? 1.0e-14 : 0.0

            f(u, p, t) = 1.0
            u0 = 0.0
            tspan = tdir .* (0.0, 1.0)
            prob = ODEProblem(f, u0, tspan; dt = 0.25, maxiters = 100)

            # Linear roots (can step on exact root)

            cb = ContinuousCallback(
                (u, t, integrator) -> poly(tdir * t),
                affect!; abstol
            )

            record = []
            sol = solve(prob, Tsit5(), callback = cb)
            @test record == [0.1, 0.4, 0.8]

            vcb = VectorContinuousCallback(
                (out, u, t, integrator) -> out .= (poly(tdir * t), poly(tdir * t - 0.1)),
                affect!, 2; abstol
            )

            record = []
            sol = solve(prob, Tsit5(), callback = vcb)
            @test record == [0.1, 0.2, 0.4, 0.5, 0.8, 0.9]

            # Quadratic roots (cannot step on exact root)

            cb = ContinuousCallback(
                (u, t, integrator) -> poly(t^2),
                affect!; abstol
            )

            record = []
            sol = solve(prob, Tsit5(), callback = cb)
            @test record ≈ sqrt.([0.1, 0.4, 0.8])

            vcb = VectorContinuousCallback(
                (out, u, t, integrator) -> out .= (poly(t^2), poly(t^2 - 0.1)),
                affect!, 2; abstol
            )

            record = []
            sol = solve(prob, Tsit5(), callback = vcb)
            @test record ≈ sqrt.([0.1, 0.2, 0.4, 0.5, 0.8, 0.9])
        end
    end
end

using DiffEqBase: ConditionWithDerivative
using ForwardDiff: ForwardDiff
@testset "Event times from a condition with its derivative" begin
    # u' = -u crosses 1/2 at t = log(2).
    prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 2.0))
    condition(u, t, integrator) = u - 0.5
    derivative_calls = Ref(0)
    derivative(u, t, integrator) = (derivative_calls[] += 1; -u)
    for rootfind in (SciMLBase.LeftRootFind, SciMLBase.RightRootFind)
        times = Float64[]
        callback(c) = ContinuousCallback(c, integrator -> push!(times, integrator.t); rootfind)
        solve_with(c) = solve(prob, Tsit5(); callback = callback(c), abstol = 1.0e-12, reltol = 1.0e-12)
        solve_with(condition)
        derivative_calls[] = 0
        solve_with(ConditionWithDerivative(condition, derivative))
        @test derivative_calls[] > 0
        @test times[1] ≈ log(2) rtol = 1.0e-10
        @test abs(times[2] - times[1]) <= 4 * eps(log(2))
    end
end

@testset "Successive events of an in-place system, with idxs" begin
    # x'' = -x from x(0) = 1, so x = cos(t) crosses zero at t = π/2 + kπ. The callback
    # sees only (x, v), not the third component.
    function oscillator!(du, u, p, t)
        du[1] = u[2]
        du[2] = -u[1]
        du[3] = -u[3]
        return nothing
    end
    condition(u, t, integrator) = u[1]
    derivative(u, t, integrator) = u[2]   # dx/dt = v, as computed by oscillator!
    expected = π / 2 .+ π .* (0:2)
    @testset for specialize in (SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize)
        prob = ODEProblem{true, specialize}(oscillator!, [1.0, 0.0, 1.0], (0.0, 9.0))
        function solve_with(c)
            times = Float64[]
            # No interior points, so that the counts below come from the root finding.
            callback = ContinuousCallback(
                c, integrator -> push!(times, integrator.t); idxs = 1:2, interp_points = 0
            )
            sol = solve(prob, Tsit5(); callback, abstol = 1.0e-12, reltol = 1.0e-12)
            return times, sol, callback
        end
        times_modab, sol_modab, _ = solve_with(condition)
        times_newton, sol_newton, callback = solve_with(ConditionWithDerivative(condition, derivative))
        @test times_newton ≈ expected rtol = 1.0e-9
        @test times_newton ≈ times_modab rtol = 1.0e-12
        @test sol_newton.stats.ncondition < sol_modab.stats.ncondition

        # The wrapping of the callbacks under `AutoSpecialize` keeps the derivative.
        integrator = init(prob, Tsit5(); callback)
        @test only(integrator.opts.callback.continuous_callbacks).condition isa ConditionWithDerivative
    end
end

@testset "Sensitivity of an event time located with the derivative" begin
    # u' = -p u from u(0) = 1 reaches 1/2 at t = log(2) / p.
    condition(u, t, integrator) = u[1] - 0.5
    derivative(u, t, integrator) = -integrator.p * u[1]
    callback = ContinuousCallback(ConditionWithDerivative(condition, derivative), terminate!)
    function event_time(p)
        prob = ODEProblem((du, u, p, t) -> (du[1] = -p * u[1]; nothing), [one(p)], (0.0, 3.0), p)
        return solve(prob, Tsit5(); callback, abstol = 1.0e-12, reltol = 1.0e-12).t[end]
    end
    for p in (0.7, 1.3)
        @test event_time(p) ≈ log(2) / p rtol = 1.0e-10
        @test ForwardDiff.derivative(event_time, p) ≈ -log(2) / p^2 rtol = 1.0e-8
    end
end

@testset "Condition that depends on the parameter only after some time" begin
    # Up to t = 1/4 the condition is a plain number, also with a dual parameter. Then it
    # crosses zero at t = 1/4 + sqrt(p).
    condition(u, t, integrator) = t < 0.25 ? -1.0 : (t - 0.25)^2 / integrator.p - 1
    derivative(u, t, integrator) = t < 0.25 ? 0.0 : 2 * (t - 0.25) / integrator.p
    decay!(du, u, p, t) = (du[1] = -p * u[1]; nothing)
    @testset for specialize in (SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize),
            c in (condition, ConditionWithDerivative(condition, derivative))

        callback = ContinuousCallback(c, terminate!; interp_points = 0)
        function event_time(p)
            prob = ODEProblem{true, specialize}(decay!, [one(p)], (0.0, 2.0), p)
            return solve(prob, Tsit5(); callback, adaptive = false, dt = 2.0).t[end]
        end
        @test event_time(0.7) ≈ 0.25 + sqrt(0.7)
        @test ForwardDiff.derivative(event_time, 0.7) ≈ 1 / (2 * sqrt(0.7))
    end
end

@testset "New event time when the parameter of a callback changes" begin
    # u = t reaches the level at t = level.
    level = Ref(0.0)
    condition(u, t, integrator) = u - level[]
    derivative(u, t, integrator) = 1.0
    callback = ContinuousCallback(ConditionWithDerivative(condition, derivative), terminate!)
    prob = ODEProblem((u, p, t) -> 1.0, 0.0, (0.0, 2.0))
    for l in (0.5, 1.5, 0.5)
        level[] = l
        @test solve(prob, Tsit5(); callback).t[end] ≈ l
    end
end
