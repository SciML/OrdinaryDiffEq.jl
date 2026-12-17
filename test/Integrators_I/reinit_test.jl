using OrdinaryDiffEq, DiffEqCallbacks, Test
import ODEProblemLibrary: prob_ode_2Dlinear

prob = prob_ode_2Dlinear

integrator = init(prob, Tsit5(); dt = 1 // 2^(4))
dt = integrator.dt
solve!(integrator)

u = copy(integrator.sol.u)
t = copy(integrator.sol.t)

reinit!(integrator)
integrator.dt = dt
solve!(integrator)

@test u == integrator.sol.u
@test t == integrator.sol.t

# Implicitly test if dt resets
integrator = init(prob, Tsit5())
dt = integrator.dt
solve!(integrator)

u = copy(integrator.sol.u)
t = copy(integrator.sol.t)

reinit!(integrator)
integrator.dt
solve!(integrator)

@test u == integrator.sol.u
@test t == integrator.sol.t

integrator = init(prob, Tsit5(); dt = 1 // 2^(4), tstops = [1 // 2], saveat = [1 // 4])
dt = integrator.dt
solve!(integrator)

u = copy(integrator.sol.u)
t = copy(integrator.sol.t)

reinit!(integrator)
integrator.dt = dt
solve!(integrator)

@test u == integrator.sol.u
@test t == integrator.sol.t

#callback test
g(u, p, t) = 2.0 * t - 2.0
u0 = 0.0
tspan = (0.0, 4.0)
prob = ODEProblem(g, u0, tspan)
saved_values = SavedValues(Float64, Float64)
cb = SavingCallback((u, t, integrator) -> u, saved_values)
integrator = init(prob, Tsit5(); dt = 1 // 2^(4), callback = cb)
dt = integrator.dt
solve!(integrator)

u = saved_values.saveval
t = saved_values.t
resize!(saved_values.t, 0)
resize!(saved_values.saveval, 0)
reinit!(integrator)
integrator.dt = dt
solve!(integrator)

@test u == saved_values.saveval
@test t == saved_values.t

@testset "set u0" begin
    prob = prob_ode_2Dlinear
    integrator = init(prob, Tsit5())
    u0 = prob.u0 .+ 1  # just make it different
    @test u0 != prob.u0
    reinit!(integrator, u0)
    @test integrator.u == u0
    @test integrator.sol.u[1] == u0
    @test integrator.sol.interp.timeseries[1] == u0
end

@testset "set u0 with save_idxs" begin
    save_idxs = [1]
    prob = prob_ode_2Dlinear
    integrator = init(prob, Tsit5(); save_idxs)
    u0 = prob.u0 .+ 1  # just make it different
    @test u0 != prob.u0
    reinit!(integrator, u0)
    @test integrator.u == u0
    @test integrator.sol.u[1] == u0[save_idxs]
    @test integrator.sol.interp.timeseries[1] == u0[save_idxs]
end

@testset "set t0" begin
    prob = prob_ode_2Dlinear
    integrator = init(prob, Tsit5())
    t0 = prob.tspan[1] - 1  # just make it different
    @test t0 != prob.tspan[1]
    reinit!(integrator; t0)
    @test integrator.t == t0
    @test integrator.sol.t[1] == t0
    @test integrator.sol.interp.ts[1] == t0
end

@testset "reinit with new tstops" begin
    prob = prob_ode_2Dlinear
    integrator = init(prob, Tsit5(); dt = 1 // 2^(4), tstops = [1 // 2])
    solve!(integrator)

    # Reinit with different tstops
    new_tstops = [1 // 4, 3 // 4]
    reinit!(integrator; tstops = new_tstops)
    solve!(integrator)

    # Check that solution includes the new tstops
    @test 1 // 4 ∈ integrator.sol.t
    @test 3 // 4 ∈ integrator.sol.t
end

@testset "reinit with new saveat" begin
    prob = prob_ode_2Dlinear
    integrator = init(prob, Tsit5(); dt = 1 // 2^(4), saveat = [1 // 4])
    solve!(integrator)

    # Reinit with different saveat
    new_saveat = [1 // 8, 3 // 8, 5 // 8, 7 // 8]
    reinit!(integrator; saveat = new_saveat)
    solve!(integrator)

    # Check that solution includes the new saveat points
    @test 1 // 8 ∈ integrator.sol.t
    @test 3 // 8 ∈ integrator.sol.t
    @test 5 // 8 ∈ integrator.sol.t
    @test 7 // 8 ∈ integrator.sol.t
end

@testset "reinit with new tf and numeric saveat" begin
    for tdir in (1.0, -1.0), save_end in (nothing, false, true)
        prob = ODEProblem((u, p, t) -> 1.0, 0.0, (0.0, tdir))
        integrator = init(prob, Tsit5(); saveat = 3 / 8, save_end)
        solve!(integrator)

        reinit!(integrator; tf = 2 * tdir)
        solve!(integrator)

        expected_t = collect(0.0:(3 / 8):2.0)
        if save_end !== false
            push!(expected_t, 2.0)
        end
        expected_t .*= tdir
        @test integrator.t == 2 * tdir
        @test integrator.sol.t == expected_t
        @test integrator.sol.u[end] ≈ expected_t[end]
    end
end

@testset "reinit endpoint save exclusion" begin
    for direction in (1.0, -1.0), save_end in (false, true),
            u0 in (0.0, [0.0, 0.0]), internal_stops in (false, true)
        problem = ODEProblem((u, p, t) -> one.(u), u0, (0.0, direction))
        tstops = internal_stops ? [0.125, 0.625] .* direction : Float64[]
        integrator = init(problem, Tsit5(); saveat = 3 / 8, save_end, tstops)
        solve!(integrator)
        for endpoint in (2.0, 1.5, 0.75, 1.0)
            reinit!(integrator; tf = endpoint * direction)
            solve!(integrator)
            fresh_problem = remake(problem; tspan = (0.0, endpoint * direction))
            fresh = solve(fresh_problem, Tsit5(); saveat = 3 / 8, save_end, tstops)
            @test integrator.t == endpoint * direction
            @test integrator.sol.t == fresh.t
            @test integrator.sol.u ≈ fresh.u
            if save_end === false
                @test endpoint * direction ∉ integrator.sol.t
            else
                @test integrator.sol.t[end] == endpoint * direction
            end
        end
    end
end

@testset "reinit default save_end resolution" begin
    for direction in (1.0, -1.0), save_end in (nothing, false, true)
        problem = ODEProblem((u, p, t) -> 1.0, 0.0, (0.0, direction))

        for saveat in (3 / 8, [0.5, 1.5] .* direction)
            integrator = init(problem, Tsit5(); saveat, save_end)
            solve!(integrator)
            for endpoint in (1.5, 2.0, 0.75)
                reinit!(integrator; tf = endpoint * direction)
                solve!(integrator)
                fresh = solve(
                    remake(problem; tspan = (0.0, endpoint * direction)),
                    Tsit5(); saveat, save_end
                )
                @test integrator.t == endpoint * direction
                @test integrator.sol.t == fresh.t
                @test integrator.sol.u ≈ fresh.u
            end
            reinit!(integrator)
            solve!(integrator)
            fresh_default = solve(problem, Tsit5(); saveat, save_end)
            @test integrator.t == direction
            @test integrator.sol.t == fresh_default.t
            @test integrator.sol.u ≈ fresh_default.u
        end

        init_saveat = [0.5] .* direction
        new_saveat = [0.5, 1.5] .* direction
        integrator = init(problem, Tsit5(); saveat = init_saveat, save_end)
        solve!(integrator)
        reinit!(integrator; tf = 1.5 * direction, saveat = new_saveat)
        solve!(integrator)
        fresh = solve(
            remake(problem; tspan = (0.0, 1.5 * direction)),
            Tsit5(); saveat = new_saveat, save_end
        )
        @test integrator.t == 1.5 * direction
        @test integrator.sol.t == fresh.t
        @test integrator.sol.u ≈ fresh.u

        reinit!(integrator)
        solve!(integrator)
        fresh_reset = solve(problem, Tsit5(); saveat = init_saveat, save_end)
        @test integrator.t == direction
        @test integrator.sol.t == fresh_reset.t
        @test integrator.sol.u ≈ fresh_reset.u
    end

    for direction in (1.0, -1.0)
        problem = ODEProblem((u, p, t) -> 1.0, 0.0, (0.0, direction))
        integrator = init(
            problem, Tsit5(); saveat = [0.5] .* direction, save_start = true
        )
        solve!(integrator)
        reinit!(integrator; tf = 1.5 * direction, saveat = ())
        solve!(integrator)
        fresh = solve(
            remake(problem; tspan = (0.0, 1.5 * direction)),
            Tsit5(); save_everystep = false, save_start = true
        )
        @test integrator.t == 1.5 * direction
        @test integrator.sol.t == fresh.t
        @test integrator.sol.u ≈ fresh.u
    end
end

@testset "reinit accepts a saveat of any type" begin
    problem = ODEProblem((u, p, t) -> 1.0, 0.0, (0.0, 1.0))
    callback = DiscreteCallback((u, t, integrator) -> t == 0.5, terminate!; save_positions = (false, false))
    common = (; callback, adaptive = false, dt = 0.25, save_start = false, save_everystep = false)
    # The solve ends at t = 0.5, which is saved only if the active schedule asks for it.
    schedules = (0.3, [0.25, 1.0], [0.5, 1.0], (0.25, 1.0), 0.25:0.75:1.0, [0, 1], ())
    for first_saveat in schedules, second_saveat in schedules
        integrator = init(problem, Tsit5(); common..., saveat = first_saveat)
        solve!(integrator)
        reinit!(integrator; saveat = second_saveat)
        @test solve!(integrator).t == solve(problem, Tsit5(); common..., saveat = second_saveat).t
        reinit!(integrator)
        @test solve!(integrator).t == solve(problem, Tsit5(); common..., saveat = first_saveat).t
    end
end

@testset "endpoint save with explicit saveat times" begin
    problem = ODEProblem((u, p, t) -> 1.0, 0.0, (0.0, 1.0))
    common = (; adaptive = false, dt = 0.2, saveat = [0.5, 0.55, 1.0])

    integrator = init(problem, Tsit5(); common...)
    foreach(_ -> step!(integrator), 1:3)
    SciMLBase.change_t_via_interpolation!(integrator, 0.5, Val{true})
    @test solve!(integrator).t == [0.5, 0.55, 1.0]

    # `save_on = false` overrides `saveat`, also where the solve stops.
    callback = DiscreteCallback((u, t, integrator) -> t == 0.5, terminate!; save_positions = (false, false))
    sol = solve(problem, Tsit5(); common..., callback, tstops = [0.5], save_on = false, save_start = true)
    @test sol.t == [0.0]
end

@testset "reinit replacement saveat governs early-termination endpoint" begin
    for direction in (1.0, -1.0)
        callback = DiscreteCallback(
            (u, t, integrator) -> t == 0.75 * direction, terminate!;
            save_positions = (false, false)
        )
        problem = ODEProblem((u, p, t) -> 1.0, 0.0, (0.0, direction))
        common = (; callback, adaptive = false, dt = 0.25 * direction)
        init_saveat = [0.25, 0.75] .* direction
        new_saveat = [0.25, 1.5] .* direction
        integrator = init(problem, Tsit5(); common..., saveat = init_saveat)
        solve!(integrator)
        reinit!(integrator; tf = 1.5 * direction, saveat = new_saveat)
        reused = solve!(integrator)
        fresh = solve(
            remake(problem; tspan = (0.0, 1.5 * direction)), Tsit5();
            common..., saveat = new_saveat
        )
        @test reused.retcode == fresh.retcode == ReturnCode.Terminated
        @test fresh.t == [0.25 * direction]
        @test reused.t == [0.25 * direction]
        @test length(reused.u) == 1
        @test only(reused.u) ≈ 0.25 * direction

        reinit!(integrator)
        reset = solve!(integrator)
        fresh_reset = solve(problem, Tsit5(); common..., saveat = init_saveat)
        @test reset.retcode == fresh_reset.retcode == ReturnCode.Terminated
        @test reset.t == fresh_reset.t
        @test reset.u ≈ fresh_reset.u
    end
end

@testset "reinit with new d_discontinuities" begin
    prob = prob_ode_2Dlinear
    integrator = init(prob, Tsit5(); dt = 1 // 2^(4), d_discontinuities = [1 // 2])
    solve!(integrator)

    # Reinit with different d_discontinuities
    new_d_discontinuities = [1 // 3, 2 // 3]
    reinit!(integrator; d_discontinuities = new_d_discontinuities)
    solve!(integrator)

    # The solver should handle the discontinuities correctly
    @test integrator.sol.retcode == ReturnCode.Success
end

@testset "reinit with null u0 (no state variables)" begin
    # Systems with only observed/algebraic variables (e.g. MTK models that
    # structurally simplify to zero dynamical states) have `prob.u0 === nothing`.
    # `init` coerces that to an empty working state, but `reinit!` used to feed the
    # raw `nothing` into `recursivecopy!`/`copyat_or_push!`. A callback forces the
    # real ODEIntegrator path rather than the NullODEIntegrator shortcut.
    prob = ODEProblem((du, u, p, t) -> nothing, nothing, (0.0, 1.0))
    cb = DiscreteCallback((u, t, integrator) -> false, integrator -> nothing)

    integrator = init(prob, Tsit5(); callback = cb)
    @test integrator.u == Float64[]
    solve!(integrator)
    @test integrator.sol.retcode == ReturnCode.Success

    reinit!(integrator)
    @test integrator.u == Float64[]
    solve!(integrator)
    @test integrator.sol.retcode == ReturnCode.Success
end

@testset "empty tstops after initialize callbacks" begin
    # A callback that calls `terminate!` in `initialize` empties the stop queue.
    terminate_on_init = DiscreteCallback(
        (u, t, integrator) -> false, integrator -> nothing;
        initialize = (c, u, t, integrator) ->
        terminate!(integrator, ReturnCode.ConvergenceFailure),
    )
    rhs_ts = Float64[]
    prob = ODEProblem((u, p, t) -> (push!(rhs_ts, t); -u), 1.0, (0.0, 1.0))
    for dt in (nothing, 0.1)
        empty!(rhs_ts)
        sol = solve(prob, Tsit5(); callback = terminate_on_init, dt)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test all(iszero, rhs_ts)
        @test all(iszero, sol.t)
    end

    # Without a stop or after a terminating callback, no step can be taken, so the first
    # step size is chosen only before the first step and the RHS is not evaluated past
    # `t0` until then. The callback acts only in `reinit!`, after the original `init`.
    @testset "$action, tdir = $tdir" for tdir in (1, -1),
            action in (:terminate, :terminate_success, :pop_last_stop, :terminate_failure)

        t0 = tdir == 1 ? 0.0 : 1.0
        armed = Ref(false)
        function initialize_cb(c, u, t, integrator)
            armed[] || return nothing
            if action === :terminate
                terminate!(integrator)
            elseif action === :terminate_success
                terminate!(integrator, ReturnCode.Success)
            elseif action === :terminate_failure
                terminate!(integrator, ReturnCode.ConvergenceFailure)
            else
                SciMLBase.pop_tstop!(integrator)
            end
            return nothing
        end
        cb = DiscreteCallback(
            (u, t, integrator) -> false, integrator -> nothing; initialize = initialize_cb
        )
        rhs_ts = Float64[]
        prob = ODEProblem((u, p, t) -> (push!(rhs_ts, t); -u), 1.0, (t0, t0 + tdir))
        expected_retcode = if action === :terminate
            ReturnCode.Terminated
        elseif action === :terminate_failure
            ReturnCode.ConvergenceFailure
        else
            ReturnCode.Success
        end

        integrator = init(prob, Tsit5(); callback = cb)
        armed[] = true
        empty!(rhs_ts)
        reinit!(integrator)
        sol = solve!(integrator)
        @test sol.retcode == expected_retcode
        @test all(==(t0), rhs_ts)
        @test all(==(t0), sol.t)

        # A stop added afterwards is reached if the return code allows to continue.
        tstop = t0 + tdir * 0.1
        add_tstop!(integrator, tstop)
        sol = solve!(integrator)
        @test sol.retcode == expected_retcode
        if expected_retcode == ReturnCode.Success
            @test sol.t[end] == tstop
            @test sol.u[end] ≈ exp(-(tstop - t0)) rtol = 1.0e-8
        else
            @test all(==(t0), rhs_ts)
            @test all(==(t0), sol.t)
        end

        # Fresh initialization behaves the same.
        empty!(rhs_ts)
        integrator = init(prob, Tsit5(); callback = cb)
        @test all(==(t0), rhs_ts)
        add_tstop!(integrator, tstop)
        sol = solve!(integrator)
        @test sol.retcode == expected_retcode
        if expected_retcode == ReturnCode.Success
            @test sol.t[end] == tstop
        else
            @test all(==(t0), rhs_ts)
        end
    end
end
