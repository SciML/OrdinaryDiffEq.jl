using OrdinaryDiffEqTsit5, OrdinaryDiffEqRosenbrock, SciMLBase, Test
import DiffEqBase

# Tests for the `sign_at_zero` hook of `ContinuousCallback` and `VectorContinuousCallback`.
#
# Without a hook, a condition that is exactly 0 has a sign of 0, and a sign of 0 never starts
# an event. So a crossing that starts from exactly 0 is not detected. Each case below asserts
# the miss without the hook (today's behaviour, which stays the default) and the detection
# with the hook. The hook gives the sign of every value within the callback's `abstol` of 0
# (the zero band), not only of an exact zero; case 8 needs the band.

const ALGS = (Tsit5(), Rodas5P())
const KINDS = (:cc, :vcc)
const TOL = (abstol = 1.0e-10, reltol = 1.0e-10)

# Build a `ContinuousCallback`, or a `VectorContinuousCallback` with the same surface as
# event 1 and an event 2 that never fires, from one scalar condition. `up` runs for an
# upcrossing and `down` for a downcrossing; `nothing` ignores that direction.
function make_callback(kind, condition, up, down; hook = nothing, kwargs...)
    if kind === :cc
        return ContinuousCallback(condition, up, down; sign_at_zero = hook, kwargs...)
    end
    function vcondition(out, u, t, integrator)
        out[1] = condition(u, t, integrator)
        out[2] = 1.0
        return nothing
    end
    function vaffect!(integrator, events)
        events[2] == 0 || error("event 2 must never fire")
        events[1] == 1 && up !== nothing && up(integrator)
        events[1] == -1 && down !== nothing && down(integrator)
        return nothing
    end
    vhook = hook === nothing ? nothing :
        (u, t, integrator, idx) -> idx == 1 ? hook(u, t, integrator) : 0
    return VectorContinuousCallback(vcondition, vaffect!, 2; sign_at_zero = vhook, kwargs...)
end

@testset "Case 1: touching contact, $kind, $(nameof(typeof(alg)))" for kind in KINDS, alg in ALGS
    # Two balls in a line, touching and at rest: x1 = x2 = 0, gap = x1 - x2 = 0. At t = 1 a
    # kick gives ball 2 a velocity towards ball 1. The collision (elastic, equal masses)
    # swaps the velocities. The balls never overlap, so at a gap of exactly 0 the state is on
    # the positive side.
    function f!(du, u, p, t)
        du[1] = u[2]
        du[2] = 0.0
        du[3] = u[4]
        du[4] = 0.0
        return nothing
    end
    function run(hook)
        collisions = Float64[]
        function collide!(integrator)
            push!(collisions, integrator.t)
            integrator.u[2], integrator.u[4] = integrator.u[4], integrator.u[2]
            return nothing
        end
        gap = make_callback(kind, (u, t, integrator) -> u[1] - u[3], nothing, collide!; hook)
        # The collision is at t = 1 too, and a step ends there again: kick only once.
        kicked = Ref(false)
        kick = DiscreteCallback(
            (u, t, integrator) -> t == 1.0 && !kicked[],
            integrator -> (kicked[] = true; integrator.u[4] = 1.0)
        )
        prob = ODEProblem(f!, [0.0, 0.0, 0.0, 0.0], (0.0, 3.0))
        sol = solve(prob, alg; callback = CallbackSet(gap, kick), tstops = [1.0], TOL...)
        return sol, collisions
    end

    sol, collisions = run(nothing)
    @test SciMLBase.successful_retcode(sol)
    @test isempty(collisions)                         # missed: the gap starts at exactly 0

    sol, collisions = run((u, t, integrator) -> 1)
    @test SciMLBase.successful_retcode(sol)
    @test length(collisions) == 1
    @test collisions[1] ≈ 1.0 atol = 1.0e-12
    @test sol.u[end][1] - sol.u[end][3] ≈ 2.0 atol = 1.0e-8  # ball 1 moves away at speed 1
    @test minimum(u -> u[1] - u[3], sol.u) ≥ -1.0e-12
end

@testset "Case 2: bouncing ball past its Zeno time, $kind, $(nameof(typeof(alg)))" for kind in KINDS, alg in ALGS
    # The affect writes x = 0 exactly and reverses the velocity. When the impact speed is
    # below `vrest`, the ball comes to rest: x = 0, v = 0, and gravity is off (p[1] = 1).
    # The floor is impenetrable, so the hook puts a ball at x == 0 on the positive side.
    e, g, vrest = 0.8, 9.81, 0.05
    t1 = sqrt(2 / g)
    zeno_time = t1 + 2t1 * e / (1 - e)
    function f!(du, u, p, t)
        du[1] = u[2]
        du[2] = p[1] == 1 ? 0.0 : -g
        return nothing
    end
    function run(hook; kwargs...)
        bounces = Float64[]
        function bounce!(integrator)
            push!(bounces, integrator.t)
            v = integrator.u[2]
            integrator.u[1] = 0.0
            if abs(v) < vrest
                integrator.u[2] = 0.0
                integrator.p[1] = 1.0
            else
                integrator.u[2] = -e * v
            end
            return nothing
        end
        cb = make_callback(kind, (u, t, integrator) -> u[1], nothing, bounce!; hook, kwargs...)
        prob = ODEProblem(f!, [1.0, 0.0], (0.0, 2zeno_time), [0.0])
        sol = solve(prob, alg; callback = cb, TOL...)
        return sol, bounces
    end
    ball_side(u, t, integrator) = 1
    no_fall_through(sol) = minimum(u -> u[1], sol.u) ≥ -1.0e-8
    function test_at_rest(sol, bounces)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 2zeno_time
        @test no_fall_through(sol)
        @test all(>(0), diff(bounces))                # no repeated events
        @test length(bounces) < 100
        @test bounces[end] < zeno_time
        @test sol.u[end] == [0.0, 0.0]                # at rest on the floor
        return nothing
    end

    # `repeat_nudge = 0` without the hook: after a bounce the condition is exactly 0, so the
    # step after it has no sign, and a short bounce inside that step is missed.
    sol, bounces = run(nothing; repeat_nudge = 0)
    @test !no_fall_through(sol)

    sol, bounces = run(ball_side; repeat_nudge = 0)
    test_at_rest(sol, bounces)

    # The default `repeat_nudge` without the hook falls through with Tsit5 but not with
    # Rodas5P at these tolerances, so that baseline is not part of this test. With the hook,
    # the ball comes to rest with both solvers.
    sol, bounces = run(ball_side)
    test_at_rest(sol, bounces)
end

@testset "Case 3: initial condition on the surface, $kind, $(nameof(typeof(alg)))" for kind in KINDS, alg in ALGS
    # A tank starts with its level exactly at the threshold and fills at rate p[1]. When the
    # level goes above the threshold, the inlet closes. While the inlet is open, a level at
    # the threshold is below it (it is about to rise).
    threshold = 1.0
    f!(du, u, p, t) = (du[1] = p[1]; nothing)
    function run(hook)
        closes = Float64[]
        close!(integrator) = (push!(closes, integrator.t); integrator.p[1] = 0.0)
        cb = make_callback(kind, (u, t, integrator) -> u[1] - threshold, close!, nothing; hook)
        prob = ODEProblem(f!, [threshold], (0.0, 2.0), [1.0])
        sol = solve(prob, alg; callback = cb, TOL...)
        return sol, closes
    end
    level_side(u, t, integrator) = integrator.p[1] > 0 ? -1 : 1

    sol, closes = run(nothing)
    @test isempty(closes)                             # missed: the level starts at the threshold
    @test sol.u[end][1] ≈ threshold + 2.0             # and the tank fills for the whole run

    sol, closes = run(level_side)
    @test SciMLBase.successful_retcode(sol)
    # `threshold + t` rounds to `threshold` until t is about eps/2: the level leaves there
    @test length(closes) == 1
    @test closes[1] ≈ 0.0 atol = 1.0e-12
    @test sol.u[end][1] ≈ threshold atol = 1.0e-12
end

@testset "Case 4: affect clamps the state to a limit, $kind, $(nameof(typeof(alg)))" for kind in KINDS, alg in ALGS
    # Anti-windup: an integrator state z' = e(t) with an upper limit of 0.5. The error e is 1
    # up to t = 1 and -1 after (continuous from the left, so that the step that ends at the
    # tstop t = 1 does not see the new value). At the limit the affect clamps z to exactly 0.5 and
    # saturates (p[1] = 1): z' = min(e, 0). The state leaves the limit at t = 1, and that
    # crossing releases the saturation. While saturated, a state at the limit is on the
    # positive side; otherwise it is on the negative side.
    #
    # With a smooth error that changes sign inside a step (e = cos(t)), the interpolant of
    # that step can go below the limit before the sign change. The hook then detects that
    # as a departure, and the clamp and release chatter. See the notes of the PR.
    zmax = 0.5
    e(t) = t <= 1 ? 1.0 : -1.0
    f!(du, u, p, t) = (du[1] = p[1] == 1 ? min(e(t), 0.0) : e(t); nothing)
    function run(hook)
        clamps = Float64[]
        releases = Float64[]
        clamp!(integrator) = (
            push!(clamps, integrator.t);
            integrator.u[1] = zmax; integrator.p[1] = 1.0
        )
        release!(integrator) = (push!(releases, integrator.t); integrator.p[1] = 0.0)
        cb = make_callback(kind, (u, t, integrator) -> u[1] - zmax, clamp!, release!; hook)
        prob = ODEProblem(f!, [0.0], (0.0, 3.0), [0.0])
        sol = solve(prob, alg; callback = cb, tstops = [1.0], TOL...)
        return sol, clamps, releases
    end
    limit_side(u, t, integrator) = integrator.p[1] == 1 ? 1 : -1

    sol, clamps, releases = run(nothing)
    @test clamps ≈ [0.5]
    @test isempty(releases)                           # missed: the state starts at the limit

    sol, clamps, releases = run(limit_side)
    @test SciMLBase.successful_retcode(sol)
    @test clamps ≈ [0.5]
    @test length(releases) == 1
    @test releases[1] ≈ 1.0 atol = 1.0e-12
    @test maximum(u -> u[1], sol.u) ≤ zmax
    @test sol.u[end][1] ≈ zmax - 2.0 atol = 1.0e-8
end

@testset "Case 5: a quantity held at zero by a mode flag, $kind, $(nameof(typeof(alg)))" for kind in KINDS, alg in ALGS
    # A slip speed s is held at exactly 0 while p[1] = 1 (stuck). A time event at t = 1
    # releases it, and a force then accelerates it: s' = 1. The crossing when it starts to
    # move records the slip start and sets p[2] = 1 (slipping). Before the slip starts, a
    # speed of exactly 0 is on the negative side (the force will move it to positive).
    f!(du, u, p, t) = (du[1] = p[1] == 1 ? 0.0 : 1.0; nothing)
    function run(hook)
        starts = Float64[]
        start!(integrator) = (push!(starts, integrator.t); integrator.p[2] = 1.0)
        cb = make_callback(kind, (u, t, integrator) -> u[1], start!, nothing; hook)
        release = DiscreteCallback((u, t, integrator) -> t == 1.0, integrator -> (integrator.p[1] = 0.0))
        prob = ODEProblem(f!, [0.0], (0.0, 2.0), [1.0, 0.0])
        sol = solve(prob, alg; callback = CallbackSet(cb, release), tstops = [1.0], TOL...)
        return sol, starts
    end
    slip_side(u, t, integrator) = integrator.p[2] == 1 ? 1 : -1

    sol, starts = run(nothing)
    @test isempty(starts)                             # missed: the speed starts at exactly 0

    sol, starts = run(slip_side)
    @test SciMLBase.successful_retcode(sol)
    @test length(starts) == 1
    @test starts[1] ≈ 1.0 atol = 1.0e-12
    @test sol.u[end][1] ≈ 1.0
end

@testset "Case 6: direction follows the hook, $(nameof(typeof(alg)))" for alg in ALGS
    # u starts at exactly 0 and moves with speed `speed`. The hook returns `side` until the
    # callback fires and `-side` after (the state is then on the other side).
    @testset "ContinuousCallback, hook = $side, speed = $speed" for side in (-1, 1), speed in (-1.0, 1.0)
        ups = Float64[]
        downs = Float64[]
        fired = Ref(false)
        cb = ContinuousCallback(
            (u, t, integrator) -> u[1],
            integrator -> (fired[] = true; push!(ups, integrator.t)),
            integrator -> (fired[] = true; push!(downs, integrator.t));
            sign_at_zero = (u, t, integrator) -> fired[] ? -side : side
        )
        prob = ODEProblem((du, u, p, t) -> (du[1] = speed; nothing), [0.0], (0.0, 1.0))
        sol = solve(prob, alg; callback = cb, TOL...)
        @test SciMLBase.successful_retcode(sol)
        if side == -1 && speed > 0       # from below to positive: upcrossing
            @test ups == [0.0] && isempty(downs)
        elseif side == 1 && speed < 0    # from above to negative: downcrossing
            @test downs == [0.0] && isempty(ups)
        else                             # moves away on the side the hook gave: no event
            @test isempty(ups) && isempty(downs)
        end
    end

    @testset "VectorContinuousCallback mask" begin
        # Three conditions start at exactly 0. u1 moves up from the negative side, u2 moves
        # down from the positive side, and u3 moves up from the positive side (no event).
        masks = Vector{Int8}[]
        times = Float64[]
        fired = falses(3)
        sides = (-1, 1, 1)
        cb = VectorContinuousCallback(
            (out, u, t, integrator) -> (out .= u; nothing),
            (integrator, events) -> (
                push!(masks, collect(events)); push!(times, integrator.t);
                fired .|= events .!= 0
            ),
            3;
            sign_at_zero = (u, t, integrator, idx) -> fired[idx] ? -sides[idx] : sides[idx]
        )
        prob = ODEProblem((du, u, p, t) -> (du .= (1.0, -1.0, 1.0); nothing), zeros(3), (0.0, 1.0))
        sol = solve(prob, alg; callback = cb, TOL...)
        @test SciMLBase.successful_retcode(sol)
        @test masks == [Int8[1, -1, 0]]
        @test times == [0.0]
    end
end

@testset "Case 7: two blocks and a wall, $kind, $(nameof(typeof(alg))), M = $M" for kind in KINDS, alg in ALGS, M in (1.0, 100.0)
    # Two blocks on a frictionless surface, with a fixed wall at x = 0. The small block (mass
    # 1, width w) rests with its left face exactly against the wall. The large block (mass M)
    # slides in at speed 1 and hits it at t = 1. The small block then has zero clearance on
    # both sides, so all the elastic collisions occur at t = 1, until the large block moves
    # away faster than the small block. The count is 3 for M = 1 and 31 for M = 100. The
    # bodies never overlap, so at a gap of exactly 0 the state is on the positive side.
    # u = [x, v, X, V]: left face and speed of the small block, then of the large block.
    w = 0.2
    function f!(du, u, p, t)
        du[1] = u[2]
        du[2] = 0.0
        du[3] = u[4]
        du[4] = 0.0
        return nothing
    end
    gap_wall(u, t, integrator) = u[1]
    gap_blocks(u, t, integrator) = u[3] - (u[1] + w)
    collide_blocks(v, V) = (((1 - M) * v + 2M * V) / (1 + M), ((M - 1) * V + 2v) / (1 + M))
    # The analytic result: apply the collision maps in turn until no collision can occur.
    function analytic()
        v, V, n = 0.0, -1.0, 0
        while v > V || v < 0
            v, V = v > V ? collide_blocks(v, V) : (-v, V)
            n += 1
        end
        return n, v, V
    end
    function run(hook)
        collisions = Float64[]
        function hit_wall!(integrator)
            push!(collisions, integrator.t)
            integrator.u[2] = -integrator.u[2]
            return nothing
        end
        function hit_blocks!(integrator)
            push!(collisions, integrator.t)
            integrator.u[2], integrator.u[4] = collide_blocks(integrator.u[2], integrator.u[4])
            return nothing
        end
        cb = if kind === :cc
            CallbackSet(
                ContinuousCallback(gap_wall, nothing, hit_wall!; sign_at_zero = hook),
                ContinuousCallback(gap_blocks, nothing, hit_blocks!; sign_at_zero = hook)
            )
        else
            function vaffect!(integrator, events)
                events[1] == -1 && hit_wall!(integrator)
                events[2] == -1 && hit_blocks!(integrator)
                return nothing
            end
            VectorContinuousCallback(
                (out, u, t, integrator) -> (
                    out[1] = gap_wall(u, t, integrator); out[2] = gap_blocks(u, t, integrator)
                ),
                vaffect!, 2;
                sign_at_zero = hook === nothing ? nothing : (u, t, integrator, idx) -> hook(u, t, integrator)
            )
        end
        prob = ODEProblem(f!, [0.0, 0.0, w + 1.0, -1.0], (0.0, 3.0))
        sol = solve(prob, alg; callback = cb, TOL...)
        return sol, collisions
    end
    n, v, V = analytic()

    sol, collisions = run(nothing)
    @test SciMLBase.successful_retcode(sol)
    # Missed: the wall gap starts at exactly 0, so only the first collision fires, and the
    # small block goes through the wall
    @test length(collisions) == 1
    @test sol.u[end][1] < 0

    sol, collisions = run((u, t, integrator) -> 1)
    @test SciMLBase.successful_retcode(sol)
    @test length(collisions) == n
    @test all(t -> abs(t - 1.0) <= 1.0e-12, collisions)
    @test sol.u[end][2] ≈ v atol = 1.0e-8
    @test sol.u[end][4] ≈ V atol = 1.0e-8
    @test minimum(u -> gap_wall(u, 0.0, nothing), sol.u) ≥ -1.0e-12
    @test minimum(u -> gap_blocks(u, 0.0, nothing), sol.u) ≥ -1.0e-12
end

@testset "Case 8: a value held near zero after a LeftRootFind event, $kind, $(nameof(typeof(alg)))" for kind in KINDS, alg in ALGS
    # A speed v moves down (v' = -1) and crosses 0 at t = 0.7. The downcrossing makes it stick
    # (v' = 0), so v keeps the value that LeftRootFind left: not 0, but a tiny value on the
    # side it came from. A time event at t = 2 drives it up (v' = 1). The hook returns the
    # side that the last event gave, so that the departure is an upcrossing at t = 2. The
    # held value is in the zero band (within the callback's `abstol` of 0), where the hook
    # gives the sign; an exactly-zero rule would read the tiny value as positive and miss it.
    # p = [mode, side]: mode 0 moving down, 1 stuck, 2 driven up.
    f!(du, u, p, t) = (du[1] = p[1] == 0 ? -1.0 : p[1] == 1 ? 0.0 : 1.0; nothing)
    function run(hook)
        downs, ups = Float64[], Float64[]
        down!(integrator) = (push!(downs, integrator.t); integrator.p .= (1.0, -1.0))
        up!(integrator) = (push!(ups, integrator.t); integrator.p[2] = 1.0)
        cb = make_callback(
            kind, (u, t, integrator) -> u[1], up!, down!; hook,
            rootfind = SciMLBase.LeftRootFind
        )
        drive = DiscreteCallback((u, t, integrator) -> t == 2.0, integrator -> (integrator.p[1] = 2.0))
        prob = ODEProblem(f!, [0.7], (0.0, 3.0), [0.0, 1.0])
        sol = solve(prob, alg; callback = CallbackSet(cb, drive), tstops = [2.0], TOL...)
        return sol, downs, ups
    end
    side(u, t, integrator) = integrator.p[2]

    sol, downs, ups = run(nothing)
    @test SciMLBase.successful_retcode(sol)
    @test length(downs) == 1
    held = sol(1.5)[1]
    @test 0 < held <= 10eps()                         # not 0, but in the zero band
    @test isempty(ups)                                # missed: the held value reads as positive

    sol, downs, ups = run(side)
    @test SciMLBase.successful_retcode(sol)
    @test length(downs) == 1
    @test downs[1] ≈ 0.7 atol = 1.0e-12
    @test 0 < abs(sol(1.5)[1]) <= 10eps()
    @test length(ups) == 1
    @test ups[1] ≈ 2.0 atol = 1.0e-12
    @test sol.u[end][1] ≈ 1.0 atol = 1.0e-10
end

@testset "Hook that breaks the contract does not loop, $(nameof(typeof(alg)))" for alg in ALGS
    # This hook still says "below" after the upcrossing has fired. The event would repeat at
    # the same time with no progress; the repeat is dropped.
    ups = Ref(0)
    cb = ContinuousCallback(
        (u, t, integrator) -> u[1], integrator -> (ups[] += 1), nothing;
        sign_at_zero = (u, t, integrator) -> -1
    )
    prob = ODEProblem((du, u, p, t) -> (du[1] = 1.0; nothing), [0.0], (0.0, 1.0))
    sol = solve(prob, alg; callback = cb, TOL...)
    @test SciMLBase.successful_retcode(sol)
    @test ups[] == 1

    events = Ref(0)
    vcb = VectorContinuousCallback(
        (out, u, t, integrator) -> (out[1] = u[1]; nothing), (integrator, ev) -> (events[] += 1), 1;
        sign_at_zero = (u, t, integrator, idx) -> -1
    )
    sol = solve(prob, alg; callback = vcb, TOL...)
    @test SciMLBase.successful_retcode(sol)
    @test events[] == 1
end

find_callback_allocs(integrator, cb) = @allocations DiffEqBase.find_callback_time(integrator, cb, 1)

@testset "No allocations with a hook, $kind, $(nameof(typeof(alg)))" for kind in KINDS, alg in ALGS
    # Julia does not specialize a method on a function argument that the method only passes
    # on. So if a hook helper in DiffEqBase gets the hook as a separate argument, in place of
    # reading it from the callback, each hook call is a dynamic dispatch, and a
    # `VectorContinuousCallback` allocates in the step after an event.
    cb = make_callback(
        kind, (u, t, integrator) -> u[1], integrator -> nothing, integrator -> nothing;
        hook = (u, t, integrator) -> u[2] >= 0 ? 1 : -1
    )
    # A harmonic oscillator that starts on the surface x = 0 and moves up
    prob = ODEProblem((du, u, p, t) -> (du[1] = u[2]; du[2] = -u[1]; nothing), [0.0, 1.0], (0.0, 10.0))

    # The first step: the condition at `tprev` is exactly 0, so the hook gives its sign
    integrator = init(prob, alg; callback = cb, adaptive = false, dt = 0.01)
    step!(integrator)
    @test integrator.tprev == 0.0
    @test integrator.event_last_time == 0
    find_callback_allocs(integrator, cb)
    @test find_callback_allocs(integrator, cb) == 0

    # The step after the event at t = π: the hook gives the sign in place of the nudge
    integrator = init(prob, alg; callback = cb, adaptive = false, dt = 0.01)
    while integrator.event_last_time == 0
        step!(integrator)
    end
    @test integrator.t ≈ π atol = 1.0e-6
    step!(integrator)
    @test integrator.event_last_time == 0
    integrator.event_last_time = 1
    find_callback_allocs(integrator, cb)
    @test find_callback_allocs(integrator, cb) == 0
end

@testset "The default hook is `nothing`" begin
    cb = ContinuousCallback((u, t, integrator) -> u[1], identity)
    @test cb.sign_at_zero === nothing
    vcb = VectorContinuousCallback((out, u, t, integrator) -> nothing, (integrator, ev) -> nothing, 2)
    @test vcb.sign_at_zero === nothing
end
