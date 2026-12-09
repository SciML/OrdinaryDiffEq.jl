using OrdinaryDiffEqTsit5, OrdinaryDiffEqRosenbrock, SciMLBase, Test

# A `DiscreteCallback` resets a state to exactly 0. A continuous callback on that state must
# fire when the state leaves 0. Without a `sign_at_zero` hook, the condition at the start of
# the step that leaves 0 is exactly 0, its sign is 0, and a sign of 0 never starts an event.
# The reset comes from a `DiscreteCallback`, so `repeat_nudge` and the continuous callback's
# own affects have no part in the miss.
#
# The model is x' = p, x(0) = 1, p = -1. At t = 0.5 a discrete event sets x = 0.
#   variant 1: p = 0 holds x at 0; at t = 1 p = +1, so x leaves 0 upwards.
#   variant 2: p = 0 holds x at 0; at t = 1 p = -1, so x leaves 0 downwards.
#   variant 3: p = +1 at the reset, so x leaves 0 upwards at t = 0.5, with no hold.

const ALGS = (Tsit5(), Rodas5P())
const KINDS = (:cc, :vcc)
const TOL = (abstol = 1.0e-10, reltol = 1.0e-10)

function f!(du, u, p, t)
    du[1] = p[1]
    return nothing
end

# Solve one variant. Return the times of the upcrossing and downcrossing affects, and for a
# `VectorContinuousCallback` the direction masks. The vector callback has the surface x as
# event 1 and an event 2 that never fires.
function run(kind, alg, variant, hook)
    up = Float64[]
    down = Float64[]
    masks = Vector{Int8}[]
    if kind === :cc
        cb = ContinuousCallback(
            (u, t, integrator) -> u[1],
            integrator -> push!(up, integrator.t),
            integrator -> push!(down, integrator.t);
            sign_at_zero = hook
        )
    else
        function vcondition(out, u, t, integrator)
            out[1] = u[1]
            out[2] = 1.0
            return nothing
        end
        function vaffect!(integrator, events)
            push!(masks, copy(events))
            events[1] == 1 && push!(up, integrator.t)
            events[1] == -1 && push!(down, integrator.t)
            return nothing
        end
        vhook = hook === nothing ? nothing :
            (u, t, integrator, idx) -> idx == 1 ? hook(u, t, integrator) : 0
        cb = VectorContinuousCallback(vcondition, vaffect!, 2; sign_at_zero = vhook)
    end
    function reset!(integrator)
        integrator.u[1] = 0.0
        integrator.p[1] = variant == 3 ? 1.0 : 0.0
        return nothing
    end
    function release!(integrator)
        variant == 3 || (integrator.p[1] = variant == 1 ? 1.0 : -1.0)
        return nothing
    end
    cbs = CallbackSet(
        cb,
        DiscreteCallback((u, t, integrator) -> t == 0.5, reset!),
        DiscreteCallback((u, t, integrator) -> t == 1.0, release!)
    )
    prob = ODEProblem(f!, [1.0], (0.0, 2.0), [-1.0])
    sol = solve(prob, alg; callback = cbs, tstops = [0.5, 1.0], TOL...)
    return (; sol, up, down, masks)
end

@testset "Discrete reset to zero, variant $variant, $kind, $(nameof(typeof(alg)))" for variant in 1:3, kind in KINDS, alg in ALGS
    leave_t = variant == 3 ? 0.5 : 1.0      # analytic time where x leaves 0
    leaves_up = variant != 2
    x_end = (1.0, -1.0, 1.5)[variant]       # analytic x(2)

    # Without a hook: the event is missed, in each variant and in each direction. This
    # asserts today's behaviour.
    r = run(kind, alg, variant, nothing)
    @test r.sol.retcode == ReturnCode.Success
    @test isempty(r.up)
    @test isempty(r.down)
    @test isempty(r.masks)
    @test r.sol.u[end][1] ≈ x_end atol = 1.0e-8

    # Hook -1: at zero, x is below the surface. Leaving upwards is an upcrossing, and
    # leaving downwards is no crossing.
    r = run(kind, alg, variant, (u, t, integrator) -> -1)
    @test r.sol.retcode == ReturnCode.Success
    @test isempty(r.down)
    if leaves_up
        @test length(r.up) == 1
        @test r.up[1] ≈ leave_t atol = TOL.abstol
        kind === :vcc && @test r.masks == [Int8[1, 0]]
    else
        @test isempty(r.up)
        @test isempty(r.masks)
    end
    @test r.sol.u[end][1] ≈ x_end atol = 1.0e-8

    # Hook +1: at zero, x is above the surface. Leaving downwards is a downcrossing, and
    # leaving upwards is no crossing.
    r = run(kind, alg, variant, (u, t, integrator) -> 1)
    @test r.sol.retcode == ReturnCode.Success
    @test isempty(r.up)
    if leaves_up
        @test isempty(r.down)
        @test isempty(r.masks)
    else
        @test length(r.down) == 1
        @test r.down[1] ≈ leave_t atol = TOL.abstol
        kind === :vcc && @test r.masks == [Int8[-1, 0]]
    end
    @test r.sol.u[end][1] ≈ x_end atol = 1.0e-8
end
