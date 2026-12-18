# Error estimates and step sizes of states tracked by reverse-mode AD are computed from
# their values (`DiffEqBase.stepcontrol_value`). Arrays tracked as a whole
# (`ReverseDiff.TrackedArray`, `Tracker.TrackedArray`), as used by `ReverseDiffAdjoint` and
# `TrackerAdjoint` for out-of-place problems, are differentiated by evaluating elementwise
# functions on `ForwardDiff.Dual`s, which must not be treated as states of a sensitivity
# system. A tracked solve therefore takes the steps of the solve of the values, and its
# gradient is the one of arrays of tracked numbers (in-place problems).

using OrdinaryDiffEq, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock, DiffEqBase
using SciMLSensitivity, ReverseDiff, Tracker, ForwardDiff, ADTypes, Test

# Lotka-Volterra; the out-of-place function returns a tracked array for tracked states
lv(u, p, t) = u .* ([p[1], -p[3]] .+ [-p[2], p[4]] .* u[[2, 1]])
function lv!(du, u, p, t)
    du[1] = u[1] * (p[1] - p[2] * u[2])
    du[2] = u[2] * (-p[3] + p[4] * u[1])
    return nothing
end

const u0 = [1.0, 1.0]
const p = [1.5, 1.0, 3.0, 1.0]
const oop = ODEProblem(lv, u0, (0.0, 1.0), p)
const iip = ODEProblem(lv!, u0, (0.0, 1.0), p)
const kwargs = (; reltol = 1.0e-10, abstol = 1.0e-10, sensealg = DiffEqBase.SensitivityADPassThrough())

# Implicit methods are differentiated through the iterations of the nonlinear solver, so
# their gradients agree with the ones of the sensitivity system only up to its tolerance.
# Arrays of tracked numbers are not supported by them.
@testset "Step control of tracked states is based on values: $(nameof(typeof(alg)))" for (alg, implicit) in (
        (Tsit5(), false),
        (KenCarp4(autodiff = AutoFiniteDiff()), true),
        (Rosenbrock23(autodiff = AutoFiniteDiff()), true),
    )
    plain = solve(oop, alg; kwargs...)
    @test SciMLBase.successful_retcode(plain)

    ts = Ref{Any}()
    function loss_oop(u)
        sol = solve(oop, alg; kwargs..., u0 = u)
        ts[] = sol.t
        return sum(last(sol.u))
    end
    # in-place problems are solved with arrays of tracked numbers, as in `ReverseDiffAdjoint`
    loss_iip(u) = sum(last(solve(iip, alg; kwargs..., u0 = [x for x in u]).u))

    g_rd = ReverseDiff.gradient(loss_oop, u0)
    @test ReverseDiff.value.(ts[]) == plain.t
    @test all(isfinite, g_rd)
    if !implicit
        @test g_rd ≈ ReverseDiff.gradient(loss_iip, u0) rtol = 1.0e-12
    end

    g_tr = Tracker.data(only(Tracker.gradient(loss_oop, u0)))
    @test Tracker.data.(ts[]) == plain.t
    @test g_tr ≈ g_rd rtol = 1.0e-12

    loss_plain(u) = sum(last(solve(oop, alg; reltol = 1.0e-10, abstol = 1.0e-10, u0 = u).u))
    @test g_rd ≈ ForwardDiff.gradient(loss_plain, u0) rtol = implicit ? 1.0e-5 : 1.0e-6
end

# With tracked time, error estimates and step sizes are tracked as well. The elementwise
# step-control computations are then differentiated as computations on plain numbers, not
# on states of a sensitivity system. Tracker does not support tracked time spans
# (`nextfloat` is not defined for `Tracker.TrackedReal`).
@testset "Tracked time span with automatic initial step size" begin
    function loss(x)
        prob = remake(oop; u0 = x[1:2], tspan = (zero(x[3]), x[3]))
        return sum(last(solve(prob, Tsit5(); kwargs...).u))
    end
    x = [1.0, 1.0, 0.2]

    g_fd = ForwardDiff.gradient(loss, x)
    g_rd = ReverseDiff.gradient(loss, x)
    @test all(isfinite, g_rd)
    @test g_rd ≈ g_fd rtol = 1.0e-6
end
