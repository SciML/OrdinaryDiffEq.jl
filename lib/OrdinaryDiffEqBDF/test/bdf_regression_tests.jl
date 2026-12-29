using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, ForwardDiff, Test, LinearAlgebra
using OrdinaryDiffEqCore: DEVerbosity
import OrdinaryDiffEqCore.SciMLLogging as SciMLLogging
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit, NLNewton, NonlinearSolveAlg
using RecursiveArrayTools: ArrayPartition
using SciMLBase: derivative_discontinuity!, get_proposed_dt, set_proposed_dt!

foop = (u, p, t) -> u * p
proboop = ODEProblem(foop, ones(2), (0.0, 1000.0), 1.0)

fiip = (du, u, p, t) -> du .= u .* p
probiip = ODEProblem(fiip, ones(2), (0.0, 1000.0), 1.0)

@testset "FBDF reinit" begin
    for prob in [proboop, probiip]
        integ = init(prob, FBDF(), verbose = DEVerbosity(SciMLLogging.None())) #suppress warning to clean up CI
        solve!(integ)
        @test integ.sol.retcode != ReturnCode.Success
        @test integ.sol.t[end] >= 700
        reinit!(integ, prob.u0)
        solve!(integ)
        @test integ.sol.retcode != ReturnCode.Success
        @test integ.sol.t[end] >= 700
    end
end

function ad_helper(alg, prob)
    return function costoop(p)
        _oprob = remake(prob; p)
        sol = solve(_oprob, alg, saveat = 1:10)
        return sum(sum, sol.u)
    end
end

@testset "parameter autodiff" begin
    for prob in [proboop, probiip]
        for alg in [FBDF(), QNDF()]
            ForwardDiff.derivative(ad_helper(alg, prob), 1.0)
        end
    end
end

@testset "FBDF with non-default max_order" begin
    # Test that FBDF works with max_order < 5 (regression test for hardcoded Val(5))
    # MO=1 (backward Euler) is more conservative with the CVODE step size formula,
    # so it reaches fewer time steps on exponential growth problems.
    for MO in 1:5
        for prob in [proboop, probiip]
            sol = solve(prob, FBDF(max_order = Val{MO}()), verbose = DEVerbosity(SciMLLogging.None()))
            @test sol.t[end] >= (MO == 1 ? 250 : 700)
        end
    end
end

@testset "FBDF LTE with unequal history steps" begin
    h = 0.625
    f(u, p, t) = 3t^2
    f!(du, u, p, t) = (du[1] = f(u, p, t); nothing)
    for iip in (false, true)
        prob = iip ? ODEProblem(f!, [0.0], (0.0, 1.0)) : ODEProblem(f, 0.0, (0.0, 1.0))
        integ = init(prob, FBDF(); dt = h, abstol = 1.0, reltol = 0.0)
        cache = integ.cache
        cache.order = 2
        cache.iters_from_event = 3
        integ.derivative_discontinuity = false
        for (j, t) in enumerate((0.0, -h / 2, -4h / 5))
            cache.ts[j] = t
            if iip
                cache.u_history[j][1] = t^3
            else
                cache.u_history[j] = t^3
            end
        end
        OrdinaryDiffEqCore.perform_step!(integ, cache)
        # BDF2 with P(-h) = -9h^3/10 gives u(h) = 23h^3/10.
        local_error = 13h^3 / 10
        @test only(integ.u) - h^3 ≈ local_error
        # For this cubic the estimate scales that error by h * Q'(h) / Q(h),
        # where Q(t) = t * (t + h/2) * (t + 4h/5).
        @test OrdinaryDiffEqCore.get_EEst(integ) ≈ (20 / 9) * local_error
    end
end

@testset "DFBDF with non-default max_order" begin
    # Test that DFBDF works with max_order < 5 (regression test for hardcoded Val(5))
    # The bug caused BoundsError when max_order != 5 due to data/type mismatch
    function dfbdf_dae_f!(resid, du, u, p, t)
        resid[1] = -0.5 * u[1] + u[2] - du[1]
        resid[2] = u[1] - u[2] - du[2]
    end
    dae_prob_mo = DAEProblem(
        dfbdf_dae_f!, zeros(2), [1.0, 1.0], (0.0, 1.0),
        differential_vars = [true, true]
    )
    for MO in 1:5
        sol = solve(
            dae_prob_mo, DFBDF(max_order = Val{MO}()), initializealg = BrownFullBasicInit(),
            abstol = 1.0e-8, reltol = 1.0e-8, verbose = DEVerbosity(SciMLLogging.None())
        )
        @test sol.t[end] > 0
    end
end

# [sources] in Project.toml requires Julia ≥ 1.11 so the local OrdinaryDiffEqCore
# fix is only picked up in CI on 1.11+.
if VERSION >= v"1.11"
    @testset "get_du during init callback (issue #3117)" begin
        # get_du must not crash when called before the first step, e.g. from a
        # callback that fires during init. Before the fix, k was empty at that
        # point and the stiff interpolation threw a BoundsError.
        f_ode!(du, u, p, t) = (du[1] = -u[1])
        prob_ode = ODEProblem(f_ode!, [1.0], (0.0, 1.0))

        du_at_init = Ref{Vector{Float64}}()
        function init_cb(c, u, t, integrator)
            du_at_init[] = get_du(integrator)
        end
        cb = DiscreteCallback(
            (u, t, integrator) -> false, identity;
            initialize = init_cb
        )

        for alg in (QNDF(), FBDF())
            du_at_init[] = Float64[]
            integrator = init(prob_ode, alg; callback = cb, save_everystep = false)
            @test du_at_init[][1] ≈ -1.0
            solve!(integrator)
        end

        # Also test get_du! (in-place variant)
        du_buf = [0.0]
        function init_cb_ip(c, u, t, integrator)
            get_du!(du_buf, integrator)
        end
        cb_ip = DiscreteCallback(
            (u, t, integrator) -> false, identity;
            initialize = init_cb_ip
        )

        for alg in (QNDF(), FBDF())
            du_buf[1] = 0.0
            integrator = init(prob_ode, alg; callback = cb_ip, save_everystep = false)
            @test du_buf[1] ≈ -1.0
            solve!(integrator)
        end

        # DFBDF (DAE): get_du before first step should throw a clear error
        # because integrator.du is not initialized until the solver steps.
        function dae_f!(resid, du, u, p, t)
            resid[1] = du[1] + u[1]
        end
        dae_prob = DAEProblem(
            dae_f!, [-1.0], [1.0], (0.0, 1.0);
            differential_vars = [true]
        )

        dae_errored = Ref(false)
        function init_cb_dae(c, u, t, integrator)
            try
                get_du(integrator)
            catch e
                dae_errored[] = isa(e, ErrorException) &&
                    contains(e.msg, "DAE problems")
            end
        end
        cb_dae = DiscreteCallback(
            (u, t, integrator) -> false, identity;
            initialize = init_cb_dae
        )

        integrator = init(dae_prob, DFBDF(); callback = cb_dae, save_everystep = false)
        @test dae_errored[]
        solve!(integrator)
    end
end

if VERSION >= v"1.12"
    @testset "FBDF in-place perform_step! non-allocating" begin
        integrator = init(
            probiip, FBDF(), abstol = 1.0e-8, reltol = 1.0e-8,
            save_everystep = false
        )
        # Warm up to reach higher orders and compile all code paths
        for _ in 1:10
            step!(integrator)
        end
        allocs = @allocated step!(integrator)
        @test allocs == 0
    end

    @testset "DFBDF in-place perform_step! non-allocating" begin
        function dae_f!(resid, du, u, p, t)
            resid[1] = -0.5 * u[1] + u[2] - du[1]
            resid[2] = u[1] - u[2] - du[2]
        end
        dae_prob = DAEProblem(
            dae_f!, zeros(2), [1.0, 1.0], (0.0, 1.0),
            differential_vars = [true, false]
        )
        integrator = init(
            dae_prob, DFBDF(), abstol = 1.0e-8, reltol = 1.0e-8,
            save_everystep = false, initializealg = BrownFullBasicInit()
        )
        for _ in 1:10
            step!(integrator)
        end
        allocs = @allocated step!(integrator)
        @test allocs == 0
    end
end

# Regression test for issue #3645: Newton failure with QNDF used to recurse
# through `post_newton_controller!(integrator, alg::QNDF)` →
# generic 2-arg in core → `BDFControllerCache` 3-arg → 2-arg again …,
# producing a `StackOverflowError` on the first failed Newton step.
@testset "QNDF Newton failure does not StackOverflow (#3645)" begin
    f_qndf!(du, u, p, t) = (du[1] = -1.0e6 * (u[1] - cos(t)); nothing)
    prob_qndf = ODEProblem(f_qndf!, [0.0], (0.0, 1.0))
    # Cripple the Newton solver so it can never converge.
    alg = QNDF(; nlsolve = NLNewton(; max_iter = 1, κ = 1.0e-30))
    sol = solve(
        prob_qndf, alg; dt = 0.5, reltol = 1.0e-12, abstol = 1.0e-12,
        verbose = DEVerbosity(SciMLLogging.None())
    )
    # With the fix, repeated Newton failures shrink dt until dtmin and
    # the solver gives up cleanly (Unstable) instead of overflowing the stack.
    @test sol.retcode != ReturnCode.Success
    @test sol.retcode != ReturnCode.Default
end

# Regression test for issue #3962: the out-of-place Newton step used
# `_reshape(W \ _vec(ztmp), axes(ztmp))`, which collapses the ArrayPartition state
# behind SecondOrderODEProblem/DynamicalODEFunction down to a bare Vector. Storing
# `z .- dz` back into the ArrayPartition-typed nlsolver fields then failed with
# `Cannot convert Vector to ArrayPartition`.
@testset "OOP SecondOrderODEProblem with FBDF preserves ArrayPartition (#3962)" begin
    # u'' = -u  ⇒  position = [cos t, sin t], velocity = [-sin t, cos t]
    ho_iip(ddu, du, u, p, t) = (@. ddu = -u)
    ho_oop(du, u, p, t) = -u
    u0 = [1.0, 0.0]
    du0 = [0.0, 1.0]
    tspan = (0.0, 1.0)
    prob_iip = SecondOrderODEProblem(ho_iip, du0, u0, tspan)
    prob_oop = SecondOrderODEProblem(ho_oop, du0, u0, tspan)

    ref = solve(prob_iip, FBDF(), abstol = 1.0e-10, reltol = 1.0e-10)
    sol = solve(prob_oop, FBDF(), abstol = 1.0e-10, reltol = 1.0e-10)
    @test sol.retcode == ReturnCode.Success
    @test sol.u[end] isa ArrayPartition
    @test norm(sol.u[end] - ref.u[end]) < 1.0e-6
end

@testset "backward-in-time step rejection shrinks |dt| (#4504)" begin
    # Signed step comparisons must compare magnitudes: for tdir < 0 both h and
    # hₖ₋₁ are negative, so `min(h, hₖ₋₁)` selects the larger |step| and |dt|
    # can grow on rejection instead of shrinking until the error test passes.
    prob = ODEProblem(fiip, [1.0], (1.0, 0.0), 1.0)
    for (alg, set_estm1) in (
            (FBDF(), (integ, v) -> (integ.cache.terkm1 = v)),
            (QNDF(), (integ, v) -> (integ.cache.EEst1 = v)),
        )
        integ = init(prob, alg; abstol = 1.0e-8, reltol = 1.0e-8)
        step!(integ)
        c = integ.cache
        c.order = 3
        c.consfailcnt = 5
        integ.dt = -1.0e-3
        OrdinaryDiffEqCore.set_EEst!(integ, 1.5)
        set_estm1(integ, 1.0e-3) # Fₖ₋₁ ≈ 7.7; signed min() would grow |dt| ~3.85×
        OrdinaryDiffEqCore.step_reject_controller!(integ, integ.alg)
        @test abs(integ.dt) <= 5.0e-4 # h was halved (cf > 1); |dt| must not exceed it
        @test c.order == 2
    end
end

# Regression test for the backward-in-time step rejection path: for tdir < 0
# (e.g. adjoint solves), `bdf_step_reject_controller!` must still shrink |dt|.
# Previously `min(h, hₖ₋₁)`/`hₖ₋₁ > hₖ` compared signed (negative) step sizes,
# picking the *larger* magnitude and letting dt hit a fixed point where
# EEst > 1 forever, hanging the solver at maxiters.
@testset "BDF step rejection shrinks |dt| for backward integration" begin
    for (t0, t1) in ((0.0, 1.0), (1.0, 0.0))
        prob = ODEProblem((u, p, t) -> -u, 1.0, (t0, t1))
        integ = init(prob, FBDF(); abstol = 1.0e-8, reltol = 1.0e-8)
        integ.cache.consfailcnt = 4
        integ.cache.order = 3
        OrdinaryDiffEqCore.set_EEst!(integ, 2.0)
        # small k-1 estimate makes the lower-order candidate much larger
        integ.cache.terkm1 = 0.01
        dt0 = integ.dt
        OrdinaryDiffEqCore.step_reject_controller!(integ, FBDF())
        @test signbit(integ.dt) == signbit(dt0)
        @test abs(integ.dt) <= abs(dt0) / 2
    end
end

@testset "QNDF2 step size control does not thrash (#4332)" begin
    prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 10.0))
    for alg in (QNDF2(), QBDF2())
        sol = solve(prob, alg, reltol = 1.0e-8, abstol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test sol.stats.nreject < sol.stats.naccept / 10
        @test abs(sol.u[end] - exp(-10.0)) < 1.0e-6
    end
end

@testset "QNDF1/QNDF2 startup completes after rejected attempts" begin
    function rober!(du, u, p, t)
        y₁, y₂, y₃ = u
        du[1] = -0.04y₁ + 1.0e4 * y₂ * y₃
        du[2] = 0.04y₁ - 3.0e7 * y₂^2 - 1.0e4 * y₂ * y₃
        du[3] = 3.0e7 * y₂^2
    end
    prob = ODEProblem(rober!, [1.0, 0.0, 0.0], (0.0, 1.0e3))
    for alg in (QNDF2(), QBDF2(), QNDF1(), QBDF1())
        sol = solve(
            prob, alg; dt = 1.0e-2, abstol = 1.0e-4, reltol = 1.0e-4,
            verbose = DEVerbosity(SciMLLogging.None())
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0e3
        @test sol.stats.naccept > 0
    end
end

# With a user `dt`, the first attempts can all be rejected. Until a step is
# accepted there is no history, so every attempt must be a consistent BDF1 step
# however many attempts came before it. The first step is accepted without an
# error estimate, so `u₁` is checked against the exact solution `1 / (c - t)`
# through the first accepted point, where `u₁(t₁)` is the BDF1 root.
@testset "QNDF1/QNDF2 startup after rejected attempts is consistent" begin
    clock_oop(u, p, t) = [u[1]^2, one(t)]
    clock_iip(du, u, p, t) = (du[1] = u[1]^2; du[2] = one(t); nothing)
    for f in (clock_oop, clock_iip), alg in (QNDF2(), QBDF2(), QNDF1(), QBDF1())
        prob = ODEProblem(f, [1.0, 0.0], (0.0, 0.9))
        sol = solve(prob, alg; dt = 0.8, abstol = 1.0e-8, reltol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 0.9
        @test sol.stats.nreject > 0
        @test all(isapprox(u[2], t; atol = 1.0e-10) for (t, u) in zip(sol.t, sol.u))
        h = sol.t[2]
        @test sol.u[2][1] ≈ (1 - sqrt(1 - 4h)) / (2h) rtol = 1.0e-8
        c = h + 1 / sol.u[2][1]
        @test all(isapprox(u[1], 1 / (c - t); rtol = 1.0e-2) for (t, u) in zip(sol.t[2:end], sol.u[2:end]))
    end

    function rober_clock!(du, u, p, t)
        y₁, y₂, y₃ = u
        du[1] = -0.04y₁ + 1.0e4 * y₂ * y₃
        du[2] = 0.04y₁ - 3.0e7 * y₂^2 - 1.0e4 * y₂ * y₃
        du[3] = 3.0e7 * y₂^2
        du[4] = 1
        return nothing
    end
    prob = ODEProblem(rober_clock!, [1.0, 0.0, 0.0, 0.0], (0.0, 1.0e3))
    for alg in (QNDF2(), QBDF2(), QNDF1(), QBDF1())
        sol = solve(
            prob, alg; dt = 1.0e-2, abstol = 1.0e-4, reltol = 1.0e-4,
            verbose = DEVerbosity(SciMLLogging.None())
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0e3
        @test all(isapprox(u[4], t; rtol = 1.0e-10) for (t, u) in zip(sol.t, sol.u))
        @test all(isapprox(sum(u[1:3]), 1; atol = 1.0e-8) for u in sol.u)
    end
end

@testset "BDF history across adjacent time stops" begin
    stop = 1.0
    adjacent = prevfloat(stop)
    dt = 0.125
    tspan = (1.25, 0.75)
    for alg in (ABDF2(), QNDF2()), iip in (false, true), adaptive in (false, true)
        prob = iip ? ODEProblem((du, u, p, t) -> (du[1] = 1.0; nothing), [0.0], tspan) :
            ODEProblem((u, p, t) -> 1.0, 0.0, tspan)
        history = Dict{Float64, Tuple{Float64, Int, Float64, Float64}}()
        function record!(integrator)
            history[integrator.t] = (
                integrator.cache.dtₙ₋₁, integrator.stats.naccept, first(integrator.u),
                get_proposed_dt(integrator),
            )
            derivative_discontinuity!(integrator, false)
        end
        callback = DiscreteCallback((u, t, integrator) -> t == stop || t == adjacent, record!)
        sol = solve(prob, alg; dt, dtmax = dt, adaptive, tstops = [stop, adjacent], callback)
        @test sol.retcode == ReturnCode.Success
        @test haskey(history, stop)
        @test haskey(history, adjacent)
        @test get(history, adjacent, nothing) == get(history, stop, nothing)
        @test sol.t[end] == last(tspan)
        @test first(sol.u[end]) ≈ last(tspan) - first(tspan) atol = 1.0e-12 rtol = 0
    end
end

@testset "Adjacent time stop outside the domain is rejected" begin
    stop = 1.0
    for alg in (ABDF2(), QNDF2()), iip in (false, true)
        tspan = (1.25, prevfloat(stop))
        prob = iip ? ODEProblem((du, u, p, t) -> (du[1] = 1.0; nothing), [0.0], tspan) :
            ODEProblem((u, p, t) -> 1.0, 0.0, tspan)
        forbidden = Float64[]
        outside(u, p, t) = t < stop && (push!(forbidden, t); true)
        callback_times = Float64[]
        callback = DiscreteCallback(
            (u, t, integrator) -> true, integrator -> push!(callback_times, integrator.t);
            save_positions = (false, false)
        )
        sol = solve(
            prob, alg; dt = 0.125, dtmax = 0.125, tstops = [stop],
            isoutofdomain = outside, callback,
            verbose = DEVerbosity(SciMLLogging.None())
        )
        @test sol.retcode == ReturnCode.Unstable
        @test sol.t[end] == stop
        @test sol.stats.nreject == 1
        @test forbidden == [last(tspan)]
        @test all(>=(stop), callback_times)
    end
end

@testset "d_discontinuities restart the history as a callback does" begin
    sw = [0.5, 1.0, 1.5, 2.0, 2.5]
    c(t) = isodd(count(<(t), sw))
    f!(du, u, p, t) = (du[1] = -3 * u[1] + c(t); nothing)
    prob = ODEProblem(f!, [0.0], (0.0, 3.0))
    # On each interval u relaxes exponentially towards c / 3.
    function exact(t)
        u, s = 0.0, 0.0
        for b in [filter(<(t), sw); t]
            ci = c((s + b) / 2)
            u = ci / 3 + (u - ci / 3) * exp(-3 * (b - s))
            s = b
        end
        return u
    end
    err(sol) = maximum(abs(u[1] - exact(t)) for (t, u) in zip(sol.t, sol.u))
    cb = DiscreteCallback(
        (u, t, integrator) -> t in sw, integrator -> nothing; save_positions = (false, false)
    )
    for alg in (FBDF(), QNDF(), QNDF2())
        kw = (; reltol = 1.0e-8, abstol = 1.0e-11, d_discontinuities = sw)
        sol = solve(prob, alg; kw...)
        restarted = solve(prob, alg; kw..., callback = cb)
        @test sol.t == restarted.t
        @test sol.u == restarted.u
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 3.0
        @test err(sol) < 1.0e-5
    end
    # Same solution with M = m * I and f scaled by m.
    m = 1.0e-9
    fm!(du, u, p, t) = (du[1] = m * (-3 * u[1] + c(t)); nothing)
    fm(u, p, t) = m .* (-3 .* u .+ c(t))
    for fun in (ODEFunction(fm!; mass_matrix = [m;;]), ODEFunction(fm; mass_matrix = [m;;]))
        mprob = ODEProblem(fun, [0.0], (0.0, 3.0))
        for alg in (QNDF2(), QNDF2(nlsolve = NonlinearSolveAlg()))
            sol = solve(mprob, alg; reltol = 1.0e-8, abstol = 1.0e-11, d_discontinuities = sw)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == 3.0
            @test err(sol) < 1.0e-5
        end
    end
end

@testset "QNDF2 restarts at a discontinuity without a reusable W" begin
    # 2u' = 2p, so u moves with slope p; at t = 0.5 set u = 4 and flip the slope.
    f(u, p, t) = [2 * p[]]
    prob = ODEProblem(ODEFunction(f; mass_matrix = [2.0;;]), [0.0], (0.0, 1.0), Ref(1.0))
    integ = init(prob, QNDF2(nlsolve = NonlinearSolveAlg()); dt = 0.125, adaptive = false)
    for _ in 1:4
        step!(integ)
    end
    integ.u = [4.0]
    integ.p[] = -1.0
    derivative_discontinuity!(integ, true)
    step!(integ)
    @test integ.u[1] ≈ 3.875 atol = 1.0e-12
    solve!(integ)
    @test integ.u[1] ≈ 3.5 atol = 1.0e-12
end

@testset "FBDF restart error estimate does not depend on the clock" begin
    # u' = g(t) with a kink at T; u(T + 0.125) = 0.1875 whatever the time origin.
    for (t0, T) in ((0.0, 2.0), (1000.0, 1002.0))
        g(t) = t > T ? 1 + 8(t - T) : 0.0
        prob = ODEProblem((u, p, t) -> g(t), 0.0, (t0, T + 0.125))
        dprob = DAEProblem((du, u, p, t) -> du .- g(t), [0.0], [0.0], (t0, T + 0.125); differential_vars = [true])
        for (pr, alg) in ((prob, FBDF()), (dprob, DFBDF()))
            sol = solve(pr, alg; d_discontinuities = [T])
            @test sol.retcode == ReturnCode.Success
            @test abs(first(sol.u[end]) - 0.1875) < 1.0e-5
        end
        # u' = 0 then 1 after a callback at T: the restart step is exact.
        cb = DiscreteCallback((u, t, i) -> t == T, i -> nothing)
        sol = solve(
            ODEProblem((u, p, t) -> t <= T ? 0.0 : 1.0, 0.0, (t0, T + 0.125)), FBDF();
            callback = cb, tstops = [T], dt = 0.125, dtmax = 0.125, abstol = 1.0e-4, reltol = 1.0e-3
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] ≈ 0.125 atol = 1.0e-10
    end
    @testset "Large-time DFBDF restart" begin
        t0 = 1.0e8
        T = t0 + 2.0
        g(t) = t > T ? 1 + 8(t - T) : 0.0
        prob = DAEProblem(
            (du, u, p, t) -> du .- g(t), [0.0], [0.0], (t0, T + 0.125);
            differential_vars = [true]
        )
        sol = solve(prob, DFBDF(); d_discontinuities = [T], dt = 0.125, reltol = 1.0e-8, abstol = 1.0e-10)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == T + 0.125
        @test abs(only(sol.u[end]) - 0.1875) < 2.0e-8
    end
    # Both callback cases integrate the same increment, (2^2 - 1^2) / 4.
    for (tspan, h, g) in (
            ((1.0, 3.0), 1.0, t -> t <= 2 ? 0.0 : (t - 1) / 2),
            ((3.0, 1.0), -1.0, t -> t >= 2 ? 0.0 : (t - 3) / 2),
        )
        prob = DAEProblem((du, u, p, t) -> du .- g(t), [0.0], [1.0], tspan; differential_vars = [true])
        cb = DiscreteCallback((u, t, i) -> t == 2.0, i -> nothing; save_positions = (false, false))
        sol = solve(prob, DFBDF(); callback = cb, tstops = [2.0], dt = h, dtmax = 1.0, abstol = 1.0e-6, reltol = 1.0e-3)
        @test sol.retcode == ReturnCode.Success
        @test first(sol.u[end]) ≈ 1.75 atol = 1.0e-4
    end
end

@testset "DFBDF restart with a jump in an algebraic variable" begin
    T = 10.00001
    tspan = (10.0, T + 1.0e-5)
    g(t) = t > T ? 1.0 : 0.0
    function dae(du, u, p, t)
        return [du[1] - u[2], u[2] - g(t)]
    end
    function dae!(res, du, u, p, t)
        res[1] = du[1] - u[2]
        res[2] = u[2] - g(t)
        return nothing
    end
    for f in (dae, dae!)
        prob = DAEProblem(f, zeros(2), zeros(2), tspan; differential_vars = [true, false])
        sol = solve(prob, DFBDF(); d_discontinuities = [T], dt = 1.0e-6, dtmax = 1.0e-6, reltol = 1.0e-10, abstol = 1.0e-12)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == last(tspan)
        @test abs(sol.u[end][1] - (last(tspan) - T)) < 2.0e-12
        @test sol.u[end][2] == 1.0
    end
end

@testset "Adaptive QNDF2 discards divided differences without a reusable W" begin
    T = 2.0
    for explicit in (false, true)
        f(u, p, t) = [(explicit ? p[] : t > T) ? 8.5 : 4t]
        prob = ODEProblem(ODEFunction(f; mass_matrix = [2.0;;]), [0.0], (1.0, 2.5), Ref(false))
        stops = explicit ? (; tstops = [T]) : (; d_discontinuities = [T])
        integ = init(prob, QNDF2(nlsolve = NonlinearSolveAlg()); dt = 0.01, reltol = 1.0e-9, abstol = 1.0e-12, stops...)
        step!(integ, T - first(prob.tspan), true)
        @test integ.t ≈ T
        start = only(integ.u)
        if explicit
            integ.p[] = true
            derivative_discontinuity!(integ, true)
        end
        set_proposed_dt!(integ, 0.125)
        step!(integ)
        @test only(integ.u) - start ≈ 4.25 * (integ.t - T) atol = 1.0e-8
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test only(integ.u) - start ≈ 2.125 atol = 1.0e-8
    end
end

@testset "DFBDF controls interpolation error after an algebraic restart" begin
    T = 2.0
    g(p, t) = t > T ? 2(t - T) + 64(t - T)^2 : p
    dae(du, u, p, t) = [du[1], u[2] - g(p, t)]
    function dae!(res, du, u, p, t)
        res[1] = du[1]
        res[2] = u[2] - g(p, t)
        return nothing
    end
    cb = DiscreteCallback((u, t, i) -> t == T, i -> derivative_discontinuity!(i, true); save_positions = (false, false))
    for f in (dae, dae!), (event, initial_y) in (
                ((; d_discontinuities = [T]), 0.0),
                ((; tstops = [T], callback = cb), 0.0),
                ((; d_discontinuities = [T]), 1.0e12),
            )
        prob = DAEProblem(
            f, zeros(2), [0.0, initial_y], (1.0, 2.125), initial_y;
            differential_vars = [true, false]
        )
        sol = solve(prob, DFBDF(); dt = 0.125, dtmax = 0.125, abstol = 1.0e-8, reltol = 1.0e-6, saveat = [2.0625], event...)
        @test sol.retcode == ReturnCode.Success
        @test only(sol.u)[2] ≈ 0.375 atol = 1.0e-6
    end
end
