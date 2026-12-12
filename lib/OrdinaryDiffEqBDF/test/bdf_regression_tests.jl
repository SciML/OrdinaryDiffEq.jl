using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, ForwardDiff, Test, LinearAlgebra
using OrdinaryDiffEqCore: DEVerbosity
import OrdinaryDiffEqCore.SciMLLogging as SciMLLogging
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit, NLNewton
using RecursiveArrayTools: ArrayPartition
using SciMLBase: derivative_discontinuity!, get_proposed_dt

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

@testset "MOOSE234 requires adaptive stepping" begin
    problems = (
        ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0)),
        ODEProblem((u, p, t) -> -u, [1.0], (0.0, 1.0)),
        ODEProblem((du, u, p, t) -> (du .= -u), [1.0], (0.0, 1.0)),
    )
    for prob in problems
        @test_throws ArgumentError("MOOSE234 requires adaptive=true.") init(
            prob, MOOSE234(); adaptive = false, dt = 0.1
        )
        @test_throws ArgumentError("MOOSE234 requires adaptive=true.") solve(
            prob, MOOSE234(); adaptive = false, dt = 0.1
        )
    end
end

@testset "MOOSE234 reinit" begin
    foop_m = (u, p, t) -> p * u
    proboop_m = ODEProblem(foop_m, ones(2), (0.0, 10.0), -1.0)

    fiip_m = (du, u, p, t) -> du .= p .* u
    probiip_m = ODEProblem(fiip_m, ones(2), (0.0, 10.0), -1.0)

    for prob in [proboop_m, probiip_m]
        integ = init(prob, MOOSE234())
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.sol.t[end] == 10.0

        reinit!(integ, prob.u0)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.sol.t[end] == 10.0
    end
end

@testset "MOOSE234 startup order progression" begin
    prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 5.0))
    integ = init(prob, MOOSE234(), dt = 0.01)

    @test integ.cache.order == 2
    @test integ.cache.iters_from_event == 0

    step!(integ)
    @test integ.cache.iters_from_event >= 1
    @test 2 <= integ.cache.order <= 4

    step!(integ)
    @test integ.cache.iters_from_event >= 2

    for _ in 1:10
        step!(integ)
    end
    @test integ.cache.iters_from_event >= 4
end

@testset "MOOSE234 adaptive order switching" begin
    prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 10.0))
    integ = init(prob, MOOSE234(), dt = 0.01)

    orders_seen = Set{Int}()
    for _ in 1:200
        step!(integ)
        push!(orders_seen, integ.cache.order)
        integ.sol.retcode == ReturnCode.Failure && break
    end

    @test length(orders_seen) >= 2
    @test all(o -> 2 <= o <= 4, orders_seen)
end

@testset "MOOSE234 startup error control: oversized dt and restart ($name)" for (
        name, f, double!,
    ) in (
        ("out-of-place", (u, p, t) -> -u, integ -> (integ.u = 2 .* integ.u)),
        ("in-place", (du, u, p, t) -> (du .= -u), integ -> (integ.u .*= 2)),
    )
    prob = ODEProblem(f, [1.0], (0.0, 1.0))

    sol = solve(prob, MOOSE234(); dt = 1.0, abstol = 1.0e-10, reltol = 1.0e-10)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nreject > 0
    @test abs(sol.u[end][1] - exp(-1.0)) < 1.0e-6

    double_at_half = DiscreteCallback((u, t, integ) -> t == 0.5, double!)
    sol = solve(
        prob, MOOSE234(); callback = double_at_half, tstops = [0.5],
        abstol = 1.0e-10, reltol = 1.0e-10
    )
    @test sol.retcode == ReturnCode.Success
    @test abs(sol.u[end][1] - 2 * exp(-1.0)) < 1.0e-6
end

@testset "MOOSE234 Van der Pol (stiff)" begin
    function vdp!(du, u, p, t)
        μ = p[1]
        du[1] = u[2]
        du[2] = μ * (1 - u[1]^2) * u[2] - u[1]
    end

    prob_mod = ODEProblem(vdp!, [2.0, 0.0], (0.0, 6.3), [100.0])
    sol_mod = solve(prob_mod, MOOSE234(), abstol = 1.0e-6, reltol = 1.0e-6)
    @test sol_mod.retcode == ReturnCode.Success
    @test sol_mod.t[end] == 6.3

    prob_stiff = ODEProblem(vdp!, [2.0, 0.0], (0.0, 6.3), [1000.0])
    sol_stiff = solve(prob_stiff, MOOSE234(), abstol = 1.0e-4, reltol = 1.0e-4)
    @test sol_stiff.retcode == ReturnCode.Success
    @test sol_stiff.t[end] == 6.3

    # KenCarp4 reference values checked by tightening reltol from 1e-11 to 1e-13.
    for (sol, times, reference, atol) in (
            (
                sol_mod, (0.01, 1.0, 6.3), (
                    (1.9999544488, -0.006334883), (1.9933371742, -0.0067037872),
                    (1.9572597128, -0.0069138501),
                ), 4.0e-6,
            ),
            (
                sol_stiff, (0.001, 1.0, 6.3), (
                    (1.9999995445, -0.0006334754), (1.9993333705, -0.0006670371),
                    (1.9957928459, -0.0006690131),
                ), 5.0e-5,
            ),
        )
        for (t, expected) in zip(times, reference)
            @test all(isapprox.(sol(t), expected; atol, rtol = 0))
        end
    end
end

@testset "MOOSE234 ROBER stiff system" begin
    function rober!(du, u, p, t)
        y1, y2, y3 = u
        du[1] = -0.04 * y1 + 1.0e4 * y2 * y3
        du[2] = 0.04 * y1 - 1.0e4 * y2 * y3 - 3.0e7 * y2^2
        du[3] = 3.0e7 * y2^2
    end
    prob = ODEProblem(rober!, [1.0, 0.0, 0.0], (0.0, 1.0e5))
    sol = solve(prob, MOOSE234(), abstol = 1.0e-8, reltol = 1.0e-8)
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == 1.0e5
    @test isapprox(sum(sol.u[end]), 1.0, atol = 1.0e-6)

    # KenCarp4 reference values checked by tightening reltol from 1e-11 to 1e-13.
    for (t, expected) in (
            (0.4, (0.985172113861, 3.38639537908e-5, 0.014794022185)),
            (40.0, (0.715827068719, 9.18553476458e-6, 0.284163745746)),
            (1.0e5, (0.017865921142, 7.27475146844e-8, 0.98213400611)),
        )
        @test all(abs.(sol(t) .- expected) .<= (1.0e-7, 7.0e-9, 1.0e-7))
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

@testset "FBDF zero-valued dense sample" begin
    zero_time = (1 + cospi(3 / 4)) / 2
    for iip in (false, true)
        alg = FBDF()
        f = iip ? ((du, u, p, t) -> fill!(du, 1.0)) : ((u, p, t) -> 1.0)
        prob = ODEProblem(f, iip ? [-zero_time] : -zero_time, (0.0, 1.0))
        scalar = iip ? only : identity
        opts = (; dt = 1.0, abstol = 1.0, reltol = 1.0e-6)
        sol = solve(prob, alg; opts...)
        @test scalar(sol(0.5)) ≈ 0.5 - zero_time
        @test scalar(sol(0.5, Val{1})) ≈ 1.0
        saved = solve(prob, alg; opts..., saveat = [0.5])
        @test scalar(only(saved.u)) ≈ 0.5 - zero_time
        callback = ContinuousCallback((u, t, integ) -> scalar(u), terminate!)
        event = solve(prob, alg; opts..., callback)
        @test event.retcode == ReturnCode.Terminated
        @test event.t[end] ≈ zero_time
        @test scalar(event(zero_time / 2)) ≈ -zero_time / 2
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
