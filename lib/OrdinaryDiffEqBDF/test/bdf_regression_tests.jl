using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, ForwardDiff, Test, LinearAlgebra
using ADTypes: AutoFiniteDiff
using SciMLBase: CheckInit, NoInit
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

@testset "DFBDF first step: O(h²) BDF1 error estimate (#4791)" begin
    λ = 8.6e8
    u0 = [1.0e-3, 1.0e12]
    du0 = [-λ * u0[1], 1.0e-3 * u0[2]]
    fiip = (out, du, u, p, t) -> (out[1] = du[1] + λ * u[1]; out[2] = du[2] - 1.0e-3 * u[2]; nothing)
    foop = (du, u, p, t) -> [du[1] + λ * u[1], du[2] - 1.0e-3 * u[2]]
    tol = 1.0e-8
    for f in (fiip, foop)
        # Forced first step in the asymptotic regime: accepted with the analytic
        # error h²λ²u/2 (only u[1] contributes; RMS norm over two components).
        h = 1.8e-12
        prob = DAEProblem(f, du0, u0, (0.0, 1000.0); differential_vars = [true, true])
        integ = init(prob, DFBDF(); dt = h, abstol = tol, reltol = tol)
        step!(integ)
        @test integ.t - integ.tprev == h
        @test integ.stats.nreject == 0
        @test integ.u[1] ≈ u0[1] / (1 + h * λ) rtol = 1.0e-10
        EEst_exact = (h * λ)^2 * u0[1] / 2 / (tol + tol * u0[1]) / sqrt(2)
        @test OrdinaryDiffEqCore.get_EEst(integ) ≈ EEst_exact rtol = 0.01

        # At t0 = 14400 the first step must resolve the transient, and steps of a
        # few eps(t0) must not be rejected for using the uncommitted dt.
        t0 = 14400.0
        prob = DAEProblem(f, du0, u0, (t0, t0 + 1000.0); differential_vars = [true, true])
        for dt in (nothing, 1.0e-11)
            kw = dt === nothing ? (;) : (; dt)
            sol = solve(prob, DFBDF(); abstol = tol, reltol = tol, kw...)
            @test sol.retcode == ReturnCode.Success
            @test sol.u[end][2] ≈ u0[2] * exp(1.0) rtol = 1.0e-7
            # Dense output in the transient: an undetected O(h) first step is off by ~1e-4.
            for s in (1.0e-10, 1.0e-9, 1.0e-8)
                @test abs(sol(t0 + s)[1] - u0[1] * exp(-λ * s)) < 100 * tol
            end
        end
    end
end

@testset "DFBDF start without a consistent du0 (#4791)" begin
    function rober(out, du, u, p, t)
        out[1] = -0.04u[1] + 1.0e4 * u[2] * u[3] - du[1]
        out[2] = 0.04u[1] - 3.0e7 * u[2]^2 - 1.0e4 * u[2] * u[3] - du[2]
        out[3] = u[1] + u[2] + u[3] - 1.0
        return nothing
    end
    dv = [true, true, false]
    t0 = 1.0e4
    tspan = (t0, t0 + 100.0)
    ref = solve(
        DAEProblem(rober, [-0.04, 0.04, 0.0], [1.0, 0.0, 0.0], tspan; differential_vars = dv),
        DFBDF(); abstol = 1.0e-10, reltol = 1.0e-10
    )
    # The residual does not constrain the algebraic du0[3]; an inconsistent algebraic
    # u0[3] fails the residual check and keeps the old first step.
    for (du0, u0, init) in (
            ([-0.04, 0.04, -1.0e6], [1.0, 0.0, 0.0], CheckInit()),
            ([-0.04, 0.04, 0.0], [1.0, 0.0, 0.1], NoInit()),
        )
        prob = DAEProblem(rober, du0, u0, tspan; differential_vars = dv)
        sol = solve(prob, DFBDF(); abstol = 1.0e-8, reltol = 1.0e-8, initializealg = init)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end][1] ≈ ref.u[end][1] rtol = 1.0e-5
        @test sum(sol.u[end]) ≈ 1 atol = 1.0e-8
    end
end

@testset "DFBDF startup stays in the residual domain" begin
    residual(du, u, p, t) = [du[1] + 3u[1] + log(u[1])]
    residual!(out, du, u, p, t) = copyto!(out, residual(du, u, p, t))
    for f in (residual!, residual), differential_vars in ([true], nothing),
            alg in (DFBDF(), DFBDF(autodiff = AutoFiniteDiff())), adaptive in (false, true)
        @testset "inplace=$(f === residual!), mask=$differential_vars, autodiff=$(typeof(alg.autodiff)), adaptive=$adaptive" begin
            prob = DAEProblem(f, [-3.0], [1.0], (0.0, 0.5); differential_vars)
            sol = solve(prob, alg; dt = 0.5, adaptive)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == 0.5
            @test all(u -> only(u) > 0, sol.u)
            if !adaptive
                u = only(sol.u[end])
                @test abs((u - 1) / 0.5 + 3u + log(u)) < 1.0e-4
            end
        end
    end
end

@testset "DFBDF startup with an out-of-domain NoInit derivative" begin
    function residual!(out, du, u, p, t)
        du[1] >= 0 || throw(DomainError(du[1], "the rate must be nonnegative"))
        out[1] = du[1] - 1
        return nothing
    end
    jac!(J, du, u, p, cj, t) = (J[1, 1] = cj; nothing)
    prob = DAEProblem(
        DAEFunction(residual!; jac = jac!), [-2.0], [1.0], (0.0, 0.1);
        differential_vars = [true]
    )
    for adaptive in (false, true)
        @testset "adaptive=$adaptive" begin
            sol = solve(prob, DFBDF(); dt = 0.1, adaptive, initializealg = NoInit())
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == 0.1
            @test only(sol.u[end]) ≈ 1.1 atol = 1.0e-8 rtol = 0
            @test only(sol(0.1, Val{1})) ≈ 1.0 atol = 1.0e-8 rtol = 0
        end
    end
end

@testset "DFBDF cold start: differential state whose increment vanishes (#4791)" begin
    # du = t - c + ϵ: the BDF1 step from t₁ to c has u - uprev = (c - t₁)ϵ ≈ 0, but a
    # local error of (c - t₁)²/2, which the explicit-Euler correction z/2 equals. The
    # nonlinear residual has the same solution; at t = 0 it also vanishes at du = ϵ.
    tol = 1.0e-6
    c = 1.0
    for ϵ in (2.0^-19, 0.0)
        turn(du, t) = du - ϵ - (t - c)
        residuals = (turn, (du, t) -> turn(du, t) * ((c - t) * (du - ϵ) - t))
        U(t) = t^2 / 2 - (c - ϵ) * t
        for r in residuals, iip in (true, false), differential_vars in ([true], nothing),
                restart in (false, true)
            f = iip ? (out, du, u, p, t) -> (out[1] = r(du[1], t); nothing) :
                (du, u, p, t) -> [r(du[1], t)]
            prob = DAEProblem(f, [ϵ - c], [0.0], (0.0, 2.0); differential_vars)
            kw = (; abstol = tol, reltol = tol, initializealg = CheckInit())
            if restart
                integ = init(prob, DFBDF(); kw...)
                for _ in 1:3
                    step!(integ)
                end
                derivative_discontinuity!(integ, true)
                @test integ.t < c / 2
                set_proposed_dt!(integ, c - integ.t)
            else
                integ = init(prob, DFBDF(); dt = c, kw...)
            end
            t1, u1 = integ.t, integ.u[1]
            step!(integ)
            err = abs(integ.u[1] - (u1 + U(integ.t) - U(t1)))
            @test err < 2 * tol
            w = tol + tol * max(abs(u1), abs(integ.u[1]))
            @test OrdinaryDiffEqCore.get_EEst(integ) ≈ err / w rtol = 0.01
        end
    end
end

@testset "DFBDF restart after a derivative discontinuity is a BDF1 cold start (#4791)" begin
    λ = 8.6e8
    u0 = [1.0e-3, 1.0e12]
    du0 = [-λ * u0[1], 1.0e-3 * u0[2]]
    fiip = (out, du, u, p, t) -> (out[1] = du[1] + λ * u[1]; out[2] = du[2] - 1.0e-3 * u[2]; nothing)
    foop = (du, u, p, t) -> [du[1] + λ * u[1], du[2] - 1.0e-3 * u[2]]
    tol = 1.0e-8
    prob(f, t0) = DAEProblem(f, du0, u0, (t0, t0 + 1000.0); differential_vars = [true, true])
    for f in (fiip, foop), t0 in (0.0, 14400.0), npre in (1, 4, 40), via_callback in (false, true)
        fire = Ref(false)
        cb = DiscreteCallback((u, t, integ) -> fire[], integ -> (fire[] = false; integ.u .= integ.u))
        integ = init(
            prob(f, t0), DFBDF(); abstol = tol, reltol = tol, callback = cb,
            initializealg = BrownFullBasicInit()
        )
        for _ in 1:npre
            step!(integ)
        end
        npre == 40 && @test integ.cache.order >= 2
        if via_callback
            fire[] = true
            step!(integ)
            @test !fire[]
        else
            derivative_discontinuity!(integ, true)
        end
        uprev = copy(integ.u)
        set_proposed_dt!(integ, max(1.0e-3 / λ, 2 * eps(integ.t)))
        nrej = integ.stats.nreject
        step!(integ)
        h = integ.t - integ.tprev
        @test integ.stats.nreject == nrej
        @test integ.u[1] ≈ uprev[1] / (1 + h * λ) rtol = 1.0e-8
        w = tol + tol * abs(uprev[1])
        @test OrdinaryDiffEqCore.get_EEst(integ) ≈ (h * λ)^2 * uprev[1] / 2 / w / sqrt(2) rtol = 0.01
    end
end

@testset "DFBDF cold start with a vanishing algebraic increment (#4791)" begin
    for (a, abstol) in ((1.0, [1.0, 1.0e-6]), (1.0e-7, 1.0e-6)), iip in (true, false)
        f = if iip
            (out, du, u, p, t) -> (out[1] = du[1] - a * (t - 1); out[2] = u[2] - u[1] / a; nothing)
        else
            (du, u, p, t) -> [du[1] - a * (t - 1), u[2] - u[1] / a]
        end
        prob = DAEProblem(f, [-a, -1.0], [0.0, 0.0], (0.0, 2.0); differential_vars = [true, false])
        integ = init(
            prob, DFBDF(nlsolve = NLNewton(κ = 1.0e-12));
            dt = 1.0, abstol, reltol = 1.0e-6, initializealg = CheckInit()
        )
        step!(integ)
        @test integ.stats.nreject > 0
        @test abs(integ.u[2] - (integ.t^2 / 2 - integ.t)) < 2.0e-6
        @test get_du(integ)[1] ≈ a * (integ.t - 1)
    end
end

@testset "DFBDF cold start with unconstrained du0 and no mask (#4791)" begin
    fiip = (out, du, u, p, t) -> (out[1] = du[1] + u[1]; out[2] = u[2] - 1; nothing)
    foop = (du, u, p, t) -> [du[1] + u[1], u[2] - 1]
    for f in (fiip, foop)
        prob = DAEProblem(f, [-1.0, -1.0e6], [1.0, 1.0], (1.0e4, 1.0e4 + 1))
        sol = solve(
            prob, DFBDF(); abstol = 1.0e-8, reltol = 1.0e-8,
            initializealg = CheckInit(), save_everystep = false
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == prob.tspan[2]
        @test sol.u[end][1] ≈ exp(-1) atol = 1.0e-7
        @test sol.u[end][2] ≈ 1.0 atol = 1.0e-8
    end
end

@testset "DFBDF starts on the continuous algebraic branch" begin
    a(t) = 1 - 2t + 2t^2
    roots(du, u, p, t) = [du[1], u[2]^2 - a(t)^2]
    log_constraint(du, u, p, t) = [du[1], log(u[2])]
    for alg in (DFBDF(), DFBDF(autodiff = AutoFiniteDiff())),
            residual in (roots, log_constraint), inplace in (true, false),
            differential_vars in ([true, false], nothing)
        residual!(out, du, u, p, t) = copyto!(out, residual(du, u, p, t))
        prob = DAEProblem(
            inplace ? residual! : residual, [0.0, -2.0], [0.0, 1.0], (0.0, 2.0);
            differential_vars
        )
        integ = init(
            prob, alg; dt = 1.0, adaptive = residual === roots,
            initializealg = CheckInit()
        )
        step!(integ)
        @test integ.t == 1.0
        @test integ.u[2] ≈ (residual === roots ? a(integ.t) : 1.0)
    end
end

@testset "DFBDF startup keeps the branch of a coupled constraint" begin
    b(x, t) = 1 - 2 * (1 - t) * x
    three_roots(du, u, p, t) = [du[1] - 1, (u[2] - b(u[1], t)) * u[2] * (u[2] + 1)]
    two_roots(du, u, p, t) = [du[1] - 1, (u[2] - b(u[1], t)) * (u[2] + 1)]
    for alg in (DFBDF(), DFBDF(autodiff = AutoFiniteDiff())),
            residual in (three_roots, two_roots), inplace in (true, false),
            differential_vars in ([true, false], nothing)
        residual!(out, du, u, p, t) = copyto!(out, residual(du, u, p, t))
        prob = DAEProblem(
            inplace ? residual! : residual, [1.0, -2.0], [0.0, 1.0], (0.0, 2.0);
            differential_vars
        )
        integ = init(prob, alg; dt = 1.0, initializealg = CheckInit())
        step!(integ)
        @test integ.u[2] > 0
        @test integ.u[2] ≈ b(integ.u[1], integ.t) atol = 1.001e-3
    end
end

@testset "DFBDF startup with componentwise reltol" begin
    decay(du, u, p, t) = [du[1] + u[1], u[2] - 1]
    decay!(out, du, u, p, t) = copyto!(out, decay(du, u, p, t))
    for f in (decay!, decay)
        prob = DAEProblem(f, [-1.0, 0.0], [1.0, 1.0], (0.0, 1.0))
        sol = solve(
            prob, DFBDF(); abstol = 1.0e-8, reltol = [1.0e-6, 2.0e-6],
            initializealg = CheckInit()
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end][1] ≈ exp(-1) rtol = 1.0e-4
        @test sol.u[end][2] ≈ 1.0 atol = 1.0e-6
    end
end

@testset "DFBDF startup meets CheckInit between callbacks" begin
    stiff(du, u, p, t) = [du[1] + exp(u[1]) - 1]
    stiff!(out, du, u, p, t) = copyto!(out, stiff(du, u, p, t))
    abstol = 1.0e-6
    for f in (stiff!, stiff)
        prob = DAEProblem(f, [1 - exp(2.0)], [2.0], (0.0, 10.0))
        cb = DiscreteCallback((u, t, integrator) -> true, integrator -> nothing)
        integ = init(
            prob, DFBDF(); dt = 0.3, abstol, reltol = 0.1, callback = cb,
            initializealg = CheckInit()
        )
        for _ in 1:4
            step!(integ)
            @test abs(only(stiff(get_du(integ), integ.u, nothing, integ.t))) <= abstol
        end
    end
end

@testset "DFBDF startup error after a domain rejection (#4791)" begin
    tol = 1.0e-6
    for a in (1.0e-11, 10^-5.7)
        fiip = (out, du, u, p, t) -> (out[1] = du[1] - a * t; nothing)
        foop = (du, u, p, t) -> [du[1] - a * t]
        for f in (fiip, foop)
            prob = DAEProblem(f, [0.0], [0.0], (0.0, 2.0))
            integ = init(
                prob, DFBDF(); dt = 1.0, abstol = tol, reltol = tol,
                initializealg = CheckInit(), isoutofdomain = (u, p, t) -> t > 0.75
            )
            step!(integ)
            h = integ.t
            @test integ.stats.nreject == 1
            @test integ.stats.nnonlinconvfail == 0
            @test integ.u[1] ≈ a * h^2
            weight = tol + tol * abs(integ.u[1])
            @test OrdinaryDiffEqCore.get_EEst(integ) ≈ (a * h^2 / 2) / weight
        end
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
