using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, ForwardDiff, Test, LinearAlgebra, SparseArrays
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

@testset "tstop on an algebraic jump of a mass-matrix DAE (#4660)" begin
    load(t) = t < 10.0 ? 0.0 : 5.0
    function f!(du, u, p, t)
        du[1] = -u[2] / 3600
        du[2] = u[2] - 1 - load(t)
        return nothing
    end
    prob = ODEProblem(
        ODEFunction(f!; mass_matrix = [1.0 0.0; 0.0 0.0]), [1.0, 1.0], (0.0, 20.0)
    )
    x20 = 1 - 10 / 3600 - 6 * 10 / 3600
    stops = ((; tstops = [10.0]), (; tstops = [10.0], d_discontinuities = [10.0]))
    for alg in (FBDF(), QNDF()), reltol in (1.0e-3, 1.0e-6), kw in stops
        sol = solve(prob, alg; reltol, abstol = reltol / 100, kw...)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 20.0
        i = findfirst(==(10.0), sol.t)
        @test i !== nothing
        # The step onto the tstop solves the constraint with the post-jump load,
        # to the accuracy of the Newton iteration.
        @test sol.u[i][2] ≈ 1 + load(10.0) rtol = 1.0e-4
        # Missing the jump would shift x(20) by 50 / 3600; allow half of that.
        @test abs(sol.u[end][1] - x20) < min(20 * reltol, 25 / 3600)
        # The solve must not creep towards the tstop through hundreds of rejected
        # steps.
        @test sol.stats.nreject < 100
    end
end

@testset "Algebraic tstop jumps preserve pre-jump dense and saved values" begin
    f(u, p, t) = [0.0, u[2] - (t < 1.0 ? 0.0 : 1.0)]
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    times = [0.25, 0.9, prevfloat(1.0), 1.0, 1.1, 2.0]
    exact(t) = t < 1.0 ? 0.0 : 1.0
    for alg in (FBDF(), QNDF()), rhs in (f, f!), discontinuities in (Float64[], [1.0])
        prob = ODEProblem(
            ODEFunction(rhs; mass_matrix = Diagonal([1.0, 0.0])), zeros(2), (0.0, 2.0)
        )
        kw = (;
            dt = 0.1, tstops = [1.0], d_discontinuities = discontinuities,
            reltol = 1.0e-9, abstol = 1.0e-11,
        )
        sol = solve(prob, alg; kw...)
        @test sol.retcode == ReturnCode.Success
        for t in times
            @test sol(t)[2] ≈ exact(t) atol = 1.0e-9
            @test sol(t; idxs = 2) ≈ exact(t) atol = 1.0e-9
            out = zeros(2)
            sol(out, t)
            @test out[2] ≈ exact(t) atol = 1.0e-9
            selected = zeros(1)
            @test sol(selected, t; idxs = 2:2) ≈ [exact(t)] atol = 1.0e-9
        end
        saved = solve(prob, alg; kw..., saveat = times)
        @test saved.retcode == ReturnCode.Success
        @test saved.t == times
        @test [u[2] for u in saved.u] ≈ exact.(times) atol = 1.0e-9
    end
end

@testset "Algebraic tstop jumps keep the pre-jump value up to the endpoint of a long step" begin
    # The first step goes from -1 straight onto the tstop at 1, where
    # (prevfloat(1.0) + 1) / 2 rounds to Θ = 1.
    f(u, p, t) = [0.0, u[2] - (t < 1.0 ? 0.0 : 1.0)]
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    times = [prevfloat(1.0), 1.0]
    for alg in (FBDF(), QNDF()), rhs in (f, f!)
        prob = ODEProblem(
            ODEFunction(rhs; mass_matrix = Diagonal([1.0, 0.0])), zeros(2), (-1.0, 2.0)
        )
        kw = (; dt = 2.0, tstops = [1.0], reltol = 1.0e-6, abstol = 1.0e-8)
        sol = solve(prob, alg; kw...)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[1:2] == [-1.0, 1.0]
        @test [sol(t)[2] for t in times] ≈ [0.0, 1.0] atol = 1.0e-9
        @test [sol(t; idxs = 2) for t in times] ≈ [0.0, 1.0] atol = 1.0e-9
        @test [sol(zeros(2), t)[2] for t in times] ≈ [0.0, 1.0] atol = 1.0e-9
        for (t, expected) in zip(times, (0.0, 1.0)), d in (0.0, 1.0)
            @test ForwardDiff.value(sol(ForwardDiff.Dual(t, d))[2]) ≈ expected atol = 1.0e-9
        end
        saved = solve(prob, alg; kw..., saveat = times)
        @test saved.t == times
        @test [u[2] for u in saved.u] ≈ [0.0, 1.0] atol = 1.0e-9

        integ = init(prob, alg; kw...)
        step!(integ)
        @test (integ.tprev, integ.t) == (-1.0, 1.0)
        @test [integ(t)[2] for t in times] ≈ [0.0, 1.0] atol = 1.0e-9
        @test [integ(t; idxs = 2) for t in times] ≈ [0.0, 1.0] atol = 1.0e-9
        @test [(out = zeros(2); integ(out, t); out[2]) for t in times] ≈ [0.0, 1.0] atol = 1.0e-9
        @test [u[2] for u in integ(times)] ≈ [0.0, 1.0] atol = 1.0e-9
        out = zeros(1)
        for (t, expected) in zip(times, (0.0, 1.0))
            integ(out, [t]; idxs = 2:2)
            @test out ≈ [expected] atol = 1.0e-9
        end
    end
end

@testset "A continuous layer wider than one rounding unit of t is not a tstop jump" begin
    # y = exp(-((1 - t) / w)²) before t = 1 rises from 0 to 1 within a few w of the
    # tstop, so only samples a few rounding units apart tell it from a jump.
    for w in (3.0e-15, 5.0e-15), alg in (FBDF(), QNDF()), iip in (true, false)
        y = t -> exp(-(max(1 - t, 0.0) / w)^2)
        f = (u, p, t) -> [0.0, u[2] - y(t)]
        f! = (du, u, p, t) -> (du .= f(u, p, t); nothing)
        prob = ODEProblem(
            ODEFunction(iip ? f! : f; mass_matrix = Diagonal([1.0, 0.0])), zeros(2), (0.0, 2.0)
        )
        sol = solve(
            prob, alg; dt = 0.1, tstops = [1.0], reltol = 1.0e-6, abstol = 1.0e-8,
            verbose = DEVerbosity(SciMLLogging.None())
        )
        err = maximum(abs(sol(1 - k * w)[2] - y(1 - k * w)) for k in (0.5, 1, 2))
        @test sol.retcode != ReturnCode.Success || err < 1.0e-5
    end
end

@testset "History restart after an algebraic jump at a high-order tstop landing" begin
    # x' = y, 0 = y - sin(t) - 2 * (t >= 3): smooth until t = 3, so the solvers reach
    # high order before the jump lands on the tstop.
    load(t) = t < 3 ? 0.0 : 2.0
    f!(du, u, p, t) = (du[1] = u[2]; du[2] = u[2] - sin(t) - load(t); nothing)
    f(u, p, t) = [u[2], u[2] - sin(t) - load(t)]
    xex(t) = 1 - cos(t) + 2 * max(t - 3, 0)
    M = [1.0 0.0; 0.0 0.0]
    used_order(c) = hasproperty(c, :prevorder) ? c.prevorder : c.prev_order
    maxerr(sol) = maximum(abs(u[1] - xex(t)) for (t, u) in zip(sol.t, sol.u))
    # The order at the landing depends on the step sequence of the approach, which
    # for some tolerances ends at order one.
    for rhs in (f!, f), alg in (FBDF(), QNDF()), reltol in (1.0e-6, 1.0e-9)
        kw = (; reltol, abstol = reltol / 100)
        prob = ODEProblem(ODEFunction(rhs; mass_matrix = M), [0.0, 0.0], (0.0, 5.0))
        integ = init(prob, alg; tstops = [3.0], dtmax = 0.05, kw...)
        while integ.t < 3
            step!(integ)
        end
        @test integ.t == 3
        @test integ.u[2] ≈ sin(3) + 2
        @test used_order(integ.cache) > 1
        @test integ.cache.restart_at_tstop
        step!(integ)
        @test used_order(integ.cache) == 1

        # A landing rejected by `isoutofdomain` is retried short of the tstop with the
        # history intact, which a restart would reset to order one.
        rejected = Ref(false)
        reject_landing = (u, p, t) -> t == 3 && !rejected[] && (rejected[] = true)
        integ = init(prob, alg; tstops = [3.0], dtmax = 0.05, isoutofdomain = reject_landing, kw...)
        while !rejected[]
            step!(integ)
        end
        @test integ.t < 3
        @test used_order(integ.cache) > 1
        while integ.t < 3
            step!(integ)
        end
        @test integ.cache.restart_at_tstop
        reinit!(integ)
        @test !integ.cache.restart_at_tstop

        sol = solve(prob, alg; tstops = [3.0], kw...)
        @test sol.retcode == ReturnCode.Success
        # Empirical accuracy floor, not a derived bound. The step onto t = 3 integrates
        # x' = y with the post-jump y over the whole step, an O(jump * dt) error that
        # only the differential error estimate limits.
        @test maxerr(sol) < 100 * reltol
    end
end

@testset "Mass-matrix scaling does not loosen error control at tstops" begin
    # σ u' = -σ u is u' = -u for every σ, alone and next to the algebraic equation
    # 0 = y. Neither has a jump, so every tstop landing keeps the full error test.
    reltol, abstol = 1.0e-6, 1.0e-8
    for dae in (false, true), iip in (true, false), alg in (FBDF(), QNDF()),
            σ in (1.0, 1.0e-3, 1.0e-6)

        if dae
            f! = (du, u, p, t) -> (du[1] = -σ * u[1]; du[2] = u[2]; nothing)
            f = (u, p, t) -> [-σ * u[1], u[2]]
            M, u0 = [σ 0.0; 0.0 0.0], [1.0, 0.0]
        else
            f! = (du, u, p, t) -> (du[1] = -σ * u[1]; nothing)
            f = (u, p, t) -> [-σ * u[1]]
            M, u0 = fill(σ, 1, 1), [1.0]
        end
        prob = ODEProblem(ODEFunction(iip ? f! : f; mass_matrix = M), u0, (0.0, 1.0))
        sol = solve(prob, alg; dt = 0.1, tstops = [0.1, 0.5], reltol, abstol)
        @test sol.retcode == ReturnCode.Success
        @test maximum(abs(u[1] - exp(-t)) for (t, u) in zip(sol.t, sol.u)) < 100 * reltol
    end
end

@testset "Non-diagonal mass matrices keep the full error test at tstops" begin
    # Smooth DAEs whose mass matrix does not identify algebraic variables by its
    # diagonal. Each has exact solution components built from exp(-t).
    problems = (
        # equation 2 is algebraic (0 = u1), variable 2 is differential (u2' = -u2)
        permuted = (
            [0.0 1.0; 0.0 0.0], (u, t) -> [-u[2], u[1]], [0.0, 1.0],
            (t, u) -> abs(u[2] - exp(-t)),
        ),
        # coupled differential block, algebraic u3 = u1
        coupled = (
            [1.0 0.5 0.0; 0.5 1.0 0.0; 0.0 0.0 0.0],
            (u, t) -> [-(u[1] + 0.5u[2]), -(0.5u[1] + u[2]), u[3] - u[1]],
            [1.0, 2.0, 1.0], (t, u) -> max(abs(u[1] - exp(-t)), abs(u[2] - 2exp(-t))),
        ),
        # dense singular: (a + b)' = -(a + b) with the constraint a = b
        dense = (
            [1.0 1.0; 1.0 1.0], (u, t) -> [-(u[1] + u[2]), -(u[1] + u[2]) + (u[1] - u[2])],
            [1.0, 1.0], (t, u) -> max(abs(u[1] - exp(-t)), abs(u[2] - exp(-t))),
        ),
    )
    reltol, abstol = 1.0e-6, 1.0e-8
    for (M, rhs, u0, err) in problems, iip in (true, false), alg in (FBDF(), QNDF())
        f! = (du, u, p, t) -> (du .= rhs(u, t); nothing)
        f = (u, p, t) -> rhs(u, t)
        prob = ODEProblem(ODEFunction(iip ? f! : f; mass_matrix = M), u0, (0.0, 1.0))
        sol = solve(prob, alg; dt = 0.1, tstops = [0.1, 0.5], reltol, abstol)
        @test sol.retcode == ReturnCode.Success
        @test maximum(err(t, u) for (t, u) in zip(sol.t, sol.u)) < 100 * reltol
    end
end

@testset "A smooth boundary layer at a tstop keeps the full error test" begin
    # 0 = y - exp((t - 1) / w) is continuous, but y changes by O(1) within w of the
    # tstop, so it looks like a jump to samples farther apart than w.
    reltol, abstol = 1.0e-6, 1.0e-8
    for w in (1.0e-9, 1.0e-11), iip in (true, false), alg in (FBDF(), QNDF())
        y = t -> exp((t - 1) / w)
        f! = (du, u, p, t) -> (du[1] = 0.0; du[2] = u[2] - y(t); nothing)
        f = (u, p, t) -> [0.0, u[2] - y(t)]
        prob = ODEProblem(
            ODEFunction(iip ? f! : f; mass_matrix = Diagonal([1.0, 0.0])),
            [0.0, 0.0], (0.0, 1.0)
        )
        sol = solve(prob, alg; dt = 0.1, tstops = [1.0], reltol, abstol)
        @test sol.retcode == ReturnCode.Success
        @test maximum(abs(sol(1 - k * w)[2] - y(1 - k * w)) for k in (1, 2, 5)) < 10 * reltol
    end
end

@testset "A jump at a tstop keeps the error test of algebraic variables it does not move" begin
    # u₂ jumps at the tstop; u₃ follows a smooth layer of width w and is independent
    # of u₂. In `crossed` the jumping equation is the one in u₃'s row.
    reltol, abstol = 1.0e-6, 1.0e-8
    load = t -> t < 1 ? 0.0 : 1.0
    for crossed in (false, true), w in (1.0e-2, 1.0e-9), iip in (true, false),
            alg in (FBDF(), QNDF())

        y = t -> exp((t - 1) / w)
        g = (u, t) -> (u[2] - load(t), u[3] - y(t))
        f = (u, p, t) -> [0.0, (crossed ? reverse(g(u, t)) : g(u, t))...]
        f! = (du, u, p, t) -> (du .= f(u, p, t); nothing)
        prob = ODEProblem(
            ODEFunction(iip ? f! : f; mass_matrix = Diagonal([1.0, 0.0, 0.0])),
            zeros(3), (0.0, 1.0)
        )
        sol = solve(prob, alg; dt = 0.1, tstops = [1.0], reltol, abstol)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end][2] ≈ 1
        @test maximum(abs(sol(1 - k * w)[3] - y(1 - k * w)) for k in (1, 2, 5)) < 10 * reltol
    end
end

@testset "An algebraic jump preserves smooth variation in the variables it moves" begin
    reltol, abstol = 1.0e-6, 1.0e-8
    load(t) = t < 1 ? 0.0 : 1.0
    # Resolve the nonlinear constraint more tightly than the endpoint assertion.
    algs = (FBDF(nlsolve = NLNewton(κ = 1.0e-6)), QNDF(nlsolve = NLNewton(κ = 1.0e-6)))
    for layout in (:additive, :chained, :nonlinear), w in (1.0e-2, 1.0e-9),
            iip in (true, false), alg in algs
        y(t) = exp((t - 1) / w)
        if layout === :additive
            f = (u, p, t) -> [0.0, u[2] - load(t) - y(t)]
            u0, final, component = [0.0, y(0.0)], 2.0, 2
            exact = y
        else
            coupling = layout === :chained ? identity : exp
            f = (u, p, t) -> [0.0, u[2] - load(t), u[3] - coupling(u[2]) - y(t)]
            u0, final, component = [0.0, 0.0, coupling(0.0) + y(0.0)], coupling(1.0) + 1, 3
            exact = t -> coupling(0.0) + y(t)
        end
        f! = (du, u, p, t) -> (du .= f(u, p, t); nothing)
        M = Diagonal([1.0; zeros(length(u0) - 1)])
        prob = ODEProblem(ODEFunction(iip ? f! : f; mass_matrix = M), u0, (0.0, 1.0))
        sol = solve(prob, alg; dt = 0.1, tstops = [1.0], reltol, abstol)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end][component] ≈ final
        @test maximum(abs(sol(1 - k * w)[component] - exact(1 - k * w)) for k in (1, 2, 5)) < 10 * reltol
    end
end

@testset "A tstop landing evaluates the RHS only inside its domain" begin
    # The solution is y = 1 - 2exp((t - 1) / w); y ≈ -1 is outside the domain of the
    # square root at any time a little before t = 1.
    f(u, p, t) = [0.0, sqrt(u[2] + 2 * exp((t - 1) / 1.0e-9)) - 1]
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    for rhs in (f, f!)
        prob = ODEProblem(
            ODEFunction(rhs; mass_matrix = Diagonal([1.0, 0.0])), [0.0, 1.0], (0.0, 1.0)
        )
        sol = solve(prob, QNDF(); dt = 1.0, tstops = [1.0], reltol = 1.0e-6, abstol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end][2] ≈ -1 atol = 1.0e-6
    end
end

@testset "A tstop jump costs a number of RHS calls independent of the sparse system size" begin
    # One differential equation, one constraint that jumps at t = 1 and n - 2
    # stationary constraints, with a diagonal sparse Jacobian.
    function landing(alg, iip, n)
        calls = Ref(0)
        rhs(u, t) = [i == 1 ? -u[1] : i == 2 ? u[2] - (t < 1 ? 0.0 : 1.0) : u[i] for i in 1:n]
        diagonal = [-1.0; ones(n - 1)]
        f = iip ? (du, u, p, t) -> (calls[] += 1; du .= rhs(u, t); nothing) :
            (u, p, t) -> (calls[] += 1; rhs(u, t))
        jac = iip ? (J, u, p, t) -> (J[diagind(J)] .= diagonal; nothing) :
            (u, p, t) -> spdiagm(diagonal)
        prob = ODEProblem(
            ODEFunction(
                f; jac, jac_prototype = spdiagm(diagonal),
                mass_matrix = Diagonal([1.0; zeros(n - 1)])
            ),
            [1.0; zeros(n - 1)], (-1.0, 2.0)
        )
        sol = solve(prob, alg; dt = 2.0, tstops = [1.0])
        return sol, calls[]
    end
    for alg in (FBDF(), QNDF()), iip in (true, false)
        small, small_calls = landing(alg, iip, 8)
        large, large_calls = landing(alg, iip, 512)
        @test small.retcode == large.retcode == ReturnCode.Success
        @test large(1.0)[2] ≈ 1
        @test large_calls <= small_calls + 20
    end
end

@testset "A large jump at a tstop leaves the pre-jump value at its own scale" begin
    load(t) = t < 1.0 ? 0.01 : 1.0e9
    f(u, p, t) = [0.0, u[2] - load(t)]
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    times = [-0.5, 0.2, 0.9, 1.0]
    for alg in (FBDF(), QNDF()), rhs in (f, f!)
        prob = ODEProblem(
            ODEFunction(rhs; mass_matrix = Diagonal([1.0, 0.0])), [0.0, 0.01], (-1.0, 2.0)
        )
        kw = (; dt = 2.0, tstops = [1.0], reltol = 1.0e-9, abstol = 1.0e-11)
        sol = solve(prob, alg; kw...)
        saved = solve(prob, alg; kw..., saveat = times)
        @test sol.retcode == saved.retcode == ReturnCode.Success
        for values in ([sol(t)[2] for t in times], [u[2] for u in saved.u])
            @test values[1:3] ≈ fill(0.01, 3) atol = 2.0e-11 rtol = 0
            @test values[4] ≈ 1.0e9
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
