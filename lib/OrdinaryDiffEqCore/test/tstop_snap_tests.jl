using OrdinaryDiffEqCore, OrdinaryDiffEqTsit5, OrdinaryDiffEqRosenbrock, Test
using OrdinaryDiffEqCore: committed_step, fix_dt_at_bounds!, modify_dt_for_tstops!,
    _get_next_step_tstop, _get_tstop_target, _prepare_dt_at_bounds!
using OrdinaryDiffEqCore.DiffEqBase: timedepentdtmin

@testset "tstop snap tolerance and committed_step (#4656)" begin
    @testset "stop inside old 100-ulp snap tolerance is not teleported" begin
        t0 = 14400.0
        h = eps(t0)
        for alg in (Rodas5P(), Tsit5()), dir in (1, -1)
            tstop = t0 + dir * 50h
            λ = dir * -8.6e8
            prob = ODEProblem((u, p, t) -> λ .* u, [1.0e-3], (t0, tstop))
            sol = solve(prob, alg; dt = dir * 2h, abstol = 1.0e-8, reltol = 1.0e-8)
            exact = 1.0e-3 * exp(λ * (tstop - t0))
            @test sol.retcode == ReturnCode.Success
            @test sol.stats.naccept > 1
            @test sol.t[end] == tstop
            @test isapprox(sol.u[end][1], exact; rtol = 1.0e-5)
        end
    end

    @testset "stop 1 ulp past a 2-ulp step is not snapped" begin
        t0 = 14400.0
        h = eps(t0)
        for dir in (1, -1), adaptive in (true, false)
            tstop = t0 + dir * 3h
            prob = ODEProblem((u, p, t) -> one.(u), [1.0], (t0, tstop))
            i = init(prob, Tsit5(); dt = dir * 2h, adaptive, abstol = 1.0, reltol = 0.0)
            step!(i)
            @test abs(i.t - t0) == 2h
            @test i.u[1] == 1.0 + dir * 2h
            step!(i)
            @test i.t == tstop
            @test i.u[1] == 1.0 + dir * 3h
        end
    end

    @testset "committed step respects dtmax and matches state increment" begin
        t0 = 14400.0
        h = eps(t0)
        for alg in (Rodas5P(), Tsit5()), dir in (1, -1), adaptive in (true, false)
            prob = ODEProblem((u, p, t) -> one.(u), [1.0], (t0, t0 + dir))
            i = init(
                prob, alg; dt = dir * 1.5h, dtmax = 1.5h,
                abstol = 1.0, reltol = 0.0, adaptive, save_everystep = false
            )
            cstep = committed_step(i)
            @test abs(cstep) <= 1.5h
            @test abs(cstep) >= timedepentdtmin(i)
            @test signbit(cstep) == signbit(dir)
            step!(i)
            @test i.t - t0 == cstep
            @test abs(i.t - t0) <= 1.5h
            @test abs(i.t - t0) == 1.0h
            @test abs(i.u[1] - 1.0) == 1.0h
        end
        # End-to-end multi-step solve at the dtmax = 1.5 ULP bound.
        for alg in (Rodas5P(), Tsit5()), dir in (1, -1)
            prob = ODEProblem((u, p, t) -> one.(u), [1.0], (t0, t0 + dir * 3h))
            sol = solve(
                prob, alg; dt = dir * 1.5h, dtmax = 1.5h,
                abstol = 1.0, reltol = 0.0
            )
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == t0 + dir * 3h
            @test all(dt -> abs(dt) <= 1.5h, diff(sol.t))
            @test sol.u[end][1] == 1.0 + dir * 3h
        end
    end

    @testset "committed_step on an explicit fixed grid" begin
        prob = ODEProblem((u, p, t) -> one(u), 1.0, (0.0, 1.0))
        i = init(prob, Tsit5(); adaptive = false, tstops = [0.5], dtmax = 0.125)
        @test committed_step(i) == 0.5
        step!(i)
        @test i.t == 0.5
    end

    @testset "committed_step honors dtmin, dtmax, tstop and snapping" begin
        # Power-of-two base time has asymmetric spacing in forward vs backward direction.
        for t0 in (14400.0, 8192.0), dir in (1, -1)
            h = eps(t0)
            prob = ODEProblem((u, p, t) -> one.(u), [1.0], (t0, t0 + dir * 10h))
            i = init(
                prob, Tsit5(); dt = dir * 1.5h, dtmax = 1.5h,
                abstol = 1.0, reltol = 0.0
            )
            cs = committed_step(i)
            @test t0 + cs != t0
            @test (t0 + cs) - t0 == cs
            @test abs(cs) <= 1.5h
            @test abs(cs) >= timedepentdtmin(i)
            @test dir * (t0 + cs) <= dir * (t0 + dir * 10h)

            # Snapping case: committed_step returns exact tstop - t.
            tstop_snap = t0 + dir * 2h
            prob_snap = ODEProblem((u, p, t) -> one.(u), [1.0], (t0, tstop_snap))
            i_snap = init(
                prob_snap, Tsit5(); dt = dir * 2h, dtmax = 5h,
                abstol = 1.0, reltol = 0.0
            )
            modify_dt_for_tstops!(i_snap)
            @test _get_next_step_tstop(i_snap)
            @test committed_step(i_snap) == _get_tstop_target(i_snap) - i_snap.t
            @test committed_step(i_snap) == dir * 2h

            nearer = t0 + dir * h
            add_tstop!(i_snap, nearer)
            modify_dt_for_tstops!(i_snap)
            @test _get_next_step_tstop(i_snap)
            @test _get_tstop_target(i_snap) == nearer
            step!(i_snap)
            @test i_snap.t == nearer
            @test i_snap.u[1] == 1.0 + dir * h
            @test !_get_next_step_tstop(i_snap)
        end

        # Tstop inside the rounding tolerance but strictly outside dtmax must not snap.
        for (t0_d, tf_d, dt_d) in (
                (0.8999999999999999, 1.0, 0.1),
                (0.10000000000000014, 0.0, -0.1),
            )
            prob_d = ODEProblem((u, p, t) -> one.(u), [1.0], (t0_d, tf_d))
            i_d = init(
                prob_d, Tsit5(); dt = dt_d, dtmax = dt_d,
                abstol = 1.0, reltol = 0.0
            )
            modify_dt_for_tstops!(i_d)
            @test !_get_next_step_tstop(i_d)
            @test abs(committed_step(i_d)) <= abs(dt_d)
        end

        # When rounding drops below dtmin and stepping up fits inside dtmax, round up.
        t0 = 14400.0
        h = eps(t0)
        for dir in (1, -1)
            prob = ODEProblem((u, p, t) -> one.(u), [1.0], (t0, t0 + dir))
            i = init(
                prob, Tsit5(); dt = dir * 1.2h, dtmin = 1.2h, dtmax = 10h,
                abstol = 1.0, reltol = 0.0
            )
            cs = committed_step(i)
            @test abs(cs) == 2.0h
            @test abs(cs) >= 1.2h
            @test abs(cs) <= 10h

            # When no representable endpoint fits in [dtmin, dtmax], dtmax wins.
            i2 = init(
                prob, Tsit5(); dt = dir * 1.5h, dtmin = 1.2h, dtmax = 1.8h,
                abstol = 1.0, reltol = 0.0
            )
            cs2 = committed_step(i2)
            @test abs(cs2) == 1.0h
            @test abs(cs2) <= 1.8h
        end

        # Tstop strictly inside a proposed dtmax-aligned step caps committed_step without passing.
        t0 = 14400.0
        h = eps(t0)
        for dir in (1, -1)
            tstop = t0 + dir * 2h
            prob = ODEProblem((u, p, t) -> one.(u), [1.0], (t0, tstop))
            i = init(prob, Tsit5(); dt = dir * 5h, dtmax = 5h, abstol = 1.0, reltol = 0.0)
            cs = committed_step(i)
            @test dir * (t0 + cs) <= dir * tstop
            @test cs == dir * 2h
        end
    end

    @testset "rejected step shrinks across representable ULP boundary" begin
        t0 = 14400.0
        h = eps(t0)
        for dir in (1, -1)
            prob = ODEProblem((u, p, t) -> (dir * -1.0e12) .* u, [1.0], (t0, t0 + dir * 10h))
            i = init(prob, Tsit5(); dt = dir * 2h, dtmax = 10h, abstol = 1.0e-8, reltol = 1.0e-8)
            _prepare_dt_at_bounds!(i)
            @test abs(i.dt) == 2h
            # Simulate a rejection factor that shrinks 2h to 1.6h: must round down to 1h, not back to 2h.
            i.dt = dir * 1.6h
            _prepare_dt_at_bounds!(i)
            @test abs(i.dt) == 1h
        end
    end

    @testset "fix_dt_at_bounds! keeps dt when the step does not shrink" begin
        prob = ODEProblem((u, p, t) -> u, [1.0], (0.0, 1.0))
        i = init(prob, Tsit5(); dt = 0.05, dtmax = 0.4, abstol = 1.0e-8, reltol = 1.0e-8)
        i.t = 0.1
        fix_dt_at_bounds!(i)
        @test i.dt == 0.05
    end

    @testset "accumulated fixed-dt drift still snaps at final tstop" begin
        prob_fwd = ODEProblem((u, p, t) -> u, 1.0, (0.0, 1.0))
        sol_fwd = solve(prob_fwd, Tsit5(); dt = 0.1, adaptive = false)
        @test length(sol_fwd.t) == 11
        @test sol_fwd.t[end] == 1.0

        prob_rev = ODEProblem((u, p, t) -> u, 1.0, (1.0, 0.0))
        sol_rev = solve(prob_rev, Tsit5(); dt = -0.1, adaptive = false)
        @test length(sol_rev.t) == 11
        @test sol_rev.t[end] == 0.0
    end

    function unit_rate!(du, u, p, t)
        fill!(du, one(eltype(du)))
        return nothing
    end

    @testset "capped adaptive accuracy" begin
        for (t0, tol) in ((14400.0f0, 1.0f-5), (1.0e7, 1.0e-10)), dir in (1, -1)
            tf = t0 + dir
            dtmax = oftype(t0, 0.1)
            for prob in (
                        ODEProblem((u, p, t) -> [one(t)], [one(t0)], (t0, tf)),
                        ODEProblem(unit_rate!, [one(t0)], (t0, tf)),
                    ), alg in (Tsit5(), Rodas5P())
                sol = solve(prob, alg; dt = dir * dtmax, dtmax, abstol = tol, reltol = tol)
                @test sol.retcode == ReturnCode.Success
                @test sol.t[end] == tf
                @test isapprox(sol.u[end][1], 1 + dir; atol = tol, rtol = tol)
            end
        end
    end
    @testset "terminal derivative under a hard step cap" begin
        for T in (Float32, Float64), adaptive in (true, false)
            tf = one(T)
            dtmax = T(0.1)
            prob = ODEProblem((u, p, t) -> [one(T)], [one(T)], (zero(T), tf))
            sol = solve(prob, Rodas5P(); dt = dtmax, dtmax, adaptive)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test sol.u[end][1] ≈ T(2) rtol = 16eps(T)
            @test sol(tf, Val{1})[1] ≈ one(T) rtol = sqrt(eps(T))
            @test maximum(diff(sol.t)) <= dtmax
        end
    end
    @testset "representable steps at dtmin" begin
        for t0 in (14400.0, 14400.0f0), dir in (1, -1)
            h = eps(t0)
            tf = t0 + dir * 1000h
            dtmax = oftype(h, 1.25) * h
            prob = ODEProblem((u, p, t) -> zero(u), oftype(t0, 7), (t0, tf))
            i = init(prob, Tsit5(); dt = dir * dtmax, dtmin = h, dtmax)
            step!(i)
            @test i.stats.naccept == 1
            @test i.t == t0 + dir * h
            @test i.u == prob.u0

            below_min = init(prob, Tsit5(); dt = dir * dtmax, dtmin = oftype(h, 1.1) * h, dtmax)
            step!(below_min)
            @test below_min.sol.retcode == ReturnCode.DtLessThanMin
            @test below_min.stats.naccept == 0

            sol = solve(prob, Tsit5(); dt = dir * dtmax, dtmin = h, dtmax)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test all(==(dir * h), diff(sol.t))
            @test sol.u[end] == prob.u0

            i = init(prob, Tsit5(); dt = dir * 2h, dtmin = 2h, dtmax = 2h)
            step!(i)
            @test i.stats.naccept == 1
            @test i.t == t0 + dir * 2h
        end
    end
    @testset "retry reaches the minimum-step policy" begin
        for t0 in (14400.0, 14400.0f0), dir in (1, -1), force_dtmin in (true, false)
            h = eps(t0)
            prob = ODEProblem(unit_rate!, [one(t0)], (t0, t0 + dir * 1000h))
            i = init(
                prob, Tsit5(); dt = dir * 3h, dtmin = oftype(h, 1.2) * h, dtmax = 10h,
                force_dtmin, maxiters = 20, isoutofdomain = (u, p, t) -> abs(t - t0) > h
            )
            step!(i)
            @test i.stats.nreject == 1
            if force_dtmin
                @test i.stats.naccept == 1
                @test i.t == t0 + dir * h
                @test i.u[1] == one(t0) + dir * h
            else
                @test i.sol.retcode == ReturnCode.DtLessThanMin
            end
        end
    end
    @testset "reinitialization prepares a fresh step after rejection" begin
        t0 = 14400.0
        h = eps(t0)
        reject = Ref(true)
        prob = ODEProblem(unit_rate!, [1.0], (t0, t0 + 100h))
        i = init(
            prob, Tsit5(); dt = 3h, dtmin = 1.2h, dtmax = 10h,
            isoutofdomain = (u, p, t) -> reject[]
        )
        step!(i)
        @test i.sol.retcode == ReturnCode.DtLessThanMin
        @test i.stats.nreject == 1

        reject[] = false
        reinit!(i; reset_dt = false)
        set_proposed_dt!(i, 1.3h)
        i.dt = 1.3h
        step!(i)
        @test i.stats.naccept == 1
        @test i.t == t0 + 2h
        @test i.u[1] == 1.0 + 2h
    end
    @testset "limiter sees the committed increment" begin
        t0 = 14400.0
        h = eps(t0)
        for dir in (1, -1), dt in (1.3h, 2h)
            seen = Ref(0.0)
            limiter!(u, i, p, t) = (seen[] = committed_step(i); nothing)
            prob = ODEProblem(unit_rate!, [1.0], (t0, t0 + dir))
            i = init(prob, Tsit5(; step_limiter! = limiter!); dt = dir * dt, dtmin = 1.2h, dtmax = 10h)
            step!(i)
            @test i.stats.naccept == 1
            @test seen[] == i.t - t0
            @test i.u[1] == 1 + seen[]
        end
    end
    @testset "fixed-grid iteration budget" begin
        for (t0, tf) in ((0.0, 1.0), (1.0, 0.0)), n in (14, 24, 100)
            prob = ODEProblem((u, p, t) -> one(u), 1.0, (t0, tf))
            sol = solve(prob, Tsit5(); dt = (tf - t0) / n, adaptive = false, maxiters = n)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test sol.stats.naccept == n
            @test sol.u[end] ≈ 1 + (tf - t0) atol = 16eps(1.0)
        end
    end
    @testset "no representable step fits dtmax" begin
        t0 = 14400.0
        h = eps(t0)
        for dir in (1, -1), adaptive in (false, true)
            prob = ODEProblem(unit_rate!, [1.0], (t0, t0 + dir * 5h))
            sol = solve(
                prob, Tsit5(); dt = dir * h / 2, dtmax = h / 2,
                adaptive, force_dtmin = true, maxiters = 5
            )
            @test sol.retcode == ReturnCode.DtLessThanMin
            @test sol.stats.naccept == 0
        end
    end
end
