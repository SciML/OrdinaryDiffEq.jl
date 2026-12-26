using OrdinaryDiffEqCore, OrdinaryDiffEqTsit5, OrdinaryDiffEqRosenbrock, Test
using OrdinaryDiffEqCore: committed_step, fix_dt_at_bounds!, modify_dt_for_tstops!,
    _get_next_step_tstop, _get_tstop_target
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
        for dir in (1, -1)
            tstop = t0 + dir * 3h
            prob = ODEProblem((u, p, t) -> one.(u), [1.0], (t0, tstop))
            i = init(prob, Tsit5(); dt = dir * 2h, abstol = 1.0, reltol = 0.0)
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
            fix_dt_at_bounds!(i)
            @test abs(i.dt) == 2h
            # Simulate a rejection factor that shrinks 2h to 1.6h: must round down to 1h, not back to 2h.
            i.dt = dir * 1.6h
            fix_dt_at_bounds!(i)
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
end
