# This definitely needs cleaning
using OrdinaryDiffEqLowOrderRK, ODEProblemLibrary, DiffEqDevTools
using Test, Random
Random.seed!(100)

## Convergence Testing
dts1 = 1 .// 2 .^ (9:-1:5)
dts2 = 1 .// 2 .^ (7:-1:3)
dts3 = 1 .// 2 .^ (12:-1:7)
dts4 = 1 .// 2 .^ (5:-1:3)
dts5 = 1 .// 2 .^ (3:-1:1)
dts6 = 1 .// 10 .^ (5:-1:1)
testTol = 0.2

f = (u, p, t) -> sin(u)
prob_ode_nonlinear = ODEProblem(
    ODEFunction(
        f;
        analytic = (u0, p, t) -> 2 * acot(
            exp(-t) *
                cot(0.5)
        )
    ), 1.0,
    (0.0, 0.5)
)

@testset "Explicit Solver Convergence Tests ($(["out-of-place", "in-place"][i]))" for i in 1:2
    prob = (
        ODEProblemLibrary.prob_ode_linear,
        ODEProblemLibrary.prob_ode_2Dlinear,
    )[i]
    dts = 1 .// 2 .^ (8:-1:4)
    @info "Very low order"
    sim = test_convergence(dts, prob, Euler())
    @test sim.𝒪est[:final] ≈ 1 atol = testTol
    sim2 = test_convergence(dts, prob, Heun())
    @test sim2.𝒪est[:l∞] ≈ 2 atol = testTol
    sim2 = test_convergence(dts, prob, Ralston())
    @test sim2.𝒪est[:l∞] ≈ 2 atol = testTol
    sim2 = test_convergence(dts, prob, Midpoint())
    @test sim2.𝒪est[:l∞] ≈ 2 atol = testTol
    sim3 = test_convergence(dts, prob, RK4())
    @test sim3.𝒪est[:l∞] ≈ 4 atol = testTol
    sim3 = test_convergence(dts, prob, Ralston4())
    @test sim3.𝒪est[:l∞] ≈ 4 atol = testTol

    sim3 = test_convergence(dts2, prob, RKO65())
    @test sim3.𝒪est[:l∞] ≈ 5 atol = testTol

    sim3 = test_convergence(dts4, prob, FRK65())
    @test sim3.𝒪est[:l∞] ≈ 6 atol = 0.6

    sim3 = test_convergence(dts, prob, RKM())
    @test sim3.𝒪est[:l∞] ≈ 4 atol = 0.2

    sim_ps6 = test_convergence(dts2, prob_ode_nonlinear, PSRK4p7q6())
    @test sim_ps6.𝒪est[:l∞] ≈ 4 atol = testTol

    sim_ps5 = test_convergence(dts2, prob_ode_nonlinear, PSRK3p6q5())
    @test sim_ps5.𝒪est[:l∞] ≈ 3 atol = testTol

    sim_ps4 = test_convergence(dts2, prob_ode_nonlinear, PSRK3p5q4())
    @test sim_ps4.𝒪est[:l∞] ≈ 3 atol = testTol

    sim_ms5 = test_convergence(dts2, prob, MSRK5())
    @test sim_ms5.𝒪est[:l∞] ≈ 5 atol = testTol

    sim_ms6 = test_convergence(dts4, prob, MSRK6())
    @test sim_ms6.𝒪est[:l∞] ≈ 6 atol = testTol

    sim_ms54 = test_convergence(dts2, prob, Stepanov5())
    @test sim_ms54.𝒪est[:l∞] ≈ 5 atol = 0.5

    sim4 = test_convergence(dts, prob, BS3())
    @test sim4.𝒪est[:l2] ≈ 3 atol = testTol

    sim4 = test_convergence(dts2, prob, SIR54())
    @test sim4.𝒪est[:l2] ≈ 4.4 atol = testTol

    sim2 = test_convergence(dts, prob, Alshina2())
    @test sim2.𝒪est[:l∞] ≈ 2 atol = testTol

    sim3 = test_convergence(dts, prob, Alshina3())
    @test sim3.𝒪est[:l∞] ≈ 3 atol = testTol

    sim6 = test_convergence(dts4, prob, Alshina6())
    @test sim6.𝒪est[:l∞] ≈ 6 atol = testTol

    sim160 = test_convergence(dts, prob, Anas5(w = 2))
    @test sim160.𝒪est[:l2] ≈ 4 atol = 2 * testTol
end

@testset "adaptive error estimates are embedded differences (#4403)" begin
    prob_const = ODEProblem((u, p, t) -> one(u), 0.0, (0.0, 1.0))
    prob_decay = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))

    for alg in (Alshina2(), FRK65(), SIR54())
        sol = solve(prob_const, alg; abstol = 1.0e-6, reltol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.naccept < 20
        @test sol.u[end] ≈ 1.0

        errs = map((1.0e-4, 1.0e-6, 1.0e-8)) do tol
            s = solve(prob_decay, alg; abstol = tol, reltol = tol)
            @test SciMLBase.successful_retcode(s)
            abs(s.u[end] - exp(-1.0))
        end
        @test errs[1] > errs[3]
        @test errs[3] < 1.0e-7
    end
end

@testset "Hermite dense output gets the slopes at both ends of the step" begin
    rhs!(du, u, p, t) = (du[1] = cos(t) - u[1]^2; nothing)
    rhs(u, p, t) = [cos(t) - u[1]^2]
    algs = (FRK65(), MSRK5(), MSRK6(), RKM(), SIR54(), Stepanov5(), Anas5())
    for alg in algs, f in (rhs!, rhs)
        integrator = init(ODEProblem(f, [1.0], (0.0, 1.0)), alg; dt = 0.1, adaptive = false)
        step!(integrator)
        @test integrator.k[1] ≈ rhs(integrator.uprev, nothing, integrator.tprev)
        @test integrator.k[2] ≈ rhs(integrator.u, nothing, integrator.t)
    end

    decay = ODEProblem((u, p, t) -> -u^2, 1.0, (0.0, 4.0))
    for alg in (FRK65(), Stepanov5())
        sol = solve(decay, alg; abstol = 1.0e-9, reltol = 1.0e-9, saveat = 0.05)
        @test maximum(abs.(sol.u .- 1 ./ (1 .+ sol.t))) < 1.0e-5
    end
end

@testset "Anas5 in-place matches out-of-place" begin
    prob_iip = ODEProblem((du, u, p, t) -> du .= sin.(u), [1.0], (0.0, 0.5))
    sol_oop = solve(prob_ode_nonlinear, Anas5(); dt = 1 // 16)
    sol_iip = solve(prob_iip, Anas5(); dt = 1 // 16)
    @test sol_iip.u[end][1] ≈ sol_oop.u[end]
end
@testset "PSRK and Alshina dense output gets the slopes at both ends of the step" begin
    rhs!(du, u, p, t) = (du[1] = cos(t) - u[1]^2; nothing)
    rhs(u, p, t) = [cos(t) - u[1]^2]
    algs = (PSRK3p5q4(), PSRK3p6q5(), PSRK4p7q6(), Alshina3(), Alshina6())
    for alg in algs, f in (rhs!, rhs)
        integrator = init(ODEProblem(f, [1.0], (0.0, 1.0)), alg; dt = 0.1, adaptive = false)
        step!(integrator)
        step!(integrator)
        @test integrator.k[1] ≈ rhs(integrator.uprev, nothing, integrator.tprev)
        @test integrator.k[2] ≈ rhs(integrator.u, nothing, integrator.t)
    end

    decay = ODEProblem((u, p, t) -> -u^2, 1.0, (0.0, 4.0))
    for alg in algs
        sol = solve(decay, alg; dt = 0.1, adaptive = false, saveat = 0.02)
        @test maximum(abs.(sol.u .- 1 ./ (1 .+ sol.t))) < 2.0e-4
    end
end

@testset "Deferred Hermite slopes respect step acceptance and projection" begin
    decay(u, p, t) = [-sqrt(only(u))]
    decay!(du, u, p, t) = (du[1] = -sqrt(only(u)); nothing)
    for f in (decay, decay!)
        prob = ODEProblem(f, [1.0], (0.0, 1.7))
        for calck in ((;), (; calck = true)), dense in (false, true), manual in (false, true)
            projected = Ref(0)
            callback = ContinuousCallback(
                (u, t, _) -> only(u),
                integrator -> (integrator.u .= 0; projected[] += 1);
                rootfind = SciMLBase.NoRootFind, interp_points = 0, save_positions = (false, false)
            )
            integrator = init(
                prob, Alshina3(); dt = 1.7, adaptive = false, callback, dense,
                save_on = false, save_start = false, save_end = false, calck...
            )
            manual ? step!(integrator) : solve!(integrator)
            @test integrator.t == 1.7
            @test integrator.u == [0.0]
            @test projected[] == 1
            @test isempty(integrator.sol.t)
        end

        limited = solve(
            prob, Alshina3(); dt = 1.7, adaptive = false,
            step_limiter = (u, args...) -> (u .= max.(u, 0))
        )
        @test SciMLBase.successful_retcode(limited)
        @test limited.u[end] == [0.0]
        @test limited(1.7, Val{1}) ≈ [0.0] atol = 1.0e-14

        rejected = solve(
            prob, Alshina3(); dt = 1.7, abstol = 1, reltol = 1,
            isoutofdomain = (u, p, t) -> only(u) < 0
        )
        @test SciMLBase.successful_retcode(rejected)
        @test rejected.stats.nreject > 0
        @test rejected.t[end] == 1.7
        @test all(u -> only(u) >= 0, rejected.u)
    end
end

@testset "Fresh tableau stages after a public time reset" begin
    rhs(u, p, t) = [t]
    rhs!(du, u, p, t) = (du[1] = t; nothing)
    algs = (PSRK3p5q4(), PSRK3p6q5(), PSRK4p7q6(), Alshina3(), Alshina6())
    for alg in algs, f in (rhs, rhs!), start in (0.0, 0.5)
        prob = ODEProblem(f, [0.0], (0.0, 1.0))
        integrator = init(prob, alg; dt = 0.125, adaptive = false, save_everystep = false)
        start != 0 && set_t!(integrator, start)
        step!(integrator)
        @test integrator.t == start + 0.125
        @test only(integrator.u) ≈ (integrator.t^2 - start^2) / 2 atol = 5.0e-14
    end
end

@testset "Deferred Hermite slopes use the exact stop time" begin
    function rhs(u, bounds, t)
        first(bounds) <= t <= last(bounds) || throw(DomainError(t))
        return [1.0]
    end
    rhs!(du, u, bounds, t) = (du .= rhs(u, bounds, t); nothing)
    algs = (PSRK3p5q4(), PSRK3p6q5(), PSRK4p7q6(), Alshina3(), Alshina6())
    for alg in algs, f in (rhs, rhs!), dense in (false, true)
        tspan = (-1.0, 0.01)
        fired = Ref(0)
        callback = ContinuousCallback(
            (u, t, _) -> t - last(tspan), _ -> (fired[] += 1);
            rootfind = SciMLBase.NoRootFind, interp_points = 0, save_positions = (false, false)
        )
        prob = ODEProblem(f, [0.0], tspan, tspan)
        integrator = init(prob, alg; dt = 1.01, adaptive = false, dense, callback)
        step!(integrator)
        @test fired[] == 1
        @test integrator.t == 0.01
        @test only(integrator.u) ≈ 1.01 atol = 5.0e-14
        @test only(integrator(-0.495)) ≈ 0.505 atol = 5.0e-14
    end
end

@testset "Deferred Hermite slopes survive parameter callbacks" begin
    rhs(u, p, t) = [p[]]
    rhs!(du, u, p, t) = (du[1] = p[]; nothing)
    algs = (PSRK3p5q4(), PSRK3p6q5(), PSRK4p7q6(), Alshina3(), Alshina6())
    for alg in algs, f in (rhs, rhs!)
        prob = ODEProblem(f, [0.0], (0.0, 1.0), Ref(1.0))
        stop = DiscreteCallback(
            (u, t, _) -> t == 0.5,
            integrator -> (integrator.p[] = 8.0; terminate!(integrator));
            save_positions = (false, false)
        )
        sol = solve(
            prob, alg; dt = 0.5, adaptive = false, dense = true,
            save_on = false, save_start = true, save_end = true, callback = stop
        )
        @test sol.retcode == ReturnCode.Terminated
        @test sol.t == [0.0, 0.5]
        @test only(sol(0.125)) ≈ 0.125 atol = 5.0e-14
        @test only(sol(0.375)) ≈ 0.375 atol = 5.0e-14

        resume!(integrator) = (integrator.opts.save_on = true; integrator.p[] = 8.0)
        prob.p[] = 1.0
        # The root truncates a step, so the incoming pair belongs to the shortened interval.
        resume = ContinuousCallback(
            (u, t, _) -> t - 0.5, resume!; save_positions = (false, true)
        )
        sol = solve(
            prob, alg; dt = 1.0, adaptive = false, dense = true,
            save_on = false, save_start = true, callback = resume
        )
        @test SciMLBase.successful_retcode(sol)
        @test 0.5 in sol.t
        @test only(sol(0.125)) ≈ 0.125 atol = 5.0e-14
        @test only(sol(0.375)) ≈ 0.375 atol = 5.0e-14
        @test only(sol.u[end]) ≈ 4.5 atol = 5.0e-13

        prob.p[] = 1.0
        resume = DiscreteCallback((u, t, _) -> t == 1.0, resume!; save_positions = (false, true))
        sol = solve(
            prob, alg; dt = 1.0, adaptive = false, dense = false,
            save_on = false, saveat = [0.25, 0.75, 1.0], callback = resume
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[1:2] == [0.25, 0.75]
        @test only(sol.u[1]) ≈ 0.25 atol = 5.0e-14
        @test only(sol.u[2]) ≈ 0.75 atol = 5.0e-14
    end
end

@testset "Dormant callback adds no endpoint RHS work" begin
    dormant = DiscreteCallback((u, t, _) -> false, _ -> error("callback fired"))
    function calls_after_eight_steps(callback)
        calls = Ref(0)
        function rhs!(du, u, p, t)
            calls[] += 1
            du .= -u
            return nothing
        end
        integrator = init(
            ODEProblem(rhs!, [1.0], (0.0, 1.0)), Alshina3(); dt = 0.125,
            adaptive = false, dense = false, calck = true, save_everystep = false, callback
        )
        for _ in 1:8
            step!(integrator)
        end
        return calls[], integrator.stats.nf
    end
    @test calls_after_eight_steps(dormant) == calls_after_eight_steps(nothing) == (25, 25)
end
