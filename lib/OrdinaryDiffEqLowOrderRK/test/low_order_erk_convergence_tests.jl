# This definitely needs cleaning
using OrdinaryDiffEqLowOrderRK, ODEProblemLibrary, DiffEqDevTools
using OrdinaryDiffEqCore: isfsal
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

    for alg in (Alshina2(), FRK65())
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

@testset "PSRK and Alshina step regressions" begin
    @testset "First-stage derivative after resetting time" begin
        rhs!(du, u, p, t) = (du[1] = t; nothing)
        rhs(u, p, t) = [t]
        algs = (Alshina2(), Alshina3(), Alshina6(), PSRK3p5q4(), PSRK4p7q6(), PSRK3p6q5())
        @testset "$(nameof(typeof(alg))), inplace=$iip, $reset" for alg in algs, iip in (false, true),
                reset in (SciMLBase.set_t!, reinit!)
            f = iip ? rhs! : rhs
            integrator = init(
                ODEProblem(f, [1.0], (0.0, 1.0)), alg;
                dt = 0.125, adaptive = false, save_everystep = false
            )
            if reset === SciMLBase.set_t!
                reset(integrator, 0.5)
            else
                reset(integrator, [1.0]; t0 = 0.5, reset_dt = false, reinit_cache = false)
            end
            step!(integrator)
            # PSRK3p6q5's rounded tableau accumulates a few ulps even for a linear RHS.
            @test integrator.u[1] ≈ 1.0703125 rtol = 0 atol = 4eps(1.0703125)
        end
    end

    @testset "Alshina3 evaluates the endpoint RHS after acceptance and limiting" begin
        rhs!(du, u, p, t) = (du[1] = -sqrt(u[1]); nothing)
        rhs(u, p, t) = [-sqrt(u[1])]
        @testset "Domain rejection, inplace=$iip" for iip in (false, true)
            domain_hits = Ref(0)
            function outofdomain(u, p, t)
                u[1] < 0 || return false
                domain_hits[] += 1
                return true
            end
            f = iip ? rhs! : rhs
            sol = solve(
                ODEProblem(f, [1.0], (0.0, 1.72)), Alshina3();
                dt = 1.7, abstol = 0.35, reltol = 0.0, dense = false, calck = false,
                isoutofdomain = outofdomain
            )
            @test SciMLBase.successful_retcode(sol)
            @test domain_hits[] > 0
            @test sol.stats.nreject >= domain_hits[]
        end
        @testset "Fixed-step positivity limiter" begin
            limiter!(u, integrator, p, t) = (u[1] = max(u[1], 0.0); nothing)
            sol = solve(
                ODEProblem(rhs!, [1.0], (0.0, 1.7)), Alshina3();
                dt = 1.7, adaptive = false, step_limiter = limiter!
            )
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] == [0.0]
            @test sol.k[end][2] == [0.0]
        end
    end

    @testset "PSRK initial derivative" begin
        prob = ODEProblem((u, p, t) -> -u, [1.0], (0.0, 1.0))
        for alg in (PSRK3p5q4(), PSRK4p7q6(), PSRK3p6q5())
            integrator = init(prob, alg; dt = 0.125)
            du = similar(prob.u0)
            @test !isfsal(alg)
            @test get_du(integrator) == [-1.0]
            @test get_du!(du, integrator) == du == [-1.0]
        end
    end
end

@testset "Alshina3 fixed-step endpoint derivatives" begin
    @testset "inplace=$iip" for iip in (false, true)
        @testset "Snapped discontinuity" begin
            forcing(t, cutoff) = t > cutoff ? 8.0 : 1.0
            rhs!(du, u, p, t) = (du[1] = forcing(t, p); nothing)
            rhs(u, p, t) = [forcing(t, p)]
            prob = ODEProblem(iip ? rhs! : rhs, [0.0], (-1.0, 0.15), 0.01)
            sol = solve(prob, Alshina3(); dt = 1.01, adaptive = false, d_discontinuities = [0.01])
            @test sol(-0.495)[1] ≈ 0.505 rtol = 0 atol = 4eps(0.505)
            @test sol(0.01, Val{1}; continuity = :left)[1] ≈ 1.0 rtol = 0 atol = 4eps()
        end

        @testset "RHS defined up to the snapped final time" begin
            forcing(t) = -1.0 <= t <= 0.01 ? 1.0 : throw(DomainError(t))
            rhs!(du, u, p, t) = (du[1] = forcing(t); nothing)
            rhs(u, p, t) = [forcing(t)]
            prob = ODEProblem(iip ? rhs! : rhs, [0.0], (-1.0, 0.01))
            sol = solve(prob, Alshina3(); dt = 1.01, adaptive = false)
            @test SciMLBase.successful_retcode(sol)
            @test sol.t[end] == 0.01
            @test sol.u[end][1] ≈ 1.01 rtol = 0 atol = 4eps(1.01)

            integrator = init(
                prob, Alshina3(); dt = 1.01, adaptive = false, dense = false, calck = true
            )
            step!(integrator)
            @test integrator.t == 0.01
            nf = integrator.stats.nf
            @test integrator(-0.495)[1] ≈ 0.505 rtol = 0 atol = 4eps(0.505)
            @test integrator(-0.495)[1] ≈ 0.505 rtol = 0 atol = 4eps(0.505)
            @test integrator.stats.nf == nf + 1

            calls = Ref(0)
            callback = ContinuousCallback(
                (u, t, integrator) -> t - 0.01, integrator -> (calls[] += 1);
                interp_points = 0, rootfind = SciMLBase.NoRootFind, save_positions = (false, false)
            )
            snapped = solve(prob, Alshina3(); dt = 1.01, adaptive = false, dense = false, callback)
            @test snapped.retcode == SciMLBase.ReturnCode.Success
            @test calls[] == 1
            @test snapped.t[end] == 0.01
            @test snapped.u[end][1] ≈ 1.01 rtol = 0 atol = 4eps(1.01)
        end

        @testset "Dense saving resumes after an RHS parameter change" begin
            rhs!(du, u, p, t) = (du[1] = p[]; nothing)
            rhs(u, p, t) = [p[]]
            callback = DiscreteCallback(
                (u, t, integrator) -> t == 1.0,
                integrator -> (integrator.opts.save_on = true; integrator.p[] = 8.0);
                save_positions = (false, true)
            )
            prob = ODEProblem(iip ? rhs! : rhs, [0.0], (0.0, 1.0), Ref(1.0))
            sol = solve(
                prob, Alshina3(); dt = 1.0, adaptive = false,
                dense = true, save_on = false, save_start = true, callback
            )
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end][1] == 1.0
            @test sol(0.25)[1] ≈ 0.25 rtol = 0 atol = 4eps(0.25)
            @test sol(0.75)[1] ≈ 0.75 rtol = 0 atol = 4eps(0.75)
        end

        @testset "Dense endpoint after early termination" begin
            rhs!(du, u, p, t) = (du[1] = p[]; nothing)
            rhs(u, p, t) = [p[]]
            function stop!(integrator)
                integrator.p[] = 8.0
                return terminate!(integrator)
            end
            callback = DiscreteCallback(
                (u, t, integrator) -> t == 0.5, stop!; save_positions = (false, false)
            )
            prob = ODEProblem(iip ? rhs! : rhs, [0.0], (0.0, 1.0), Ref(1.0))
            sol = solve(
                prob, Alshina3(); dt = 0.5, adaptive = false, dense = true,
                save_on = false, save_start = true, save_end = true, callback
            )
            @test sol.retcode == SciMLBase.ReturnCode.Terminated
            @test sol.t == [0.0, 0.5]
            @test sol(0.125)[1] ≈ 0.125
            @test sol(0.375)[1] ≈ 0.375
        end

        @testset "Interior interpolation across a discrete affect!" begin
            rhs!(du, u, p, t) = (du[1] = p[]; nothing)
            rhs(u, p, t) = [p[]]
            algs = (Alshina3(), Alshina6(), PSRK3p5q4(), PSRK3p6q5(), PSRK4p7q6())
            @testset "$(nameof(typeof(alg))), state change=$change_u" for alg in algs,
                    change_u in (false, true)
                function affect!(integrator)
                    integrator.p[] = 8.0
                    change_u && (integrator.u[1] += 2.0)
                    integrator.opts.save_on = true
                    return nothing
                end
                # PSRK3p6q5's rounded weights accumulate a larger error over a unit step.
                dt = alg isa PSRK3p6q5 ? 0.25 : 1.0
                callback = DiscreteCallback(
                    (u, t, integrator) -> t == dt, affect!; save_positions = (false, true)
                )
                prob = ODEProblem(iip ? rhs! : rhs, [0.0], (0.0, dt), Ref(1.0))
                saveat = [0.25, 0.75, 1.0] .* dt
                final_state = dt + (change_u ? 2.0 : 0.0)
                sol = solve(
                    prob, alg; dt, adaptive = false, dense = false, save_on = false,
                    saveat, callback
                )
                @test sol.retcode == SciMLBase.ReturnCode.Success
                @test sol.t[1:3] == saveat
                @test only.(sol.u[1:2]) ≈ saveat[1:2] rtol = 0 atol = 16eps()
                @test sol.u[end][1] ≈ final_state rtol = 0 atol = 16eps()

                prob.p[] = 1.0
                integrator = init(prob, alg; dt, adaptive = false, dense = false, callback)
                step!(integrator)
                @test [only(integrator(t)) for t in saveat[1:2]] ≈ saveat[1:2] rtol = 0 atol = 16eps()
                out = similar(integrator.u)
                integrator(out, first(saveat))
                @test only(out) ≈ first(saveat) rtol = 0 atol = 16eps()
                @test integrator.u[1] ≈ final_state rtol = 0 atol = 16eps()
            end
        end

        @testset "Save at a step endpoint without interpolation" begin
            forcing(t) = 0.0 <= t < 1.0 ? 1.0 : throw(DomainError(t))
            rhs!(du, u, p, t) = (du[1] = forcing(t); nothing)
            rhs(u, p, t) = [forcing(t)]
            prob = ODEProblem(iip ? rhs! : rhs, [0.0], (0.0, 1.0))
            sol = solve(
                prob, Alshina3(); dt = 0.25, adaptive = false,
                dense = false, save_everystep = false, saveat = [1.0]
            )
            @test SciMLBase.successful_retcode(sol)
            @test sol.t == [1.0]
            @test sol.u == [[1.0]]
        end

        @testset "Discrete callback projects a step endpoint, post-save=$save_after" for save_after in (false, true)
            rhs!(du, u, p, t) = (du[1] = -sqrt(u[1]); nothing)
            rhs(u, p, t) = [-sqrt(u[1])]
            callback = DiscreteCallback(
                (u, t, integrator) -> u[1] < 0,
                integrator -> (integrator.u[1] = 0.0);
                save_positions = (false, save_after)
            )
            prob = ODEProblem(iip ? rhs! : rhs, [1.0], (0.0, 1.7))
            sol = solve(
                prob, Alshina3(); dt = 1.7, adaptive = false,
                dense = false, save_everystep = false, callback
            )
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] == [0.0]
        end

        @testset "Endpoint-only continuous callback projects a step endpoint, dense=$dense" for dense in (false, true)
            rhs!(du, u, p, t) = (du[1] = -sqrt(u[1]); nothing)
            rhs(u, p, t) = [-sqrt(u[1])]
            projections = Ref(0)
            function project!(integrator)
                projections[] += 1
                return integrator.u[1] = 0.0
            end
            callback = ContinuousCallback(
                (u, t, integrator) -> u[1], nothing, project!;
                interp_points = 0, rootfind = SciMLBase.NoRootFind, save_positions = (false, false)
            )
            prob = ODEProblem(iip ? rhs! : rhs, [1.0], (0.0, 1.7))
            sol = solve(
                prob, Alshina3(); dt = 1.7, adaptive = false,
                dense, save_everystep = false, save_on = !dense, save_start = !dense,
                save_end = !dense, callback
            )
            @test SciMLBase.successful_retcode(sol)
            @test projections[] == 1
            if dense
                @test isempty(sol.t)
            else
                @test sol.u[end] == [0.0]

                projections[] = 0
                integrator = init(
                    prob, Alshina3(); dt = 1.7, adaptive = false,
                    dense = false, calck = true, save_everystep = false, callback
                )
                step!(integrator)
                @test integrator.t == 1.7
                @test integrator.u == [0.0]
                @test projections[] == 1
            end
        end
    end

    @testset "Dormant discrete callback uses no extra endpoint RHS calls" begin
        function count_rhs_calls(callback)
            calls = Ref(0)
            function rhs!(du, u, p, t)
                calls[] += 1
                du .= -u
                return nothing
            end
            prob = ODEProblem(rhs!, ones(65_536), (0.0, 1.0))
            integrator = init(
                prob, Alshina3(); dt = 1 / 32, adaptive = false, dense = false,
                calck = true, save_on = false, save_start = false, save_end = false, callback
            )
            for _ in 1:32
                step!(integrator)
            end
            @test integrator.t == 1.0
            @test integrator.stats.nf == calls[]
            return calls[]
        end
        callback = DiscreteCallback((u, t, integrator) -> false, terminate!)
        @test count_rhs_calls(callback) == count_rhs_calls(nothing)
    end
end
