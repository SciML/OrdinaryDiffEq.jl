using OrdinaryDiffEqNonlinearSolve: NLNewton
using OrdinaryDiffEqCore
using OrdinaryDiffEqSDIRK
using DiffEqDevTools
using DiffEqBase
using LineSearches
using Test

using ODEProblemLibrary: prob_ode_lorenz, prob_ode_orego

for prob in (prob_ode_lorenz, prob_ode_orego)
    sol1 = solve(prob, Trapezoid(), reltol = 1.0e-12, abstol = 1.0e-12)
    @test sol1.retcode == SciMLBase.ReturnCode.Success
    sol2 = solve(
        prob, Trapezoid(nlsolve = NLNewton(relax = BackTracking())),
        reltol = 1.0e-12, abstol = 1.0e-12
    )
    @test sol2.retcode == SciMLBase.ReturnCode.Success
    @test sol2.stats.nf <= sol1.stats.nf + 20
end


@testset "fixed-step ImplicitEuler respects solve-level adaptivity (#4905)" begin
    rhs(u, p, t) = -8u
    prob = ODEProblem(rhs, 1.0, (0.0, 1.5))
    dt = 1 / 8
    integ = init(
        prob, ImplicitEuler(); adaptive = false, dt = dt,
        abstol = 1.0e-3, reltol = 1.0e-3
    )

    # Backward Euler gives u[n+1] = u[n] / (1 + 8dt) = u[n] / 2.
    expected = 1.0
    for n in 1:12
        previous_t = integ.t
        previous_iterations = integ.stats.nnonliniter
        step!(integ)

        # Stop after the first rejected step so a failed solve cannot leave the
        # test repeating at the same time.
        if !integ.accept_step
            @test integ.accept_step
            break
        end

        @test integ.t > previous_t
        @test integ.t ≈ n * dt

        iterations = integ.stats.nnonliniter - previous_iterations
        @test iterations >= 2

        expected /= 2
        @test integ.u ≈ expected atol = 1.0e-12
    end
    @test integ.stats.nreject == 0
end

@testset "Newton line search with a positive initial merit slope" begin
    @testset "line searches respect the current Jacobian" begin
        # BackTracking can accept a slightly uphill full trial when its Armijo bound uses a positive slope.
        a_bt = pkgversion(LineSearches) < v"7.7.2" ? 33601 / 160000 : 1 / 5
        @testset "$(nameof(typeof(linesearch)))" for (linesearch, a) in ((Static(), 1.0), (BackTracking(), a_bt))
            g(u) = (u + 3) * (a * (u - 2)^2 + (u - 2) / 25 + 4 / 5)
            rhs!(du, u, p, t) = (du[1] = u[1] - 1 - g(u[1]); nothing)
            predict!(upred, uprev, p, t, dt) = (upred[1] = 2; nothing)
            prob = ODEProblem(rhs!, [1.0], (0.0, 1.0))
            alg = ImplicitEuler(
                nlsolve = NLNewton(relax = linesearch, predictor = predict!, always_new = true, κ = 1.0e-9)
            )
            sol = solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-3, reltol = 1.0e-3)
            @test SciMLBase.successful_retcode(sol)
            @test sol.t[end] == 1.0
            @test only(sol.u[end]) ≈ -3.0
        end
    end

    @testset "full trial solves the stage with $(nameof(typeof(linesearch)))" for linesearch in (Static(), BackTracking())
        rhs!(du, u, p, t) = (du[1] = -3; nothing)
        predict!(upred, uprev, p, t, dt) = (upred[1] = 2; nothing)
        prob = ODEProblem(rhs!, [1.0], (0.0, 1.0))
        sol = solve(
            prob, ImplicitEuler(nlsolve = NLNewton(relax = linesearch, predictor = predict!));
            dt = 1.0, adaptive = false, abstol = 1.0e-3, reltol = 1.0e-3
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test only(sol.u[end]) == -2.0
    end

    @testset "uphill full trial refreshes the stale Jacobian" begin
        dt = 0.125
        jac_calls = Float64[]
        stale_trials = Float64[]
        function rhs!(du, u, p, t)
            if t > dt && length(jac_calls) == 1
                push!(stale_trials, u[1])
            end
            du[1] = (t < dt ? -1 : 24) * (u[1] - (t <= dt ? 1 : 0))
            return nothing
        end
        function jac!(J, u, p, t)
            push!(jac_calls, t)
            J[1, 1] = t < dt ? -1 : 24
            return nothing
        end
        prob = ODEProblem(ODEFunction(rhs!; jac = jac!), [1.0], (0.0, 1.0))
        integ = init(
            prob, ImplicitEuler(nlsolve = NLNewton(relax = BackTracking()));
            dt, dtmax = dt, abstol = 1.0, reltol = 1.0
        )
        step!(integ)
        @test integ.t == dt

        SciMLBase.set_proposed_dt!(integ, dt)
        step!(integ)
        @test integ.t == 2dt
        @test only(integ.u) ≈ 1 / (1 - 24dt)
        @test integ.stats.nnonlinconvfail == 0
        @test integ.stats.njacs == 2
        @test jac_calls == [0.0, dt]
        # The reused W is -(1 + inv(dt)), so its full trial moves away from the stage root.
        stale_full_trial = 1 + 24 / (1 + inv(dt))
        @test any(u -> u ≈ stale_full_trial, stale_trials)
    end
end
