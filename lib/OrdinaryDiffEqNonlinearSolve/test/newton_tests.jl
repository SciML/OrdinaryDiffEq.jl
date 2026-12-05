using OrdinaryDiffEqNonlinearSolve: NLNewton, _linesearch_α
using OrdinaryDiffEqCore
using OrdinaryDiffEqSDIRK
using DiffEqDevTools
using DiffEqBase
using LineSearches
using Test

using ODEProblemLibrary: prob_ode_lorenz, prob_ode_orego

@testset "Newton line searches with a positive initial slope" begin
    predictor(guess, uprev, p, t, dt) = (guess[1] = 2; guess)
    @testset "Static backtracks to a finite trial" begin
        function rhs!(du, u, p, t)
            x = u[1]
            s = x - 2
            du[1] = x <= 0 ? NaN : 10 * (1 + 0.4s - 1.92s^2 - 1.28s^3 + x - 1)
            return nothing
        end
        prob = ODEProblem(rhs!, [1.0], (0.0, 0.1))
        alg = ImplicitEuler(nlsolve = NLNewton(; relax = LineSearches.Static(), predictor))
        sol = solve(prob, alg; adaptive = false, dt = 0.1)
        @test SciMLBase.successful_retcode(sol.retcode)
        @test sol.u[end][1] ≈ 3 / 4 atol = 32eps(Float64) rtol = 0
    end

    @testset "BackTracking falls back to an improving full step" begin
        function rhs!(du, u, p, t)
            du[1] = -20
            return nothing
        end
        prob = ODEProblem(rhs!, [1.0], (0.0, 0.1))
        alg = ImplicitEuler(nlsolve = NLNewton(; relax = BackTracking(), predictor))
        sol = solve(prob, alg; adaptive = false, dt = 0.1)
        @test SciMLBase.successful_retcode(sol.retcode)
        @test sol.u[end][1] == -1
    end
end

@testset "A rejected non-descent direction needs a finite decrease" begin
    reject(args...) = throw(LineSearchException("Search direction is not a direction of descent.", 0.0))
    dϕ(α) = 1.0
    for trial in (1.0, 2.0, Inf, NaN)
        ϕ = α -> α == 1 ? trial : 1 + α
        ϕdϕ = α -> (ϕ(α), dϕ(α))
        @test_throws LineSearchException _linesearch_α(reject, ϕ, dϕ, ϕdϕ, 1.0)
    end
end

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
