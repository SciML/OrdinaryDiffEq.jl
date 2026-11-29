using DelayDiffEq, OrdinaryDiffEqSSPRK, StochasticDiffEqLowOrder
using OrdinaryDiffEqNonlinearSolve: NLAnderson, NLFunctional
using SciMLBase: ReturnCode
using Test

# These caches only define `perform_step!(integrator, cache)`, so the fixed-point
# recompute must not pass `repeat_step`.

lag(u, p, t) = 1 + 0.1 * abs(first(u))
f(u, h, p, t) = -h(p, t - lag(u, p, t))
f!(du, u, h, p, t) = (du[1] = -h(p, t - lag(u, p, t))[1]; nothing)
g(u, h, p, t) = 0.1
g!(du, u, h, p, t) = (du[1] = 0.1; nothing)

@testset "ODE: KYKSSPRK42" begin
    prob = DDEProblem(f, 1.0, (p, t) -> 1.0, (0.0, 5.0); dependent_lags = (lag,))
    sol = solve(prob, MethodOfSteps(KYKSSPRK42()); dt = 1.5)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nfpiter > 0
end

@testset "SDE: LambaEM, out-of-place" begin
    prob = SDDEProblem(f, g, 1.0, (p, t) -> 1.0, (0.0, 5.0); dependent_lags = (lag,))
    sol = solve(prob, MethodOfSteps(LambaEM()); seed = 1)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nfpiter > 0
end

@testset "SDE: LambaEM, in-place" begin
    prob = SDDEProblem(f!, g!, [1.0], (p, t) -> [1.0], (0.0, 5.0); dependent_lags = (lag,))
    sol = solve(prob, MethodOfSteps(LambaEM()); seed = 1)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nfpiter > 0
end

@testset "KYKSSPRK42 delayed feedback" begin
    dependent_lag(u, p, t) = p
    exact(t) = 1 + t
    feedback(u, h, p, t) = 1 + (first(h(p, t - p)) - exact(t - p))
    feedback!(du, u, h, p, t) = (du[1] = feedback(u, h, p, t); nothing)
    abstol = reltol = 1.0e-12

    for (lag, dt, t_end, fpsolve) in (
            (0.25, 0.5, 2.0, NLFunctional()),
            (15 / 16, 1.0, 1.0, NLFunctional()),
            (15 / 16, 1.0, 1.0, NLAnderson()),
        )
        for (form, rhs, u0, history) in (
                ("out-of-place", feedback, exact(0.0), (p, t) -> exact(t)),
                ("in-place", feedback!, [exact(0.0)], (p, t) -> [exact(t)]),
            )
            @testset "$form, lag = $lag, $(nameof(typeof(fpsolve)))" begin
                prob = DDEProblem(rhs, u0, history, (0.0, t_end), lag; dependent_lags = (dependent_lag,))
                sol = solve(prob, MethodOfSteps(KYKSSPRK42(); fpsolve); dt, abstol, reltol)
                @test sol.retcode == ReturnCode.Success
                @test sol.stats.nfpiter > 0

                midpoint = dt / 2
                @test abs(first(sol(midpoint)) - exact(midpoint)) <= 10 * (abstol + reltol * exact(midpoint))

                accepted_history(p, t) = t <= first(sol.t) ? history(p, t) : sol(t)
                for i in 2:length(sol.t)
                    t = sol.t[i]
                    tol = 10 * (abstol + reltol * abs(exact(t)))
                    @test abs(first(sol.u[i]) - exact(t)) <= tol
                    slope = first(sol.k[i][2])
                    @test abs(slope - 1) <= tol
                    @test abs(slope - feedback(sol.u[i], accepted_history, lag, t)) <= tol
                end
            end
        end
    end
end

@testset "KYKSSPRK42 dependent Anderson columns" begin
    exact(t) = [1 + t, 0.0]
    dependent_lag(u, p, t) = p
    feedback(u, h, p, t) = [1 + (h(p, t - p)[1] - (1 + t - p)), 0.0]
    function feedback!(du, u, h, p, t)
        du[1] = 1 + (h(p, t - p)[1] - (1 + t - p))
        du[2] = 0
        return nothing
    end
    lag, dt = 0.25, 0.5
    abstol = reltol = 1.0e-12
    for rhs in (feedback, feedback!)
        @testset "$(nameof(rhs))" begin
            prob = DDEProblem(
                rhs, exact(0.0), (p, t) -> exact(t), (0.0, 2.0), lag;
                dependent_lags = (dependent_lag,)
            )
            sol = solve(prob, MethodOfSteps(KYKSSPRK42(); fpsolve = NLAnderson()); dt, abstol, reltol)
            @test sol.retcode == ReturnCode.Success
            @test sol.stats.nfpiter > 0
            accepted_history(p, t) = t <= first(sol.t) ? exact(t) : sol(t)
            for i in 2:length(sol.t)
                t = sol.t[i]
                tol = 10 * (abstol + reltol * (1 + t))
                @test sol.u[i] ≈ exact(t) atol = tol rtol = 0
                @test sol.k[i][2] ≈ [1.0, 0.0] atol = tol rtol = 0
                @test sol.k[i][2] ≈ feedback(sol.u[i], accepted_history, lag, t) atol = tol rtol = 0
            end
        end
    end
end

@testset "KYKSSPRK42 rolling Anderson history" begin
    exact(t) = [1 + t, 1 + t]
    dependent_lag(u, p, t) = p
    feedback(u, h, p, t) = 1 .+ [-0.2, 0.2] .* (h(p, t - p) .- exact(t - p))
    function feedback!(du, u, h, p, t)
        du .= feedback(u, h, p, t)
        return nothing
    end
    lag, dt = 0.05, 1.0
    abstol = reltol = 1.0e-12
    for rhs in (feedback, feedback!)
        @testset "$(nameof(rhs))" begin
            prob = DDEProblem(
                rhs, exact(0.0), (p, t) -> exact(t), (0.0, dt), lag;
                dependent_lags = (dependent_lag,)
            )
            sol = solve(prob, MethodOfSteps(KYKSSPRK42(); fpsolve = NLAnderson()); dt, abstol, reltol)
            @test sol.retcode == ReturnCode.Success
            @test sol.t == [0.0, dt]
            @test sol.stats.nsolve > 0
            tol = 10 * (abstol + reltol * (1 + dt))
            @test sol.u[end] ≈ exact(dt) atol = tol rtol = 0
            @test sol(dt / 2) ≈ exact(dt / 2) atol = tol rtol = 0
            @test sol.k[end][2] ≈ [1.0, 1.0] atol = tol rtol = 0
        end
    end
end
