using DelayDiffEq, OrdinaryDiffEqSSPRK, StochasticDiffEqLowOrder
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
    lag = 0.25
    dependent_lag(u, p, t) = p
    exact(t) = 1 + t
    feedback(u, h, p, t) = 1 + (first(h(p, t - p)) - exact(t - p))
    feedback!(du, u, h, p, t) = (du[1] = feedback(u, h, p, t); nothing)
    abstol = reltol = 1.0e-12

    for (form, rhs, u0, history) in (
            ("out-of-place", feedback, exact(0.0), (p, t) -> exact(t)),
            ("in-place", feedback!, [exact(0.0)], (p, t) -> [exact(t)]),
        )
        @testset "$form" begin
            prob = DDEProblem(rhs, u0, history, (0.0, 2.0), lag; dependent_lags = (dependent_lag,))
            sol = solve(prob, MethodOfSteps(KYKSSPRK42()); dt = 0.5, abstol, reltol)
            @test sol.retcode == ReturnCode.Success
            @test sol.stats.nfpiter > 0

            accepted_history(p, t) = t <= first(sol.t) ? history(p, t) : sol(t)
            for i in 2:length(sol.t)
                t = sol.t[i]
                tol = 10 * (abstol + reltol * abs(exact(t)))
                @test abs(first(sol.u[i]) - exact(t)) <= tol
                @test abs(first(sol.k[i][2]) - feedback(sol.u[i], accepted_history, lag, t)) <= tol
            end
        end
    end
end
