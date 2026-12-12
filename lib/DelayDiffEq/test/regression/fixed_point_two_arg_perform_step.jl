using DelayDiffEq, OrdinaryDiffEqFIRK, StochasticDiffEqLowOrder
using SciMLBase: ReturnCode
using Test

# These caches only define `perform_step!(integrator, cache)`, so the fixed-point
# recompute must not pass `repeat_step`.
# u(t) = 1 + t solves the problem exactly, and dt = 0.5 is larger than the lag, so steps iterate.

const τ = 0.25
lag(u, p, t) = τ
f(u, h, p, t) = 1 + h(p, t - τ) - (1 + t - τ)
f!(du, u, h, p, t) = (du[1] = 1 + h(p, t - τ)[1] - (1 + t - τ); nothing)
g(u, h, p, t) = 0.0
g!(du, u, h, p, t) = (du[1] = 0.0; nothing)

function maxerror(sol)
    ts = [t0 + θ * (t1 - t0) for (t0, t1) in zip(sol.t[1:(end - 1)], sol.t[2:end]) for θ in (0, 0.25, 0.5, 0.75, 1)]
    return maximum(abs(first(sol(t)) - (1 + t)) for t in ts)
end

@testset "ODE: RadauIIA3, out-of-place" begin
    prob = DDEProblem(f, 1.0, (p, t) -> 1 + t, (0.0, 2.0); dependent_lags = (lag,))
    sol = solve(prob, MethodOfSteps(RadauIIA3()); dt = 0.5, adaptive = false, abstol = 1.0e-10, reltol = 1.0e-10)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nfpiter > 0
    @test maxerror(sol) < 1.0e-8
end

@testset "SDE: LambaEM, out-of-place" begin
    prob = SDDEProblem(f, g, 1.0, (p, t) -> 1 + t, (0.0, 2.0); dependent_lags = (lag,))
    sol = solve(prob, MethodOfSteps(LambaEM()); dt = 0.5, abstol = 1.0e-10, reltol = 1.0e-10, seed = 1)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nfpiter > 0
    @test maxerror(sol) < 1.0e-8
end

@testset "SDE: LambaEM, in-place" begin
    prob = SDDEProblem(f!, g!, [1.0], (p, t) -> [1 + t], (0.0, 2.0); dependent_lags = (lag,))
    sol = solve(prob, MethodOfSteps(LambaEM()); dt = 0.5, abstol = 1.0e-10, reltol = 1.0e-10, seed = 1)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nfpiter > 0
    @test maxerror(sol) < 1.0e-8
end

@testset "SDE: LambaEM with noise and a state-dependent lag" begin
    lagu(u, p, t) = 1 + 0.1 * abs(u)
    prob = SDDEProblem(
        (u, h, p, t) -> -h(p, t - lagu(u, p, t)), (u, h, p, t) -> 0.1, 1.0, (p, t) -> 1.0, (0.0, 5.0);
        dependent_lags = (lagu,)
    )
    sol = solve(prob, MethodOfSteps(LambaEM()); seed = 1)
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nfpiter > 0
end
