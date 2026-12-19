using DelayDiffEq
using StochasticDiffEqLowOrder
using DiffEqNoiseProcess: NoiseFunction
using Test

# With zero drift, unit diffusion and u0 = 0, Euler-Maruyama gives u(t) = W(t) - W(0).
f(u, h, p, t) = zero(u)
g(u, h, p, t) = one.(u)
f!(du, u, h, p, t) = fill!(du, 0)
g!(du, u, h, p, t) = fill!(du, 1)
history(p, t) = 0.0

path(u, p, t) = 10t
path!(out, u, p, t) = fill!(out, 10t)

@testset "NoiseFunction is applied from the first step" begin
    prob = SDDEProblem(
        f, g, 0.0, history, (0.0, 0.3);
        constant_lags = [0.1], noise = NoiseFunction(0.0, path)
    )
    sol = solve(prob, MethodOfSteps(EM()); dt = 0.1)
    @test sol.u ≈ path.(nothing, nothing, sol.t)

    prob = SDDEProblem(
        f!, g!, [0.0], (p, t) -> [0.0], (0.0, 0.3);
        constant_lags = [0.1], noise = NoiseFunction(0.0, path!, noise_prototype = [0.0])
    )
    sol = solve(prob, MethodOfSteps(EM()); dt = 0.1)
    @test first.(sol.u) ≈ path.(nothing, nothing, sol.t)
end

@testset "Seeded default noise matches the SDE solve" begin
    sdde = SDDEProblem(f, g, 0.0, history, (0.0, 0.3); constant_lags = [0.1])
    sde = SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.0, 0.3))
    sdde_sol = solve(sdde, MethodOfSteps(EM()); dt = 0.1, seed = 1)
    sde_sol = solve(sde, EM(); dt = 0.1, seed = 1)
    @test !iszero(sdde_sol.u[2])
    @test sdde_sol.u ≈ sde_sol.u
end
