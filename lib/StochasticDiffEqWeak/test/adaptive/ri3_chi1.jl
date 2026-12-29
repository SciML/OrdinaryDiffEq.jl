using DiffEqNoiseProcess: NoiseGrid
using SciMLBase: successful_retcode
using StaticArrays: SVector
using StochasticDiffEqWeak: RI3, SDEProblem, solve
using Test

@testset "RI3 in-place three-point diagonal integral" begin
    f!(du, u, p, t) = fill!(du, 0)
    g!(du, u, p, t) = copyto!(du, u)
    h = 0.125
    u0 = [1.0, -2.0]
    for q in (-sqrt(3h), 0.0, sqrt(3h)), dw in (q, SVector(q), [q])
        noise = NoiseGrid([0.0, h], [zero(dw), dw], [zero(dw), zero(dw)])
        prob = SDEProblem(
            f!, g!, u0, (0.0, h); noise, noise_rate_prototype = zeros(2, 1)
        )
        sol = solve(prob, RI3(); dt = h, adaptive = false)
        @test successful_retcode(sol)
        @test sol.stats.naccept == 1
        # For du = u dW, the two diffusion stages give the Milstein polynomial.
        @test sol.u[end] ≈ u0 * (1 + q + (q^2 - h) / 2) rtol = 0 atol = 8eps()
    end
end
