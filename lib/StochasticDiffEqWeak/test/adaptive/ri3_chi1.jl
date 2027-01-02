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

@testset "RI3 in-place static auxiliary increments" begin
    f!(du, u, p, t) = fill!(du, 0)
    g!(du, u, p, t) = copyto!(du, [1.0 0.0; 0.0 u[1]])
    h = 0.125
    times = collect(0.0:h:(3h))
    z = [SVector(x, t) for (x, t) in zip((0.0, 0.25, 0.25, 0.0), times)]
    noise = NoiseGrid(times, fill(zero(first(z)), length(times)), z)
    prob = SDEProblem(
        f!, g!, zeros(2), extrema(times); noise, noise_rate_prototype = zeros(2, 2)
    )
    sol = solve(prob, RI3(); dt = h, adaptive = false)
    # With zero primary increments, the mixed integral adds h/2 for a positive
    # first auxiliary increment and subtracts h/2 for a zero or negative one.
    @test successful_retcode(sol)
    @test sol.stats.naccept == 3
    @test sol[2, :] ≈ [0.0, h / 2, 0.0, -h / 2] rtol = 0 atol = 8eps()
end
