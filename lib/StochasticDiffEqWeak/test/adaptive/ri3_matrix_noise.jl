using DiffEqNoiseProcess: NoiseGrid
using OrdinaryDiffEqCore: get_EEst
using SciMLBase: init, set_proposed_dt!, step!, successful_retcode
using StochasticDiffEqWeak: RI3, SDEProblem, solve
using Test

@testset "Adaptive RI3 with one-column in-place diffusion" begin
    f!(du, u, p, t) = (fill!(du, 0); nothing)
    g!(du, u, p, t) = (fill!(du, 1); nothing)
    dw = sqrt(3.0)
    noise = NoiseGrid([0.0, 1.0], [[0.0], [dw]], [[0.0], [0.0]])
    prob = SDEProblem(
        f!, g!, zeros(2), (0.0, 1.0); noise, noise_rate_prototype = zeros(2, 1)
    )
    sol = solve(prob, RI3(); dt = 1.0, adaptive = true, abstol = 10.0, reltol = 0.0)
    @test successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test sol.stats.naccept == 1
    @test sol.stats.nreject == 0
    @test sol.u[end] ≈ [dw, dw]
end

@testset "Adaptive RI3 refreshes the embedded matrix diffusion" begin
    f!(du, u, p, t) = (fill!(du, t^2); nothing)
    function g!(du, u, p, t)
        du[1, 1] = p[]
        du[2, 1] = -2 * p[]
        return nothing
    end

    dt = 0.5
    times = [0.0, 0.5, 1.0, 1.5]
    noise = NoiseGrid(times, [[0.0], [1.0], [0.0], [0.125]], [[0.0] for _ in times])
    scale = Ref(1.0)
    prob = SDEProblem(
        f!, g!, zeros(2), (first(times), last(times)), scale;
        noise, noise_rate_prototype = zeros(2, 1)
    )
    abstol = 1.0
    delta = 0.5
    integ = init(prob, RI3(); adaptive = true, dt, dtmax = dt, abstol, reltol = 0.0, delta)
    diffusion = [0.0, 0.0]
    # RI3 integrates t² exactly. Its embedded weights shift by δ(1, 1, -2)
    # at offsets (0, dt, dt/2), so the drift difference is δ*dt³/2.
    for (t, amplitude, dw) in zip(times[2:end], (1.0, 2.0, 3.0), (sqrt(3dt), -sqrt(3dt), 0.0))
        scale[] = amplitude
        set_proposed_dt!(integ, dt)
        step!(integ)
        diffusion .+= amplitude * dw .* [1.0, -2.0]
        @test integ.t == t
        @test integ.u ≈ t^3 / 3 .+ diffusion
        @test get_EEst(integ) ≈ delta * dt^3 / (2 * abstol)
    end
    @test integ.sol.stats.naccept == 3
    @test integ.sol.stats.nreject == 0
end
