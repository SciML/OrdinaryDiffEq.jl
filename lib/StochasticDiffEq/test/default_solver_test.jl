using StochasticDiffEq, Test
import SciMLBase
using Random

# Additive SDE test problem
f_additive(u, p, t) = @. p[2] / sqrt(1 + t) - u / (2 * (1 + t))
σ_additive(u, p, t) = @. p[1] * p[2] / sqrt(1 + t)
p = (0.1, 0.05)
additive_analytic(u0, p, t, W) = @. u0 / sqrt(1 + t) + p[2] * (t + p[1] * W) / sqrt(1 + t)
ff_additive = SDEFunction(f_additive, σ_additive, analytic = additive_analytic)
prob_sde_additive = SDEProblem(ff_additive, σ_additive, 1.0, (0.0, 1.0), p)

Random.seed!(100)

# Test default (no algorithm specified) - should use SOSRI
prob = prob_sde_additive
sol = solve(prob, dt = 1 / 2^(3))
@test sol.alg isa SOSRI

# Test with :additive hint - should use SOSRA
sol = solve(prob, dt = 1 / 2^(3), alg_hints = [:additive])
@test sol.alg isa SOSRA

# Test with :stratonovich hint - should use RKMil with Stratonovich interpretation
sol = solve(prob, dt = 1 / 2^(3), alg_hints = [:stratonovich])
@test SciMLBase.alg_interpretation(sol.alg) ==
    SciMLBase.AlgorithmInterpretation.Stratonovich
@test sol.alg isa RKMil

# Non-diagonal noise test problem
f = (du, u, p, t) -> du .= 1.01u
g = function (du, u, p, t)
    du[1, 1] = 0.3u[1]
    du[1, 2] = 0.6u[1]
    du[1, 3] = 0.9u[1]
    du[1, 4] = 0.12u[2]
    du[2, 1] = 1.2u[1]
    du[2, 2] = 0.2u[2]
    du[2, 3] = 0.3u[2]
    du[2, 4] = 1.8u[2]
    return
end
prob = SDEProblem(f, g, ones(2), (0.0, 1.0), noise_rate_prototype = zeros(2, 4))

# Test default with non-diagonal noise - should use LambaEM
sol = solve(prob, dt = 1 / 2^(3))
@test sol.alg isa LambaEM

# Test with :stiff hint - should use ISSEM
sol = solve(prob, dt = 1 / 2^(3), alg_hints = [:stiff])
@test sol.alg isa ISSEM

# Test with :additive hint - should still use SOSRA (overrides non-diagonal)
sol = solve(prob, dt = 1 / 2^(3), alg_hints = [:additive])
@test sol.alg isa SOSRA

# Test with :stratonovich hint - should use LambaEulerHeun
sol = solve(prob, dt = 1 / 2^(3), alg_hints = [:stratonovich])
@test sol.alg isa LambaEulerHeun

@testset "Matrix state with non-diagonal noise" begin
    f!(du, u, p, t) = (du .= 1.01 .* u)
    function g!(du, u, p, t)
        for k in 1:3
            du[k, 1, k] = 1.0
            du[k, 2, k] = 1.0
        end
        return nothing
    end
    prob = SDEProblem(
        f!, g!, ones(3, 2), (0.0, 1.0); noise_rate_prototype = zeros(3, 2, 3)
    )
    sol = solve(prob; seed = 42, save_noise = true)
    @test SciMLBase.successful_retcode(sol)
    @test size(sol.u[end]) == (3, 2)
    @test length(sol.W.W[end]) == 3
    @test sol.u[end][:, 1] == sol.u[end][:, 2]
end

@testset "Tensor diffusion with prescribed increments" begin
    diffusion = zeros(Float32, 3, 2, 3)
    diffusion[1, 1, 1] = 2
    diffusion[2, 2, 2] = -3
    diffusion[3, 1, 3] = 4
    diffusion[1, 2, 3] = 5

    f_oop(u, p, t) = zero(u)
    g_oop(u, p, t) = diffusion
    f_iip!(du, u, p, t) = fill!(du, 0)
    g_iip!(du, u, p, t) = copyto!(du, diffusion)

    tspan = (0.0f0, 1.0f0)
    u0 = zeros(Float32, 3, 2)
    expected = Float32[2 15; 0 -6; 12 0]
    for (drift, diffusion_function) in ((f_oop, g_oop), (f_iip!, g_iip!))
        for alg in (LambaEM(), EM())
            noise = NoiseGrid(collect(tspan), [zeros(Float32, 3), Float32[1, 2, 3]])
            prob = SDEProblem(
                drift, diffusion_function, u0, tspan;
                noise, noise_rate_prototype = diffusion
            )
            sol = solve(prob, alg; dt = 1.0f0, adaptive = false)
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] == expected
            @test eltype(sol.u[end]) == Float32
        end
    end
end
