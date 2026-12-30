using StochasticDiffEqWeak, Test
using SciMLBase: successful_retcode

function two_channel_drift(u, p, t)
    return [-6u[1], zero(u[2])]
end

function two_channel_diffusion(u, p, t)
    return [0.0 0.0; 0.2 0.3]
end

function two_channel_drift!(du, u, p, t)
    du .= two_channel_drift(u, p, t)
    return nothing
end

function two_channel_diffusion!(du, u, p, t)
    du .= two_channel_diffusion(u, p, t)
    return nothing
end

@testset "RI5 matrix noise with two Wiener channels" begin
    for (f, g) in (
            (two_channel_drift, two_channel_diffusion),
            (two_channel_drift!, two_channel_diffusion!),
        )
        prob = SDEProblem(
            f, g, [1.0, 1.0], (0.0, 1.0);
            noise_rate_prototype = zeros(2, 2), seed = UInt(667)
        )
        composite = StochasticCompositeAlgorithm((RI3(), RI5()), integrator -> 2)
        for alg in (RI5(), composite)
            @test_throws ArgumentError(
                "RI5 requires adaptive = false for non-diagonal noise with more than one Wiener channel."
            ) solve(prob, alg; adaptive = true, dt = 1.0)
            sol = solve(prob, alg; adaptive = false, dt = 1 / 128)
            @test successful_retcode(sol)
            @test sol.t[end] == 1.0
            @test sol.u[end][1] ≈ exp(-6) atol = 7.0e-8
        end
    end
end
