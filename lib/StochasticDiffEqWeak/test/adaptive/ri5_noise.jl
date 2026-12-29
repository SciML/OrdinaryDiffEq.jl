using DiffEqNoiseProcess: NoiseGrid
using SciMLBase: successful_retcode
using StochasticDiffEqWeak: SDEProblem, RI5, solve
using Test

@testset "RI5 adaptive standard Wiener noise" begin
    @testset "One-channel replay" begin
        times = [0.0, 0.5, 1.0]
        for inplace in (false, true)
            noise = inplace ?
                NoiseGrid(times, [[0.0], [0.2], [0.4]], [[0.0], [0.0], [0.0]]) :
                NoiseGrid(times, [0.0, 0.2, 0.4], [0.0, 0.0, 0.0])
            prob = if inplace
                function f!(du, u, p, t)
                    fill!(du, 0)
                    return nothing
                end
                function g!(du, u, p, t)
                    fill!(du, 1)
                    return nothing
                end
                SDEProblem(f!, g!, [0.0, 0.0], (0.0, 1.0); noise, noise_rate_prototype = zeros(2, 1))
            else
                SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.0, 1.0); noise)
            end
            for tstops in (Float64[], [0.5])
                sol = solve(prob, RI5(); adaptive = true, dt = 1.0, tstops, seed = 1844)
                @test successful_retcode(sol)
                @test all(x -> x ≈ 0.4, sol.u[end])
                @test sol.stats.nreject == 0
            end
            sol = solve(prob, RI5(); adaptive = false, dt = 0.5, seed = 1844)
            @test successful_retcode(sol)
            @test iszero(sol.u[end])
        end
    end

    @testset "Actual rejections" begin
        f(u, p, t) = 1.01u
        g(u, p, t) = 0.87u
        prob = SDEProblem(f, g, 0.5, (0.0, 1.0))
        sol = solve(
            prob, RI5(); seed = 123, dt = 0.25, dtmax = 0.25, abstol = 0.001,
            reltol = 0.001, maxiters = 2_000, save_noise = true, save_everystep = false
        )
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test sol.stats.nreject > 0
        t = sol.t[end]
        w = sol.W(t)[1]
        exact = 0.5 * exp((1.01 - 0.87^2 / 2) * t + 0.87 * w)
        @test isapprox(sol.u[end], exact; rtol = 0.01)
    end
end
