using DiffEqNoiseProcess: NoiseGrid
using SciMLBase: successful_retcode
using StochasticDiffEqWeak: AutoAlgSwitch, SDEProblem, RI3, RI5, solve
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

    @testset "Fixed-step replay with mixed precision" begin
        f!(du, u, p, t) = fill!(du, 0.0f0)
        g!(du, u, p, t) = fill!(du, 1.0f0)
        dt = prevfloat(1.0)
        increment = 0.9674216f0
        # The normalized increment rounds to the zero-bin boundary in Float32.
        noise = NoiseGrid([0.0, dt], [[0.0f0], [increment]], [[0.0f0], [0.0f0]])
        prob = SDEProblem(f!, g!, [0.0f0], (0.0, dt); noise)
        sol = solve(prob, RI5(); adaptive = false, dt)
        @test successful_retcode(sol)
        @test only(sol.u[end]) == 0.0f0
    end

    @testset "AutoAlgSwitch uses the active tableau" begin
        function f!(du, u, p, t)
            fill!(du, 0)
            return nothing
        end
        function g!(du, u, p, t)
            fill!(du, 1)
            return nothing
        end

        # RI3 receives a three-point increment. RI5 must preserve the given
        # Wiener increment even when it lies in the quantizer's zero bin.
        for (algs, increment) in (((RI5(), RI3()), sqrt(3.0)), ((RI3(), RI5()), 0.4))
            alg = AutoAlgSwitch(algs...; stiffalgfirst = true)
            times = [0.0, 1.0]
            scalar_noise = NoiseGrid(times, [0.0, increment], [0.0, 0.0])
            vector_noise = NoiseGrid(times, [[0.0], [increment]], [[0.0], [0.0]])
            scalar_prob = SDEProblem(
                (u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.0, 1.0); noise = scalar_noise
            )
            vector_prob = SDEProblem(f!, g!, [0.0], (0.0, 1.0); noise = vector_noise)
            for prob in (scalar_prob, vector_prob)
                sol = solve(prob, alg; adaptive = true, dt = 1.0, abstol = 10.0, reltol = 0.0)
                @test successful_retcode(sol)
                @test only(sol.u[end]) ≈ increment
            end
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
