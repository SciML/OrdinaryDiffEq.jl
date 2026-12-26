using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

if TEST_GROUP == "ALL" || TEST_GROUP == "Core"
    @time @safetestset "Module loads and constructors" begin
        using StochasticDiffEqImplicit
        using SciMLBase: SDEProblem, solve, successful_retcode
        using Test

        @test ImplicitEM() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test ImplicitEulerHeun() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test ImplicitRKMil() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test STrapezoid() isa ImplicitEM
        @test SImplicitMidpoint() isa ImplicitEM
        @test ISSEM() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test ISSEulerHeun() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test SKenCarp() isa StochasticDiffEqNewtonAdaptiveAlgorithm

        f = (du, u, p, t) -> (du .= -u; nothing)
        g = (du, u, p, t) -> (du .= zero(eltype(u)); nothing)
        prob = SDEProblem(f, g, ones(2), (0.0, 1.0))
        sol = solve(prob, ISSEM(); dt = 0.1, adaptive = false)
        @test successful_retcode(sol)
    end

    @time @safetestset "Non-diagonal noise, out-of-place, fixed step (OrdinaryDiffEq.jl#3172)" begin
        using StochasticDiffEqImplicit
        using SciMLBase: SDEProblem, solve, successful_retcode
        using LinearAlgebra: norm
        using Test

        f_oop(u, p, t) = [-u[1] + 0.1 * u[2], -u[2] - 0.1 * u[1]]
        g_oop(u, p, t) = [0.3 0.1; 0.0 0.2]
        f_iip(du, u, p, t) = (du .= f_oop(u, p, t); nothing)
        g_iip(du, u, p, t) = (du .= g_oop(u, p, t); nothing)
        u0 = [1.0, 0.0]
        tspan = (0.0, 1.0)
        prob_oop = SDEProblem(f_oop, g_oop, u0, tspan; noise_rate_prototype = zeros(2, 2))
        prob_iip = SDEProblem(f_iip, g_iip, u0, tspan; noise_rate_prototype = zeros(2, 2))

        # Same seed and fixed step: out-of-place and in-place must agree
        for alg in (ImplicitEM(), ImplicitEulerHeun())
            sol_oop = solve(prob_oop, alg; dt = 0.01, adaptive = false, seed = 7)
            sol_iip = solve(prob_iip, alg; dt = 0.01, adaptive = false, seed = 7)
            @test successful_retcode(sol_oop)
            @test sol_oop.u[end] ≈ sol_iip.u[end] rtol = 1.0e-10
        end

        # With zero noise, ImplicitEM() reduces to backward Euler.
        g_zero(u, p, t) = zeros(2, 2)
        prob_zero = SDEProblem(f_oop, g_zero, u0, tspan; noise_rate_prototype = zeros(2, 2))
        A = [-1.0 0.1; -0.1 -1.0]
        sol_zero = solve(prob_zero, ImplicitEM(); dt = 0.001, adaptive = false)
        @test norm(sol_zero.u[end] - exp(A) * u0) < 1.0e-3
    end

    @time @safetestset "ImplicitEulerHeun with state-dependent one-column diffusion" begin
        using DiffEqNoiseProcess: NoiseGrid
        using LinearAlgebra: I
        using SciMLBase: SDEProblem, solve, successful_retcode
        using StochasticDiffEqImplicit
        using Test

        A = [-1.0 0.25; 0.0 -2.0]
        f(u, p, t) = A * u
        g(u::AbstractVector, p, t) = reshape([1 + u[1], 2 - u[2]], 2, 1)
        u0 = [0.25, -0.5]
        dt = 0.125
        dW = [0.25]
        noise = NoiseGrid([0.0, dt], [zero(dW), dW])
        prob = SDEProblem(f, g, u0, (0.0, dt); noise, noise_rate_prototype = zeros(2, 1))
        G0 = g(u0, nothing, 0.0)
        G1 = g(u0 + G0 * dW, nothing, 0.0)
        expected = (I - dt * A) \ (u0 + ((G0 + G1) / 2) * dW)

        sol = solve(prob, ImplicitEulerHeun(); dt, adaptive = false)
        @test successful_retcode(sol)
        @test sol.t[end] == dt
        @test sol.u[end] ≈ expected rtol = 1.0e-14
    end

    @time @safetestset "Vector diffusion with a single Wiener driver" begin
        using DiffEqNoiseProcess: NoiseGrid
        using SciMLBase: SDEProblem, solve, successful_retcode
        using StochasticDiffEqImplicit
        using Test

        f(u, p, t) = -u
        g(u, p, t) = [1.0, 0.5, 2.0]
        u0 = [0.25, -0.5, 0.75]
        dt = 0.125
        for alg in (ImplicitEM(), ImplicitEulerHeun())
            noise = NoiseGrid([0.0, dt], [[0.0], [0.25]])
            prob = SDEProblem(f, g, u0, (0.0, dt); noise, noise_rate_prototype = zeros(3))
            sol = solve(prob, alg; dt, adaptive = false)
            @test successful_retcode(sol)
            @test sol.t[end] == dt
            @test sol.u[end] ≈ [4 / 9, -1 / 3, 10 / 9] rtol = 1.0e-14
        end
    end

    @time @safetestset "Diagonal and matrix noise shapes" begin
        using LinearAlgebra: norm
        using SciMLBase: SDEProblem, solve, successful_retcode
        using StochasticDiffEqImplicit
        using Test

        f_oop(u, p, t) = -u
        f_iip(du, u, p, t) = (du .= -u; nothing)
        diag_oop(u, p, t) = 0.1 .* u
        diag_iip(du, u, p, t) = (du .= 0.1 .* u; nothing)
        add_diag_oop(u, p, t) = fill(0.1, length(u))
        add_diag_iip(du, u, p, t) = (du .= 0.1; nothing)
        mat_oop(u, p, t) = [0.1 0.0 0.1 0.0; 0.0 0.1 0.0 0.1]
        mat_iip(du, u, p, t) = (du .= [0.1 0.0 0.1 0.0; 0.0 0.1 0.0 0.1]; nothing)
        u0 = [1.0, 1.0]
        tspan = (0.0, 0.2)
        mat_kw = (; noise_rate_prototype = zeros(2, 4))

        # Documented noise shapes must solve, including the default adaptive path.
        for (g_oop, g_iip, kw) in (
                    (diag_oop, diag_iip, (;)),
                    (mat_oop, mat_iip, mat_kw),
                ),
                Alg in (ImplicitEM, ImplicitEulerHeun)

            sol_oop = solve(SDEProblem(f_oop, g_oop, u0, tspan; seed = 1, kw...), Alg())
            sol_iip = solve(SDEProblem(f_iip, g_iip, u0, tspan; seed = 1, kw...), Alg())
            @test successful_retcode(sol_oop)
            @test successful_retcode(sol_iip)
        end

        for (g_oop, g_iip, kw) in (
                (add_diag_oop, add_diag_iip, (;)),
                (mat_oop, mat_iip, mat_kw),
            )
            sol_oop = solve(SDEProblem(f_oop, g_oop, u0, tspan; seed = 1, kw...), SKenCarp())
            sol_iip = solve(SDEProblem(f_iip, g_iip, u0, tspan; seed = 1, kw...), SKenCarp())
            @test successful_retcode(sol_oop)
            @test successful_retcode(sol_iip)
        end

        # Same seed and fixed step: out-of-place and in-place must agree.
        for (g_oop, g_iip, kw) in (
                    (diag_oop, diag_iip, (;)),
                    (mat_oop, mat_iip, mat_kw),
                ),
                Alg in (ImplicitEM, ImplicitEulerHeun)

            prob_oop = SDEProblem(f_oop, g_oop, u0, tspan; seed = 7, kw...)
            prob_iip = SDEProblem(f_iip, g_iip, u0, tspan; seed = 7, kw...)
            sol_oop = solve(prob_oop, Alg(); dt = 0.05, adaptive = false)
            sol_iip = solve(prob_iip, Alg(); dt = 0.05, adaptive = false)
            @test successful_retcode(sol_oop)
            @test sol_oop.u[end] ≈ sol_iip.u[end] rtol = 1.0e-10
        end

        for (g_oop, g_iip, kw) in (
                (add_diag_oop, add_diag_iip, (;)),
                (mat_oop, mat_iip, mat_kw),
            )
            prob_oop = SDEProblem(f_oop, g_oop, u0, tspan; seed = 7, kw...)
            prob_iip = SDEProblem(f_iip, g_iip, u0, tspan; seed = 7, kw...)
            sol_oop = solve(prob_oop, SKenCarp(); dt = 0.05, adaptive = false)
            sol_iip = solve(prob_iip, SKenCarp(); dt = 0.05, adaptive = false)
            @test successful_retcode(sol_oop)
            @test sol_oop.u[end] ≈ sol_iip.u[end] rtol = 1.0e-10
        end

        # Zero diffusion: ImplicitEM is backward Euler on u' = -u.
        g_zero(u, p, t) = zero(u)
        sol_zero = solve(
            SDEProblem(f_oop, g_zero, u0, tspan; seed = 1), ImplicitEM();
            dt = 0.001, adaptive = false
        )
        @test norm(sol_zero.u[end] - u0 .* exp(-tspan[2])) < 1.0e-3
    end
end

# Run QA tests (Aqua, JET) - skip on pre-release Julia
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "QA (Aqua and JET)" include("qa/qa.jl")
end
