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

    @time @safetestset "Split SDE error estimates include f2 when jac is supplied (#5465)" begin
        using ADTypes: AutoFiniteDiff
        using SciMLBase: SplitSDEFunction, SplitSDEProblem, solve, successful_retcode
        using StochasticDiffEqImplicit
        using Test

        f1_oop(u, p, t) = [100 * (1 - u[1]), 0.0]
        f2_oop(u, p, t) = [0.0, -5 * u[2]]
        g_oop(u, p, t) = zero(u)
        jac_oop(u, p, t) = [-100.0 0.0; 0.0 0.0]

        f1_iip(du, u, p, t) = (du[1] = 100 * (1 - u[1]); du[2] = 0.0; nothing)
        f2_iip(du, u, p, t) = (du[1] = 0.0; du[2] = -5 * u[2]; nothing)
        g_iip(du, u, p, t) = (du .= 0.0; nothing)
        jac_iip(J, u, p, t) = (J .= 0.0; J[1, 1] = -100.0; nothing)

        prob_oop = SplitSDEProblem(
            SplitSDEFunction{false}(f1_oop, f2_oop, g_oop; jac = jac_oop),
            ones(2), (0.0, 0.1)
        )
        prob_iip = SplitSDEProblem(
            SplitSDEFunction{true}(f1_iip, f2_iip, g_iip; jac = jac_iip),
            ones(2), (0.0, 0.1)
        )
        exact2 = exp(-0.5)

        for (prob, alg_kwargs) in ((prob_oop, (;)), (prob_iip, (; autodiff = AutoFiniteDiff()))),
                Alg in (ISSEM, ImplicitEM, ImplicitRKMil, ISSEulerHeun)
            sol = solve(prob, Alg(; alg_kwargs...); dt = 0.1, abstol = 1.0e-6, reltol = 1.0e-3)
            @test successful_retcode(sol)
            @test sol.stats.naccept > 2
            @test isapprox(sol.u[end][2], exact2; rtol = 0.02)
        end
    end
end

# Run QA tests (Aqua, JET) - skip on pre-release Julia
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "QA (Aqua and JET)" include("qa/qa.jl")
end
