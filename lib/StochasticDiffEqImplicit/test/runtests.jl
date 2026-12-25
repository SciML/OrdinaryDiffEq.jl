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

    @time @safetestset "Adaptive in-place ISSEM and ISSEulerHeun noise increment (OrdinaryDiffEq.jl#5414)" begin
        using DiffEqNoiseProcess: NoiseGrid
        using OrdinaryDiffEqCore: get_EEst
        using SciMLBase: SDEProblem, init, step!
        using StochasticDiffEqImplicit
        using Test

        f_oop(u, p, t) = -u
        f_iip(du, u, p, t) = (du .= -u; nothing)
        g_oop(u, p, t) = 0.5 .* u
        g_iip(du, u, p, t) = (du .= 0.5 .* u; nothing)
        u0 = [1.0, 2.0]
        dt = 0.1
        dW = [0.3, 0.3]
        noise() = NoiseGrid([0.0, dt, 2dt], [zero(dW), dW, dW])

        # Independent closed-form one-step values for f(u) = -u, g(u) = 0.5u
        gtmp0 = (0.5 .* u0) .* dW
        u_be = u0 / (1 + dt)
        u_im = u0 * (1 - dt / 2) / (1 + dt / 2)
        expected_issem = u_be + gtmp0
        expected_isseh = u_be + ((0.5 .* u0 + 0.5 .* (u_be + gtmp0)) / 2) .* dW
        expected_issem_im = u_im + gtmp0
        expected_isseh_im = u_im + ((0.5 .* u0 + 0.5 .* (u_im + gtmp0)) / 2) .* dW

        for (alg, expected) in (
                (ISSEM(), expected_issem),
                (ISSEulerHeun(), expected_isseh),
                (ISSEM(symplectic = true), expected_issem_im),
                (ISSEulerHeun(symplectic = true), expected_isseh_im),
            )
            for adaptive in (false, true)
                oop, iip = map((false, true)) do is_iip
                    f = is_iip ? f_iip : f_oop
                    g = is_iip ? g_iip : g_oop
                    prob = SDEProblem{is_iip}(f, g, u0, (0.0, dt); noise = noise())
                    integrator = init(prob, alg; dt, adaptive, abstol = 1.0e3, reltol = 1.0e3)
                    step!(integrator)
                    (t = integrator.t, u = copy(integrator.u), eest = get_EEst(integrator))
                end
                @test oop.t == dt
                @test iip.t == dt
                @test oop.u ≈ expected rtol = 1.0e-12
                @test iip.u ≈ expected rtol = 1.0e-12
                if adaptive
                    @test iip.eest ≈ oop.eest rtol = 1.0e-12
                end
            end
        end
    end
end

# Run QA tests (Aqua, JET) - skip on pre-release Julia
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "QA (Aqua and JET)" include("qa/qa.jl")
end
