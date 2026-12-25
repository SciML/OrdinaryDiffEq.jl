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

    @time @safetestset "Drift error estimate with Wfact_t (OrdinaryDiffEq.jl#5428)" begin
        using LinearAlgebra: Diagonal, I, mul!
        using OrdinaryDiffEqCore: get_EEst
        using SciMLBase: SDEFunction, SDEProblem, init, step!
        using StochasticDiffEqImplicit
        using Test

        f(du, u, p, t) = (du .= -2 .* u; nothing)
        g(du, u, p, t) = (du .= 0; nothing)
        W(W, u, p, h, t) = (W[1, 1] = -2 - inv(h); nothing)
        njac = Ref(0)
        jac(J, u, p, t) = (njac[] += 1; J[1, 1] = -2; nothing)

        # Without jac, with jac, and with a nonzero-initialized jac_prototype.
        for kw in (
                (; Wfact_t = W),
                (; Wfact_t = W, jac = jac),
                (; Wfact_t = W, jac_prototype = ones(1, 1)),
            )
            njac[] = 0
            prob = SDEProblem(SDEFunction(f, g; kw...), [1.0], (0.0, 1.0))
            integrator = init(
                prob, ImplicitEM(); dt = 0.1, abstol = 1.0, reltol = 0.0, delta = 1.0
            )
            step!(integrator)
            # Expected: dt^2 / 2 * |J * f(u0)| = 0.1^2 / 2 * |-2 * -2| = 0.02
            @test get_EEst(integrator) ≈ 0.02 rtol = 1.0e-14
            @test integrator.cache.nlsolver.cache.J ≈ [-2.0;;] rtol = 1.0e-14
            if haskey(kw, :jac)
                @test njac[] == 1
            end
        end

        # Sibling in-place algorithms sharing the drift error estimate path.
        for alg in (ImplicitEulerHeun(), ImplicitRKMil(), ISSEM(), ISSEulerHeun())
            prob_ref = SDEProblem(SDEFunction(f, g), [1.0], (0.0, 1.0))
            prob_w = SDEProblem(SDEFunction(f, g; Wfact_t = W), [1.0], (0.0, 1.0))
            int_ref = init(prob_ref, alg; dt = 0.1, abstol = 1.0, reltol = 0.0, delta = 1.0)
            int_w = init(prob_w, alg; dt = 0.1, abstol = 1.0, reltol = 0.0, delta = 1.0)
            step!(int_ref)
            step!(int_w)
            @test get_EEst(int_w) ≈ get_EEst(int_ref) rtol = 1.0e-14
            @test int_w.cache.nlsolver.cache.J ≈ [-2.0;;] rtol = 1.0e-14
        end

        # Non-identity mass matrix and small dt (unit-magnitude h avoids cancelling inv(dt)).
        A = [-2.0 0.5; 0.0 -3.0]
        M = Diagonal([2.0, 3.0])
        f2(du, u, p, t) = (mul!(du, A, u); nothing)
        g2(du, u, p, t) = (du .= 0; nothing)
        function W2(W, u, p, h, t)
            copyto!(W, A)
            inv_h = inv(h)
            W[1, 1] -= M[1, 1] * inv_h
            W[2, 2] -= M[2, 2] * inv_h
            return nothing
        end
        u0 = [1.0, 2.0]
        dt_small = 1.0e-8
        expected_eest = sqrt(sum(abs2, dt_small^2 .* (A * (A * u0)) ./ 2) / 2)
        prob_m = SDEProblem(
            SDEFunction(f2, g2; mass_matrix = M, Wfact_t = W2), u0, (0.0, 1.0)
        )
        int_m = init(
            prob_m, ImplicitEM(); dt = dt_small, abstol = 1.0, reltol = 0.0, delta = 1.0
        )
        step!(int_m)
        @test int_m.cache.nlsolver.cache.J ≈ A rtol = 1.0e-14
        @test get_EEst(int_m) ≈ expected_eest rtol = 1.0e-13
    end
end

# Run QA tests (Aqua, JET) - skip on pre-release Julia
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "QA (Aqua and JET)" include("qa/qa.jl")
end
