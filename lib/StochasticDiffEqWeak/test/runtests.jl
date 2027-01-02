using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

if TEST_GROUP == "ALL" || TEST_GROUP == "Core"
    @time @safetestset "Module loads and constructors" begin
        using StochasticDiffEqWeak
        using Test

        @test DRI1() isa StochasticDiffEqAdaptiveAlgorithm
        @test DRI1NM() isa StochasticDiffEqAdaptiveAlgorithm
        @test RI1() isa StochasticDiffEqAdaptiveAlgorithm
        @test RI3() isa StochasticDiffEqAdaptiveAlgorithm
        @test RI5() isa StochasticDiffEqAdaptiveAlgorithm
        @test RI6() isa StochasticDiffEqAdaptiveAlgorithm
        @test RDI1WM() isa StochasticDiffEqAlgorithm
        @test RDI2WM() isa StochasticDiffEqAdaptiveAlgorithm
        @test RDI3WM() isa StochasticDiffEqAdaptiveAlgorithm
        @test RDI4WM() isa StochasticDiffEqAdaptiveAlgorithm
        @test W2Ito1() isa StochasticDiffEqAdaptiveAlgorithm
        @test RS1() isa StochasticDiffEqAlgorithm
        @test RS2() isa StochasticDiffEqAlgorithm
        @test PL1WM() isa StochasticDiffEqAlgorithm
        @test PL1WMA() isa StochasticDiffEqAlgorithm
        @test NON() isa StochasticDiffEqAlgorithm
        @test NON2() isa StochasticDiffEqAlgorithm
        @test COM() isa StochasticDiffEqAlgorithm
        @test SIEA() isa StochasticDiffEqAlgorithm
        @test SIEB() isa StochasticDiffEqAlgorithm
        @test SMEA() isa StochasticDiffEqAlgorithm
        @test SMEB() isa StochasticDiffEqAlgorithm
        @test IRI1() isa StochasticDiffEqNewtonAdaptiveAlgorithm
    end

    @time @safetestset "Adaptive RI3 matrix noise" begin
        include("adaptive/ri3_matrix_noise.jl")
    end

    @time @safetestset "W2Ito1 vector state with scalar WienerProcess" begin
        using StochasticDiffEqWeak, DiffEqNoiseProcess, SciMLBase, Random, Test

        function brusselator_f!(du, u, p, t)
            du[1] = (p[1] - 1) * u[1] + p[1] * u[1]^2 + (u[1] + 1)^2 * u[2]
            du[2] = -p[1] * u[1] - p[1] * u[1]^2 - (u[1] + 1)^2 * u[2]
            return nothing
        end
        function brusselator_f(u, p, t)
            return [
                (p[1] - 1) * u[1] + p[1] * u[1]^2 + (u[1] + 1)^2 * u[2],
                -p[1] * u[1] - p[1] * u[1]^2 - (u[1] + 1)^2 * u[2],
            ]
        end
        function scalar_noise!(du, u, p, t)
            du[1] = p[2] * u[1] * (1 + u[1])
            du[2] = -p[2] * u[1] * (1 + u[1])
            return nothing
        end
        function scalar_noise(u, p, t)
            v = p[2] * u[1] * (1 + u[1])
            return [v, -v]
        end

        u0 = [-0.1, 0.0]
        tspan = (0.0, 1.0)
        p = [1.9, 0.1]

        Random.seed!(42)
        prob_iip = SDEProblem(
            brusselator_f!, scalar_noise!, copy(u0), tspan, p;
            noise = WienerProcess(0.0, 0.0, 0.0),
        )
        sol_iip = solve(prob_iip, W2Ito1(); dt = 0.1, adaptive = false)
        @test SciMLBase.successful_retcode(sol_iip)
        @test all(isfinite, sol_iip.u[end])

        Random.seed!(42)
        prob_oop = SDEProblem(
            brusselator_f, scalar_noise, copy(u0), tspan, p;
            noise = WienerProcess(0.0, 0.0, 0.0),
        )
        sol_oop = solve(prob_oop, W2Ito1(); dt = 0.1, adaptive = false)
        @test SciMLBase.successful_retcode(sol_oop)
        @test sol_iip.u[end] ≈ sol_oop.u[end] atol = 1.0e-12

        Random.seed!(42)
        prob_iip_adapt = SDEProblem(
            brusselator_f!, scalar_noise!, copy(u0), tspan, p;
            noise = WienerProcess(0.0, 0.0, 0.0),
        )
        sol_iip_adapt = solve(prob_iip_adapt, W2Ito1(); abstol = 1.0e-2, reltol = 1.0e-2)
        @test SciMLBase.successful_retcode(sol_iip_adapt)
        @test all(isfinite, sol_iip_adapt.u[end])
    end

    @time @safetestset "CorrelatedWienerProcess guard for discrete-increment weak methods" begin
        using StochasticDiffEqWeak, DiffEqNoiseProcess, SciMLBase, Random, Statistics, Test

        Γ = [4.0 1.5; 1.5 1.0]
        f!(du, u, p, t) = fill!(du, 0.0)
        g!(du, u, p, t) = fill!(du, 1.0)
        f_oop(u, p, t) = zeros(2)
        g_oop(u, p, t) = ones(2)

        W_corr_iip = CorrelatedWienerProcess!(Γ, 0.0, zeros(2), zeros(2))
        W_corr_oop = CorrelatedWienerProcess(Γ, 0.0, zeros(2), zeros(2))
        W_cov_meta = WienerProcess!(0.0, zeros(2), zeros(2); covariance = Γ)
        W_grid = NoiseGrid([0.0, 1.0], [zeros(2), zeros(2)], [zeros(2), zeros(2)])
        W_wiener = WienerProcess!(0.0, zeros(2), zeros(2))
        W_simple = SimpleWienerProcess!(0.0, zeros(2), zeros(2))

        prob_corr_iip = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W_corr_iip)
        prob_corr_oop = SDEProblem(f_oop, g_oop, zeros(2), (0.0, 1.0); noise = W_corr_oop)
        prob_wrap_corr = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = NoiseWrapper(W_corr_iip))
        prob_cov_meta = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W_cov_meta)
        prob_grid = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W_grid)
        prob_default = SDEProblem(f!, g!, zeros(2), (0.0, 1.0))
        prob_wiener = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W_wiener)
        prob_simple = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W_simple)
        prob_wrap_wiener = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = NoiseWrapper(W_wiener))

        guarded_algs = (
            DRI1(), DRI1NM(), RI1(), RI3(), RI5(), RI6(),
            RDI1WM(), RDI2WM(), RDI3WM(), RDI4WM(), W2Ito1(),
            RS1(), RS2(), PL1WM(), PL1WMA(), NON(), NON2(), IRI1(),
        )
        for alg in guarded_algs
            @test alg_uses_discrete_increments(alg)
            for prob in (prob_corr_iip, prob_corr_oop, prob_wrap_corr, prob_cov_meta, prob_grid)
                @test !alg_compatible(prob, alg)
                err = try
                    solve(prob, alg; dt = 0.05, adaptive = false)
                    nothing
                catch e
                    e
                end
                @test err isa ErrorException
                @test occursin("discrete two- or three-point", err.msg)
            end
            for prob in (prob_default, prob_wiener, prob_simple, prob_wrap_wiener)
                @test alg_compatible(prob, alg)
            end
        end

        comp = StochasticCompositeAlgorithm((SIEA(), DRI1()), _ -> 1)
        @test alg_uses_discrete_increments(comp)
        @test_throws ErrorException solve(prob_corr_iip, comp; dt = 0.05, adaptive = false)

        # Representative guarded method still solves standard Wiener noise.
        sol_wiener = solve(prob_wiener, DRI1(); dt = 0.05, adaptive = false, seed = UInt64(1))
        @test SciMLBase.successful_retcode(sol_wiener)

        # Methods that do not replace W.dW preserve the covariance Γ.
        preserving_algs = (SIEA(), SMEA(), SIEB(), SMEB(), COM())
        for alg in preserving_algs
            @test !alg_uses_discrete_increments(alg)
            @test alg_compatible(prob_corr_iip, alg)
            rng = MersenneTwister(42)
            us = map(1:10_000) do _
                W = CorrelatedWienerProcess!(
                    Γ, 0.0, zeros(2), zeros(2); rng = Xoshiro(rand(rng, UInt64))
                )
                prob = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W)
                solve(prob, alg; dt = 0.1, adaptive = false).u[end]
            end
            @test isapprox(cov(stack(us); dims = 2), Γ; atol = 0.35)
        end
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "WeakConvergence1"
    @time @safetestset "Platen's PL1WM weak second order" begin
        include("weak_convergence/PL1WM.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "WeakConvergence2"
    @time @safetestset "Roessler weak SRK Tests" begin
        include("weak_convergence/srk_weak_final.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "W2Ito1WeakConvergence"
    @time @safetestset "Tang & Xiao weak SRK Tests" begin
        include("weak_convergence/W2Ito1.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "WeakConvergence3"
    @time @safetestset "Roessler weak SRK (non-diagonal) Tests" begin
        include("weak_convergence/srk_weak_final_non_diagonal.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "SIESMEWeakConvergence"
    @time @safetestset "SIE SME weak Tests" begin
        include("weak_convergence/SIE_SME.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "WeakConvergence4"
    @time @safetestset "Weak Stratonovich (non-diagonal) Tests" begin
        include("weak_convergence/weak_strat_non_diagonal.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "WeakConvergence5"
    @time @safetestset "Weak Stratonovich Tests" begin
        include("weak_convergence/weak_strat.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "WeakConvergence6"
    @time @safetestset "Roessler weak SRK diagonal Tests" begin
        include("weak_convergence/srk_weak_diagonal_final.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "IRI1WeakConvergence"
    @time @safetestset "IRI1 Weak Convergence Tests" begin
        include("weak_convergence/iri1_weak.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "WeakOOPRegression"
    @time @safetestset "Out-of-place weak SDE regression" begin
        include("weak_convergence/oop_weak_regression.jl")
    end
end

if TEST_GROUP == "ALL" || TEST_GROUP == "WeakAdaptiveCPU"
    @time @safetestset "CPU Weak adaptive" begin
        include("adaptive/sde_weak_adaptive.jl")
    end
    @time @safetestset "CPU Weak adaptive step size Brusselator" begin
        include("adaptive/sde_weak_brusselator_adaptive.jl")
    end
end

# Run QA tests (Aqua, JET) - skip on pre-release Julia
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "QA (Aqua and JET)" include("qa/qa.jl")
end
