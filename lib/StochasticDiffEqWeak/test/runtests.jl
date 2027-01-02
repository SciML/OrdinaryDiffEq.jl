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

    @time @safetestset "CorrelatedWienerProcess compatibility (#5447)" begin
        using StochasticDiffEqWeak, DiffEqNoiseProcess, LinearAlgebra, SciMLBase, Test

        Γ = [4.0 1.5; 1.5 1.0]
        f!(du, u, p, t) = fill!(du, 0.0)
        g!(du, u, p, t) = fill!(du, 1.0)
        f_oop(u, p, t) = zeros(length(u))
        g_oop(u, p, t) = ones(length(u))

        for alg in (DRI1(), DRI1NM(), RI1(), RDI1WM(), RS1(), PL1WM(), PL1WMA(), NON(), W2Ito1(), IRI1())
            W = CorrelatedWienerProcess!(Γ, 0.0, zeros(2), zeros(2))
            prob = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W)
            @test_throws ErrorException solve(prob, alg; dt = 0.05, adaptive = false)
        end

        for alg in (SIEA(), SMEA(), SIEB(), SMEB(), COM())
            W = CorrelatedWienerProcess!(Γ, 0.0, zeros(2), zeros(2))
            prob = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W)
            sol = solve(prob, alg; dt = 0.05, adaptive = false)
            @test SciMLBase.successful_retcode(sol)
        end

        # COM preserves exact correlated additive path in both IIP and OOP
        W_com_iip = CorrelatedWienerProcess!(Γ, 0.0, zeros(2), zeros(2))
        sol_com_iip = solve(
            SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W_com_iip),
            COM(); dt = 0.0625, adaptive = false, seed = UInt64(42)
        )
        @test SciMLBase.successful_retcode(sol_com_iip)
        @test all(i -> isapprox(sol_com_iip.u[i], sol_com_iip.W.u[i] .- sol_com_iip.W.u[1]; atol = 1.0e-12), eachindex(sol_com_iip.u))

        W_com_oop = CorrelatedWienerProcess(Γ, 0.0, zeros(2))
        sol_com_oop = solve(
            SDEProblem(f_oop, g_oop, zeros(2), (0.0, 1.0); noise = W_com_oop),
            COM(); dt = 0.0625, adaptive = false, seed = UInt64(42)
        )
        @test SciMLBase.successful_retcode(sol_com_oop)
        @test all(i -> isapprox(sol_com_oop.u[i], sol_com_oop.W.u[i] .- sol_com_oop.W.u[1]; atol = 1.0e-12), eachindex(sol_com_oop.u))

        # Standard Wiener, RealWienerProcess(!), and identity covariance are accepted
        W_std = WienerProcess!(0.0, zeros(2), zeros(2))
        prob_std = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W_std)
        @test SciMLBase.successful_retcode(solve(prob_std, DRI1(); dt = 0.05, adaptive = false))

        W_real_oop = RealWienerProcess(0.0, zeros(2), zeros(2))
        prob_real_oop = SDEProblem(f_oop, g_oop, zeros(2), (0.0, 1.0); noise = W_real_oop)
        @test SciMLBase.successful_retcode(solve(prob_real_oop, DRI1(); dt = 0.05, adaptive = false))

        W_real_iip = RealWienerProcess!(0.0, zeros(2), zeros(2))
        prob_real_iip = SDEProblem(f!, g!, zeros(2), (0.0, 1.0); noise = W_real_iip)
        @test SciMLBase.successful_retcode(solve(prob_real_iip, DRI1(); dt = 0.05, adaptive = false))

        W_ident = CorrelatedWienerProcess(1.0 * I(2), 0.0, zeros(2), zeros(2))
        prob_ident = SDEProblem(f_oop, g_oop, zeros(2), (0.0, 1.0); noise = W_ident)
        @test SciMLBase.successful_retcode(solve(prob_ident, DRI1(); dt = 0.05, adaptive = false))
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
