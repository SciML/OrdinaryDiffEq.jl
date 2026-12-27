using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

if TEST_GROUP == "ALL" || TEST_GROUP == "Core"
    @time @safetestset "Module loads and constructors" begin
        using StochasticDiffEqLeaping
        using Test

        @test TauLeaping() isa StochasticDiffEqJumpAdaptiveAlgorithm
        @test CaoTauLeaping() isa StochasticDiffEqJumpAdaptiveAlgorithm
        @test ImplicitTauLeaping() isa StochasticDiffEqJumpAdaptiveAlgorithm
        @test ThetaTrapezoidalTauLeaping() isa StochasticDiffEqJumpAdaptiveAlgorithm
        @test ThetaTrapezoidalTauLeaping(theta = 0.7).theta == 0.7
    end

    @time @safetestset "Unsupported nlsolve rejected" begin
        using StochasticDiffEqLeaping
        using OrdinaryDiffEqNonlinearSolve:
            NLFunctional, NLAnderson, NLNewton, NonlinearSolveAlg, HomotopyNonlinearSolveAlg
        using JumpProcesses, SciMLBase
        using Test

        for Alg in (ImplicitTauLeaping, ThetaTrapezoidalTauLeaping)
            @test Alg(nlsolve = NLFunctional()) isa StochasticDiffEqJumpAdaptiveAlgorithm
            @test Alg(nlsolve = NLAnderson()) isa StochasticDiffEqJumpAdaptiveAlgorithm
            for nl in (NLNewton(), NonlinearSolveAlg(), HomotopyNonlinearSolveAlg())
                @test_throws ArgumentError Alg(nlsolve = nl)
            end
        end
        @test_throws ArgumentError ImplicitTauLeaping(NLNewton())
        @test_throws ArgumentError ThetaTrapezoidalTauLeaping(0.5, NLNewton())

        functional_type = typeof(NLFunctional())
        newton_type = typeof(NLNewton())
        @test ImplicitTauLeaping{functional_type}(NLFunctional()) isa ImplicitTauLeaping
        @test ThetaTrapezoidalTauLeaping{Float64, functional_type}(0.5, NLFunctional()) isa
            ThetaTrapezoidalTauLeaping
        @test_throws ArgumentError ImplicitTauLeaping{newton_type}(NLNewton())
        @test_throws ArgumentError ThetaTrapezoidalTauLeaping{Float64, newton_type}(0.5, NLNewton())

        rate_iip(out, u, p, t) = (out[1] = 0.5 * u[1]; nothing)
        rate_oop(u, p, t) = [0.5 * u[1]]
        c_iip(du, u, p, t, counts, mark) = (du[1] = -counts[1]; du[2] = counts[1]; nothing)
        c_oop(u, p, t, counts, mark) = [-counts[1], counts[1]]
        f_iip(du, u, p, t) = (du .= u; nothing)
        f_oop(u, p, t) = u

        for iip in (true, false), Alg in (ImplicitTauLeaping, ThetaTrapezoidalTauLeaping)
            dprob = iip ? DiscreteProblem{true}(f_iip, [1000.0, 0.0], (0.0, 1.0)) :
                DiscreteProblem{false}(f_oop, [1000.0, 0.0], (0.0, 1.0))
            rj = iip ? RegularJump(rate_iip, c_iip, 1) : RegularJump(rate_oop, c_oop, 1)
            prob = JumpProblem(dprob, PureLeaping(), rj)
            for nl in (NLFunctional(), NLAnderson())
                sol = solve(prob, Alg(nlsolve = nl); dt = 0.05, adaptive = false)
                @test SciMLBase.successful_retcode(sol)
            end
            for nl in (NLNewton(), NonlinearSolveAlg(), HomotopyNonlinearSolveAlg())
                @test_throws ArgumentError solve(prob, Alg(nlsolve = nl); dt = 0.05)
            end
        end
    end
end

# Run QA tests (Aqua, JET) - skip on pre-release Julia
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "QA (Aqua and JET)" include("qa/qa.jl")
end
