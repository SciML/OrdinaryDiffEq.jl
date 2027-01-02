using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

if TEST_GROUP == "ALL" || TEST_GROUP == "Core"
    @time @safetestset "Module loads and types" begin
        using StochasticDiffEqCore
        using Test

        @testset "Module loads" begin
            @test isdefined(StochasticDiffEqCore, :SDEIntegrator)
            @test isdefined(StochasticDiffEqCore, :StochasticDiffEqAlgorithm)
            @test isdefined(StochasticDiffEqCore, :StochasticDiffEqAdaptiveAlgorithm)
            @test isdefined(StochasticDiffEqCore, :StochasticCompositeAlgorithm)
            @test isdefined(StochasticDiffEqCore, :IICommutative)
            @test isdefined(StochasticDiffEqCore, :IILevyArea)
            @test isdefined(StochasticDiffEqCore, :AutoSwitch)
        end

        @testset "Abstract type hierarchy" begin
            @test StochasticDiffEqNewtonAdaptiveAlgorithm <: StochasticDiffEqAdaptiveAlgorithm
            @test StochasticDiffEqNewtonAlgorithm <: StochasticDiffEqAlgorithm
            @test StochasticDiffEqJumpAlgorithm <: StochasticDiffEqAlgorithm
            @test StochasticDiffEqJumpAdaptiveAlgorithm <: StochasticDiffEqAlgorithm
        end

        @testset "Iterated integrals" begin
            @test IICommutative() isa IteratedIntegralApprox
            @test IILevyArea() isa IteratedIntegralApprox
        end
    end

    @time @safetestset "Independent Wiener noise predicate" begin
        using StochasticDiffEqCore, DiffEqNoiseProcess, Test

        Γ = [4.0 1.5; 1.5 1.0]
        W_iip = WienerProcess!(0.0, zeros(2), zeros(2))
        W_oop = WienerProcess(0.0, zeros(2), zeros(2))
        W_simple = SimpleWienerProcess(0.0, zeros(2))
        W_simple_iip = SimpleWienerProcess!(0.0, zeros(2))
        W_real = RealWienerProcess(0.0, 0.0)
        W_real_iip = RealWienerProcess!(0.0, zeros(2))

        @test is_independent_wiener_noise(nothing)
        @test is_independent_wiener_noise(W_iip)
        @test is_independent_wiener_noise(W_oop)
        @test is_independent_wiener_noise(W_simple)
        @test is_independent_wiener_noise(W_simple_iip)
        @test is_independent_wiener_noise(W_real)
        @test is_independent_wiener_noise(W_real_iip)
        @test is_independent_wiener_noise(NoiseWrapper(W_iip))
        @test is_independent_wiener_noise(NoiseWrapper(NoiseWrapper(W_oop)))

        W_corr_iip = CorrelatedWienerProcess!(Γ, 0.0, zeros(2), zeros(2))
        W_corr_oop = CorrelatedWienerProcess(Γ, 0.0, zeros(2), zeros(2))
        W_cov_meta = WienerProcess!(0.0, zeros(2); covariance = Γ)
        W_grid = NoiseGrid([0.0, 1.0], [zeros(2), zeros(2)])
        W_func = NoiseFunction(0.0, (u, p, t) -> [t, t])
        W_ou = OrnsteinUhlenbeckProcess(1.0, 0.0, 1.0, 0.0, 0.0)
        W_custom = NoiseProcess(
            0.0, zeros(2), nothing,
            (dW, W, dt, u, p, t, rng) -> zeros(2),
            nothing
        )

        @test !is_independent_wiener_noise(W_corr_iip)
        @test !is_independent_wiener_noise(W_corr_oop)
        @test !is_independent_wiener_noise(W_cov_meta)
        @test !is_independent_wiener_noise(NoiseWrapper(W_corr_iip))
        @test !is_independent_wiener_noise(W_grid)
        @test !is_independent_wiener_noise(W_func)
        @test !is_independent_wiener_noise(W_ou)
        @test !is_independent_wiener_noise(W_custom)
    end
end

# Run QA tests (Aqua, JET) - skip on pre-release Julia
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "QA (Aqua and JET)" include("qa/qa.jl")
end
