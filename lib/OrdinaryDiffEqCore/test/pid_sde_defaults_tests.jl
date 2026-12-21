using OrdinaryDiffEqCore: StochasticDiffEqAdaptiveAlgorithm, PIDController,
    controller_order
import OrdinaryDiffEqCore: alg_order, alg_adaptive_order, beta1_default, beta2_default
using Test

struct ExternalSDE <: StochasticDiffEqAdaptiveAlgorithm end
alg_order(::ExternalSDE) = 2
alg_adaptive_order(::ExternalSDE) = 1
beta2_default(::ExternalSDE) = -2 // 5
beta1_default(::ExternalSDE, beta2) = 7 // 10

@testset "PIDController defaults for an external SDE algorithm" begin
    alg = ExternalSDE()
    k = controller_order(alg)
    @test k == 2
    controller = PIDController(Float64, alg)
    @test controller.beta[1] ≈ (7 // 10) / k
    @test controller.beta[2] ≈ (2 // 5) / k
    @test controller.beta[3] == 0
    explicit = PIDController(Float64, alg; beta = (0.1, -0.2, 0.0))
    @test explicit.beta == (0.1, -0.2, 0.0)
end
