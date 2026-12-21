using StochasticDiffEqLowOrder, Test
using StochasticDiffEqLowOrder.SciMLBase
using OrdinaryDiffEqCore: PIDController

f!(du, u, p, t) = (du .= -u)
g!(du, u, p, t) = (du .= 0.1 .* u)
prob = SDEProblem(f!, g!, [1.0], (0.0, 0.2))

@testset "LambaEM algorithm-selected PID gains" begin
    alg = LambaEM()
    controller = PIDController(Float64, alg)
    # Unscaled historical PID gains: 7/(10p) and 2/(5p) with p = 1/2.
    @test controller.beta[1] ≈ 7 / 5
    @test controller.beta[2] ≈ 4 / 5
    @test controller.beta[3] == 0
    sol = solve(prob, alg; controller, abstol = 1.0e-2, reltol = 1.0e-2)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 0.2
end
