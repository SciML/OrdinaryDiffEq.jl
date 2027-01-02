using GlobalDiffEq, OrdinaryDiffEqTsit5
using OrdinaryDiffEqSSPRK, OrdinaryDiffEqRosenbrock
using ADTypes: AutoForwardDiff
using SciMLSensitivity
using Test
import DiffEqBase: SciMLBase

@testset "Algorithm traits forwarding" begin
    alg_inner = SSPRK33()
    alg = GlobalRichardson(alg_inner)

    @test SciMLBase.allows_arbitrary_number_types(alg) ==
        SciMLBase.allows_arbitrary_number_types(alg_inner)
    @test SciMLBase.allowscomplex(alg) == SciMLBase.allowscomplex(alg_inner)
    @test SciMLBase.isautodifferentiable(alg) == SciMLBase.isautodifferentiable(alg_inner)

    # The outer solve wraps f according to these traits. An implicit inner solver needs the
    # dual signatures for its Jacobian.
    for inner in (SSPRK33(), Rodas5P(), Rodas5P(autodiff = AutoForwardDiff(chunksize = 2)))
        for alg in (GlobalRichardson(inner), GlobalErrorEstimation(inner), GlobalAdjoint(inner))
            @test SciMLBase.forwarddiffs_model(alg) == SciMLBase.forwarddiffs_model(inner)
            @test SciMLBase.forwarddiffs_model_time(alg) ==
                SciMLBase.forwarddiffs_model_time(inner)
            @test SciMLBase.forwarddiff_chunksize(alg) == SciMLBase.forwarddiff_chunksize(inner)
        end
    end
    @test SciMLBase.forwarddiffs_model(GlobalErrorEstimation(Rodas5P()))
    decay!(du, u, p, t) = (du[1] = -u[1]; nothing)
    prob = ODEProblem(decay!, [1.0], (0.0, 1.0))
    @test SciMLBase.successful_retcode(solve(prob, GlobalRichardson(Rodas5P()); dt = 0.01))
    # The two other wrappers also complete a solve with an implicit inner solver.
    error_sol = solve(prob, GlobalErrorEstimation(Rodas5P(); gtol = 1.0e-5))
    @test SciMLBase.successful_retcode(error_sol)
    @test error_sol.t[end] == 1.0
    @test error_sol.u[end][1] ≈ exp(-1.0) atol = 1.0e-5
    # ReverseDiffVJP keeps the test on the outer trait wrapper. The default EnzymeVJP takes
    # about 16 minutes to compile through the Rodas5P interpolation.
    adjoint_sol = solve(
        prob, GlobalAdjoint(
            Rodas5P(); sensealg = InterpolatingAdjoint(autojacvec = ReverseDiffVJP()),
            gtol = 1.0e-4, samples = 1
        )
    )
    @test SciMLBase.successful_retcode(adjoint_sol)
    @test adjoint_sol.u[end][1] ≈ exp(-1.0) atol = 1.0e-4
end
