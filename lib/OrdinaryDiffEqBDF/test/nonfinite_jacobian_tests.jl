using ADTypes: AutoFiniteDiff
using OrdinaryDiffEqBDF: ABDF2, FBDF, QNDF
using SciMLBase: ODEProblem, ReturnCode, solve
using Test

@testset "Non-finite Jacobian at equilibrium" begin
    rhs(u, p, t) = -sqrt(sum(abs2, u)) * u
    function rhs!(du, u, p, t)
        du .= rhs(u, p, t)
        return nothing
    end

    for f in (rhs, rhs!), alg in (FBDF, QNDF, ABDF2)
        prob = ODEProblem(f, zeros(2), (1.0, 2.0))
        sol = @test_logs (:warn, r"Jacobian has non-finite entries.*AutoFiniteDiff") solve(
            prob, alg(); dt = 0.01
        )
        @test sol.retcode === ReturnCode.Unstable

        recovered = @test_logs solve(prob, alg(; autodiff = AutoFiniteDiff()); dt = 0.01)
        @test recovered.retcode === ReturnCode.Success
        @test all(==(prob.u0), recovered.u)
    end
end
