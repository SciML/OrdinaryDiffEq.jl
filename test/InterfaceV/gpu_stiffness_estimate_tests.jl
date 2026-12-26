using OrdinaryDiffEq, OrdinaryDiffEqLowOrderRK, Test
import OrdinaryDiffEqCore
using JLArrays, RecursiveArrayTools

@testset "Stiffness estimate on GPU-backed ArrayPartition without scalar indexing: iip = $iip" for iip in (true, false)
    u0 = ArrayPartition(JLArray([1.0, 2.0]), JLArray([3.0, 4.0]))
    # Scalar indexing is disallowed by default if Julia is not run interactively
    @test_throws ErrorException u0.x[1][1]
    decay = iip ? ((du, u, p, t) -> (du .= -p .* u; nothing)) : ((u, p, t) -> -p .* u)
    prob = ODEProblem{iip}(decay, u0, (0.0, 1.0), 0.25)
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(DP5(), DP5())
    sol = solve(prob, alg; dt = 0.25, adaptive = false, dense = false, save_everystep = false)
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.maxeig ≈ 0.25
    @test Array(sol.u[end]) ≈ [1.0, 2.0, 3.0, 4.0] .* exp(-0.25) rtol = 1.0e-6
end
