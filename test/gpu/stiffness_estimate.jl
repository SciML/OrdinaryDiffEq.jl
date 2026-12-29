using OrdinaryDiffEq, CUDA, RecursiveArrayTools, Test
using OrdinaryDiffEqLowOrderRK: AutoDP5, DP5
CUDA.allowscalar(false)

# The stiffness estimate of GPU-backed `ArrayPartition`s does not use scalar indexing
@testset "Stiffness estimate of ArrayPartition: iip = $iip" for iip in (true, false)
    u0 = ArrayPartition(CuArray([1.0, 2.0]), CuArray([3.0, 4.0]))
    decay = iip ? ((du, u, p, t) -> (du .= -p .* u; nothing)) : ((u, p, t) -> -p .* u)
    sol = solve(
        ODEProblem{iip}(decay, u0, (0.0, 1.0), 0.25), AutoDP5(DP5());
        dt = 0.25, adaptive = false, dense = false, save_everystep = false
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.maxeig ≈ 0.25
    @test Array(sol.u[end]) ≈ [1.0, 2.0, 3.0, 4.0] .* exp(-0.25) rtol = 1.0e-6
end
