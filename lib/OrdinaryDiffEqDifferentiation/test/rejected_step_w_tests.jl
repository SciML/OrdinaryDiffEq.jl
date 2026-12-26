using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, Test

@testset "$(nameof(typeof(alg))) iip=$iip" for alg in (QNDF1(), ImplicitEuler()), iip in (false, true)
    prob = iip ? ODEProblem((du, u, p, t) -> (du[1] = -u[1]; nothing), [1.0], (0.0, 0.5)) :
        ODEProblem((u, p, t) -> -u, 1.0, (0.0, 0.5))
    rejected = Ref(false)
    isoutofdomain = (u, p, t) -> !rejected[] && (rejected[] = true)
    sol = solve(prob, alg; dt = 0.01, abstol = 1.0e-4, reltol = 1.0e-4, isoutofdomain)
    @test rejected[]
    @test sol.stats.nnonlinconvfail == 0
    @test sol.t[2] ≈ 0.002
end
