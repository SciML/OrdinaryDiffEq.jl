using OrdinaryDiffEqRKN, Test

@testset "DPRKN6 interpolation description" begin
    description = "6th order for position and 5th order for velocity"
    prob = SecondOrderODEProblem((v, u, p, t) -> -u, [0.0], [1.0], (0.0, 1.0))
    sol = solve(prob, DPRKN6())
    @test occursin(description, string(@doc DPRKN6))
    @test occursin(description, sprint(show, MIME("text/plain"), sol))
end
