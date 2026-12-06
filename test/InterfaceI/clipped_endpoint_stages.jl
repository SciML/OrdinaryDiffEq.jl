using OrdinaryDiffEq, Test

@testset "Clipped endpoint stage times" begin
    for alg in (Tsit5(), Rodas5P()), inplace in (true, false)
        times = Float64[]
        function rhs!(du, u, p, t)
            t isa Float64 && push!(times, t)
            fill!(du, 0)
            return nothing
        end
        function rhs(u, p, t)
            t isa Float64 && push!(times, t)
            return zero(u)
        end
        f = inplace ? rhs! : rhs
        prob = ODEProblem(f, [0.0], (-1.0, 0.1))
        sol = solve(prob, alg; dt = 1.1, adaptive = false)
        @test sol.t[end] == 0.1
        @test maximum(times) == 0.1
    end
end
