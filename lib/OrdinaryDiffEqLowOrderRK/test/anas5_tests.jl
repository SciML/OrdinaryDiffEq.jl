using OrdinaryDiffEqLowOrderRK, Test

@testset "Anas5 small frequency" begin
    f(u, p, t) = u * (1 - u)
    exact = 1 / (1 + 9 * exp(-1.0))
    prob = ODEProblem(f, 0.1, (0.0, 1.0))
    for w in (0.0, 1.0e-5, 1.0e-4, 0.01, -0.01)
        sol = solve(prob, Anas5(w = w); dt = 1 / 64)
        @test abs(sol.u[end] - exact) < 1.0e-12
    end
    f!(du, u, p, t) = (du[1] = u[1] * (1 - u[1]))
    prob_inplace = ODEProblem(f!, [0.1], (0.0, 1.0))
    for w in (0.0, 1.0e-5)
        sol = solve(prob_inplace, Anas5(w = w); dt = 1 / 64)
        @test isfinite(sol.u[end][1])
    end
    setprecision(BigFloat, 256) do
        exact_big = 1 / (1 + 9 * exp(-big(1)))
        prob_big = ODEProblem(f, big"0.1", (big(0), big(1)))
        for w in (0, 1, 2)
            errors = [
                abs(solve(prob_big, Anas5(w = big(w)); dt = big(1) / n).u[end] - exact_big)
                    for n in (64, 128, 256)
            ]
            @test all(errors[1:2] ./ errors[2:3] .> 25)
        end
    end
end
