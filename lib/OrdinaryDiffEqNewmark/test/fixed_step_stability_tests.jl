using OrdinaryDiffEqNewmark, Test

@testset "Fixed-step order on a time-dependent problem" begin
    # u'' = -u + cos(2t), exact solution cos(t) - cos(2t)/3
    y(t) = cos(t) - cos(2t) / 3
    dy(t) = -sin(t) + 2sin(2t) / 3
    f!(ddu, du, u, p, t) = (ddu[1] = -u[1] + cos(2t); nothing)
    f(du, u, p, t) = [-u[1] + cos(2t)]
    probs = (
        SecondOrderODEProblem(f!, [dy(0.5)], [y(0.5)], (0.5, 2.5)),
        SecondOrderODEProblem(f, [dy(0.5)], [y(0.5)], (0.5, 2.5)),
    )
    for prob in probs, alg in (NewmarkBeta(), GeneralizedAlpha(alpha_hht = 0.0))
        errs = map((32, 64, 128, 256)) do n
            sol = solve(prob, alg, dt = 2 / n, adaptive = false)
            abs(sol.u[end].x[2][1] - y(2.5))
        end
        for i in 1:3
            @test log2(errs[i] / errs[i + 1]) ≈ 2 atol = 0.1
        end
    end
end
