using OrdinaryDiffEqNewmark, Test
using SciMLBase: ReturnCode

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

@testset "rho_inf uses the Chung-Hulbert β" begin
    # β = (1 - αm + αf)²/4 = 1/(1 + ρ∞)²
    for ρ in (0.4, 0.5, 0.9, 1.0)
        @test GeneralizedAlpha(rho_inf = ρ).β ≈ 1 / (1 + ρ)^2
    end
end

@testset "rho_inf and alpha_hht are stable at large steps" begin
    osc!(ddu, du, u, p, t) = (ddu .= -u; nothing)
    algs = (
        (GeneralizedAlpha(rho_inf = ρ) for ρ in (0.34, 0.5, 0.9, 1.0))...,
        (GeneralizedAlpha(alpha_hht = α) for α in (-0.3, -0.1))...,
    )
    for alg in algs, dt in (3.0, 30.0)
        prob = SecondOrderODEProblem(osc!, [0.0], [1.0], (0.0, 40dt))
        sol = solve(prob, alg, dt = dt, adaptive = false)
        @test sol.retcode == ReturnCode.Success
        @test maximum(x -> abs(x.x[2][1]), sol.u) <= 1 + 1.0e-8
    end
end

@testset "β stability bound" begin
    # β ≥ 1/4 + (αf - αm)/2
    @test_throws AssertionError GeneralizedAlpha(0.5, 0.5, 0.0625, 0.5)
    @test_throws AssertionError GeneralizedAlpha(0.1, 0.2, 0.29, 0.6)
    @test GeneralizedAlpha(0.1, 0.2, 0.3, 0.6) isa GeneralizedAlpha
    # the bound holds with near equality here, so rounding must not reject these
    for ρ in (0.9999999999999993, prevfloat(1.0))
        @test GeneralizedAlpha(rho_inf = ρ) isa GeneralizedAlpha
    end
    for α in (-8.326672684688674e-17, -1.4901161f-8)
        @test GeneralizedAlpha(alpha_hht = α) isa GeneralizedAlpha
    end
end
