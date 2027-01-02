# This definitely needs cleaning
using OrdinaryDiffEqLowOrderRK, ODEProblemLibrary, DiffEqDevTools
using Test, Random
Random.seed!(100)

## Convergence Testing
dts1 = 1 .// 2 .^ (9:-1:5)
dts2 = 1 .// 2 .^ (7:-1:3)
dts3 = 1 .// 2 .^ (12:-1:7)
dts4 = 1 .// 2 .^ (5:-1:3)
dts5 = 1 .// 2 .^ (3:-1:1)
dts6 = 1 .// 10 .^ (5:-1:1)
testTol = 0.2

f = (u, p, t) -> sin(u)
prob_ode_nonlinear = ODEProblem(
    ODEFunction(
        f;
        analytic = (u0, p, t) -> 2 * acot(
            exp(-t) *
                cot(0.5)
        )
    ), 1.0,
    (0.0, 0.5)
)

# Linear constant-coefficient problems do not exercise all order conditions.
@testset "RKM order on nonlinear and nonautonomous problems" begin
    rhs = (
        (u, p, t) -> u * (1 - u),
        (u, p, t) -> cos(t) * u,
    )
    sols = (
        (u0, p, t) -> u0 / (u0 + (1 - u0) * exp(-t)),
        (u0, p, t) -> u0 * exp(sin(t)),
    )
    @testset "problem $j, $T" for j in 1:2, T in (Float64, BigFloat)
        u0, tspan = T(1) / 10, (T(0), T(1))
        # BigFloat step sizes are small enough to expose coefficients with only ~8 digits.
        dts = T === BigFloat ? 1 .// 2 .^ (11:-1:8) : 1 .// 2 .^ (7:-1:3)
        oop = ODEProblem(ODEFunction(rhs[j]; analytic = sols[j]), u0, tspan)
        iip = ODEProblem(
            ODEFunction((du, u, p, t) -> (du[1] = rhs[j](u[1], p, t)); analytic = (u0, p, t) -> [sols[j](u0[1], p, t)]),
            [u0], tspan
        )
        for prob in (oop, iip)
            sim = test_convergence(dts, prob, RKM())
            @test sim.𝒪est[:l∞] ≈ 4 atol = testTol
        end
    end
    # Rational time with floating-point state
    sol = solve(ODEProblem((u, p, t) -> -u, 1.0, (0 // 1, 1 // 1)), RKM(); dt = 1 // 4, adaptive = false)
    @test sol.u[end] ≈ exp(-1) atol = 1.0e-4
end

@testset "Explicit Solver Convergence Tests ($(["out-of-place", "in-place"][i]))" for i in 1:2
    prob = (
        ODEProblemLibrary.prob_ode_linear,
        ODEProblemLibrary.prob_ode_2Dlinear,
    )[i]
    dts = 1 .// 2 .^ (8:-1:4)
    @info "Very low order"
    sim = test_convergence(dts, prob, Euler())
    @test sim.𝒪est[:final] ≈ 1 atol = testTol
    sim2 = test_convergence(dts, prob, Heun())
    @test sim2.𝒪est[:l∞] ≈ 2 atol = testTol
    sim2 = test_convergence(dts, prob, Ralston())
    @test sim2.𝒪est[:l∞] ≈ 2 atol = testTol
    sim2 = test_convergence(dts, prob, Midpoint())
    @test sim2.𝒪est[:l∞] ≈ 2 atol = testTol
    sim3 = test_convergence(dts, prob, RK4())
    @test sim3.𝒪est[:l∞] ≈ 4 atol = testTol
    sim3 = test_convergence(dts, prob, Ralston4())
    @test sim3.𝒪est[:l∞] ≈ 4 atol = testTol

    sim3 = test_convergence(dts2, prob, RKO65())
    @test sim3.𝒪est[:l∞] ≈ 5 atol = testTol

    sim3 = test_convergence(dts4, prob, FRK65())
    @test sim3.𝒪est[:l∞] ≈ 6 atol = 0.6

    sim3 = test_convergence(dts, prob, RKM())
    @test sim3.𝒪est[:l∞] ≈ 4 atol = 0.2

    sim_ps6 = test_convergence(dts2, prob_ode_nonlinear, PSRK4p7q6())
    @test sim_ps6.𝒪est[:l∞] ≈ 4 atol = testTol

    sim_ps5 = test_convergence(dts2, prob_ode_nonlinear, PSRK3p6q5())
    @test sim_ps5.𝒪est[:l∞] ≈ 3 atol = testTol

    sim_ps4 = test_convergence(dts2, prob_ode_nonlinear, PSRK3p5q4())
    @test sim_ps4.𝒪est[:l∞] ≈ 3 atol = testTol

    sim_ms5 = test_convergence(dts2, prob, MSRK5())
    @test sim_ms5.𝒪est[:l∞] ≈ 5 atol = testTol

    sim_ms6 = test_convergence(dts4, prob, MSRK6())
    @test sim_ms6.𝒪est[:l∞] ≈ 6 atol = testTol

    sim_ms54 = test_convergence(dts2, prob, Stepanov5())
    @test sim_ms54.𝒪est[:l∞] ≈ 5 atol = 0.5

    sim4 = test_convergence(dts, prob, BS3())
    @test sim4.𝒪est[:l2] ≈ 3 atol = testTol

    sim4 = test_convergence(dts2, prob, SIR54())
    @test sim4.𝒪est[:l2] ≈ 4.4 atol = testTol

    sim2 = test_convergence(dts, prob, Alshina2())
    @test sim2.𝒪est[:l∞] ≈ 2 atol = testTol

    sim3 = test_convergence(dts, prob, Alshina3())
    @test sim3.𝒪est[:l∞] ≈ 3 atol = testTol

    sim6 = test_convergence(dts4, prob, Alshina6())
    @test sim6.𝒪est[:l∞] ≈ 6 atol = testTol

    sim160 = test_convergence(dts, prob, Anas5(w = 2))
    @test sim160.𝒪est[:l2] ≈ 4 atol = 2 * testTol
end

@testset "adaptive error estimates are embedded differences (#4403)" begin
    prob_const = ODEProblem((u, p, t) -> one(u), 0.0, (0.0, 1.0))
    prob_decay = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))

    for alg in (Alshina2(), FRK65(), SIR54())
        sol = solve(prob_const, alg; abstol = 1.0e-6, reltol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.naccept < 20
        @test sol.u[end] ≈ 1.0

        errs = map((1.0e-4, 1.0e-6, 1.0e-8)) do tol
            s = solve(prob_decay, alg; abstol = tol, reltol = tol)
            @test SciMLBase.successful_retcode(s)
            abs(s.u[end] - exp(-1.0))
        end
        @test errs[1] > errs[3]
        @test errs[3] < 1.0e-7
    end
end

@testset "Hermite dense output gets the slopes at both ends of the step" begin
    rhs!(du, u, p, t) = (du[1] = cos(t) - u[1]^2; nothing)
    rhs(u, p, t) = [cos(t) - u[1]^2]
    algs = (FRK65(), MSRK5(), MSRK6(), RKM(), SIR54(), Stepanov5(), Anas5())
    for alg in algs, f in (rhs!, rhs)
        integrator = init(ODEProblem(f, [1.0], (0.0, 1.0)), alg; dt = 0.1, adaptive = false)
        step!(integrator)
        @test integrator.k[1] ≈ rhs(integrator.uprev, nothing, integrator.tprev)
        @test integrator.k[2] ≈ rhs(integrator.u, nothing, integrator.t)
    end

    decay = ODEProblem((u, p, t) -> -u^2, 1.0, (0.0, 4.0))
    for alg in (FRK65(), Stepanov5())
        sol = solve(decay, alg; abstol = 1.0e-9, reltol = 1.0e-9, saveat = 0.05)
        @test maximum(abs.(sol.u .- 1 ./ (1 .+ sol.t))) < 1.0e-5
    end
end

@testset "Anas5 in-place matches out-of-place" begin
    prob_iip = ODEProblem((du, u, p, t) -> du .= sin.(u), [1.0], (0.0, 0.5))
    sol_oop = solve(prob_ode_nonlinear, Anas5(); dt = 1 // 16)
    sol_iip = solve(prob_iip, Anas5(); dt = 1 // 16)
    @test sol_iip.u[end][1] ≈ sol_oop.u[end]
end
