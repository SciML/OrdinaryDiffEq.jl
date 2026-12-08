# This definitely needs cleaning
using OrdinaryDiffEqLowOrderRK, ODEProblemLibrary, DiffEqDevTools
using OrdinaryDiffEqCore: OrdinaryDiffEqCore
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

    for alg in (Alshina2(), Alshina3(), FRK65(), SIR54())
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

@testset "Anas5 in-place matches out-of-place" begin
    prob_iip = ODEProblem((du, u, p, t) -> du .= sin.(u), [1.0], (0.0, 0.5))
    sol_oop = solve(prob_ode_nonlinear, Anas5(); dt = 1 // 16)
    sol_iip = solve(prob_iip, Anas5(); dt = 1 // 16)
    @test sol_iip.u[end][1] ≈ sol_oop.u[end]
end

@testset "RKO65 and Alshina2 dense output (#5182)" begin
    rhs(u, p, t) = cos.(t) .+ (1 .+ sin.(t)) .^ 2 .- u .^ 2    # u(t) = 1 + sin(t)
    rhs!(du, u, p, t) = (du .= rhs(u, p, t); nothing)
    # Cubic Hermite orders, capped by the order of the method
    algs = ((RKO65(), 4, 3), (Alshina2(), 2, 2))

    for (alg, _, _) in algs, f in (rhs, rhs!)
        ncalls = Ref(0)
        counted = f === rhs ? (u, p, t) -> (ncalls[] += 1; rhs(u, p, t)) :
            (du, u, p, t) -> (ncalls[] += 1; rhs!(du, u, p, t))
        kick = DiscreteCallback((u, t, integrator) -> t == 0.25, integrator -> (integrator.u .*= 2))
        integrator = init(
            ODEProblem(counted, [1.0], (0.0, 1.0)), alg;
            dt = 0.125, adaptive = false, callback = kick
        )
        for _ in 1:4
            step!(integrator)
            @test integrator.k[1] ≈ rhs(integrator.uprev, nothing, integrator.tprev)
            if integrator.t != 0.25    # the callback changes u after the step
                @test integrator.k[2] ≈ rhs(integrator.u, nothing, integrator.t)
            end
        end
        @test integrator.stats.nf == ncalls[]
    end

    prob = ODEProblem(rhs, 1.0, (0.0, 1.0))
    ts = range(0, 1, length = 1001)
    for (alg, value_order, deriv_order) in algs
        errs = map((16, 32, 64, 128)) do n
            sol = solve(prob, alg; dt = 1 / n, adaptive = false)
            (
                maximum(t -> abs(sol(t) - 1 - sin(t)), ts),
                maximum(t -> abs(sol(t, Val{1}) - cos(t)), ts),
            )
        end
        @test log2(errs[end - 1][1] / errs[end][1]) > value_order - testTol
        @test log2(errs[end - 1][2] / errs[end][2]) > deriv_order - testTol
    end
end

@testset "Alshina3 error estimate is third order in dt (#5182)" begin
    rhs(u, p, t) = cos(t) + (1 + sin(t))^2 - u^2
    rhs!(du, u, p, t) = (du[1] = rhs(u[1], p, t); nothing)
    u0 = 1 + sin(0.3)

    for (f, y0) in ((rhs, u0), (rhs!, [u0]))
        ests = map((6, 7)) do k
            integrator = init(
                ODEProblem(f, y0, (0.3, 1.0)), Alshina3();
                dt = 2.0^-k, abstol = 1.0, reltol = 0.0
            )
            step!(integrator)
            OrdinaryDiffEqCore.get_EEst(integrator)
        end
        @test log2(ests[1] / ests[2]) ≈ 3 atol = testTol
    end
end
