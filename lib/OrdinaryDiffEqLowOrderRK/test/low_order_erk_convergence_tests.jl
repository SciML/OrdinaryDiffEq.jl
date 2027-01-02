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

@testset "RKO65 and Alshina2 dense output (#5182)" begin
    rhs(u, p, t) = cos.(t) .+ (1 .+ sin.(t)) .^ 2 .- u .^ 2    # u(t) = 1 + sin(t)
    rhs!(du, u, p, t) = (du .= rhs(u, p, t); nothing)
    # RKO65: quartic interpolant of order 4; Alshina2: capped by the order of the method
    algs = ((RKO65(), 5, 4), (Alshina2(), 2, 2))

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
            @test integrator(integrator.tprev, Val{1}) ≈
                rhs(integrator.uprev, nothing, integrator.tprev)
            if integrator.t != 0.25    # the callback changes u after the step
                @test integrator(integrator.t, Val{1}) ≈ rhs(integrator.u, nothing, integrator.t)
            end
        end
        @test integrator.stats.nf == ncalls[]
    end

    # RKO65's node error hides an order 4 interpolant until dt is far below Float64 range
    for ((alg, value_order, deriv_order), T, n) in zip(algs, (BigFloat, Float64), (1024, 64))
        prob = ODEProblem(rhs, one(T), (zero(T), one(T)))
        ts = range(zero(T), one(T), length = 1001)
        errs = map((n, 2n)) do steps
            sol = solve(prob, alg; dt = one(T) / steps, adaptive = false)
            (
                maximum(t -> abs(sol(t) - 1 - sin(t)), ts),
                maximum(t -> abs(sol(t, Val{1}) - cos(t)), ts),
            )
        end
        @test log2(errs[1][1] / errs[2][1]) > value_order - testTol
        @test log2(errs[1][2] / errs[2][2]) > deriv_order - testTol
    end
end

@testset "RKO65 interpolant (#5182)" begin
    # Order conditions up to order 4 over f(uprev), the six stages and f(u), exactly.
    # The first stage is at c = 2//3 with an empty row of A, so conditions in the
    # node c and in the row sum of A are distinct.
    R = Rational{BigInt}
    tab = OrdinaryDiffEqLowOrderRK.RKO65ConstantCache(R, R)
    A = zeros(R, 8, 8)
    A[3, 2] = tab.α21
    A[4, 2:3] = [tab.α31, tab.α32]
    A[5, 2:4] = [tab.α41, tab.α42, tab.α43]
    A[6, 2:5] = [tab.α51, tab.α52, tab.α53, tab.α54]
    A[7, 3:6] = [tab.α62, tab.α63, tab.α64, tab.α65]
    β = R[0, 0, tab.β2, tab.β3, tab.β4, tab.β5, tab.β6, 0]
    A[8, :] = β
    c = R[0, tab.c1, tab.c2, tab.c3, tab.c4, tab.c5, tab.c6, 1]
    first_slope, last_slope = R.(1:8 .== 1), R.(1:8 .== 8)
    bspl = first_slope - β
    d = R[tab.d0, 0, tab.d2, tab.d3, tab.d4, tab.d5, tab.d6, tab.d7]
    xs = (c, A * ones(R, 8))
    for Θ in R.((0, 1 // 4, 1 // 2, 3 // 4, 1))
        b = Θ * β + Θ * (1 - Θ) * bspl + Θ^2 * (1 - Θ) * (β - last_slope - bspl) +
            Θ^2 * (1 - Θ)^2 * d
        @test sum(b) == Θ
        for x in xs
            @test sum(b .* x) == Θ^2 / 2
        end
        for x in xs, y in xs
            @test sum(b .* x .* y) == Θ^3 / 3
            @test sum(b .* x .* (A * y)) == Θ^4 / 8
            @test sum(b .* (A * (x .* y))) == Θ^4 / 12
        end
        for x in xs
            @test sum(b .* (A * x)) == Θ^3 / 6
            @test sum(b .* (A * (A * x))) == Θ^4 / 24
        end
        for x in xs, y in xs, z in xs
            @test sum(b .* x .* y .* z) == Θ^4 / 4
        end
    end

    # Quadrature of a cubic: the interpolant is the exact quartic
    for (f, u0) in (((u, p, t) -> 4t^3, 0.0), ((du, u, p, t) -> (du .= 4t^3; nothing), [0.0]))
        sol = solve(ODEProblem(f, u0, (0.0, 1.0)), RKO65(); dt = 0.25)
        @test all(t -> first(sol(t)) ≈ t^4, 0.05:0.1:0.95)
        @test all(t -> first(sol(t, Val{1})) ≈ 4t^3, 0.05:0.1:0.95)
    end

    # A step shortened by a callback has the stages of the shortened step
    rhs(u, p, t) = cos.(t) .+ (1 .+ sin.(t)) .^ 2 .- u .^ 2
    rhs!(du, u, p, t) = (du .= rhs(u, p, t); nothing)
    root = ContinuousCallback((u, t, integrator) -> t - 0.7, integrator -> nothing)
    for f in (rhs, rhs!)
        prob = ODEProblem(f, [1.0], (0.0, 1.0))
        sol = solve(prob, RKO65(); dt = 0.25, adaptive = false, callback = root)
        ref = solve(prob, RKO65(); dt = 0.25, adaptive = false, tstops = [0.7])
        ts = 0.5:0.02:0.7
        @test sol(ts).u ≈ ref(ts).u rtol = 1.0e-12
        @test sol(ts, Val{1}).u ≈ ref(ts, Val{1}).u rtol = 1.0e-12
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
