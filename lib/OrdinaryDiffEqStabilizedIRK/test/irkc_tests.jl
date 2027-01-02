using OrdinaryDiffEqStabilizedIRK, Test, LinearAlgebra, Random
using OrdinaryDiffEqStabilizedIRK: maxeig!
using LinearSolve: KrylovJL_GMRES
import OrdinaryDiffEqCore

@testset "alg_can_repeat_jac extends OrdinaryDiffEqCore" begin
    @test OrdinaryDiffEqCore.alg_can_repeat_jac(IRKC()) == false
end

@testset "IRKC smooths with a reused W" begin
    f1(u, p, t) = -2 * u
    f2(u, p, t) = zero(u)
    f1!(du, u, p, t) = (du .= -2 .* u; nothing)
    f2!(du, u, p, t) = (fill!(du, 0); nothing)
    eigen_est = integrator -> (integrator.eigen_est = 1.0)
    alg = IRKC(; eigen_est)
    # First-stage coefficient for the 50-stage IRKC tableau.
    ω = 1 + 2 / (13 * 50^2)
    θ = 50 * acosh(ω)
    γ = (ω^2 - 1) / (ω * (50 * sqrt(ω^2 - 1) / tanh(θ) - ω))
    dt = 0.01
    next_dt = 1.05 * dt
    tol = 1.0e-3

    for (implicit, explicit) in ((f1!, f2!), (f1, f2))
        prob = SplitODEProblem(implicit, explicit, [1.0], (0.0, 1.0))
        integrator = init(prob, alg; dt, abstol = tol, reltol = tol, adaptive = true)
        step!(integrator)
        built_scale = OrdinaryDiffEqCore.get_W_γdt(integrator.cache.nlsolver)
        @test built_scale ≈ γ * dt
        old_u = only(integrator.u)
        old_t = integrator.t

        SciMLBase.set_proposed_dt!(integrator, next_dt)
        step!(integrator)
        @test integrator.t - old_t ≈ next_dt
        @test OrdinaryDiffEqCore.get_W_γdt(integrator.cache.nlsolver) == built_scale
        new_u = only(integrator.u)
        defect = next_dt * (0.5 - γ) * (-2) * (new_u - old_u)
        expected = abs(defect) / ((1 + 2 * γ * dt) * tol * (1 + max(abs(old_u), abs(new_u))))
        @test OrdinaryDiffEqCore.get_EEst(integrator) ≈ expected
    end

    @testset "Live W operator" begin
        prob = SplitODEProblem(f1!, f2!, ones(2), (0.0, 1.0))
        krylov = IRKC(; eigen_est, linsolve = KrylovJL_GMRES(), concrete_jac = false)
        integrator = init(prob, krylov; dt, abstol = tol, reltol = tol)
        step!(integrator)
        old_u = integrator.u[1]
        old_t = integrator.t
        nlsolver = integrator.cache.nlsolver
        @test OrdinaryDiffEqCore.get_W_γdt(nlsolver) ≈ γ * dt

        SciMLBase.set_proposed_dt!(integrator, next_dt)
        step!(integrator)
        @test integrator.t - old_t ≈ next_dt
        action = mul!(zeros(2), OrdinaryDiffEqCore.get_W(nlsolver), ones(2))
        active_scale = -inv(action[1] + 2)
        @test active_scale ≈ γ * next_dt
        @test OrdinaryDiffEqCore.get_W_γdt(nlsolver) ≈ active_scale
        new_u = integrator.u[1]
        defect = next_dt * (0.5 - γ) * (-2) * (new_u - old_u)
        expected = abs(defect) / ((1 + 2 * active_scale) * tol * (1 + max(abs(old_u), abs(new_u))))
        @test OrdinaryDiffEqCore.get_EEst(integrator) ≈ expected
    end

    @testset "Mass-weighted defect" begin
        for (implicit, explicit) in ((f1!, f2!), (f1, f2)), mass in (0.5, 2.0)
            f = ODEFunction(implicit; mass_matrix = mass * I)
            prob = SplitODEProblem(f, explicit, [1.0], (0.0, 1.0))
            integrator = init(prob, alg; dt, abstol = tol, reltol = tol)
            step!(integrator)
            @test integrator.t ≈ dt
            new_u = only(integrator.u)
            defect = dt * (0.5 - γ) * (-2) * (new_u - 1)
            expected = abs(defect) / ((mass + 2 * γ * dt) * tol * (1 + max(1, abs(new_u))))
            @test OrdinaryDiffEqCore.get_EEst(integrator) ≈ expected
        end
    end
end

@testset "Power Iteration of Runge-Kutta-Chebyshev Tests" begin
    Random.seed!(123)
    eigen_est = (integrator) -> integrator.eigen_est = 1.5e2
    for iip in [true, false], Alg in [IRKC]
        alg = Alg()
        println(typeof(alg))
        A = randn(20, 20)
        B = randn(20, 20)
        test_f1 = !iip ? (u, p, t) -> A * u : (du, u, p, t) -> mul!(du, A, u)
        test_f2 = !iip ? (u, p, t) -> B * u : (du, u, p, t) -> mul!(du, B, u)
        ff_split = SplitFunction{iip}(test_f1, test_f2)
        prob = SplitODEProblem{iip}(ff_split, randn(20, 1), (0.0, 1.0))
        integrator = init(prob, alg)
        eigm = maximum(abs.(eigvals(A)))
        maxeig!(integrator, integrator.cache)
        eigest = integrator.eigen_est
        @test eigest ≈ eigm rtol = 0.1eigm

        A = A - 1.0e2I
        test_f1 = !iip ? (u, p, t) -> A * u : (du, u, p, t) -> mul!(du, A, u)
        prob = SplitODEProblem{iip}(
            SplitFunction{iip}(test_f1, test_f2), ones(20),
            (0.0, 1.0)
        )
        @test_nowarn solve(prob, alg)
    end
end

@testset "IRKC in-place matches out-of-place" begin
    A1 = [-100.0 0.0; 0.0 -50.0]
    A2 = [0.0 1.0; -1.0 0.0]
    u0 = [1.0, 1.0]
    tspan = (0.0, 0.1)
    exact = exp((A1 + A2) * 0.1) * u0

    f1! = (du, u, p, t) -> (mul!(du, A1, u); nothing)
    f2! = (du, u, p, t) -> (mul!(du, A2, u); nothing)
    f1 = (u, p, t) -> A1 * u
    f2 = (u, p, t) -> A2 * u
    prob_iip = SplitODEProblem(f1!, f2!, u0, tspan)
    prob_oop = SplitODEProblem(f1, f2, u0, tspan)

    dts = [0.1 / 2^i for i in 3:7]
    err(prob) = [
        maximum(abs.(solve(prob, IRKC(); dt = dt, adaptive = false).u[end] .- exact))
            for dt in dts
    ]
    eiip = err(prob_iip)
    eoop = err(prob_oop)

    @test maximum(abs.(eiip .- eoop)) < 1.0e-10

    orders = [log2(eiip[i] / eiip[i + 1]) for i in 1:(length(dts) - 1)]
    @test minimum(orders) > 1.5
end

@testset "IRKC error estimate is independent of the time unit" begin
    # Same decay with time rescaled by s: adaptive work and the endpoint must
    # not depend on the unit of time. Exact endpoint is exp(-49).
    exact = exp(-49)
    eigen_est = s -> (integrator) -> integrator.eigen_est = s
    function solve_scaled(s, tol, iip)
        if iip
            f1! = (du, u, p, t) -> (du .= -50s .* u; nothing)
            f2! = (du, u, p, t) -> (du .= s .* [u[2], u[1]]; nothing)
            prob = SplitODEProblem(f1!, f2!, [1.0, 1.0], (0.0, 1 / s))
        else
            f1 = (u, p, t) -> -50s .* u
            f2 = (u, p, t) -> s .* [u[2], u[1]]
            prob = SplitODEProblem(f1, f2, [1.0, 1.0], (0.0, 1 / s))
        end
        return solve(
            prob, IRKC(eigen_est = eigen_est(s));
            reltol = tol, abstol = tol
        )
    end

    scales = (1.0e-3, 1.0, 1.0e3)
    for iip in (true, false), tol in (1.0e-3, 1.0e-6)
        sols = [solve_scaled(s, tol, iip) for s in scales]
        naccepts = [sol.stats.naccept for sol in sols]
        endpoints = [sol.u[end][1] for sol in sols]
        for sol in sols
            @test SciMLBase.successful_retcode(sol)
            # Broken smoothing produced O(0.1) to O(1) endpoint error at these tols.
            @test abs(sol.u[end][1] - exact) < 100 * tol
        end
        @test all(==(naccepts[1]), naccepts)
        @test maximum(endpoints) - minimum(endpoints) < 100 * tol
    end
end
