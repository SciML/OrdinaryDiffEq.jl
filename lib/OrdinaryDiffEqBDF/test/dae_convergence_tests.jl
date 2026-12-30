using OrdinaryDiffEqBDF, DiffEqDevTools, ADTypes
using SciMLBase: successful_retcode
using OrdinaryDiffEqNonlinearSolve: NLNewton
import SciMLBase
using Test, Random
Random.seed!(100)

dts = 1 .// 2 .^ (9:-1:5)
testTol = 0.2

f_dae_linear = (res, du, u, p, t) -> (@. res = du - u)
function f_dae_linear_jac(J, du, u, p, gamma, t)
    J[1, 1] = gamma - 1.0
    J[2, 2] = gamma - 1.0
    return
end
f_dae_linear_analytic = (du0, u0, p, t) -> @. u0 * exp(t)
prob_dae_linear_iip = DAEProblem(
    DAEFunction(
        f_dae_linear;
        analytic = f_dae_linear_analytic
    ),
    [1.0, 1.0], [1.0, 1.0], (0.0, 1.0)
)

@testset "DAE Solver Convergence Tests (in-place, ad jac)" begin
    prob = prob_dae_linear_iip

    sim11 = test_convergence(dts, prob, DImplicitEuler())
    @test sim11.𝒪est[:final] ≈ 1 atol = testTol

    sim12 = test_convergence(dts, prob, DImplicitEuler(; autodiff = AutoFiniteDiff()))
    @test sim12.𝒪est[:final] ≈ 1 atol = testTol

    sim13 = test_convergence(dts, prob, DABDF2())
    @test sim13.𝒪est[:final] ≈ 2 atol = testTol

    sim14 = test_convergence(dts, prob, DABDF2(; autodiff = AutoFiniteDiff()))
    @test sim14.𝒪est[:final] ≈ 2 atol = testTol

    @test_nowarn solve(prob, DFBDF())
end

prob_dae_linear_iip_jac = DAEProblem(
    DAEFunction(
        f_dae_linear;
        jac = f_dae_linear_jac,
        analytic = f_dae_linear_analytic
    ),
    [1.0, 1.0], [1.0, 1.0], (0.0, 1.0)
)

@testset "DAE Solver Convergence Tests (in-place, custom jac)" begin
    prob = prob_dae_linear_iip

    sim11 = test_convergence(dts, prob, DImplicitEuler())
    @test sim11.𝒪est[:final] ≈ 1 atol = testTol

    sim12 = test_convergence(dts, prob, DImplicitEuler(; autodiff = AutoFiniteDiff()))
    @test sim12.𝒪est[:final] ≈ 1 atol = testTol

    sim13 = test_convergence(dts, prob, DABDF2())
    @test sim13.𝒪est[:final] ≈ 2 atol = testTol

    sim14 = test_convergence(dts, prob, DABDF2(; autodiff = AutoFiniteDiff()))
    @test sim14.𝒪est[:final] ≈ 2 atol = testTol

    @test_nowarn solve(prob, DFBDF())
end

# IIP separated Jacobians: jac_u and jac_du
function f_dae_linear_jac_u_iip(J, du, u, p, t)
    fill!(J, 0)
    J[1, 1] = -1.0
    J[2, 2] = -1.0
    return nothing
end
function f_dae_linear_jac_du_iip(J, du, u, p, t)
    fill!(J, 0)
    J[1, 1] = 1.0
    J[2, 2] = 1.0
    return nothing
end
prob_dae_linear_iip_sep = DAEProblem(
    DAEFunction(
        (res, du, u, p, t) -> (@. res = du - u);
        jac_u = f_dae_linear_jac_u_iip,
        jac_du = f_dae_linear_jac_du_iip,
        analytic = (du0, u0, p, t) -> @. u0 * exp(t)
    ),
    [1.0, 1.0], [1.0, 1.0], (0.0, 1.0)
)

@testset "DAE Solver Convergence Tests (in-place, separated jac_u/jac_du)" begin
    prob = prob_dae_linear_iip_sep

    sim11 = test_convergence(dts, prob, DImplicitEuler())
    @test sim11.𝒪est[:final] ≈ 1 atol = testTol

    sim13 = test_convergence(dts, prob, DABDF2())
    @test sim13.𝒪est[:final] ≈ 2 atol = testTol

    @test_nowarn solve(prob, DFBDF())
end

f_dae_linear = (du, u, p, t) -> (@. du - u)
function f_dae_linear_jac(du, u, p, gamma, t)
    return gamma - 1.0
end
f_dae_linear_analytic = (du0, u0, p, t) -> @. u0 * exp(t)
prob_dae_linear_oop = DAEProblem(
    DAEFunction(
        f_dae_linear;
        analytic = f_dae_linear_analytic
    ),
    1.0, 1.0, (0.0, 1.0)
)

@testset "DAE Solver Convergence Tests (out-of-place, ad jac)" begin
    prob = prob_dae_linear_oop

    sim21 = test_convergence(dts, prob, DImplicitEuler())
    @test sim21.𝒪est[:final] ≈ 1 atol = testTol

    sim22 = test_convergence(dts, prob, DImplicitEuler(; autodiff = AutoFiniteDiff()))
    @test sim22.𝒪est[:final] ≈ 1 atol = testTol

    sim23 = test_convergence(dts, prob, DABDF2())
    @test sim23.𝒪est[:final] ≈ 2 atol = testTol

    sim24 = test_convergence(dts, prob, DABDF2(; autodiff = AutoFiniteDiff()))
    @test sim24.𝒪est[:final] ≈ 2 atol = testTol

    @test_nowarn solve(prob, DFBDF())
end

prob_dae_linear_oop = DAEProblem(
    DAEFunction(
        f_dae_linear;
        jac = f_dae_linear_jac,
        analytic = f_dae_linear_analytic
    ),
    1.0, 1.0, (0.0, 1.0)
)

@testset "DAE Solver Convergence Tests (out-of-place, custom jac)" begin
    prob = prob_dae_linear_oop

    sim21 = test_convergence(dts, prob, DImplicitEuler())
    @test sim21.𝒪est[:final] ≈ 1 atol = testTol

    sim22 = test_convergence(dts, prob, DImplicitEuler(; autodiff = AutoFiniteDiff()))
    @test sim22.𝒪est[:final] ≈ 1 atol = testTol

    sim23 = test_convergence(dts, prob, DABDF2())
    @test sim23.𝒪est[:final] ≈ 2 atol = testTol

    sim24 = test_convergence(dts, prob, DABDF2(; autodiff = AutoFiniteDiff()))
    @test sim24.𝒪est[:final] ≈ 2 atol = testTol

    @test_nowarn solve(prob, DFBDF())
end

# OOP separated Jacobians: jac_u and jac_du (scalar problem)
f_dae_linear_jac_u_oop(du, u, p, t) = -1.0
f_dae_linear_jac_du_oop(du, u, p, t) = 1.0
prob_dae_linear_oop_sep = DAEProblem(
    DAEFunction(
        (du, u, p, t) -> (@. du - u);
        jac_u = f_dae_linear_jac_u_oop,
        jac_du = f_dae_linear_jac_du_oop,
        analytic = (du0, u0, p, t) -> @. u0 * exp(t)
    ),
    1.0, 1.0, (0.0, 1.0)
)

@testset "DAE Solver Convergence Tests (out-of-place, separated jac_u/jac_du)" begin
    prob = prob_dae_linear_oop_sep

    sim21 = test_convergence(dts, prob, DImplicitEuler())
    @test sim21.𝒪est[:final] ≈ 1 atol = testTol

    sim23 = test_convergence(dts, prob, DABDF2())
    @test sim23.𝒪est[:final] ≈ 2 atol = testTol

    @test_nowarn solve(prob, DFBDF())
end

# Regression test for issue #3960: DABDF2 adaptive error estimate blew up on the
# first BDF2 step (the FSAL startup left integrator.fsallast stale, so fsalfirst
# was ~0 at the first estimate), forcing dt below eps and returning Unstable on a
# trivial index-1 DAE that DImplicitEuler/DFBDF solve. The fixed-dt convergence
# tests above do not exercise the adaptive controller, so this uses adaptive solves.
@testset "DABDF2 adaptive index-1 DAE (issue #3960)" begin
    # u1' = -u1 ;  0 = u2 - u1     exact: u1 = u2 = exp(-t)
    f_index1_iip = (res, du, u, p, t) -> begin
        res[1] = du[1] + u[1]
        res[2] = u[2] - u[1]
        return nothing
    end
    prob_iip = DAEProblem(
        f_index1_iip, [-1.0, -1.0], [1.0, 1.0], (0.0, 1.0);
        differential_vars = [true, false]
    )
    # scalar out-of-place hits the DABDF2ConstantCache path
    f_scalar_oop = (du, u, p, t) -> du + u
    prob_oop = DAEProblem(f_scalar_oop, -1.0, 1.0, (0.0, 1.0))

    exact = exp(-1.0)
    prev_err = Inf
    for tol in (1.0e-4, 1.0e-6, 1.0e-8, 1.0e-10)
        # atol 2e-3 cleanly separates a correct solve (worst observed err ~8e-4)
        # from the pre-fix Unstable behavior (u stuck near the u0 = 1.0, err ~0.6)
        sol_iip = solve(prob_iip, DABDF2(), abstol = tol, reltol = tol)
        @test SciMLBase.successful_retcode(sol_iip)
        @test sol_iip.u[end][1] ≈ exact atol = 2.0e-3
        @test sol_iip.u[end][2] ≈ exact atol = 2.0e-3

        sol_oop = solve(prob_oop, DABDF2(), abstol = tol, reltol = tol)
        @test SciMLBase.successful_retcode(sol_oop)
        @test sol_oop.u[end] ≈ exact atol = 2.0e-3

        # tightening the tolerance must improve accuracy (estimator is meaningful)
        err = abs(sol_iip.u[end][1] - exact)
        @test err <= prev_err
        prev_err = err
    end
end

@testset "DABDF2 dense interpolation derivatives" begin
    # u₁ = u₂ = t + t² with u₁′ = 1 + 2t and u₂ constrained to u₁.
    function residual!(res, du, u, p, t)
        res[1] = du[1] - (1 + 2t)
        res[2] = u[2] - u[1]
        return nothing
    end
    residual(du, u, p, t) = [du[1] - (1 + 2t), u[2] - u[1]]
    dt = 1 / 8
    @testset "In-place = $iip" for (iip, f) in ((true, residual!), (false, residual))
        prob = DAEProblem(
            f, [1.0, 1.0], [0.0, 0.0], (0.0, 1.0); differential_vars = [true, false]
        )
        sol = solve(prob, DABDF2(); dt, adaptive = false, dense = true)
        @test successful_retcode(sol)
        @test sol(dt, Val{1}; idxs = 1) ≈ 1 + 2dt
        for t in (17 / 32, 19 / 32, 29 / 32, 31 / 32)
            @test sol(t, Val{1}; idxs = 1) ≈ 1 + 2t atol = 1.0e-2
        end
    end
end

@testset "DABDF2 accepted startup history" begin
    # Exact solution y(t) = t + t²/2. BDF2 differentiates this quadratic exactly.
    exact(t) = t + t^2 / 2
    function residual!(res, du, u, p, t)
        res[1] = du[1] - (1 + t)
        res[2] = u[2] - u[1]
        return nothing
    end
    residual(du, u, p, t) = du - (1 + t)
    prob_iip = DAEProblem(
        residual!, [1.0, 1.0], [0.0, 0.0], (0.0, 1.0);
        differential_vars = [true, false]
    )
    prob_oop = DAEProblem(residual, 1.0, 0.0, (0.0, 1.0))

    for (prob, state) in ((prob_iip, x -> [x, x]), (prob_oop, identity))
        @testset "in-place=$(SciMLBase.isinplace(prob))" begin
            domain_end = Ref(Inf)
            # Resolve the stage equations more tightly than the step tolerance so
            # the history checks below measure the analytic BDF recurrence.
            alg = DABDF2(; nlsolve = NLNewton(; κ = 1.0e-9))
            integrator = init(
                prob, alg; dt = 0.25, abstol = 1.0e-4, reltol = 1.0e-8,
                isoutofdomain = (u, p, t) -> t > domain_end[]
            )
            step!(integrator)
            t₁ = integrator.t
            @test integrator.stats.nreject > 0
            @test 0 < t₁ < 0.02
            @test integrator.u ≈ state(t₁ * (1 + t₁))

            # The derivative difference for BDF2 vanishes only with the true left
            # derivative from startup. The Euler state error is propagated by BDF2.
            h₂ = 0.25
            set_proposed_dt!(integrator, h₂)
            step!(integrator)
            t₂ = integrator.t
            @test t₂ ≈ t₁ + h₂
            ρ = h₂ / t₁
            e₁ = t₁^2 / 2
            e₂ = (1 + ρ^2 / (1 + 2ρ)) * e₁
            @test integrator.u ≈ state(exact(t₂) + e₂)

            # This rejected BDF2 trial has zero LTE. Its dt and left derivative
            # must stay out of the accepted history used by the retry.
            domain_end[] = t₂ + 0.125
            nreject = integrator.stats.nreject
            set_proposed_dt!(integrator, 0.25)
            step!(integrator)
            t₃ = integrator.t
            @test integrator.stats.nreject > nreject
            @test t₂ < t₃ ≤ domain_end[]
            ρ = (t₃ - t₂) / h₂
            @test integrator.u ≈ state(exact(t₃) + e₂ + (ρ^2 / (1 + 2ρ)) * (e₂ - e₁))

            fixed = init(
                prob, DABDF2(); dt = 0.125, adaptive = false, tstops = [0.1875],
                save_everystep = false
            )
            step!(fixed)
            step!(fixed)
            step!(fixed)
            @test fixed.t ≈ 0.3125
            # Fixed steps of 1/8, 1/16, 1/8 give successive BDF2 factors 1/8 and 4/5.
            @test fixed.u ≈ state(exact(fixed.t) + (1 + (1 + 4 / 5) / 8) * (0.125^2 / 2))

            event_time = fixed.t
            SciMLBase.set_u!(fixed, state(2.0))
            step!(fixed)
            @test fixed.t > event_time
            @test fixed.u ≈ state(2 + (fixed.t - event_time) * (1 + fixed.t))

            reinit!(fixed; reinit_cache = false)
            step!(fixed)
            @test fixed.t ≈ 0.125
            @test fixed.u ≈ state(fixed.t * (1 + fixed.t))
        end
    end
end

@testset "DABDF2 adaptive forcing at a tstop" begin
    # u₁' = forcing(t) and u₂ = u₁, so both states equal the integral of the forcing.
    tstop = 1.0
    residual(du, u, forcing, t) = [du[1] - forcing(t), u[2] - u[1]]
    function residual!(res, du, u, forcing, t)
        res[1] = du[1] - forcing(t)
        res[2] = u[2] - u[1]
        return nothing
    end

    # Use the left-hand derivative at the exact stop so the jump enters the next trial.
    cases = (
        ("jump", t -> t <= tstop ? 0.0 : 1.0, t -> max(0.0, t - tstop), 0.25, 1.0e-5),
        ("smooth", t -> t^2, t -> t^3 / 3, 1 / 1024, 5.0e-4),
    )
    forms = (("in-place", residual!), ("out-of-place", residual))
    for (case, forcing, exact, dt, error_bound) in cases, (form, f) in forms
        @testset "$case, $form" begin
            prob = DAEProblem(
                f, zeros(2), zeros(2), (0.0, 2.0), forcing;
                differential_vars = [true, false]
            )
            sol = solve(
                prob, DABDF2(); dt, tstops = [tstop], abstol = 1.0e-6,
                reltol = 1.0e-6, dense = false
            )
            @test successful_retcode(sol)
            @test tstop in sol.t
            @test sol.t[end] == 2.0
            max_error = maximum(maximum(abs, u .- exact(t)) for (t, u) in zip(sol.t, sol.u))
            @test max_error < error_bound
        end
    end
end
