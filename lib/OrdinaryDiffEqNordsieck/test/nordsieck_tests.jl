using OrdinaryDiffEqNordsieck
using OrdinaryDiffEqTsit5: Tsit5
using OrdinaryDiffEqCore: CompositeAlgorithm
using DiffEqDevTools, Test, LinearAlgebra
import ODEProblemLibrary: prob_ode_bigfloatlinear,
    prob_ode_bigfloat2Dlinear,
    prob_ode_linear, prob_ode_2Dlinear

probArr = [prob_ode_bigfloatlinear, prob_ode_bigfloat2Dlinear]
testTol = 0.25
dts = 1 .// (2 .^ (10:-1:5))

@testset "Nordsieck Convergence Tests" begin
    for i in eachindex(probArr)
        sim = test_convergence(dts, probArr[i], AN5())
        @test sim.𝒪est[:final] ≈ 5 atol = testTol
        @test sim.𝒪est[:l2] ≈ 5 atol = testTol
        @test sim.𝒪est[:l∞] ≈ 5 atol = testTol
    end
end

@testset "JVODE corrector failure recovery" begin
    function lorenz!(du, u, p, t)
        du[1] = 10 * (u[2] - u[1])
        du[2] = u[1] * (28 - u[3]) - u[2]
        du[3] = u[1] * u[2] - (8 / 3) * u[3]
        return nothing
    end
    lorenz(u, p, t) = (du = similar(u); lorenz!(du, u, p, t); du)
    for f in (lorenz!, lorenz)
        prob = ODEProblem(f, [1.0, 0.0, 0.0], (0.0, 2.0))
        ref = solve(prob, Tsit5(); reltol = 1.0e-12, abstol = 1.0e-12)
        for alg in (JVODE_Adams(), JVODE_BDF())
            sol = solve(prob, alg; reltol = 1.0e-6, abstol = 1.0e-6)
            @test SciMLBase.successful_retcode(sol)
            @test sol.t[end] == 2.0
            @test sol.stats.nreject > 0
            @test norm(sol.u[end] - ref.u[end], Inf) < 1.0e-3
        end
    end
end

@testset "JVODE_BDF uses BDF formulas" begin
    oscillator!(du, u, p, t) = (du[1] = u[2]; du[2] = -u[1]; nothing)
    prob = ODEProblem(oscillator!, [1.0, 0.0], (0.0, 10.0))
    integ = init(prob, JVODE_BDF(); adaptive = false, dt = 1 / 64)
    for _ in 1:200
        step!(integ)
    end
    q = integ.cache.order
    @test q >= 2
    # Constant-step BDF coefficients in CVODE's normalization: the coefficients
    # of the polynomial ∏ⱼ₌₁^q (1 + x/j)
    expected = foldl((c, j) -> [c; 0] .+ [0; c] ./ j, 1:q; init = [1.0])
    @test integ.cache.l[1:(q + 1)] ≈ expected

    for prob in (prob_ode_linear, prob_ode_2Dlinear), tol in (1.0e-8, 1.0e-10)
        integ = init(prob, JVODE_BDF(); reltol = tol, abstol = tol)
        maxorder = 0
        while integ.t < prob.tspan[2]
            step!(integ)
            maxorder = max(maxorder, integ.cache.order)
        end
        @test maxorder == 5
    end

    sol_adams = solve(prob_ode_2Dlinear, JVODE_Adams(); reltol = 1.0e-6, abstol = 1.0e-6)
    sol_bdf = solve(prob_ode_2Dlinear, JVODE_BDF(); reltol = 1.0e-6, abstol = 1.0e-6)
    @test sol_adams.t != sol_bdf.t

    function rober!(du, u, p, t)
        y1, y2, y3 = u
        du[1] = -0.04y1 + 1.0e4 * y2 * y3
        du[2] = 0.04y1 - 3.0e7 * y2^2 - 1.0e4 * y2 * y3
        du[3] = 3.0e7 * y2^2
        return nothing
    end
    prob = ODEProblem(rober!, [1.0, 0.0, 0.0], (0.0, 1.0))
    # Rodas5P with reltol = 1e-13, abstol = 1e-14
    ref = [0.9664597373330047, 3.0746265785776e-5, 0.03350951640120991]
    sol_adams = solve(prob, JVODE_Adams(); reltol = 1.0e-6, abstol = 1.0e-6)
    sol_bdf = solve(prob, JVODE_BDF(); reltol = 1.0e-6, abstol = 1.0e-6)
    @test SciMLBase.successful_retcode(sol_bdf)
    @test sol_bdf.stats.naccept < sol_adams.stats.naccept
    @test norm(sol_bdf.u[end] - ref, Inf) < 1.0e-5
end

probArr = [
    prob_ode_linear,
    prob_ode_2Dlinear,
]
@testset "Nordsieck Adaptivity Tests: AN5" begin
    for i in eachindex(probArr)
        prob = probArr[i]
        sol = solve(prob, AN5(), reltol = 1.0e-6)
        @test length(sol.t) < 11
        @test SciMLBase.successful_retcode(sol)
        exact = prob.f.analytic(prob.u0, prob.p, prob.tspan[end])
        @test exact ≈ sol.u[end] atol = 1.0e-5
    end
end

@testset "Nordsieck Adaptivity Tests: JVODE" begin
    for i in eachindex(probArr),
            sol in [JVODE_Adams(), JVODE_BDF()]

        prob = probArr[i]
        sol = solve(prob, sol, reltol = 1.0e-4, abstol = 1.0e-7)
        @test length(sol.t) < 22
        @test SciMLBase.successful_retcode(sol)
        exact = prob.f.analytic(prob.u0, prob.p, prob.tspan[end])
        @test norm(exact - sol.u[end], Inf) < 3.0e-3
    end
end

@testset "AN5 restarts its history when a solve returns to it" begin
    nonlinear(u, p, t) = [-u[1] * (1 + 20t^4) + u[2], -u[1] + cos(5t) * u[2]]
    nonlinear!(du, u, p, t) = (du .= nonlinear(u, p, t); nothing)
    prob = ODEProblem(nonlinear, [1.0, 0.5], (0.0, 2.0))
    ref = solve(prob, Tsit5(); reltol = 1.0e-13, abstol = 1.0e-13).u[end]
    alternate(an5) = integrator -> mod(integrator.iter ÷ 10, 2) == 0 ? an5 : 3 - an5
    composites = (
        CompositeAlgorithm((AN5(), Tsit5()), alternate(1)),
        CompositeAlgorithm((Tsit5(), AN5()), alternate(2)),
        CompositeAlgorithm((Tsit5(), Tsit5(), AN5()), i -> mod(i.iter ÷ 10, 3) + 1),
    )
    for alg in composites, inplace in (false, true)
        f = inplace ? ((du, u, p, t) -> (du .= u; nothing)) : ((u, p, t) -> u)
        sol = solve(ODEProblem(f, [1.0], (0.0, 1.0)), alg; dt = 0.01, adaptive = false)
        @test count(!iszero, diff(sol.alg_choice)) >= 6
        @test sol.u[end][1] ≈ exp(1) rtol = 1.0e-9

        f = inplace ? nonlinear! : nonlinear
        sol = solve(ODEProblem(f, prob.u0, prob.tspan), alg; reltol = 1.0e-7, abstol = 1.0e-7)
        @test SciMLBase.successful_retcode(sol)
        @test count(!iszero, diff(sol.alg_choice)) >= 6
        @test sol.u[end] ≈ ref rtol = 1.0e-4
    end
end

@testset "AN5 restarts its history after reinit!" begin
    for inplace in (false, true)
        f = inplace ? ((du, u, p, t) -> (du .= u; nothing)) : ((u, p, t) -> u)
        integrator = init(ODEProblem(f, [1.0], (0.0, 1.0)), AN5(); dt = 0.01, adaptive = false)
        solve!(integrator)
        reinit!(integrator)
        @test solve!(integrator).u[end][1] ≈ exp(1) rtol = 1.0e-9
    end
end

@testset "AN5 entered on a rejected step after a resize" begin
    f!(du, u, p, t) = (du .= u .* (1 + 2000 * exp(-2000 * (t - 0.6)^2)) ./ 100; nothing)
    resized, entered = Ref(false), Ref(false)
    choice = function (integrator)
        resized[] && !integrator.accept_step && integrator.iter > 0 && (entered[] = true)
        return entered[] ? 2 : 1
    end
    cb = DiscreteCallback(
        (u, t, integrator) -> !resized[] && t == 0.2,
        integrator -> (resize!(integrator, 2); integrator.u[2] = 1.0; resized[] = true);
        save_positions = (false, false)
    )
    sol = solve(
        ODEProblem(f!, [1.0], (0.0, 1.0)), CompositeAlgorithm((Tsit5(), AN5()), choice);
        callback = cb, abstol = 1.0e-9, reltol = 1.0e-9, dtmax = 0.1,
        tstops = [0.2]
    )
    @test entered[]
    # ∫₀¹ of the rate, with the Gaussian pulse integrated over the whole line
    growth = exp((1 + 2000 * sqrt(π / 2000)) / 100)
    @test sol.u[end] ≈ [growth, growth * exp(-0.002)] rtol = 1.0e-6
end

const A_resize = [-1.0 0.35 0.1; 0.2 -1.4 0.25; 0.15 0.3 -1.2]
const U0_resize = [1.0, -0.5]
const UNEW_resize = 0.3
const TG_resize = 0.5
const TS_resize = 0.65
const TF_resize = 0.8

f_resize!(du, u, p, t) = (mul!(du, view(A_resize, 1:length(u), 1:length(u)), u); nothing)

function exact_resize(t)
    u = exp(A_resize[1:2, 1:2] * min(t, TG_resize)) * U0_resize
    t <= TG_resize && return u
    u3 = exp(A_resize * (min(t, TS_resize) - TG_resize)) * vcat(u, UNEW_resize)
    t <= TS_resize && return u3
    return exp(A_resize[1:2, 1:2] * (t - TS_resize)) * u3[1:2]
end

resize_cases = (
    (AN5(), 1.0e-10, 1.0e-12, 1.0e-7),
    (JVODE_Adams(), 1.0e-8, 1.0e-10, 1.0e-6),
    (JVODE_BDF(), 1.0e-8, 1.0e-10, 1.0e-6),
)
@testset "Nordsieck state resizing ($alg, u_modified=$modified, resume_dt_after_tstop=$resume)" for
    (alg, reltol, abstol, check_rtol) in resize_cases, modified in (true, false),
        resume in (false, true)
    grew = Ref(false)
    shrank = Ref(false)
    restart_orders = Int[]
    function affect!(integrator)
        n = grew[] ? 2 : 3
        resize!(integrator, n)
        n == 3 && (integrator.u[3] = UNEW_resize)
        u_modified!(integrator, modified)
        push!(restart_orders, integrator.cache.order)
        grew[] ? (shrank[] = true) : (grew[] = true)
        return nothing
    end
    cb = DiscreteCallback(
        (u, t, integrator) -> (!grew[] && t >= TG_resize) || (!shrank[] && t >= TS_resize),
        affect!;
        save_positions = (false, false)
    )
    sol = solve(
        ODEProblem(f_resize!, copy(U0_resize), (0.0, TF_resize)), alg;
        callback = cb, tstops = [TG_resize, TS_resize], reltol = reltol, abstol = abstol,
        resume_dt_after_tstop = resume
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol(0.58) ≈ exact_resize(0.58) rtol = check_rtol atol = 1.0e-10
    @test sol.u[end] ≈ exact_resize(TF_resize) rtol = check_rtol atol = 1.0e-10
    @test restart_orders == [1, 1]
end

@testset "resize before first step initializes restart state" begin
    for alg in (AN5(), JVODE_Adams(), JVODE_BDF())
        it = init(ODEProblem(f_resize!, [1.0, -0.5], (0.0, 0.1)), alg; adaptive = false, dt = 1.0e-4)
        resize!(it, 3)
        it.u[3] = 0.3
        it.uprev[3] = NaN
        u_modified!(it, true)
        step!(it)
        @test all(isfinite, it.u)
    end
end
