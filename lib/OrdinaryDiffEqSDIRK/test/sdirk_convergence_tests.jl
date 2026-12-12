# This definitely needs cleaning
using OrdinaryDiffEqSDIRK, ODEProblemLibrary, DiffEqDevTools, ADTypes
using OrdinaryDiffEqNonlinearSolve: NLFunctional, NLAnderson, NLNewton, NonlinearSolveAlg
using LinearAlgebra: Diagonal, I, mul!
using Test, Random
using OrdinaryDiffEqCore: OrdinaryDiffEqCore
Random.seed!(100)

## Convergence Testing
testTol = 0.2

@testset "Implicit Solver Convergence Tests ($(["out-of-place", "in-place"][i]))" for i in 1:2
    prob = (
        ODEProblemLibrary.prob_ode_linear,
        ODEProblemLibrary.prob_ode_2Dlinear,
    )[i]

    dts = 1 .// 2 .^ (9:-1:5)

    @show "Very low order"

    sim11 = test_convergence(dts, prob, ImplicitEuler(predictor = Predictor.Linear))
    @test sim11.𝒪est[:final] ≈ 1 atol = testTol

    sim112 = test_convergence(
        dts, prob, ImplicitEuler(nlsolve = NLFunctional()),
        reltol = 1.0e-2
    )
    @test sim112.𝒪est[:final] ≈ 1 atol = testTol

    sim113 = test_convergence(
        dts, prob, ImplicitEuler(nlsolve = NLAnderson()),
        reltol = 1.0e-2
    )
    @test sim113.𝒪est[:final] ≈ 1 atol = testTol

    sim114 = test_convergence(
        dts, prob, ImplicitEuler(nlsolve = NonlinearSolveAlg()),
        reltol = 1.0e-2
    )
    @test sim114.𝒪est[:final] ≈ 1 atol = testTol

    sim13 = test_convergence(dts, prob, ImplicitMidpoint())
    @test sim13.𝒪est[:final] ≈ 2 atol = testTol

    sim132 = test_convergence(dts, prob, ImplicitMidpoint(nlsolve = NLFunctional()))
    @test sim132.𝒪est[:final] ≈ 2 atol = testTol

    sim134 = test_convergence(dts, prob, ImplicitMidpoint(nlsolve = NLAnderson()))
    @test sim134.𝒪est[:final] ≈ 2 atol = testTol

    sim136 = test_convergence(dts, prob, ImplicitMidpoint(nlsolve = NonlinearSolveAlg()))
    @test sim136.𝒪est[:final] ≈ 2 atol = testTol

    sim13 = test_convergence(dts, prob, Trapezoid())
    @test sim13.𝒪est[:final] ≈ 2 atol = testTol

    sim133 = test_convergence(dts, prob, Trapezoid(nlsolve = NLFunctional()))
    @test sim133.𝒪est[:final] ≈ 2 atol = testTol

    sim135 = test_convergence(dts, prob, Trapezoid(nlsolve = NLAnderson()))
    @test sim135.𝒪est[:final] ≈ 2 atol = testTol

    sim137 = test_convergence(dts, prob, Trapezoid(nlsolve = NonlinearSolveAlg()))
    @test sim137.𝒪est[:final] ≈ 2 atol = testTol

    sim14 = test_convergence(dts, prob, TRBDF2())
    @test sim14.𝒪est[:final] ≈ 2 atol = testTol

    sim152 = test_convergence(dts, prob, TRBDF2(autodiff = AutoFiniteDiff()))
    @test sim152.𝒪est[:final] ≈ 2 atol = testTol + 0.1

    sim15 = test_convergence(dts, prob, SDIRK2())
    @test sim15.𝒪est[:final] ≈ 2 atol = testTol

    sim15 = test_convergence(dts, prob, SDIRK22())
    @test sim15.𝒪est[:final] ≈ 2 atol = testTol
    sim152 = test_convergence(dts, prob, SSPSDIRK2())
    @test sim152.𝒪est[:final] ≈ 2 atol = testTol

    @show "Mid SDIRKs"

    sim16 = test_convergence(dts, prob, Kvaerno3())
    @test sim16.𝒪est[:final] ≈ 3 atol = testTol

    # NLFunctional default κ=1//100 is too loose for order-3 measurement at the
    # tested dt range; tighten κ + raise max_iter so the nonlinear residual is
    # below truncation error. See SciML/OrdinaryDiffEq.jl#3595.
    sim162 = test_convergence(
        dts, prob,
        Kvaerno3(nlsolve = NLFunctional(κ = 1 // 1000, max_iter = 100));
        abstol = 1.0e-12, reltol = 1.0e-12
    )
    @test sim162.𝒪est[:final] ≈ 3 atol = testTol

    sim17 = test_convergence(dts, prob, KenCarp3())
    @test sim17.𝒪est[:final] ≈ 3 atol = testTol

    sim019 = test_convergence(dts, prob, CFNLIRK3())
    @test sim019.𝒪est[:final] ≈ 3 atol = testTol

    dts = (1 / 2) .^ (5:-1:1)
    sim13 = test_convergence(dts, prob, SFSDIRK8())
    @test sim13.𝒪est[:final] ≈ 4 atol = testTol

    dts = (1 / 2) .^ (5:-1:1)
    sim14 = test_convergence(dts, prob, SFSDIRK7())
    @test sim14.𝒪est[:final] ≈ 4 atol = testTol

    dts = (1 / 2) .^ (8:-1:1)
    sim15 = test_convergence(dts, prob, SFSDIRK6())
    @test sim15.𝒪est[:final] ≈ 4 atol = testTol

    dts = (1 / 2) .^ (6:-1:1)
    sim16 = test_convergence(dts, prob, SFSDIRK5())
    @test sim16.𝒪est[:final] ≈ 4 atol = testTol

    dts = 1 .// 2 .^ (7:-1:4)
    sim17 = test_convergence(dts, prob, SFSDIRK4())
    @test sim17.𝒪est[:final] ≈ 4 atol = testTol

    sim18 = test_convergence(dts, prob, Cash4())
    @test sim18.𝒪est[:final] ≈ 4 atol = testTol

    sim19 = test_convergence(dts, prob, Hairer4())
    @test sim19.𝒪est[:final] ≈ 4 atol = testTol

    sim110 = test_convergence(dts, prob, Hairer42())
    @test sim110.𝒪est[:final] ≈ 4 atol = testTol

    sim111 = test_convergence(dts, prob, Kvaerno4())
    @test sim111.𝒪est[:final] ≈ 4 atol = testTol

    sim112 = test_convergence(dts, prob, KenCarp4())
    @test sim112.𝒪est[:final] ≈ 4 atol = testTol

    sim113 = test_convergence(dts, prob, Kvaerno5())
    @test sim113.𝒪est[:final] ≈ 5 atol = testTol

    sim114 = test_convergence(dts, prob, KenCarp5())
    @test sim114.𝒪est[:final] ≈ 5 atol = testTol

    sim115 = test_convergence(dts, prob, KenCarp5(nlsolve = NLFunctional()))
    @test_broken sim115.𝒪est[:final] ≈ 5 atol = testTol

    sim116 = test_convergence(dts, prob, ESDIRK54I8L2SA())
    @test sim116.𝒪est[:final] ≈ 5 atol = testTol

    sim117 = test_convergence(dts, prob, KenCarp47())
    @test sim117.𝒪est[:final] ≈ 4 atol = testTol

    sim118 = test_convergence(dts, prob, KenCarp58())
    @test sim118.𝒪est[:final] ≈ 5 atol = testTol

    sim118b = test_convergence(dts, prob, ESDIRK325L2SA())
    @test sim118b.𝒪est[:final] ≈ 3 atol = testTol

    sim119 = test_convergence(dts, prob, ESDIRK436L2SA2())
    @test sim119.𝒪est[:final] ≈ 4 atol = testTol

    sim120 = test_convergence(dts, prob, ESDIRK437L2SA())
    @test sim120.𝒪est[:final] ≈ 4 atol = testTol

    sim121 = test_convergence(dts, prob, ESDIRK547L2SA2())
    @test 5 - testTol <= sim121.𝒪est[:final] <= 6

    dts = (1 / 2) .^ (5:-1:1)
    sim122 = test_convergence(dts, prob, ESDIRK659L2SA())
    @test sim122.𝒪est[:final] ≈ 6 atol = testTol
end

@testset "ARS343 SplitODEProblem" begin
    dts = 1 .// 2 .^ (8:-1:4)

    # OOP: regression test for #3623 (BoundsError at index [0]) + order check
    f1_oop = (u, p, t) -> -u
    f2_oop = (u, p, t) -> 2u
    ff_oop = SplitFunction(f1_oop, f2_oop; analytic = (u0, p, t) -> exp(t) * u0)
    prob_oop = SplitODEProblem(ff_oop, 1.0, (0.0, 1.0))
    sim_oop = test_convergence(dts, prob_oop, ARS343())
    @test sim_oop.𝒪est[:l∞] ≈ 3 atol = testTol

    # IIP: same problem, in-place
    f1_iip! = (du, u, p, t) -> (du .= -u)
    f2_iip! = (du, u, p, t) -> (du .= 2u)
    ff_iip = SplitFunction(f1_iip!, f2_iip!; analytic = (u0, p, t) -> exp(t) .* u0)
    prob_iip = SplitODEProblem(ff_iip, [1.0, 0.5], (0.0, 1.0))
    sim_iip = test_convergence(dts, prob_iip, ARS343())
    @test sim_iip.𝒪est[:l∞] ≈ 3 atol = testTol
end

@testset "IMEX-SSP family SplitODEProblem" begin
    dts = 1 .// 2 .^ (10:-1:6)
    f1_oop = (u, p, t) -> -u
    f2_oop = (u, p, t) -> 2u
    ff_oop = SplitFunction(f1_oop, f2_oop; analytic = (u0, p, t) -> exp(t) * u0)
    prob_oop = SplitODEProblem(ff_oop, 1.0, (0.0, 1.0))
    f1_iip! = (du, u, p, t) -> (du .= -u)
    f2_iip! = (du, u, p, t) -> (du .= 2u)
    ff_iip = SplitFunction(f1_iip!, f2_iip!; analytic = (u0, p, t) -> exp(t) .* u0)
    prob_iip = SplitODEProblem(ff_iip, [1.0, 0.5], (0.0, 1.0))
    forced = (u0, p, t) -> (cos(t) + sin(t)) / 2 .+ (u0 .- 1 / 2) .* exp(-t)
    ff_forced_oop = SplitFunction(f1_oop, (u, p, t) -> cos(t); analytic = forced)
    prob_forced_oop = SplitODEProblem(ff_forced_oop, 1.0, (0.0, 1.0))
    ff_forced_iip = SplitFunction(f1_iip!, (du, u, p, t) -> (du .= cos(t)); analytic = forced)
    prob_forced_iip = SplitODEProblem(ff_forced_iip, [1.0, 0.5], (0.0, 1.0))
    for (alg, expected) in (
            (IMEXSSP222(), 2), (IMEXSSP2322(), 2),
            (IMEXSSP3332(), 2), (IMEXSSP3433(), 3),
        )
        sim_oop = test_convergence(dts, prob_oop, alg)
        @test sim_oop.𝒪est[:l∞] ≈ expected atol = testTol
        sim_iip = test_convergence(dts, prob_iip, alg)
        @test sim_iip.𝒪est[:l∞] ≈ expected atol = testTol
        sim_forced_oop = test_convergence(dts, prob_forced_oop, alg)
        @test sim_forced_oop.𝒪est[:l∞] ≈ expected atol = testTol
        sim_forced_iip = test_convergence(dts, prob_forced_iip, alg)
        @test sim_forced_iip.𝒪est[:l∞] ≈ expected atol = testTol
    end
end

@testset "BHR553 SplitODEProblem" begin
    # BHR(5,5,3)* — Boscarino-Russo 2009. Uses a coarser dt range than the
    # IMEX-SSP family because BHR's pre-asymptotic regime extends to ~1/16.
    dts = 1 .// 2 .^ (6:-1:2)
    f1_oop = (u, p, t) -> -u
    f2_oop = (u, p, t) -> 2u
    ff_oop = SplitFunction(f1_oop, f2_oop; analytic = (u0, p, t) -> exp(t) * u0)
    prob_oop = SplitODEProblem(ff_oop, 1.0, (0.0, 1.0))
    f1_iip! = (du, u, p, t) -> (du .= -u)
    f2_iip! = (du, u, p, t) -> (du .= 2u)
    ff_iip = SplitFunction(f1_iip!, f2_iip!; analytic = (u0, p, t) -> exp(t) .* u0)
    prob_iip = SplitODEProblem(ff_iip, [1.0, 0.5], (0.0, 1.0))
    sim_oop = test_convergence(dts, prob_oop, BHR553())
    @test sim_oop.𝒪est[:l∞] ≈ 3 atol = 0.3
    sim_iip = test_convergence(dts, prob_iip, BHR553())
    @test sim_iip.𝒪est[:l∞] ≈ 3 atol = 0.3
end

@testset "ARS222/ARS232/ARS443 SplitODEProblem" begin
    dts = 1 .// 2 .^ (8:-1:4)
    f1_oop = (u, p, t) -> -u
    f2_oop = (u, p, t) -> 2u
    ff_oop = SplitFunction(f1_oop, f2_oop; analytic = (u0, p, t) -> exp(t) * u0)
    prob_oop = SplitODEProblem(ff_oop, 1.0, (0.0, 1.0))
    f1_iip! = (du, u, p, t) -> (du .= -u)
    f2_iip! = (du, u, p, t) -> (du .= 2u)
    ff_iip = SplitFunction(f1_iip!, f2_iip!; analytic = (u0, p, t) -> exp(t) .* u0)
    prob_iip = SplitODEProblem(ff_iip, [1.0, 0.5], (0.0, 1.0))
    for (alg, expected) in ((ARS222(), 2), (ARS232(), 2), (ARS443(), 3))
        sim_oop = test_convergence(dts, prob_oop, alg)
        @test sim_oop.𝒪est[:l∞] ≈ expected atol = testTol
        sim_iip = test_convergence(dts, prob_iip, alg)
        @test sim_iip.𝒪est[:l∞] ≈ expected atol = testTol
    end

    # ARS232 and ARS343 have one more explicit stage than implicit, so they do not end on the last stage.
    ε = 1.0e-10
    relax! = (du, u, p, t) -> (du[1] = 0; du[2] = (u[1] - u[2]) / ε; nothing)
    rotate! = (du, u, p, t) -> (du[1] = -u[2]; du[2] = u[1]; nothing)
    stiff_prob = SplitODEProblem(relax!, rotate!, [1.0, 1.0], (0.0, 0.1))
    for alg in (ARS222(), ARS443())
        u = solve(stiff_prob, alg; dt = 0.1, adaptive = false).u[end]
        @test abs(u[2] - u[1]) < 100ε
    end
end

# Regression test: Kvaerno3/4/5 with SplitODEProblem must integrate the full RHS (f1+f2),
# not just f1. These are non-IMEX (issplit=false) methods, so f.f2 must flow through
# fsalfirst rather than being split off into the explicit ks arrays (which have Ae=be=0).
# f = f1 + f2 = -u + 2u = u  =>  exact solution u(t) = exp(t) * u0
@testset "Kvaerno SplitODEProblem" begin
    dts = 1 .// 2 .^ (8:-1:4)

    f1_oop = (u, p, t) -> -u
    f2_oop = (u, p, t) -> 2u
    ff_oop = SplitFunction(f1_oop, f2_oop; analytic = (u0, p, t) -> exp(t) * u0)
    prob_oop = SplitODEProblem(ff_oop, 1.0, (0.0, 1.0))

    f1_iip! = (du, u, p, t) -> (du .= -u)
    f2_iip! = (du, u, p, t) -> (du .= 2u)
    ff_iip = SplitFunction(f1_iip!, f2_iip!; analytic = (u0, p, t) -> exp(t) .* u0)
    prob_iip = SplitODEProblem(ff_iip, [1.0, 0.5], (0.0, 1.0))

    sim_oop = test_convergence(dts, prob_oop, Kvaerno4())
    @test sim_oop.𝒪est[:l∞] ≈ 4 atol = testTol

    sim_iip = test_convergence(dts, prob_iip, Kvaerno4())
    @test sim_iip.𝒪est[:l∞] ≈ 4 atol = testTol
end

# Regression test: Kvaerno3/4/5 must evaluate stage 2 at c₂ = 2γ (= Ai[2,1] + Ai[2,2]),
# otherwise they lose order on non-autonomous problems (they are unaffected on autonomous ones).
# u' = -u + cos(t) + sin(t)  =>  u(t) = sin(t) + exp(-t) * u0
@testset "Kvaerno non-autonomous convergence" begin
    f_oop = ODEFunction(
        (u, p, t) -> -u .+ (cos(t) + sin(t));
        analytic = (u0, p, t) -> sin(t) .+ exp(-t) .* u0
    )
    f_iip = ODEFunction(
        (du, u, p, t) -> (du .= -u .+ (cos(t) + sin(t)));
        analytic = (u0, p, t) -> sin(t) .+ exp(-t) .* u0
    )
    prob_oop = ODEProblem(f_oop, [1.0, 0.5], (0.0, 1.0))
    prob_iip = ODEProblem(f_iip, [1.0, 0.5], (0.0, 1.0))
    for (alg, order, dts) in (
            (Kvaerno3(), 3, 1 .// 2 .^ (8:-1:4)),
            (Kvaerno4(), 4, 1 .// 2 .^ (7:-1:3)),
            (Kvaerno5(), 5, 1 .// 2 .^ (6:-1:3)),
        )
        @testset "$(nameof(typeof(alg)))" begin
            sim = test_convergence(dts, prob_oop, alg)
            @test sim.𝒪est[:l∞] ≈ order atol = testTol
            sim = test_convergence(dts, prob_iip, alg)
            @test sim.𝒪est[:l∞] ≈ order atol = testTol
        end
    end
end

@testset "IMEX methods without an embedded pair are not adaptive" begin
    f1 = (u, p, t) -> -u
    f2 = (u, p, t) -> 0.1 * u
    prob = SplitODEProblem(f1, f2, 1.0, (0.0, 1.0))
    for alg in (
            ARS222(), ARS232(), ARS343(), ARS443(),
            IMEXSSP222(), IMEXSSP2322(), IMEXSSP3332(), IMEXSSP3433(), BHR553(),
        )
        @test !OrdinaryDiffEqCore.isadaptive(alg)
        @test_throws ArgumentError solve(prob, alg)
        @test solve(prob, alg; dt = 0.1).retcode == ReturnCode.Success
    end
end

@testset "ImplicitEuler step size control matches its O(dt^2) error estimate (#4808)" begin
    alg = ImplicitEuler()
    @test OrdinaryDiffEqCore.alg_adaptive_order(alg) == 1
    # Exact: u1(t) = 1 / (1 - t), u2(t) = t; O(dt^2) error estimate gives dt ~ sqrt(tol) and relerr(u1) ~ 16 * sqrt(tol).
    f! = (du, u, p, t) -> (du[1] = u[1]^2; du[2] = 1.0; nothing)
    prob = ODEProblem(f!, [1.0, 0.0], (0.0, 0.9))
    tols = (1.0e-4, 1.0e-6, 1.0e-8)
    u1_rel_errs = Float64[]
    sol_tight = nothing
    for tol in tols
        sol = solve(prob, alg; reltol = tol, abstol = tol)
        @test sol.retcode == ReturnCode.Success
        u1_rel = maximum(
            abs(u[1] - 1.0 / (1.0 - t)) / (1.0 / (1.0 - t))
                for (t, u) in zip(sol.t, sol.u)
        )
        u2_abs = maximum(abs(u[2] - t) for (t, u) in zip(sol.t, sol.u))
        @test u1_rel < 25 * sqrt(tol)
        @test u2_abs < 100 * tol
        push!(u1_rel_errs, u1_rel)
        sol_tight = sol
    end
    for k in 1:(length(tols) - 1)
        rate = log(u1_rel_errs[k] / u1_rel_errs[k + 1]) / log(tols[k] / tols[k + 1])
        @test rate ≈ 0.5 atol = 0.1
    end
    @test sol_tight.stats.nreject < sol_tight.stats.naccept / 100
end

@testset "ImplicitEuler backward-Euler defect" begin
    stiffness(p, t) = p[1] + p[2] * sin(0.8 * t)
    function stiff_tracking!(du, u, p, t)
        du[1] = -stiffness(p, t) * (u[1] - cos(t)) - sin(t)
        du[2] = u[1] - u[2]
        return nothing
    end
    stiff_tracking(u, p, t) = (du = similar(u); stiff_tracking!(du, u, p, t); du)

    rhs_forms = (iip = stiff_tracking!, oop = stiff_tracking)
    mass_matrices = (identity = I, singular = Diagonal([1.0, 0.0]))
    algs = (
        default = ImplicitEuler(), NLNewton = ImplicitEuler(nlsolve = NLNewton()),
        NonlinearSolveAlg = ImplicitEuler(nlsolve = NonlinearSolveAlg()),
    )
    @testset "$alg_name, $form, $matrix_name, p = $p, tol = $tol" for (alg_name, alg) in pairs(algs),
            (form, rhs) in pairs(rhs_forms), (matrix_name, mass_matrix) in pairs(mass_matrices),
            (p, tol) in (((100.0, 0.0), 1.0e-3), ((30.0, 0.0), 1.0e-2), ((100.0, 90.0), 1.0e-4))

        f = ODEFunction{form === :iip}(rhs; mass_matrix)
        prob = ODEProblem(f, [1.0, 1.0], (0.0, 20.0), p)
        sol = solve(prob, alg; reltol = tol, abstol = tol, save_everystep = true)
        @test sol.retcode == ReturnCode.Success
        @test length(sol.t) == sol.stats.naccept + 1

        worst_defect = maximum(2:length(sol.t)) do i
            t = sol.t[i]
            h = t - sol.t[i - 1]
            u, uprev = sol.u[i], sol.u[i - 1]
            q = stiffness(p, t)
            x = (uprev[1] + h * (q * cos(t) - sin(t))) / (1 + q * h)
            y = mass_matrix === I ? (uprev[2] + h * x) / (1 + h) : x
            scale = @. tol + tol * max(abs(uprev), abs(u))
            return sqrt(sum(abs2, (u .- (x, y)) ./ scale) / length(u))
        end
        @test worst_defect <= 1.0
    end
end

@testset "ImplicitEuler accepts a first iterate from an always_new W" begin
    tracking(u, p, t) = -100 .* (u .- cos(t)) .- sin(t)
    tracking!(du, u, p, t) = (du .= -100 .* (u .- cos(t)) .- sin(t); nothing)
    alg = ImplicitEuler(nlsolve = NLNewton(always_new = true))
    iip, oop = map((true, false), (tracking!, tracking)) do inplace, f
        solve(ODEProblem{inplace}(f, [1.0], (0.0, 20.0)), alg; abstol = 1.0e-3, reltol = 1.0e-3)
    end
    @test iip.retcode == ReturnCode.Success
    @test iip.stats.naccept == oop.stats.naccept
    @test iip.stats.nw == oop.stats.nw
end

@testset "ImplicitEuler reuses the Newton matrix on a dense affine problem" begin
    n = 384
    slow_rate, fast_rate = 0.5, 100.0
    jacobian = fill((fast_rate - slow_rate) / n, n, n) - fast_rate * I
    function rhs!(du, u, p, t)
        mul!(du, jacobian, u)
        du .+= slow_rate
        return nothing
    end
    jac!(J, u, p, t) = copyto!(J, jacobian)

    u0 = [fill(3.0, n ÷ 2); fill(1.0, n ÷ 2)]
    prob = ODEProblem(ODEFunction(rhs!; jac = jac!), u0, (0.0, 1.0))
    tol = 1.0e-5
    sol = solve(
        prob, ImplicitEuler();
        controller = OrdinaryDiffEqCore.PIController(7 // 20, 1 // 5),
        abstol = tol, reltol = tol
    )
    @test sol.retcode == ReturnCode.Success
    @test length(sol.t) == sol.stats.naccept + 1

    worst_defect = maximum(2:length(sol.t)) do i
        h = sol.t[i] - sol.t[i - 1]
        u, uprev = sol.u[i], sol.u[i - 1]
        # The displacement from the equilibrium u = 1 splits into the mean and zero-sum modes.
        slow = sum(uprev) / n - 1
        exact = @. 1 + slow / (1 + h * slow_rate) + (uprev - 1 - slow) / (1 + h * fast_rate)
        scale = @. tol + tol * max(abs(uprev), abs(u))
        return sqrt(sum(abs2, (u .- exact) ./ scale) / n)
    end
    @test worst_defect <= 1.0
    @test 2 * sol.stats.nw < sol.stats.naccept
end
