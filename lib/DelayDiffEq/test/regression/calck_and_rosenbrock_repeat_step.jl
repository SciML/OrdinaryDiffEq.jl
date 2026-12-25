using Test, DelayDiffEq
using OrdinaryDiffEqCore: CompositeAlgorithm
using OrdinaryDiffEqLowOrderRK: DP5
using OrdinaryDiffEqRosenbrock: Rodas4, Rodas5P, Rosenbrock23
using OrdinaryDiffEqSDIRK: ImplicitEuler, SDIRK2
using SciMLBase: ReturnCode

@testset "MethodOfSteps always maintains dense history (calck)" begin
    function f_oreg!(du, u, h, p, t)
        k1, k2, k3, k4, f, A, B, τ = p
        y2d = h(p, t - τ; idxs = 2)
        du[1] = k1 * A * u[2] - k2 * u[1] * y2d + k3 * B * u[1] - 2 * k4 * u[1]^2
        du[2] = -k1 * A * u[2] - k2 * u[1] * y2d + f * k3 * B * u[1]
        return nothing
    end
    h_oreg(p, t; idxs = nothing) = idxs === nothing ? [1.0e-10, 1.0e-5] : (idxs == 1 ? 1.0e-10 : 1.0e-5)
    prob_oreg = DDEProblem(
        f_oreg!, h_oreg, (0.0, 100.5), (1.34, 1.6e9, 8000.0, 4.0e7, 1.0, 0.06, 0.06, 0.15);
        constant_lags = [0.15]
    )

    ref_r = solve(
        prob_oreg, MethodOfSteps(Rodas5P());
        abstol = 1.0e-15, reltol = 1.0e-6, save_everystep = false, calck = true, maxiters = 50_000
    )
    @test ref_r.retcode == ReturnCode.Success
    for kwargs in (
            (; save_everystep = false),
            (; save_everystep = false, calck = false),
            (; saveat = 0.0:10.0:100.0),
        )
        sol = solve(
            prob_oreg, MethodOfSteps(Rodas5P());
            abstol = 1.0e-15, reltol = 1.0e-6, maxiters = 50_000, kwargs...
        )
        @test sol.retcode == ReturnCode.Success
        @test !sol.dense
        @test length(sol.k) <= 1
        @test sol.stats.naccept == ref_r.stats.naccept
        @test sol.stats.nreject == ref_r.stats.nreject
        @test sol.stats.nf == ref_r.stats.nf
        @test sol.stats.njacs == ref_r.stats.njacs
    end

    function f_mg!(du, u, h, p, t)
        β, n, γ, τ = p
        hist = h(p, t - τ; idxs = 1)
        du[1] = β * hist / (1 + hist^n) - γ * u[1]
        return nothing
    end
    prob_mg = DDEProblem(
        f_mg!, [0.5], (p, t; idxs = nothing) -> idxs === nothing ? [0.5] : 0.5,
        (0.0, 100.0), (0.2, 10, 0.1, 20.0); constant_lags = [20.0]
    )
    ref_dp = solve(
        prob_mg, MethodOfSteps(DP5());
        abstol = 1.0e-10, reltol = 1.0e-8, save_everystep = false, calck = true
    )
    @test ref_dp.retcode == ReturnCode.Success
    for kwargs in (
            (; save_everystep = false),
            (; save_everystep = false, calck = false),
            (; saveat = 0.0:10.0:100.0),
        )
        sol = solve(
            prob_mg, MethodOfSteps(DP5());
            abstol = 1.0e-10, reltol = 1.0e-8, kwargs...
        )
        @test sol.retcode == ReturnCode.Success
        @test !sol.dense
        @test length(sol.k) <= 1
        @test sol.stats.naccept == ref_dp.stats.naccept
        @test sol.stats.nreject == ref_dp.stats.nreject
        @test sol.stats.nf == ref_dp.stats.nf
        @test sol.u[end] ≈ ref_dp.u[end] rtol = 1.0e-12 atol = 1.0e-12
    end
end

@testset "Fixed-point repeat_step policy: reuse for Rosenbrock/non-Newton, refresh for Newton" begin
    function f_rob!(du, u, h, p, t)
        a, b, c, τ = p
        y2d = h(p, t - τ; idxs = 2)
        du[1] = -a * u[1] + b * y2d * u[3]
        du[2] = a * u[1] - b * y2d * u[3] - c * u[2]^2
        du[3] = c * u[2]^2
        return nothing
    end
    h_rob(p, t; idxs = nothing) = idxs === nothing ? [1.0, 0.0, 0.0] : (idxs == 1 ? 1.0 : 0.0)
    prob_rob = DDEProblem(
        f_rob!, h_rob, (0.0, 1.0), (0.04, 1.0e4, 3.0e7, 0.01);
        constant_lags = [0.01], dt = 1.0e-6
    )

    # Policy check on standalone and composite algorithms.
    for (alg, expected) in (
            (DP5(), true),
            (Rosenbrock23(), true),
            (Rodas4(), true),
            (Rodas5P(), true),
            (ImplicitEuler(), false),
            (SDIRK2(), false),
        )
        ig = init(prob_rob, MethodOfSteps(alg); abstol = [1.0e-12, 1.0e-18, 1.0e-12], reltol = 1.0e-6)
        @test DelayDiffEq._fp_repeat_step(ig) == expected
    end

    comp = CompositeAlgorithm((DP5(), Rodas5P(), SDIRK2()), _ -> 1)
    ig_comp = init(prob_rob, MethodOfSteps(comp); abstol = [1.0e-12, 1.0e-18, 1.0e-12], reltol = 1.0e-6)
    ig_comp.cache.current = 1
    @test DelayDiffEq._fp_repeat_step(ig_comp)
    ig_comp.cache.current = 2
    @test DelayDiffEq._fp_repeat_step(ig_comp)
    ig_comp.cache.current = 3
    @test !DelayDiffEq._fp_repeat_step(ig_comp)

    # Rosenbrock methods must not recompute J/W on every fixed-point iteration.
    for alg in (Rodas4(), Rodas5P())
        sol = solve(
            prob_rob, MethodOfSteps(alg);
            abstol = [1.0e-12, 1.0e-18, 1.0e-12], reltol = 1.0e-6,
            save_everystep = false, maxiters = 50_000
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.stats.njacs <= sol.stats.naccept + sol.stats.nreject + 1
    end

    # Newton solvers still refresh stale Jacobians and converge on Robertson.
    calls = Ref(0)
    function f_rob_budget!(du, u, h, p, t)
        calls[] += 1
        calls[] <= 100_000 || error("Newton solver exceeded RHS evaluation budget")
        return f_rob!(du, u, h, p, t)
    end
    prob_rob_budget = DDEProblem(
        f_rob_budget!, h_rob, (0.0, 1.0), (0.04, 1.0e4, 3.0e7, 0.01);
        constant_lags = [0.01], dt = 1.0e-6
    )
    sol_sdirk = solve(
        prob_rob_budget, MethodOfSteps(SDIRK2());
        abstol = 1.0e-4, reltol = 0.1, save_everystep = false, maxiters = 1000
    )
    @test sol_sdirk.retcode == ReturnCode.Success
    @test sol_sdirk.t[end] == 1.0
    @test sum(sol_sdirk.u[end]) ≈ 1.0 atol = 1.0e-12
end
