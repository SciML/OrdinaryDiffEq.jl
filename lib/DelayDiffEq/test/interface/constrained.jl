using DelayDiffEq, DDEProblemLibrary
using OrdinaryDiffEqLowOrderRK
using OrdinaryDiffEqTsit5
using SciMLBase: ReturnCode
using Test

# Check that numerical solutions approximate analytical solutions,
# independent of problem structure

const alg = MethodOfSteps(BS3(); constrained = true)

# Single constant delay
@testset "single constant delay" begin
    ## Scalar function
    sol_scalar = solve(prob_dde_constant_1delay_scalar, alg; dt = 0.1)

    @test sol_scalar.errors[:l∞] < 3.0e-5
    @test sol_scalar.errors[:final] < 2.1e-5
    @test sol_scalar.errors[:l2] < 1.3e-5

    ## Out-of-place function
    sol_oop = solve(prob_dde_constant_1delay_oop, alg; dt = 0.1)

    @test sol_scalar.t ≈ sol_oop.t && sol_scalar.u ≈ sol_oop[1, :]

    ## In-place function
    sol_ip = solve(prob_dde_constant_1delay_ip, alg; dt = 0.1)

    @test sol_scalar.t ≈ sol_ip.t && sol_scalar.u ≈ sol_ip[1, :]
end

# Two constant delays
@testset "two constant delays" begin
    ## Scalar function
    sol_scalar = solve(prob_dde_constant_2delays_scalar, alg; dt = 0.1)

    @test sol_scalar.errors[:l∞] < 4.1e-6
    @test sol_scalar.errors[:final] < 1.5e-6
    @test sol_scalar.errors[:l2] < 2.3e-6

    ## Out-of-place function
    sol_oop = solve(prob_dde_constant_2delays_oop, alg; dt = 0.1)

    @test sol_scalar.t ≈ sol_oop.t && sol_scalar.u ≈ sol_oop[1, :]

    ## In-place function
    sol_ip = solve(prob_dde_constant_2delays_ip, alg; dt = 0.1)

    @test sol_scalar.t ≈ sol_ip.t && sol_scalar.u ≈ sol_ip[1, :]
end

# No constant lags
@testset "no constant lags" begin
    lag(u, p, t) = 1 + 0.1 * abs(u)
    f(u, h, p, t) = -h(p, t - lag(u, p, t))
    h(p, t) = 1.0
    @testset "$name" for (name, prob) in (
            ("dependent lags", DDEProblem(f, 1.0, h, (0.0, 20.0); dependent_lags = (lag,))),
            ("no lags", DDEProblem(f, 1.0, h, (0.0, 20.0))),
        )
        sol = solve(prob, alg)
        sol_unconstrained = solve(prob, MethodOfSteps(BS3()))

        @test sol.retcode == ReturnCode.Success
        @test sol.t ≈ sol_unconstrained.t && sol.u ≈ sol_unconstrained.u
    end
end

# Fixed steps longer than the lag
@testset "fixed steps" begin
    sol = solve(prob_dde_constant_1delay_scalar, alg; adaptive = false, dt = 1.5)

    @test maximum(diff(sol.t)) ≈ 1
    @test sol.stats.nfpiter == 0

    # without `dt`, fixed steps would run from one tstop to the next
    sol = solve(prob_dde_constant_1delay_scalar, alg; adaptive = false)

    @test maximum(diff(sol.t)) ≈ 1
    @test sol.stats.nfpiter == 0

    # a user `dtmax` does not limit fixed steps
    sol = solve(prob_dde_constant_1delay_scalar, alg; adaptive = false, dt = 0.5, dtmax = 0.2)

    @test maximum(diff(sol.t)) ≈ 0.5
end

# Time spans that end at zero
@testset "tspan ending at zero" begin
    @testset "tdir = $tdir" for tdir in (1, -1)
        prob = DDEProblem(
            (u, h, p, t) -> -h(p, t - tdir * 0.1), 1.0, (p, t) -> 1.0, (-tdir * 1.0, 0.0);
            constant_lags = [tdir * 0.1]
        )
        sol = solve(prob, MethodOfSteps(DP5(); constrained = true))

        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 0
    end
end

@testset "rounded tstop distance" begin
    @testset "tdir = $tdir" for tdir in (1, -1)
        e = eps(1.0)
        endpoint = tdir * e / 4
        prob = DDEProblem(
            (u, h, p, t) -> tdir * h(p, t - 2 * tdir), 1.0, (p, t) -> 1.0,
            (-tdir * 1.0, endpoint); constant_lags = [2 * tdir]
        )
        sol = solve(
            prob, MethodOfSteps(Tsit5(); constrained = true);
            adaptive = false, dt = tdir * (1 - 100 * e)
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == endpoint
        @test maximum(abs(sol(t) - (2 + tdir * t)) for t in range(-tdir * 1.0, endpoint; length = 5)) <= 104 * e
    end
end

@testset "tstop just beyond the lag" begin
    @testset "t0 = $t0, tdir = $tdir, dt = $dt" for (t0, lag) in (
                (1.0f0, 2.0f0^-14), (2.0^30, 2.0^-13),
            ),
            tdir in (1, -1), dt in (nothing, 2 * tdir * lag)

        tf = t0 + tdir * (lag + 50 * eps(t0))
        exact(t) = 1 + tdir * (t - t0) / lag
        f(u, h, p, t) = tdir * (1 + (h(p, t - tdir * lag) - exact(t - tdir * lag)) / 128) / lag
        # a smooth start leaves `tf` as the only tstop
        prob = DDEProblem(
            f, one(t0), (p, t) -> exact(t), (t0, tf);
            constant_lags = [tdir * lag], order_discontinuity_t0 = 6
        )
        kwargs = dt === nothing ? (;) : (; dt)
        sol = solve(prob, MethodOfSteps(Tsit5(); constrained = true); adaptive = false, kwargs...)

        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == tf
        @test all(tdir * b <= tdir * (a + tdir * lag) for (a, b) in zip(sol.t, sol.t[2:end]))
        @test sol.u[end] ≈ exact(tf)
    end
end

@testset "decimal lag fixed steps" begin
    @testset "t0 = $t0, tdir = $tdir, span = $span, dt = $dt" for (t0, lag) in (
                (2.0^30, 1.0e-4), (1.0f0, 1.0f-4),
            ),
            tdir in (1, -1), span in (1.1, 20), dt in (nothing, 2 * tdir * lag)

        tf = typeof(t0)(t0 + tdir * span * lag)
        exact(t) = 1 + Float64(tdir * (t - t0)) / lag
        function f(u, h, p, t)
            # Match the interpolation precision to the state precision.
            delayed_t = Float64(t - tdir * lag)
            return tdir * (1 + (h(p, delayed_t) - exact(delayed_t)) / 128) / lag
        end
        prob = DDEProblem(
            f, 1.0, (p, t) -> exact(t), (t0, tf);
            constant_lags = [tdir * lag], order_discontinuity_t0 = 6
        )
        kwargs = dt === nothing ? (;) : (; dt)
        method = MethodOfSteps(Tsit5(); constrained = true)

        @testset "step! = $use_step" for use_step in (false, true)
            integ = init(prob, method; adaptive = false, advance_to_tstop = use_step, kwargs...)
            if use_step
                step!(integ)
                @test integ.t == tf
            end
            sol = solve!(integ)

            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test all(tdir * b <= tdir * (a + tdir * lag) for (a, b) in zip(sol.t, sol.t[2:end]))
            @test maximum(abs.(sol.u .- exact.(sol.t))) <= 1.0e-8
        end
    end
end

@testset "fixed step smaller than the lag near a tstop" begin
    t0 = 2.0^30
    dt = 4 * eps(t0)
    tf = t0 + 16 * dt
    prob = DDEProblem(
        (u, h, p, t) -> -u / dt, 1.0, (p, t) -> 1.0, (t0, tf);
        constant_lags = [1.0], order_discontinuity_t0 = 6
    )
    sol = solve(prob, MethodOfSteps(Tsit5(); constrained = true); adaptive = false, dt)

    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == tf
    @test maximum(diff(sol.t)) <= dt
    @test sol.u[end] ≈ exp(-16) rtol = 0.02
end
