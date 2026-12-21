# Fetch packages.
using DiffEqDevTools, NonlinearSolve, Plots, Test

ENV["GKSwstype"] = "100"

let
    # Prepares NonlinearProblem.
    f(u, p) = 3u .^ 3 .+ 2u .^ 2 .+ u + .-p
    u0 = [1.0, 6.0]
    p = [1.0, 3.0]
    static_prob = NonlinearProblem(f, u0, p)
    real_sol = solve(static_prob, NewtonRaphson(), reltol = 1.0e-15, abstol = 1.0e-15)

    # Sets WP input.
    abstols = 1.0 ./ 10.0 .^ (8:12)
    reltols = 1.0 ./ 10.0 .^ (8:12)
    setups = [
        Dict(:alg => NewtonRaphson())
        Dict(:alg => TrustRegion())
    ]
    solnames = ["NewtonRaphson"; "TrustRegion"]

    # Makes WP-diagram
    wp = WorkPrecisionSet(
        static_prob, abstols, reltols, setups; names = solnames,
        numruns = 100, appxsol = real_sol, error_estimate = :l2
    )

    # Checks that all errors are small (they definitely should be).
    @test all(vcat(getproperty.(getfield.(wp.wps, :errors), wp.error_estimate)...) .< 10.0e-9)
    plt = @test_nowarn plot(wp)
    @test length(plt.series_list) == 2

    # Check without appxsol.
    wp = WorkPrecisionSet(
        static_prob, abstols, reltols, setups;
        names = solnames, numruns = 100, error_estimate = :l2
    )
    @test all(vcat(getproperty.(getfield.(wp.wps, :errors), wp.error_estimate)...) .< 10.0e-9)
    plt = @test_nowarn plot(wp)
    @test length(plt.series_list) == 2

    # Check explicit error_estimates keyword is consumed without leaking to solve,
    # and computes all requested norms (:l2, :l∞, :linf) from the same difference.
    wp_ee = WorkPrecisionSet(
        static_prob, abstols, reltols, setups;
        names = solnames, numruns = 10, error_estimate = :l2, error_estimates = [:l2, :l∞, :linf]
    )
    @test available_errors(wp_ee) == [:l2, :l∞, :linf]
    for metric in available_errors(wp_ee)
        @test all(isfinite, vcat(getproperty.(getfield.(wp_ee.wps, :errors), metric)...))
        p_metric = @test_nowarn plot(wp_ee; x = metric)
        @test length(p_metric.series_list) == 2
    end
    @test all(isfinite, vcat(getfield.(wp_ee.wps, :times)...))

    # Known difference [3, 4] asserts :l2 => 5.0 and :l∞ => 4.0 for both direct and wrapped calls.
    known_ref = real_sol.u .- [3.0, 4.0]
    wp_direct = WorkPrecision(
        static_prob, NewtonRaphson(), [1.0e-12], [1.0e-12];
        numruns = 2, appxsol = known_ref, error_estimate = :l2, error_estimates = [:l2, :l∞]
    )
    @test isapprox(wp_direct.errors.l2[1], 5.0; atol = 1.0e-10)
    @test isapprox(wp_direct.errors.l∞[1], 4.0; atol = 1.0e-10)

    wps_multi = WorkPrecisionSet(
        static_prob, [1.0e-12], [1.0e-12], [Dict(:alg => NewtonRaphson())];
        names = ["NewtonRaphson"], numruns = 2, appxsol = known_ref,
        error_estimate = :l2, error_estimates = [:l2, :l∞, :linf]
    )
    @test available_errors(wps_multi) == [:l2, :l∞, :linf]
    @test isapprox(wps_multi.wps[1].errors.l2[1], 5.0; atol = 1.0e-10)
    @test isapprox(wps_multi.wps[1].errors.l∞[1], 4.0; atol = 1.0e-10)
    @test isapprox(wps_multi.wps[1].errors.linf[1], 4.0; atol = 1.0e-10)
    for metric in available_errors(wps_multi)
        @test_nowarn plot(wps_multi; x = metric)
    end

    # Unsupported norm retains error.
    @test_throws ErrorException WorkPrecision(
        static_prob, NewtonRaphson(), [1.0e-8], [1.0e-8];
        numruns = 1, error_estimate = :l2, error_estimates = [:l2, :final]
    )

    # Timeout populates all requested keys with NaN.
    wp_timeout = WorkPrecision(
        static_prob, NewtonRaphson(), [1.0e-10], [1.0e-10];
        numruns = 1, timeout = 0.0, error_estimate = :l2, error_estimates = [:l2, :l∞]
    )
    @test isnan(wp_timeout.errors.l2[1])
    @test isnan(wp_timeout.errors.l∞[1])
    @test isnan(wp_timeout.times[1])

    # NonlinearLeastSquaresProblem and IntervalNonlinearProblem support.
    fnlls(u, p) = [u[1]^2 - p[1], u[2]^2 - p[2], u[1] + u[2] - 1.0]
    nlls_prob = NonlinearLeastSquaresProblem(fnlls, [1.0, 1.0], [1.0, 2.0])
    wp_nlls = WorkPrecisionSet(
        nlls_prob, [1.0e-6, 1.0e-9], [1.0e-6, 1.0e-9],
        [Dict(:alg => TrustRegion()), Dict(:alg => LevenbergMarquardt())];
        numruns = 2, error_estimate = :l2, error_estimates = [:l2, :l∞]
    )
    @test available_errors(wp_nlls) == [:l2, :l∞]
    @test all(isfinite, wp_nlls.wps[1].errors.l2)
    @test all(isfinite, wp_nlls.wps[1].errors.l∞)

    int_prob = IntervalNonlinearProblem((u, p) -> u * sin(u) - p, (0.0, 2.0), 0.5)
    int_ref = solve(int_prob, Brent(); abstol = 1.0e-15, reltol = 1.0e-15)
    wp_int = WorkPrecisionSet(
        int_prob, [1.0e-6, 1.0e-9], [1.0e-6, 1.0e-9],
        [Dict(:alg => Brent()), Dict(:alg => Bisection())];
        numruns = 2, appxsol = int_ref, error_estimate = :l∞, error_estimates = [:l2, :l∞]
    )
    @test available_errors(wp_int) == [:l2, :l∞]
    @test all(wp_int.wps[1].errors.l2 .< 1.0e-5)
    @test all(wp_int.wps[1].errors.l∞ .< 1.0e-5)
    @test_nowarn plot(wp_int; x = :l2)
    @test_nowarn plot(wp_int; x = :l∞)
end
