using OrdinaryDiffEq, DiffEqDevTools, Test
using OrdinaryDiffEqLowOrderRK: Euler, BS3, DP5, RK4
using OrdinaryDiffEqTsit5: Tsit5
using OrdinaryDiffEqRosenbrock: Rosenbrock23
using OrdinaryDiffEqSDIRK: TRBDF2
using DiffEqDevTools: _default_name
using ODEProblemLibrary: prob_ode_linear

prob = prob_ode_linear
abstols = 1 ./ 10 .^ (3:6)
reltols = 1 ./ 10 .^ (3:6)

setups = [
    Dict{Symbol, Any}(:alg => RK4(), :tags => [:rk, :fourth_order]),
    Dict{Symbol, Any}(:alg => DP5(), :tags => [:rk, :fifth_order]),
    Dict{Symbol, Any}(:alg => Tsit5(), :tags => [:rk, :fifth_order]),
    Dict{Symbol, Any}(:alg => BS3(), :tags => [:rk, :third_order]),
    Dict{Symbol, Any}(:alg => Euler(), :tags => [:euler, :first_order, :reference]),
]
wp_set = WorkPrecisionSet(prob, abstols, reltols, setups; dt = 1 / 2^4, numruns = 2)

@testset "wp_area" begin
    @test all(isfinite, wp_area.(wp_set.wps))

    # A curve with fewer than two usable points has no area to integrate.
    lonely = deepcopy(wp_set[1])
    lonely.times = [NaN; fill(NaN, length(lonely.times) - 2); 1.0]
    @test wp_area(lonely) == Inf
end

@testset "best_by_tag" begin
    @test length(best_by_tag(wp_set, :rk; n = 2)) == 2
    @test best_by_tag(wp_set, :euler).names == ["Euler"]
    @test length(@test_logs (:warn,) best_by_tag(wp_set, :nonexistent)) == 0
    @test_throws ArgumentError best_by_tag(wp_set, :rk; metric = :unknown)

    # `n` truncates one ranking rather than re-ranking each time
    @test best_by_tag(wp_set, :rk; n = 2).names == best_by_tag(wp_set, :rk; n = 4).names[1:2]

    # Ranking prefers the method that produced usable results at every tolerance.
    crippled = deepcopy(wp_set)
    crippled.wps[2].times = [crippled.wps[2].times[1]; fill(NaN, length(abstols) - 1)]
    @test "DP5" ∉ best_by_tag(crippled, :rk; n = 3).names
end

@testset "best_of_families" begin
    best = best_of_families(wp_set, [:rk, :euler]; n = 1)
    @test length(best) == 2
    @test "Euler" in best.names
    @test_throws ArgumentError best_of_families(wp_set, [:nonexistent])

    # A method in two families is included once
    overlapping = best_of_families(wp_set, [:rk, :fifth_order]; n = 5)
    @test length(overlapping) == 4
    @test allunique(overlapping.names)
end

@testset "autoplot" begin
    plots = autoplot(wp_set; families = [:rk, :euler])
    @test sort(collect(keys(plots))) == ["all", "best_of_families", "family_euler", "family_rk"]
    @test length(plots["family_rk"]) == 4
    @test length(plots["family_euler"]) == 1
    @test plots["all"] === wp_set
    @test length(plots["best_of_families"]) == 3  # best 2 of :rk, and the lone :euler

    @testset "reference methods join every family" begin
        plots = autoplot(wp_set; families = [:rk], reference_tags = :reference)
        @test plots["family_rk"].names == ["RK4", "DP5", "Tsit5", "BS3", "Euler"]
        @test "Euler" in plots["best_of_families"].names
    end

    @testset "auto-detected families" begin
        @test DiffEqDevTools.SciMLBenchmarkTools._auto_detect_families(wp_set) == [:explicit_rk, :rk]
        uniform = filter_by_tags(wp_set, :rk)
        @test DiffEqDevTools.SciMLBenchmarkTools._auto_detect_families(uniform) == [:explicit_rk, :rk]
        @test haskey(autoplot(wp_set), "family_explicit_rk")
        @test haskey(autoplot(wp_set), "family_rk")
        @test !haskey(autoplot(wp_set), "family_fifth_order")
        @test !haskey(autoplot(wp_set), "family_reference")
    end

    @testset "families with no entries are skipped" begin
        plots = autoplot(wp_set; families = [:rk, :nonexistent])
        @test !haskey(plots, "family_nonexistent")
    end

    @testset "error_estimate selection across multi-error sets" begin
        multi_set = WorkPrecisionSet(
            prob, abstols, reltols, setups; dt = 1 / 2^4, numruns = 2,
            error_estimates = [:final, :l2, :L2]
        )
        @test isfinite(wp_area(multi_set[1]; error_estimate = :L2))
        @test_throws ArgumentError wp_area(multi_set[1]; error_estimate = :nonexistent)
        best_l2 = best_by_tag(multi_set, :rk; n = 2, error_estimate = :L2)
        @test best_l2.error_estimate == :L2
        best_fams_l2 = best_of_families(multi_set, [:rk]; n = 1, error_estimate = :L2)
        @test best_fams_l2.error_estimate == :L2
        plots_l2 = autoplot(multi_set; families = [:rk], error_estimate = :L2)
        @test plots_l2["family_rk"].error_estimate == :L2
        @test plots_l2["best_of_families"].error_estimate == :L2
        @test plots_l2["all"].error_estimate == :L2
    end
end

@testset "with_autodiff_variants" begin
    original = Dict{Symbol, Any}(:alg => Rosenbrock23(), :tags => [:rosenbrock])
    expanded = with_autodiff_variants(
        [original, Dict{Symbol, Any}(:alg => TRBDF2()), Dict{Symbol, Any}(:alg => Tsit5())];
        ad_backends = [AutoForwardDiff(), AutoFiniteDiff()]
    )

    @test DiffEqDevTools.SciMLBenchmarkTools.ad_backend_name(AutoForwardDiff()) == "ForwardDiff"

    # two implicit setups expand to three entries each, Tsit5 takes no autodiff
    @test length(expanded) == 7
    @test expanded[1][:tags] == [:rosenbrock, :autodiff_default]
    @test expanded[2][:tags] == [:rosenbrock, :autodiff_forwarddiff]
    @test expanded[2][:alg].autodiff isa AutoForwardDiff
    @test expanded[3][:alg].autodiff isa AutoFiniteDiff
    @test expanded[3][:name] == "Rosenbrock23 (FiniteDiff)"
    @test expanded[7][:tags] == [:autodiff_default]
    @test _default_name(expanded[7][:alg]) == "Tsit5"
    @test !haskey(expanded[1], :name)

    @test original[:tags] == [:rosenbrock]  # inputs are not mutated

    @test with_autodiff_variants(
        [original]; ad_backends = [AutoForwardDiff()], tag_prefix = :ad
    )[1][:tags] == [:rosenbrock, :ad_default]

    @testset "the variants reach the benchmark" begin
        ad_set = WorkPrecisionSet(
            prob, abstols, reltols,
            with_autodiff_variants(
                [Dict{Symbol, Any}(:alg => Rosenbrock23())];
                ad_backends = [AutoFiniteDiff()]
            ); numruns = 2
        )
        @test ad_set.names == ["Rosenbrock23", "Rosenbrock23 (FiniteDiff)"]
        @test get_tags(ad_set) == [
            [
                :order_2, :adaptive, :implicit, :ordinarydiffeq,
                :rosenbrock, :autodiff_default,
            ],
            [
                :order_2, :adaptive, :implicit, :ordinarydiffeq,
                :rosenbrock, :autodiff_finitediff,
            ],
        ]
        @test ad_set.setups[2][:alg].autodiff isa AutoFiniteDiff
    end
end


@testset "wp_area ignores non-finite errors" begin
    using StructArrays: StructArray
    prob_inf = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    wp_fin = WorkPrecision(
        prob_inf,
        [1.0e-5, 1.0e-7],
        [1.0e-5, 1.0e-7],
        StructArray((final = [1.0e-5, 1.0e-7],)),
        [0.01, 0.1],
        nothing,
        nothing,
        "FiniteControl",
        :final,
        2,
        Symbol[],
    )
    wp_inf = WorkPrecision(
        prob_inf,
        [1.0e-3, 1.0e-5, 1.0e-7],
        [1.0e-3, 1.0e-5, 1.0e-7],
        StructArray((final = [Inf, 1.0e-5, 1.0e-7],)),
        [0.001, 0.01, 0.1],
        nothing,
        nothing,
        "WithInf",
        :final,
        3,
        Symbol[],
    )
    a_fin = wp_area(wp_fin)
    a_inf = wp_area(wp_inf)
    @test isfinite(a_fin)
    @test isfinite(a_inf)
    @test a_inf == a_fin
end

@testset "Public count-first vs report penalized ranking & stochastic attempted count" begin
    using StructArrays: StructArray
    # Single-tolerance failed (all-NaN) vs successful curve in both orders
    prob_one = prob_ode_linear
    ok_wp = WorkPrecision(
        prob_one, [1.0e-5], [1.0e-5],
        StructArray((final = [1.55e-9],)), [0.002], nothing, nothing,
        "Good", :final, 1, [:rk],
    )
    bad_wp = WorkPrecision(
        prob_one, [1.0e-5], [1.0e-5],
        StructArray((final = [NaN],)), [NaN], nothing, nothing,
        "AllNaN", :final, 1, [:rk],
    )
    for (first_wp, second_wp) in ((bad_wp, ok_wp), (ok_wp, bad_wp))
        wps_pair = WorkPrecisionSet(
            [first_wp, second_wp], 1, [1.0e-5], [1.0e-5], prob_one,
            [Dict{Symbol, Any}(), Dict{Symbol, Any}()], [first_wp.name, second_wp.name], :final, 1, [:final],
        )
        @test best_by_tag(wps_pair, :rk; n = 1).names == ["Good"]
        @test best_of_families(wps_pair, [:rk]; n = 1).names == ["Good"]
        @test DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(ok_wp) < DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(bad_wp)
    end

    # Public :area preserves count-first ordering (3/3 beats faster 2/3),
    # while report ranking lets a fast 7/8 beat a 30x slower 8/8.
    errs3 = [1.0e-3, 1.0e-5, 1.0e-7]
    wp_3of3 = WorkPrecision(
        prob_one, fill(1.0e-5, 3), fill(1.0e-5, 3),
        StructArray((final = errs3,)), [0.5, 0.5, 0.5], nothing, nothing,
        "Full3of3", :final, 3, [:rk],
    )
    wp_2of3 = WorkPrecision(
        prob_one, fill(1.0e-5, 3), fill(1.0e-5, 3),
        StructArray((final = errs3,)), [0.1, 0.1, NaN], nothing, nothing,
        "Fast2of3", :final, 3, [:rk],
    )
    wps_cov = WorkPrecisionSet(
        [wp_2of3, wp_3of3], 3, fill(1.0e-5, 3), fill(1.0e-5, 3), prob_one,
        [Dict{Symbol, Any}(), Dict{Symbol, Any}()], ["Fast2of3", "Full3of3"], :final, 1, [:final],
    )
    @test best_by_tag(wps_cov, :rk; n = 1).names == ["Full3of3"]

    errs8 = 10.0 .^ range(-3, -10; length = 8)
    wp_7of8 = WorkPrecision(
        prob_one, fill(1.0e-6, 8), fill(1.0e-6, 8),
        StructArray((final = errs8,)), [1.0e-5, 2.0e-5, 3.0e-5, 4.0e-5, 5.0e-5, 6.0e-5, 7.0e-5, NaN],
        nothing, nothing, "Fast7of8", :final, 8, [:extrapolation],
    )
    wp_8of8 = WorkPrecision(
        prob_one, fill(1.0e-6, 8), fill(1.0e-6, 8),
        StructArray((final = errs8,)), fill(3.0e-4, 8),
        nothing, nothing, "Slow8of8", :final, 8, [:extrapolation],
    )
    @test DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_7of8) < DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_8of8)

    # Stochastic / merged curves where wp.N is setup count (1 vs 2) while length(wp.times) == 4
    errs4 = [1.0e-2, 1.0e-3, 1.0e-4, 1.0e-5]
    wp_s1 = WorkPrecision(
        prob_one, fill(1.0e-4, 4), fill(1.0e-4, 4),
        StructArray((final = errs4,)), fill(2.0e-3, 4),
        nothing, nothing, "SlowSetupCount1", :final, 1, [:sde],
    )
    wp_s2 = WorkPrecision(
        prob_one, fill(1.0e-4, 4), fill(1.0e-4, 4),
        StructArray((final = errs4,)), fill(1.0e-3, 4),
        nothing, nothing, "FastSetupCount2", :final, 2, [:sde],
    )
    wp_s2_miss = WorkPrecision(
        prob_one, fill(1.0e-4, 4), fill(1.0e-4, 4),
        StructArray((final = errs4,)), [1.0e-3, 1.0e-3, 1.0e-3, NaN],
        nothing, nothing, "Miss1of4", :final, 2, [:sde],
    )
    wps_merged = WorkPrecisionSet(
        [wp_s1, wp_s2], 4, fill(1.0e-4, 4), fill(1.0e-4, 4), prob_one,
        [Dict{Symbol, Any}(), Dict{Symbol, Any}()], ["SlowSetupCount1", "FastSetupCount2"], :final, 1, [:final],
    )
    @test best_by_tag(wps_merged, :sde; n = 1).names == ["FastSetupCount2"]
    @test DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_s1) == (0, log10(2.0e-3))
    @test DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_s2) == (0, log10(1.0e-3))
    @test DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_s2_miss)[2] ≈ log10(1.0e-3) + 0.125
end
