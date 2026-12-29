using DiffEqDevTools
using OrdinaryDiffEqCore
using OrdinaryDiffEqTsit5
using OrdinaryDiffEqVerner
using OrdinaryDiffEqLowOrderRK
using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqBDF
using Test
import Serialization

function _analysis_test_prob()
    f = (du, u, p, t) -> begin
        du[1] = -p[1] * u[1] + 0.1 * u[2]
        du[2] = 0.05 * u[1] - p[2] * u[2]
    end
    return ODEProblem(f, [1.0, 0.5], (0.0, 1.0), (0.8, 0.3))
end

@testset "Persistence & Report Table" begin
    prob = _analysis_test_prob()
    profile = NonstiffODE(
        coverage = :core,
        accuracies = (:l2, :linf),
        outputs = (:endpoint, :dense),
        external = :none,
        abstols = [1.0e-4, 1.0e-6],
        reltols = [1.0e-2, 1.0e-4],
        numruns = 1,
    )
    ref = solve(prob, Vern9(); abstol = 1.0e-12, reltol = 1.0e-12)
    report = autobenchmark(prob, profile; reference = ref, problem_name = "analysis_linear")

    mktempdir() do dir
        path = joinpath(dir, "nested", "report.jls")
        @test save_report(path, report) == path
        @test isfile(path)

        loaded = load_report(path)
        @test loaded isa BenchmarkReport
        @test loaded.fingerprint == report.fingerprint
        @test loaded.plan.problem_name == "analysis_linear"
        @test loaded.lane_order == report.lane_order
        @test loaded.endpoint.names == report.endpoint.names
        @test length(loaded.endpoint.wps) == length(report.endpoint.wps)
        @test wp_area(loaded.endpoint.wps[1]) ≈ wp_area(report.endpoint.wps[1])

        # Reloaded report must remain compatible with autoplot and summary helpers
        views = autoplot(loaded)
        @test !isempty(views)

        # Fingerprint checks
        loaded_fp = load_report(path; expected_fingerprint = report.fingerprint)
        @test loaded_fp.fingerprint == report.fingerprint
        @test_throws ArgumentError load_report(path; expected_fingerprint = "deadbeef")
        loaded_stale = @test_logs (:warn, r"does not match expected fingerprint") load_report(
            path; expected_fingerprint = "deadbeef", allow_stale = true
        )
        @test loaded_stale.fingerprint == report.fingerprint

        # Invalid path and wrong format version
        @test_throws ArgumentError load_report(joinpath(dir, "missing.jls"))
        bad_ver_path = joinpath(dir, "bad_version.jls")
        open(bad_ver_path, "w") do io
            DiffEqDevTools.SciMLBenchmarkTools.serialize(io, (format_version = 999, fingerprint = report.fingerprint, report = loaded))
        end
        @test_throws ArgumentError load_report(bad_ver_path)
        bad_ver_loaded = @test_logs (:warn, r"format version") load_report(bad_ver_path; allow_stale = true)
        @test bad_ver_loaded.fingerprint == report.fingerprint
    end

    # report_table single report and failure rows
    tbl = report_table(report)
    @test tbl isa NamedTuple
    @test all(
        col -> haskey(tbl, col),
        (
            :problem, :lane, :algorithm_id, :algorithm_name, :family, :provider, :variant,
            :abstol, :reltol, :error_metric, :error, :time, :nf, :naccept, :status, :tags,
        ),
    )
    nrows = length(tbl.problem)
    @test nrows > 0
    @test all(==(nrows), length.(values(tbl)))
    @test all(==("analysis_linear"), tbl.problem)
    @test :final in tbl.error_metric
    @test :l2 in tbl.error_metric
    @test :L2 in tbl.error_metric
    @test :endpoint in tbl.lane && :dense_output in tbl.lane
    @test all(==(:ok), tbl.status)

    # Failure row propagation
    fail_report = BenchmarkReport(
        report.plan,
        getfield(report, :lanes),
        report.lane_order,
        [BenchmarkFailure(:endpoint, :FakeAlg, "FakeAlg", 1.0e-6, 1.0e-4, :error, "boom")],
        report.skipped,
        report.metadata,
        report.fingerprint,
    )
    ftbl = report_table(fail_report)
    @test length(ftbl.problem) == nrows + 1
    @test ftbl.status[end] == :error
    @test ftbl.algorithm_name[end] == "FakeAlg"
    @test isnan(ftbl.error[end])

    # Multi-report table
    mtbl = report_table([report, fail_report])
    @test length(mtbl.problem) == length(tbl.problem) + length(ftbl.problem)
end

@testset "Pareto, Ranking, Multi-Problem Summary, and Diff" begin
    prob = _analysis_test_prob()
    profile = NonstiffODE(
        coverage = :core,
        accuracies = (:l2,),
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-4, 1.0e-6, 1.0e-8],
        reltols = [1.0e-2, 1.0e-4, 1.0e-6],
        numruns = 1,
    )
    ref = solve(prob, Vern9(); abstol = 1.0e-12, reltol = 1.0e-12)
    report1 = autobenchmark(prob, profile; reference = ref, problem_name = "prob_a")
    report2 = autobenchmark(prob, profile; reference = ref, problem_name = "prob_b")

    # Pareto frontier & summary
    wp_set = report1.endpoint
    pf_strict = pareto_frontier(wp_set; rtol = 0.0)
    @test !isempty(pf_strict)
    @test all(p -> p.is_strict_pareto, pf_strict)
    @test issorted([p.error for p in pf_strict])
    # Non-decreasing error implies strictly non-increasing time along strict frontier
    for i in 2:length(pf_strict)
        @test pf_strict[i].time <= pf_strict[i - 1].time || pf_strict[i].error == pf_strict[i - 1].error
    end

    pf_tol = pareto_frontier(wp_set; rtol = 10.0)
    @test length(pf_tol) >= length(pf_strict)

    ps = pareto_summary(report1)
    @test ps.problem == "prob_a"
    @test ps.lane == :endpoint
    @test !isempty(ps.winning_algorithms)
    @test sum(values(ps.counts)) == length(ps.frontier)

    # Ranking modes
    r_area = rank_methods(wp_set; ranking = :coverage_area)
    @test [r.rank for r in r_area] == collect(1:length(r_area))
    @test issorted([r.area for r in r_area])

    r_pareto = rank_methods(wp_set; ranking = :pareto)
    @test [r.rank for r in r_pareto] == collect(1:length(r_pareto))
    @test issorted([-r.pareto_points for r in r_pareto])

    # Choose a target error strictly inside at least one solver's error range
    errs1 = collect(getproperty(wp_set.wps[1].errors, Symbol(wp_set.error_estimate)))
    finite_errs = sort!(filter(e -> isfinite(e) && e > 0, errs1))
    target_err = sqrt(finite_errs[1] * finite_errs[end])
    r_time = rank_methods(wp_set; ranking = :time_at_error, target_error = target_err)
    @test any(r -> isfinite(r.time_at_target), r_time)
    @test_throws ArgumentError rank_methods(wp_set; ranking = :time_at_error)
    @test_throws ArgumentError rank_methods(wp_set; ranking = :time_at_error, target_error = -1.0)
    @test_throws ArgumentError rank_methods(wp_set; ranking = :invalid_mode)

    # Multi-report summary
    summary = summarize_reports([report1, report2]; lane = :endpoint)
    @test length(summary) == length(wp_set.wps)
    @test all(row -> row.problems_run == 2, summary)
    @test sum(row -> row.wins, summary) == 2

    # diff_reports provenance check & synthetic regression/improvement detection
    @test_throws ArgumentError diff_reports(report1, report2)
    diff_mismatch = @test_logs (:warn, r"provenance mismatch") diff_reports(
        report1, report2; allow_provenance_mismatch = true
    )
    @test !diff_mismatch.provenance_match

    # Clone report1 and inject a 3x runtime regression on alg 1 and a 3x speedup on alg 2
    base_wps = report1.endpoint
    slow_wps = deepcopy(base_wps)
    slow_wps.wps[1].times .= base_wps.wps[1].times .* 3.0
    if length(slow_wps.wps) >= 2
        slow_wps.wps[2].times .= base_wps.wps[2].times ./ 3.0
    end
    # Drop last algo and add a synthetic failure in modified report
    trimmed_wps = WorkPrecisionSet(
        slow_wps.wps[1:max(1, end - 1)],
        max(1, length(slow_wps.wps) - 1),
        slow_wps.abstols,
        slow_wps.reltols,
        slow_wps.prob,
        slow_wps.setups[1:max(1, end - 1)],
        slow_wps.names[1:max(1, end - 1)],
        slow_wps.error_estimate,
        slow_wps.numruns,
        slow_wps.active_error_estimates,
    )
    curr_rep = BenchmarkReport(
        report1.plan,
        Dict(:endpoint => trimmed_wps),
        [:endpoint],
        [BenchmarkFailure(:endpoint, :FakeAlg, "FakeAlg", 1.0e-4, 1.0e-2, :error, "regressed")],
        report1.skipped,
        report1.metadata,
        report1.fingerprint,
    )
    rdiff = diff_reports(report1, curr_rep; time_rtol = 0.2, error_rtol = 0.2)
    @test rdiff.provenance_match
    @test any(r -> r.algorithm_name == String(base_wps.wps[1].name), rdiff.regressions)
    if length(base_wps.wps) >= 2
        @test any(r -> r.algorithm_name == String(base_wps.wps[2].name), rdiff.improvements)
    end
    if length(base_wps.wps) >= 2
        @test (:endpoint, String(base_wps.wps[end].name)) in rdiff.removed_algorithms
    end
    @test length(rdiff.new_failures) == 1
    @test !isempty(sprint(show, rdiff))
end


@testset "Astra review regressions: fixed-step diff, config identity, zero error, full stats & metadata round-trip" begin
    using SciMLLogging: None
    using OrdinaryDiffEqRosenbrock: Rodas5P
    using ODEProblemLibrary: prob_ode_vanderpol_stiff
    using StaticArrays: SA

    # 1. load_report docstring includes trusted-source requirement
    @test occursin("trusted source", string(@doc load_report))

    # 2. Fixed-step self-comparison preserves dt identity and 1-to-1 matching
    f_decay = ODEFunction((u, p, t) -> -u; analytic = (u0, p, t) -> u0 * exp(-t))
    prob_decay = ODEProblem(f_decay, 1.0, (0.0, 1.0))
    prof_fixed = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-6, 1.0e-6],
        reltols = [1.0e-6, 1.0e-6],
        numruns = 1,
        extra_setups = [
            Dict{Symbol, Any}(
                :alg => Tsit5(),
                :name => "Tsit5 Fixed",
                :spec_id => :tsit5_fixed,
                :dts => [0.25, 0.125],
                :adaptive => false,
                :tags => [:explicit_rk],
            ),
        ],
    )
    # Build synthetic fixed-step report from real WorkPrecisionSet
    wp_fixed = WorkPrecisionSet(
        prob_decay,
        [1.0e-6, 1.0e-6],
        [1.0e-6, 1.0e-6],
        [Dict(:alg => Tsit5(), :name => "Tsit5 Fixed", :dts => [0.25, 0.125], :adaptive => false)];
        numruns = 1,
        verbose = None(),
    )
    plan_fixed = benchmark_plan(prob_decay, prof_fixed; env = @__MODULE__, problem_name = "FixedStep")
    rep_fixed = BenchmarkReport(
        BenchmarkPlan(
            plan_fixed.problem_name,
            plan_fixed.prob,
            plan_fixed.profile,
            plan_fixed.context,
            [
                LaneSpec(
                    :endpoint,
                    [Dict{Symbol, Any}(:alg => Tsit5(), :name => "Tsit5 Fixed", :spec_id => :tsit5_fixed)],
                    [:tsit5_fixed],
                    [1.0e-6, 1.0e-6],
                    [1.0e-6, 1.0e-6],
                    [:final],
                    :final,
                    NamedTuple(),
                    nothing,
                ),
            ],
            plan_fixed.dispositions,
            plan_fixed.skipped,
            plan_fixed.plot_plan,
            plan_fixed.budget,
            plan_fixed.fingerprint,
        ),
        Dict(:endpoint => wp_fixed),
        [:endpoint],
        BenchmarkFailure[],
        CandidateDisposition[],
        Dict{Symbol, Any}(),
        plan_fixed.fingerprint,
    )
    self_diff = diff_reports(rep_fixed, rep_fixed)
    @test length(self_diff.unchanged) == 2
    @test isempty(self_diff.regressions)
    @test isempty(self_diff.improvements)
    @test [r.dt for r in self_diff.unchanged] == [0.25, 0.125]

    wp_fixed_slow = deepcopy(wp_fixed)
    wp_fixed_slow.wps[1].times[2] *= 10.0
    rep_fixed_slow = BenchmarkReport(
        rep_fixed.plan,
        Dict(:endpoint => wp_fixed_slow),
        [:endpoint],
        BenchmarkFailure[],
        CandidateDisposition[],
        Dict{Symbol, Any}(),
        rep_fixed.fingerprint,
    )
    dt_diff = diff_reports(rep_fixed, rep_fixed_slow)
    @test length(dt_diff.regressions) == 1
    @test dt_diff.regressions[1].dt == 0.125
    @test length(dt_diff.unchanged) == 1
    @test dt_diff.unchanged[1].dt == 0.25

    # 3. Same-name configurations with distinct spec_ids, static table ID, and AD variant failures
    prob_iip = ODEProblem(
        ODEFunction((du, u, p, t) -> (du[1] = -u[1]; nothing); analytic = (u0, p, t) -> u0 .* exp(-t)),
        [1.0],
        (0.0, 1.0),
    )
    prob_sa = ODEProblem{false}(
        ODEFunction((u, p, t) -> -u; analytic = (u0, p, t) -> u0 * exp(-t)),
        SA[1.0],
        (0.0, 1.0),
    )
    prof_same = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        include_static = true,
        abstols = [1.0e-5, 1.0e-7],
        reltols = [1.0e-5, 1.0e-7],
        numruns = 1,
        extra_setups = [
            Dict{Symbol, Any}(:alg => Tsit5(), :name => "Tsit5", :dtmax => 0.1, :tags => [:explicit_rk]),
        ],
    )
    rep_same = autobenchmark(prob_iip, prof_same; static_prob = prob_sa, env = @__MODULE__, problem_name = "SameName", verbose = None())
    tbl_same = report_table(rep_same; lane = :endpoint)
    @test :tsit5_static in tbl_same.algorithm_id

    # Slow ONLY the first same-name Tsit5 setup
    ep_lane = only(l for l in rep_same.plan.lanes if l.name === :endpoint)
    tsit_indices = findall(wp -> wp.name == "Tsit5", rep_same.endpoint.wps)
    @test length(tsit_indices) == 2
    slow_wps = deepcopy(rep_same.endpoint)
    slow_wps.wps[tsit_indices[1]].times .*= 10.0
    rep_same_slow = BenchmarkReport(
        rep_same.plan,
        Dict(:endpoint => slow_wps),
        [:endpoint],
        BenchmarkFailure[],
        rep_same.skipped,
        rep_same.metadata,
        rep_same.fingerprint,
    )
    same_diff = diff_reports(rep_same, rep_same_slow)
    reg_ids = unique(r.algorithm_id for r in same_diff.regressions)
    @test reg_ids == [ep_lane.spec_ids[tsit_indices[1]]]
    @test !(ep_lane.spec_ids[tsit_indices[2]] in reg_ids)

    summ_same = summarize_reports([rep_same]; lane = :endpoint)
    @test sum(r -> r.wins, summ_same) == 1
    @test length(filter(r -> r.algorithm_name == "Tsit5", summ_same)) == 2
    @test length(unique(r.algorithm_id for r in filter(r -> r.algorithm_name == "Tsit5", summ_same))) == 2

    # Failure moving between two AD variants with the same algorithm_id
    f_fd = BenchmarkFailure(:autodiff_variants, :rodas5p, "Rodas5P (ForwardDiff)", 1.0e-4, 1.0e-4, :error, "boom")
    f_fi = BenchmarkFailure(:autodiff_variants, :rodas5p, "Rodas5P (FiniteDiff)", 1.0e-4, 1.0e-4, :error, "boom")
    rep_f1 = BenchmarkReport(rep_same.plan, Dict(:endpoint => rep_same.endpoint), [:endpoint], [f_fd], rep_same.skipped, rep_same.metadata, rep_same.fingerprint)
    rep_f2 = BenchmarkReport(rep_same.plan, Dict(:endpoint => rep_same.endpoint), [:endpoint], [f_fi], rep_same.skipped, rep_same.metadata, rep_same.fingerprint)
    fdiff = diff_reports(rep_f1, rep_f2)
    @test length(fdiff.new_failures) == 1 && fdiff.new_failures[1].algorithm_name == "Rodas5P (FiniteDiff)"
    @test length(fdiff.resolved_failures) == 1 && fdiff.resolved_failures[1].algorithm_name == "Rodas5P (ForwardDiff)"

    # 4. Exact zero-error measurements retained in pareto_frontier and diff_reports
    f_zero = ODEFunction((u, p, t) -> zero(u); analytic = (u0, p, t) -> u0)
    prob_zero = ODEProblem(f_zero, 1.0, (0.0, 1.0))
    rep_zero = autobenchmark(
        prob_zero,
        NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, abstols = [1.0e-4, 1.0e-6], reltols = [1.0e-4, 1.0e-6], numruns = 1);
        env = @__MODULE__,
        problem_name = "ZeroErr",
        verbose = None(),
    )
    pf_zero = pareto_frontier(rep_zero.endpoint; rtol = 0.0)
    @test !isempty(pf_zero)
    @test all(p -> p.error == 0.0 && p.is_strict_pareto, pf_zero)

    wps_zero_slow = deepcopy(rep_zero.endpoint)
    for wp in wps_zero_slow.wps
        wp.times .*= 10.0
    end
    rep_zero_slow = BenchmarkReport(rep_zero.plan, Dict(:endpoint => wps_zero_slow), [:endpoint], BenchmarkFailure[], rep_zero.skipped, rep_zero.metadata, rep_zero.fingerprint)
    zdiff = diff_reports(rep_zero, rep_zero_slow)
    @test length(zdiff.regressions) == sum(length(wp.times) for wp in rep_zero.endpoint.wps)

    # Zero-to-positive and positive-to-zero crossings at equal runtime
    wps_pos = deepcopy(rep_zero.endpoint)
    wps_pos.wps[1].errors.final[1] = 1.0e-5
    rep_pos = BenchmarkReport(rep_zero.plan, Dict(:endpoint => wps_pos), [:endpoint], BenchmarkFailure[], rep_zero.skipped, rep_zero.metadata, rep_zero.fingerprint)
    @test length(diff_reports(rep_zero, rep_pos).regressions) == 1
    @test length(diff_reports(rep_pos, rep_zero).improvements) == 1

    # 5. Stiff solve save/load preserves all DEStats fields, :nsolve accessor, and metadata Dict keys
    prob_stiff = prob_ode_vanderpol_stiff
    sol_stiff = solve(prob_stiff, Rodas5P(); abstol = 1.0e-10, reltol = 1.0e-10)
    rep_stiff = autobenchmark(
        prob_stiff,
        StiffODE(coverage = :core, outputs = (:endpoint,), external = :none, abstols = [1.0e-4, 1.0e-6], reltols = [1.0e-4, 1.0e-6], numruns = 1);
        reference = TestSolution(sol_stiff),
        env = @__MODULE__,
        problem_name = "VanDerPolRoundTrip",
        verbose = None(),
    )
    tmp_stiff = joinpath(mktempdir(), "stiff_rep.jls")
    save_report(tmp_stiff, rep_stiff)
    loaded_stiff = load_report(tmp_stiff; expected_fingerprint = rep_stiff.fingerprint)

    orig_wp = rep_stiff.endpoint.wps[1]
    load_wp = loaded_stiff.endpoint.wps[1]
    @test DiffEqDevTools.SciMLBenchmarkTools.get_val_from_wp(load_wp, :nsolve) == DiffEqDevTools.SciMLBenchmarkTools.get_val_from_wp(orig_wp, :nsolve)
    for k in propertynames(orig_wp.stats[1])
        v = getproperty(orig_wp.stats[1], k)
        (v === nothing || v isa Number || v isa Bool) || continue
        @test getproperty(load_wp.stats[1], k) === v
    end
    @test loaded_stiff.metadata[:budget]["numruns"] == rep_stiff.metadata[:budget]["numruns"]
    @test loaded_stiff.metadata == rep_stiff.metadata
end


@testset "Astra round-2 regressions: filtered same-name ID resolution & failure multiplicity" begin
    using SciMLLogging: None
    using StaticArrays: SA

    # 1. Filtering out the FIRST of two same-name setups preserves the retained setup's spec_id
    #    both live and after save_report/load_report (tables, diffs, summaries).
    f_lin = ODEFunction((u, p, t) -> -u; analytic = (u0, p, t) -> u0 * exp(-t))
    prob_lin = ODEProblem(f_lin, 1.0, (0.0, 1.0))
    prof_same = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-4, 1.0e-6, 1.0e-8],
        reltols = [1.0e-4, 1.0e-6, 1.0e-8],
        numruns = 1,
        extra_setups = [
            Dict{Symbol, Any}(
                :alg => Tsit5(),
                :name => "Tsit5",
                :spec_id => :production,
                :tags => [:explicit_rk, :prod],
            ),
            Dict{Symbol, Any}(
                :alg => Tsit5(),
                :name => "Tsit5",
                :spec_id => :experiment,
                :tags => [:explicit_rk, :exp],
            ),
        ],
    )
    base_same = autobenchmark(prob_lin, prof_same; catalog = AlgorithmCatalog(AlgorithmSpec[]), problem_name = "same_name_filter", verbose = None())
    base_wps = base_same.endpoint
    @test length(base_wps.wps) == 2

    # Retain only :experiment (drop first series :production) and slow it down 10x
    filt_wps = filter_by_tags(base_wps, :exp)
    @test length(filt_wps.wps) == 1
    base_copy_wps = deepcopy(base_wps)
    for wp in base_copy_wps.wps
        wp.times .= 1.0
    end
    base_norm = BenchmarkReport(
        base_same.plan,
        Dict(:endpoint => base_copy_wps),
        [:endpoint],
        BenchmarkFailure[],
        base_same.skipped,
        base_same.metadata,
        base_same.fingerprint,
    )
    slow_filt_wps = deepcopy(filt_wps)
    slow_filt_wps.wps[1].times .= 10.0
    curr_filt = BenchmarkReport(
        base_same.plan,
        Dict(:endpoint => slow_filt_wps),
        [:endpoint],
        BenchmarkFailure[],
        base_same.skipped,
        base_same.metadata,
        base_same.fingerprint,
    )

    for (label, b_rep, c_rep) in (
            ("live", base_norm, curr_filt),
            (
                "reloaded",
                begin
                    mktempdir() do d
                        p1 = joinpath(d, "b.jls")
                        save_report(p1, base_norm)
                        load_report(p1)
                    end
                end,
                begin
                    mktempdir() do d
                        p2 = joinpath(d, "c.jls")
                        save_report(p2, curr_filt)
                        load_report(p2)
                    end
                end,
            ),
        )
        ftbl = report_table(c_rep)
        @test !isempty(ftbl.algorithm_id)
        @test all(==(:experiment), ftbl.algorithm_id)
        @test !any(==(:production), ftbl.algorithm_id)

        fdiff = diff_reports(b_rep, c_rep; time_rtol = 0.2, error_rtol = 0.2)
        @test length(fdiff.regressions) == 3
        @test all(r -> r.algorithm_id === :experiment, fdiff.regressions)
        @test !any(r -> r.algorithm_id === :production, fdiff.regressions)

        fsum = summarize_reports([c_rep]; lane = :endpoint)
        @test length(fsum) == 1
        @test fsum[1].algorithm_id === :experiment
    end

    # Also verify filtering a static variant preserves its lane-suffixed :tsit5_static ID
    f_iip = ODEFunction((du, u, p, t) -> (du .= -u; nothing); analytic = (u0, p, t) -> u0 .* exp(-t))
    f_oop = ODEFunction((u, p, t) -> -u; analytic = (u0, p, t) -> u0 .* exp(-t))
    prob_iip = ODEProblem(f_iip, [1.0, 2.0], (0.0, 1.0))
    prob_sa = ODEProblem(f_oop, SA[1.0, 2.0], (0.0, 1.0))
    prof_static = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        include_static = true,
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
    )
    rep_static = autobenchmark(prob_iip, prof_static; static_prob = prob_sa, problem_name = "static_filter", verbose = None())
    only_static_wps = filter_by_tags(rep_static.endpoint, :static)
    @test !isempty(only_static_wps.wps)
    rep_only_static = BenchmarkReport(
        rep_static.plan,
        Dict(:endpoint => only_static_wps),
        [:endpoint],
        BenchmarkFailure[],
        rep_static.skipped,
        rep_static.metadata,
        rep_static.fingerprint,
    )
    st_ids = unique(report_table(rep_only_static).algorithm_id)
    @test :tsit5_static in st_ids
    @test all(id -> endswith(String(id), "_static"), st_ids)
    mktempdir() do d
        ps = joinpath(d, "s.jls")
        save_report(ps, rep_only_static)
        r_ids = unique(report_table(load_report(ps)).algorithm_id)
        @test r_ids == st_ids
    end

    # 2. Fixed-step failure multiplicity: 1 failure (maxiters=12) vs 2 failures (maxiters=6)
    #    at identical tolerances with dts = [0.25, 0.125, 0.0625] on u' = -u.
    fixed_setup = [
        Dict{Symbol, Any}(
            :alg => Tsit5(),
            :name => "Tsit5 Fixed",
            :spec_id => :tsit5_fixed,
            :dts => [0.25, 0.125, 0.0625],
            :adaptive => false,
            :tags => [:explicit_rk],
        ),
    ]
    prof_m12 = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-6, 1.0e-6, 1.0e-6],
        reltols = [1.0e-6, 1.0e-6, 1.0e-6],
        numruns = 1,
        maxiters = 12,
        extra_setups = deepcopy(fixed_setup),
    )
    prof_m6 = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-6, 1.0e-6, 1.0e-6],
        reltols = [1.0e-6, 1.0e-6, 1.0e-6],
        numruns = 1,
        maxiters = 6,
        extra_setups = deepcopy(fixed_setup),
    )
    rep_m12 = autobenchmark(prob_lin, prof_m12; catalog = AlgorithmCatalog(AlgorithmSpec[]), problem_name = "fixed_fail_mult", verbose = None())
    rep_m6 = autobenchmark(prob_lin, prof_m6; catalog = AlgorithmCatalog(AlgorithmSpec[]), problem_name = "fixed_fail_mult", verbose = None())
    @test length(rep_m12.failures) == 1
    @test length(rep_m6.failures) == 2

    df_fwd = diff_reports(rep_m12, rep_m6; allow_provenance_mismatch = true)
    @test length(df_fwd.new_failures) == 1
    @test isempty(df_fwd.resolved_failures)
    df_rev = diff_reports(rep_m6, rep_m12; allow_provenance_mismatch = true)
    @test isempty(df_rev.new_failures)
    @test length(df_rev.resolved_failures) == 1
    @test occursin("multiplicity", string(@doc diff_reports))
end


@testset "Astra 6.3 round-3 regressions: failure variant attribution, report-index summary & dt_convergence reload" begin
    using ADTypes: AutoFiniteDiff, AutoForwardDiff
    import Plots
    using RecipesBase: apply_recipe
    using SciMLLogging: None

    # 1. Failure rows preserve per-(lane, algorithm_id, algorithm_name) AD variant tags live,
    #    under lane filtering, and after save_report/load_report.
    f_decay2! = (du, u, p, t) -> (du[1] = -u[1]; du[2] = -2.0 * u[2]; nothing)
    prob_decay2 = ODEProblem(
        ODEFunction(f_decay2!; analytic = (u0, p, t) -> [u0[1] * exp(-t), u0[2] * exp(-2.0 * t)]),
        [1.0, 2.0],
        (0.0, 1.0),
    )
    rodas_spec = only([s for s in default_catalog(; env = @__MODULE__).specs if s.id === :rodas5p])
    rodas_cat = AlgorithmCatalog([rodas_spec])
    prof_ad_fail = StiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        ad_backends = (AutoForwardDiff(), AutoFiniteDiff()),
        maxiters = 1,
        numruns = 1,
        abstols = [1.0e-7],
        reltols = [1.0e-7],
    )
    rep_ad_fail = autobenchmark(prob_decay2, prof_ad_fail; catalog = rodas_cat, env = @__MODULE__, verbose = None())
    @test length(rep_ad_fail.failures) == 4

    reloaded_ad_fail = mktempdir() do d
        p = joinpath(d, "ad_fail.jls")
        save_report(p, rep_ad_fail)
        load_report(p)
    end

    for r_check in (rep_ad_fail, reloaded_ad_fail)
        tbl_all = report_table(r_check)
        fail_idxs = findall(s -> s !== :ok && s !== :failed, tbl_all.status)
        @test length(fail_idxs) == 4
        by_key = Dict(
            (tbl_all.lane[k], tbl_all.algorithm_name[k]) => tbl_all.variant[k]
                for k in fail_idxs
        )
        @test by_key[(:endpoint, "Rodas5P")] === nothing
        @test by_key[(:autodiff_variants, "Rodas5P")] === :autodiff_default
        @test by_key[(:autodiff_variants, "Rodas5P (ForwardDiff)")] === :autodiff_forwarddiff
        @test by_key[(:autodiff_variants, "Rodas5P (FiniteDiff)")] === :autodiff_finitediff

        tbl_ep = report_table(r_check; lane = :endpoint)
        ep_fidxs = findall(s -> s !== :ok && s !== :failed, tbl_ep.status)
        @test length(ep_fidxs) == 1
        @test tbl_ep.variant[ep_fidxs[1]] === nothing

        tbl_ad = report_table(r_check; lane = :autodiff_variants)
        ad_fidxs = findall(s -> s !== :ok && s !== :failed, tbl_ad.status)
        @test length(ad_fidxs) == 3
        ad_by_name = Dict(tbl_ad.algorithm_name[k] => tbl_ad.variant[k] for k in ad_fidxs)
        @test ad_by_name["Rodas5P"] === :autodiff_default
        @test ad_by_name["Rodas5P (ForwardDiff)"] === :autodiff_forwarddiff
        @test ad_by_name["Rodas5P (FiniteDiff)"] === :autodiff_finitediff
    end

    # 2. summarize_reports counts distinct input reports even when both use default problem_name "ODE"
    tsit_spec = only([s for s in default_catalog(; env = @__MODULE__).specs if s.id === :tsit5])
    tsit_cat = AlgorithmCatalog([tsit_spec])
    p_rate1 = ODEProblem(ODEFunction((u, p, t) -> -u; analytic = (u0, p, t) -> u0 * exp(-t)), 1.0, (0.0, 1.0))
    p_rate3 = ODEProblem(ODEFunction((u, p, t) -> -3.0 * u; analytic = (u0, p, t) -> u0 * exp(-3.0 * t)), 1.0, (0.0, 1.0))
    prof_one = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-5, 1.0e-7],
        reltols = [1.0e-5, 1.0e-7],
        numruns = 1,
    )
    r_def1 = autobenchmark(p_rate1, prof_one; catalog = tsit_cat, env = @__MODULE__, verbose = None())
    r_def3 = autobenchmark(p_rate3, prof_one; catalog = tsit_cat, env = @__MODULE__, verbose = None())
    @test r_def1.plan.problem_name == "ODE"
    @test r_def3.plan.problem_name == "ODE"
    s_def = summarize_reports([r_def1, r_def3]; lane = :endpoint)
    @test length(s_def) == 1
    @test s_def[1].problems_run == 2
    @test s_def[1].wins == 2

    # 3. Fixed-step :dts survives save_report/load_report so view = :dt_convergence plots cleanly
    dts_in = [0.25, 0.125, 0.0625]
    prof_dts = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-6, 1.0e-6, 1.0e-6],
        reltols = [1.0e-6, 1.0e-6, 1.0e-6],
        numruns = 1,
        extra_setups = [
            Dict{Symbol, Any}(
                :alg => Tsit5(),
                :name => "Tsit5 Fixed",
                :spec_id => :tsit5_fixed_dt,
                :dts => dts_in,
                :adaptive => false,
                :tags => [:explicit_rk],
            ),
        ],
    )
    rep_dts = autobenchmark(p_rate1, prof_dts; catalog = AlgorithmCatalog(AlgorithmSpec[]), env = @__MODULE__, verbose = None())
    reloaded_dts = mktempdir() do d
        p = joinpath(d, "dts.jls")
        save_report(p, rep_dts)
        load_report(p)
    end
    @test haskey(reloaded_dts.endpoint.setups[1], :dts)
    @test reloaded_dts.endpoint.setups[1][:dts] == dts_in
    live_series = apply_recipe(Dict{Symbol, Any}(:view => :dt_convergence), rep_dts.endpoint)
    series = apply_recipe(Dict{Symbol, Any}(:view => :dt_convergence), reloaded_dts.endpoint)
    @test length(series) == 2
    @test all(sd -> sd.args[1] == [dts_in], series)
    @test [sd.args for sd in series] == [sd.args for sd in live_series]
end

@testset "Legacy 15-field NonstiffODE report deserialization & include_tuning round-trip" begin
    prob = _analysis_test_prob()
    for (ab, rl) in ((nothing, nothing), ([1.0e-4, 1.0e-6], [1.0e-4, 1.0e-6]))
        prof_new = NonstiffODE(
            coverage = :core,
            outputs = (:endpoint,),
            external = :none,
            abstols = ab,
            reltols = rl,
            numruns = 1,
        )
        # Emit a legacy 15-field NonstiffODE payload (without include_tuning) using public API
        buf = IOBuffer()
        serializer = Serialization.Serializer(buf)
        for f in (
                :coverage, :accuracies, :outputs, :external,
                :include_static, :include_simd, :include_sdc,
                :abstols, :reltols, :numruns, :maxiters, :timeout,
                :reference_ids, :exclude, :extra_setups,
            )
            Serialization.serialize(serializer, getfield(prof_new, f))
        end
        Serialization.serialize(serializer, :trailing_sentinel)
        seekstart(buf)
        deserializer = Serialization.Serializer(buf)
        loaded_prof = Serialization.deserialize(deserializer, NonstiffODE)
        @test loaded_prof isa NonstiffODE
        @test loaded_prof.include_tuning === false
        @test loaded_prof.abstols == ab
        @test loaded_prof.reltols == rl
        @test loaded_prof.coverage === :core
        @test loaded_prof.reference_ids == prof_new.reference_ids
        @test Serialization.deserialize(deserializer) === :trailing_sentinel

        # Round-trip save_report/load_report for both include_tuning values
        mktempdir() do d
            ref = TestSolution(solve(prob, Vern7(); abstol = 1.0e-10, reltol = 1.0e-10))
            for tune in (false, true)
                pt = NonstiffODE(
                    coverage = :core,
                    outputs = (:endpoint,),
                    external = :none,
                    include_tuning = tune,
                    abstols = ab,
                    reltols = rl,
                    numruns = 1,
                )
                rt = autobenchmark(prob, pt; reference = ref, env = @__MODULE__, problem_name = "rt_$(tune)")
                rp = joinpath(d, "rt_$(tune).jls")
                save_report(rp, rt)
                reloaded = load_report(rp)
                @test reloaded.plan.profile.include_tuning === tune
                @test reloaded.fingerprint == rt.fingerprint
                @test reloaded.endpoint.names == rt.endpoint.names
                @test reloaded.endpoint.abstols == rt.endpoint.abstols
                @test reloaded.endpoint.wps[1].errors.final ≈ rt.endpoint.wps[1].errors.final
            end
        end
    end
end
