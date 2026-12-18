using DiffEqDevTools
using OrdinaryDiffEqCore
using OrdinaryDiffEqTsit5
using OrdinaryDiffEqVerner
using OrdinaryDiffEqLowOrderRK
using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqBDF
using Test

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
            DiffEqDevTools.serialize(io, (format_version = 999, fingerprint = report.fingerprint, report = loaded))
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
    @test DiffEqDevTools.get_val_from_wp(load_wp, :nsolve) == DiffEqDevTools.get_val_from_wp(orig_wp, :nsolve)
    for k in propertynames(orig_wp.stats[1])
        v = getproperty(orig_wp.stats[1], k)
        (v === nothing || v isa Number || v isa Bool) || continue
        @test getproperty(load_wp.stats[1], k) === v
    end
    @test loaded_stiff.metadata[:budget]["numruns"] == rep_stiff.metadata[:budget]["numruns"]
    @test loaded_stiff.metadata == rep_stiff.metadata
end
