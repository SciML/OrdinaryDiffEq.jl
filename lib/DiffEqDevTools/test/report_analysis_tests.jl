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
