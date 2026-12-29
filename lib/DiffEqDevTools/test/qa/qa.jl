using SciMLTesting, DiffEqDevTools, Test

run_qa(
    DiffEqDevTools;
    aqua_kwargs = (;
        ambiguities = false, piracies = false, unbound_args = false, stale_deps = false,
        deps_compat = (; check_extras = false),
    ),
    explicit_imports = true,
    # residual_order_condition is owned by RootedTrees; DiffEqDevTools reexports it
    # after extending it for ODERKTableau (tableau_info.jl).
    # The remaining symbols are the shared cross-domain benchmarking API owned by
    # SciMLBenchmarkTools and reexported for backwards compatibility.
    reexports_allow = (
        :residual_order_condition,
        :WorkPrecision, :WorkPrecisionSet, :available_errors,
        :auto_tags, :preset_algorithm_tags, :tag_kind, :filter_by_tags, :exclude_by_tags,
        :get_tags, :unique_tags, :merge_wp_sets,
        :wp_area, :best_by_tag, :best_of_families, :with_autodiff_variants,
        :autoplot,
        :AlgorithmSpec, :AlgorithmCatalog, :CandidateDisposition,
        :default_catalog, :catalog_specs, :register_catalog_provider!,
        :unregister_catalog_provider!,
        :AbstractBenchmarkProfile, :BenchmarkContext, :benchmark_context,
        :LaneSpec, :PlotSpec, :PlotPlan, :BenchmarkPlan, :benchmark_plan,
        :BenchmarkFailure, :BenchmarkReport, :execute_plan, :autobenchmark,
        :plot_views, :failure_table, :exclusion_table, :report_summary_markdown,
        :save_report, :load_report, :report_table, :pareto_frontier, :pareto_summary,
        :rank_methods, :summarize_reports, :ReportDiff, :diff_reports,
    ),
    ei_kwargs = (;
        # SciMLBase-owned solver-interface predicates accessed via SciMLBase (their
        # owner) but not declared `public` in the registered SciMLBase release.
        all_qualified_accesses_are_public = (;
            ignore = (:allowedkeywords, :calculate_ensemble_errors),
        ),
        # SciMLBase-owned `@def`, imported from SciMLBase (its owner) but not declared
        # `public` in the registered SciMLBase release.
        all_explicit_imports_are_public = (;
            ignore = (
                Symbol("@def"),
                :TIMESERIES_ERRORS, :DENSE_ERRORS, :WEAK_TIMESERIES_ERRORS,
                :WEAK_DENSE_ERRORS, :WEAK_ERRORS,
                :_COVERAGE_ORDER, :_nan_errors, :_setup_tags, :_setup_name,
                :_combined_tags, :_timed_out, :_dicts_to_structarray, :_default_name,
                :_needs_timeseries, :_needs_dense, :_detect_providers,
                :_evaluate_spec, :_spec_to_setup, :_build_plot_plan,
                :_plan_fingerprint, :_build_lane_appxsol, :_sanitize_setup,
                :_sanitize_meta_value,
            ),
        ),
    ),
)
