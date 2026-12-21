# DiffEqDevTools

Public API for convergence testing, work-precision benchmarks, and Runge–Kutta
tableau utilities.

## Convergence

```@docs
DiffEqDevTools.ConvergenceSimulation
DiffEqDevTools.ConvergenceTrajectory
DiffEqDevTools.test_convergence
DiffEqDevTools.analyticless_test_convergence
DiffEqDevTools.appxtrue
DiffEqDevTools.TestSolution
```

## Benchmarks

```@docs
DiffEqDevTools.Shootout
DiffEqDevTools.ShootoutSet
DiffEqDevTools.WorkPrecision
DiffEqDevTools.WorkPrecisionSet
DiffEqDevTools.get_sample_errors
```

## Tagging and comparison helpers

```@docs
DiffEqDevTools.auto_tags
DiffEqDevTools.preset_algorithm_tags
DiffEqDevTools.tag_kind
DiffEqDevTools.get_tags
DiffEqDevTools.unique_tags
DiffEqDevTools.filter_by_tags
DiffEqDevTools.exclude_by_tags
DiffEqDevTools.merge_wp_sets
DiffEqDevTools.available_errors
DiffEqDevTools.wp_area
DiffEqDevTools.best_by_tag
DiffEqDevTools.best_of_families
DiffEqDevTools.with_autodiff_variants
DiffEqDevTools.autoplot
```

## Tableaus

```@docs
DiffEqDevTools.stability_region
DiffEqDevTools.imaginary_stability_interval
DiffEqDevTools.check_tableau
DiffEqDevTools.deduce_Butcher_tableau
DiffEqDevTools.residual_order_condition
```

## Benchmark catalogs, profiles, and reports

```@docs
DiffEqDevTools.AlgorithmSpec
DiffEqDevTools.AlgorithmCatalog
DiffEqDevTools.CandidateDisposition
DiffEqDevTools.default_catalog
DiffEqDevTools.catalog_specs
DiffEqDevTools.register_catalog_provider!
DiffEqDevTools.unregister_catalog_provider!
DiffEqDevTools.AbstractBenchmarkProfile
DiffEqDevTools.NonstiffODE
DiffEqDevTools.StiffODE
DiffEqDevTools.NonstiffDDE
DiffEqDevTools.StiffDDE
DiffEqDevTools.DAE
DiffEqDevTools.NonlinearRootfind
DiffEqDevTools.NonlinearLeastSquares
DiffEqDevTools.IntervalNonlinear
DiffEqDevTools.BenchmarkContext
DiffEqDevTools.benchmark_context
DiffEqDevTools.LaneSpec
DiffEqDevTools.PlotSpec
DiffEqDevTools.PlotPlan
DiffEqDevTools.BenchmarkPlan
DiffEqDevTools.benchmark_plan
DiffEqDevTools.BenchmarkFailure
DiffEqDevTools.BenchmarkReport
DiffEqDevTools.execute_plan
DiffEqDevTools.autobenchmark
DiffEqDevTools.plot_views
DiffEqDevTools.failure_table
DiffEqDevTools.exclusion_table
DiffEqDevTools.report_summary_markdown
DiffEqDevTools.save_report
DiffEqDevTools.load_report
DiffEqDevTools.report_table
DiffEqDevTools.pareto_frontier
DiffEqDevTools.pareto_summary
DiffEqDevTools.rank_methods
DiffEqDevTools.summarize_reports
DiffEqDevTools.ReportDiff
DiffEqDevTools.diff_reports
```
