module DiffEqDevTools

import DiffEqBase
using DiffEqBase: ExplicitRKTableau, ImplicitRKTableau
import RecipesBase
using RecipesBase: @recipe
import RecursiveArrayTools
using RecursiveArrayTools: recursive_mean, vecvecapply
using DiffEqNoiseProcess: NoiseGrid, NoiseWrapper
import StructArrays
import SciMLBase
using SciMLBase: AbstractODEAlgorithm, AbstractODEProblem,
    AbstractSDEProblem, AbstractEnsembleProblem, AbstractDAEProblem,
    AbstractDEAlgorithm, AbstractTimeseriesSolution,
    DAEProblem, EnsembleProblem, EnsembleSolution, EnsembleThreads,
    NonlinearProblem, ODEProblem, ReturnCode, SDDEProblem, SDEProblem, remake
import SciMLBenchmarkTools
using SciMLBenchmarkTools:
    WorkPrecision, WorkPrecisionSet, available_errors,
    auto_tags, preset_algorithm_tags, tag_kind, filter_by_tags, exclude_by_tags,
    get_tags, unique_tags, merge_wp_sets,
    wp_area, best_by_tag, best_of_families, with_autodiff_variants,
    autoplot,
    AlgorithmSpec, AlgorithmCatalog, CandidateDisposition,
    default_catalog, catalog_specs, register_catalog_provider!,
    unregister_catalog_provider!,
    AbstractBenchmarkProfile, BenchmarkContext, benchmark_context,
    LaneSpec, PlotSpec, PlotPlan, BenchmarkPlan, benchmark_plan,
    BenchmarkFailure, BenchmarkReport, execute_plan, autobenchmark,
    plot_views, failure_table, exclusion_table, report_summary_markdown,
    save_report, load_report, report_table, pareto_frontier, pareto_summary,
    rank_methods, summarize_reports, ReportDiff, diff_reports
using SciMLBenchmarkTools:
    TIMESERIES_ERRORS, DENSE_ERRORS, WEAK_TIMESERIES_ERRORS, WEAK_DENSE_ERRORS,
    WEAK_ERRORS,
    _COVERAGE_ORDER, _nan_errors, _setup_tags, _setup_name, _combined_tags,
    _timed_out, _dicts_to_structarray, _default_name, _needs_timeseries,
    _needs_dense, _detect_providers, _evaluate_spec, _spec_to_setup,
    _build_plot_plan, _plan_fingerprint, _build_lane_appxsol,
    _sanitize_setup, _sanitize_meta_value
using CommonSolve: init, solve, step!
import SimpleNonlinearSolve
using SimpleNonlinearSolve: SimpleTrustRegion, AutoFiniteDiff
import LinearAlgebra
import RootedTrees
using RootedTrees: RootedTreeIterator, RungeKuttaMethod, residual_order_condition
import Distributed
import Random
using Serialization: Serialization
import Statistics
using Statistics: mean

import Base: length

# These problem/solution/algorithm abstracts are owned by SciMLBase but not yet declared
# `public` there; accessed via SciMLBase (their owner).
using SciMLBase: AbstractODESolution, AbstractRODEProblem,
    AbstractSDDEProblem, AbstractBVProblem
# `ConvergenceSetup` and `ODERKTableau` are defined and owned only in DiffEqBase
# (not re-exported by SciMLBase) and are not declared `public` there.
using DiffEqBase: ConvergenceSetup, ODERKTableau

import LinearAlgebra: norm, I

include("benchmark.jl")
include("convergence.jl")
include("plotrecipes.jl")
include("catalog.jl")
include("profiles.jl")
include("sde_profiles.jl")
include("report.jl")
include("persistence.jl")
include("test_solution.jl")
include("ode_tableaus.jl")
include("tableau_info.jl")

function __init__()
    register_catalog_provider!(:diffeq_external, _external_catalog_specs)
    return nothing
end

export ConvergenceSimulation, ConvergenceTrajectory, Shootout, ShootoutSet, TestSolution

#Benchmark Functions
export Shootout, ShootoutSet, WorkPrecision, WorkPrecisionSet

export test_convergence, analyticless_test_convergence, appxtrue

export get_sample_errors

#Tagging and filtering
export auto_tags, preset_algorithm_tags, tag_kind, filter_by_tags, exclude_by_tags, get_tags, unique_tags,
    merge_wp_sets

#Multiple error estimates from one run
export available_errors

#Best-of-family selection
export wp_area, best_by_tag, best_of_families

#AutoDiff comparison helpers
export with_autodiff_variants

#Comparison plot sets
export autoplot

#Catalogs, profiles, plans, and reports
export AlgorithmSpec, AlgorithmCatalog, CandidateDisposition,
    default_catalog, catalog_specs, register_catalog_provider!,
    unregister_catalog_provider!
export AbstractBenchmarkProfile, NonstiffODE, StiffODE, NonstiffDDE, StiffDDE, DAE,
    NonstiffSDE, StiffSDE,
    BenchmarkContext, benchmark_context, LaneSpec, PlotSpec, PlotPlan,
    BenchmarkPlan, benchmark_plan
export BenchmarkFailure, BenchmarkReport, execute_plan, autobenchmark,
    plot_views, failure_table, exclusion_table, report_summary_markdown
export save_report, load_report, report_table, pareto_frontier, pareto_summary,
    rank_methods, summarize_reports, ReportDiff, diff_reports

#Tab Functions
export stability_region, residual_order_condition, check_tableau, imaginary_stability_interval

export deduce_Butcher_tableau

end # module
