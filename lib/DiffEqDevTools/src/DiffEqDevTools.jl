module DiffEqDevTools

import DiffEqBase
using DiffEqBase: ExplicitRKTableau, ImplicitRKTableau
import RecipesBase
using RecipesBase: @recipe, @series
import RecursiveArrayTools
using RecursiveArrayTools: recursive_mean, vecvecapply
using DiffEqNoiseProcess: NoiseGrid, NoiseWrapper
import StructArrays
using StructArrays: StructArray
import SciMLBase
using SciMLBase: AbstractODEAlgorithm, AbstractODEProblem,
    AbstractSDEProblem, AbstractEnsembleProblem, AbstractDAEProblem,
    AbstractDEAlgorithm, AbstractTimeseriesSolution,
    AbstractIntervalNonlinearProblem, AbstractNonlinearProblem, AbstractNonlinearSolution,
    DAEProblem, EnsembleProblem, EnsembleSolution, EnsembleThreads,
    NonlinearProblem, ODEProblem, ReturnCode, SDDEProblem, SDEProblem, remake
using CommonSolve: init, solve, step!
import SimpleNonlinearSolve
using SimpleNonlinearSolve: SimpleTrustRegion, AutoFiniteDiff
import LinearAlgebra
import RootedTrees
using RootedTrees: RootedTreeIterator, RungeKuttaMethod, residual_order_condition
using Dates: Dates, UTC, now
import Distributed
using Printf: @sprintf
using SHA: sha256
using Serialization: Serialization, serialize, deserialize
import Statistics
using Statistics: mean, median

import Base: length

# These problem/solution/algorithm abstracts are owned by SciMLBase but not yet declared
# `public` there; accessed via SciMLBase (their owner).
using SciMLBase: AbstractDDEAlgorithm, AbstractODESolution, AbstractRODEProblem,
    AbstractSDDEProblem, AbstractBVProblem
# `ConvergenceSetup` and `ODERKTableau` are defined and owned only in DiffEqBase
# (not re-exported by SciMLBase) and are not declared `public` there.
using DiffEqBase: ConvergenceSetup, ODERKTableau

import LinearAlgebra: norm, I

const TIMESERIES_ERRORS = Set([:l2, :l∞, :L2, :L∞])
const DENSE_ERRORS = Set([:L2, :L∞])
const WEAK_TIMESERIES_ERRORS = Set([:weak_l2, :weak_l∞])
const WEAK_DENSE_ERRORS = Set([:weak_L2, :weak_L∞])
const WEAK_ERRORS = union(
    Set([:weak_final]),
    WEAK_TIMESERIES_ERRORS, WEAK_DENSE_ERRORS
)
const ALL_ERRORS = union(
    [:final],
    TIMESERIES_ERRORS, DENSE_ERRORS, WEAK_TIMESERIES_ERRORS, WEAK_DENSE_ERRORS, WEAK_ERRORS
)

include("benchmark.jl")
include("convergence.jl")
include("plotrecipes.jl")
include("autoplot.jl")
include("catalog.jl")
include("profiles.jl")
include("nonlinear_profiles.jl")
include("report.jl")
include("persistence.jl")
include("analysis.jl")
include("test_solution.jl")
include("ode_tableaus.jl")
include("tableau_info.jl")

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
    NonlinearRootfind, NonlinearLeastSquares, IntervalNonlinear,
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
