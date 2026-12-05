module DiffEqBase
if isdefined(Base, :Experimental) &&
        isdefined(Base.Experimental, Symbol("@max_methods"))
    @eval Base.Experimental.@max_methods 1
end

import PrecompileTools

import FastPower

import ArrayInterface

using StaticArraysCore: StaticArraysCore, Size # data arrays

using LinearAlgebra: LinearAlgebra, lu, norm
using Printf: Printf, @printf

using DocStringExtensions: DocStringExtensions, TYPEDEF

using FunctionWrappers: FunctionWrapper

using MuladdMacro: MuladdMacro, @muladd


using FastBroadcast: @.., Serial, Threaded

import RecursiveArrayTools
import TruncatedStacktraces

using Setfield: Setfield, @set, @set!


import Markdown

using FastClosures: @closure

import FunctionWrappersWrappers

using SciMLLogging: SciMLLogging, AbstractVerbositySpecifier, AbstractVerbosityPreset,
    None, Minimal, Standard, Detailed, All, Silent, InfoLevel, WarnLevel, ErrorLevel,
    MessageLevel, @verbosity_specifier, verbosity_to_bool, @SciMLMessage

using SciMLOperators: SciMLOperators, AbstractSciMLOperator,
    DEFAULT_UPDATE_FUNC
using SciMLOperators: isconstant, islinear
import SciMLOperators: update_coefficients, update_coefficients!

import SciMLBase
# This list is a namespace contract: many names are not used by DiffEqBase
# itself but are reached through `DiffEqBase.X` by its extensions, downstream
# sublibraries and packages (DelayDiffEq, Sundials, SciMLSensitivity, ...),
# and test files (see the `no_stale_explicit_imports` ignore in test/qa/qa.jl).
using SciMLBase: @def, DEIntegrator, AbstractDEProblem,
    AbstractDiffEqInterpolation,
    DECallback, DECache, AbstractContinuousCallback,
    AbstractDiscreteCallback,
    AbstractJumpProblem,
    AbstractNoiseProblem, AbstractEnsembleProblem,
    AbstractDynamicalODEProblem,
    AbstractDEAlgorithm, StandardODEProblem,
    AbstractSensitivityAlgorithm, AbstractODEAlgorithm,
    AbstractSDEAlgorithm, AbstractDDEAlgorithm, AbstractDAEAlgorithm,
    AbstractRODEAlgorithm, AbstractBVPAlgorithm,
    DAEInitializationAlgorithm,
    AbstractSteadyStateAlgorithm, AbstractODEProblem,
    AbstractDiscreteProblem, AbstractNonlinearAlgorithm,
    AbstractSDEProblem, AbstractRODEProblem, AbstractDDEProblem,
    AbstractDAEProblem, AbstractSDDEProblem, AbstractBVProblem,
    AbstractTimeseriesSolution, AbstractNoTimeSolution, numargs,
    AbstractODEFunction,
    AbstractDDEFunction,
    AbstractEnsembleSolution,
    AbstractODESolution, AbstractRODESolution, AbstractDAESolution,
    EnsembleSolution, EnsembleSummary,
    NonlinearSolution,
    TimeGradientWrapper, TimeDerivativeWrapper, UDerivativeWrapper,
    UJacobianWrapper, ParamJacobianWrapper,
    check_error!, has_jac, has_tgrad, has_Wfact, has_Wfact_t, has_paramjac,
    AbstractODEIntegrator, AbstractSDEIntegrator, AbstractRODEIntegrator,
    AbstractDDEIntegrator, AbstractSDDEIntegrator,
    unwrap_cache, has_reinit, reinit!,
    postamble!, last_step_failed, has_stats,
    initialize_dae!, build_solution, solution_new_retcode,
    solution_new_tslocation, plot_indices,
    NullParameters, isinplace,
    DISCRETE_OUTOFPLACE_DEFAULT, DISCRETE_INPLACE_DEFAULT,
    has_analytic, calculate_solution_errors!, AbstractNoiseProcess,
    has_colorvec, parameterless_type, undefined_exports,
    is_diagonal_noise, AbstractDiffEqFunction, sensitivity_solution,
    interp_summary, AbstractHistoryFunction, LinearInterpolation,
    ConstantInterpolation, HermiteInterpolation, SensitivityInterpolation,
    @add_kwonly,
    calculate_ensemble_errors,
    isautodifferentiable,
    isdiscrete,
    wrap_sol,
    BVProblem, CallbackSet, ContinuousCallback, DAEFunction, DAEProblem,
    DDEProblem, DiscreteCallback, DiscreteProblem, IntervalNonlinearProblem,
    ODEFunction, ODEProblem, PDEProblem, ReturnCode, SDDEProblem, SDEFunction,
    SDEProblem, SplitFunction, SteadyStateProblem, VectorContinuousCallback,
    addsteps!, change_t_via_interpolation!, get_tmp_cache,
    reeval_internals_due_to_modification!, remake, savevalues!,
    set_proposed_dt!

import SciMLBase: solve, init, step!, solve!, __init, __solve,
    isadaptive, wrapfun_oop, wrapfun_iip,
    unwrap_fw, promote_tspan, set_u!, set_t!, set_ut!,
    extract_alg, checkkwargs, has_kwargs, _concrete_solve_adjoint, _concrete_solve_forward,
    eltypedual, get_updated_symbolic_problem, get_concrete_p, get_concrete_u0, promote_u0,
    isconcreteu0, isconcretedu0, get_concrete_du0, _reshape, value, unitfulvalue, anyeltypedual, allowedkeywords,
    sse, totallength, __sum, DualEltypeChecker,
    NoDefaultAlgorithmError, NoTspanError,
    NaNTspanError, NonSolverError, NoiseSizeIncompatibilityError,
    ProblemSolverPairingError, DirectAutodiffError, NonNumberEltypeError,
    GenericNumberTypeError, ComplexSupportError, ComplexTspanError,
    LateBindingTstopsNotSupportedError,
    NonConcreteEltypeError, _vec

import SciMLStructures

using Reexport: @reexport
@reexport using SciMLBase

const AbstractLinearProblem = SciMLBase.AbstractLinearProblem
const AbstractNonlinearProblem = SciMLBase.AbstractNonlinearProblem
const AbstractIntegralProblem = SciMLBase.AbstractIntegralProblem
const AbstractSteadyStateProblem = SciMLBase.AbstractSteadyStateProblem

SciMLBase.isfunctionwrapper(x::FunctionWrapper) = true

# Rootfinder for callbacks
using BracketingNonlinearSolve: ModAB, NonlinearVerbosity

import SymbolicIndexingInterface as SII

## Extension Functions

## Types

"""
$(TYPEDEF)
"""
abstract type Tableau end

"""
$(TYPEDEF)
"""
abstract type ODERKTableau <: Tableau end

"""
$(TYPEDEF)
"""
abstract type DECostFunction end

import SciMLBase: Void, unwrapped_f, AutoDespecialize, AutoRespecialize, AutoDePSpecialize

import RespecializeParams

include("opaque_void.jl")

include("utils.jl")
include("stats.jl")
include("calculate_residuals.jl")
include("tableaus.jl")
include("dae_initialization.jl")

include("callbacks.jl")
include("common_defaults.jl")
include("solve.jl")
include("internal_euler.jl")
include("norecompile.jl")
include("integrator_accessors.jl")
include("verbosity.jl")
include("check_error.jl")

# This is only used for oop stiff solvers
"""
    default_factorize(A)

Factorize matrix `A` for out-of-place stiff solver paths.

The default implementation uses unchecked LU factorization and is intended as a
solver-author extension hook.
"""
default_factorize(A) = lu(A; check = false)

if isdefined(SciMLBase, :AbstractParameterizedFunction)
    import SciMLBase: AbstractParameterizedFunction
else
    """
    $(TYPEDEF)
    """
    abstract type AbstractParameterizedFunction{iip} <: AbstractODEFunction{iip} end
end

"""
$(TYPEDEF)
"""
struct ConvergenceSetup{P, C}
    probs::P
    convergence_axis::C
end

export DEVerbosity
export initialize!, finalize!

export SensitivityADPassThrough

export AutoDespecialize, AutoRespecialize, AutoDePSpecialize

# Declare DiffEqBase-owned, documented API names `public` so downstream packages can
# drop their `DiffEqBase.X` non-public ExplicitImports ignores. The `public` keyword is
# only parseable on Julia >= 1.11.0-DEV.469, so it is gated to keep the 1.10 floor parsing.
# Only names DiffEqBase itself owns are listed here; names re-exported from SciMLBase (and
# other upstreams) are handled by migrating callers to the owning package.
@static if VERSION >= v"1.11.0-DEV.469"
    eval(
        Expr(
            :public,
            :get_tstops, :get_tstops_array, :get_tstops_max,
            :ExplicitRKTableau, :ImplicitRKTableau, :DECostFunction, :merge_problem_kwargs,
            :has_callbacks,
            # Error checks shared by host and staged (compiled) integrator loops
            :de_check_error, :staged_check_error, :check_error_failed_retcode,
            :check_error_dt_at_min, :check_error_dt_below_time_eps,
            # Callback API (DiffEqBase-owned shared functionality used by downstream solvers)
            :apply_callback!, :apply_discrete_callback!, :CallbackCache,
            :find_first_continuous_callback, :find_callback_time,
            :findall_events!, :max_vector_callback_length, :max_vector_callback_length_int,
            :get_condition,
            # Default-callback API (integrator defaults overridable via solver keywords)
            :ODE_DEFAULT_NORM, :ODE_DEFAULT_ISOUTOFDOMAIN, :ODE_DEFAULT_PROG_MESSAGE,
            :ODE_DEFAULT_UNSTABLE_CHECK, :NAN_CHECK,
            # Tableau extension supertypes downstream tableau packages subtype
            :Tableau, :ODERKTableau,
            # Error-estimate residual hooks solvers call/extend
            :calculate_residuals, :calculate_residuals!,
            # Algorithm/dt setup hooks solvers specialize
            :prepare_alg, :solver_specific_kwargs, :prob2dtmin, :timedepentdtmin, :check_prob_alg_pairing,
            :default_factorize, :stripunits, Symbol("@tight_loop_macros"),
            # Solver-author wrapper/tag types and convergence-testing entry type
            :EvalFunc, :OrdinaryDiffEqTag, :ConvergenceSetup,
            # Bounded rendering of user data for diagnostics, used by solver packages
            :truncate_str
        )
    )
end

include("precompilation.jl")

end # module
