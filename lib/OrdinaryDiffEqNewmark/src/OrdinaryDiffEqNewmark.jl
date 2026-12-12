module OrdinaryDiffEqNewmark

import OrdinaryDiffEqCore: step_end_time, step_stage_time,
    initialize!, perform_step!, unwrap_alg,
    alg_extrapolates, isadaptive, alg_order,
    OrdinaryDiffEqAlgorithm, OrdinaryDiffEqNewtonAlgorithm,
    OrdinaryDiffEqMutableCache, OrdinaryDiffEqConstantCache,
    OrdinaryDiffEqNewtonAdaptiveAlgorithm,
    OrdinaryDiffEqImplicitSecondOrderAlgorithm,
    OrdinaryDiffEqAdaptiveImplicitSecondOrderAlgorithm,
    OrdinaryDiffEqAdaptiveAlgorithm, CompiledFloats, uses_uprev,
    alg_cache, _vec, _reshape, @cache, isfsal,
    constvalue, _unwrap_val, _ode_interpolant,
    trivial_limiter!, _ode_interpolant!,
    get_fsalfirstlast, generic_solver_docstring,
    OrdinaryDiffEqCore
import DiffEqBase: calculate_residuals, calculate_residuals!
import PreallocationTools: DiffCache, get_tmp
using TruncatedStacktraces, MuladdMacro, MacroTools, FastBroadcast, RecursiveArrayTools
import SciMLBase: full_cache
using SciMLBase: DynamicalODEFunction
using LinearAlgebra: mul!, lmul!, I
import FastBroadcast: @..
import MuladdMacro: @muladd
import ADTypes: AutoForwardDiff

using NonlinearSolveFirstOrder

using Reexport
@reexport using DiffEqBase

using ConcreteStructs

include("algorithms.jl")
include("alg_utils.jl")
include("newmark_caches.jl")
include("newmark_nlsolve.jl")
include("newmark_perform_step.jl")

export NewmarkBeta, GeneralizedAlpha
end
