module OrdinaryDiffEqMultirateImplicit

import OrdinaryDiffEqCore: step_end_time, step_stage_time,
    alg_order, isfsal,
    OrdinaryDiffEqAdaptiveImplicitAlgorithm,
    OrdinaryDiffEqNewtonAdaptiveAlgorithm, OrdinaryDiffEqRosenbrockAdaptiveAlgorithm,
    generic_solver_docstring, differentiation_rk_docstring,
    unwrap_alg, initialize!, perform_step!,
    calculate_residuals, calculate_residuals!,
    OrdinaryDiffEqMutableCache, OrdinaryDiffEqConstantCache,
    @cache, alg_cache, full_cache, get_fsalfirstlast,
    nlsolve_f, issplit, _fixup_ad, _unwrap_val,
    _vec, _reshape, LinearAliasSpecifier
import OrdinaryDiffEqCore
import FastBroadcast: @..
import MuladdMacro: @muladd
import RecursiveArrayTools: recursivefill!
import DiffEqBase
import LinearAlgebra: UniformScaling
import LinearSolve
import SparseArrays: SparseMatrixCSC, getcolptr, issparse, nnz, nonzeros, rowvals
using SciMLBase: SplitFunction, LinearProblem, init
import SciMLBase
import SciMLOperators: AbstractSciMLOperator, WOperator, update_coefficients!
using OrdinaryDiffEqNonlinearSolve: build_nlsolver, nlsolve!, nlsolvefail,
    markfirststage!, isnewton, set_new_W!, NLNewton
using OrdinaryDiffEqDifferentiation: build_uf, build_jac_config, build_J_W,
    calc_J, calc_J!, jacobian2W, jacobian2W!, dolinsolve, wrapprecs, issuccess_W
import ADTypes: AutoForwardDiff
import OrdinaryDiffEqMultirate: mri_gark_tableau
using OrdinaryDiffEqMultirate: MRIGARKTableau, _extrapolation_sequence,
    _mrigark_substage, _mrigark_substage!

using Reexport
@reexport using SciMLBase

include("algorithms.jl")
include("alg_utils.jl")
include("multirate_implicit_tableaus.jl")
include("multirate_implicit_caches.jl")
include("multirate_implicit_perform_step.jl")

export MREIL, MRIGARKIRK21a, MRIGARKESDIRK34a, MRIGARKESDIRK46a

end
