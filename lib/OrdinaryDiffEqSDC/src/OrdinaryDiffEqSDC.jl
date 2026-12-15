module OrdinaryDiffEqSDC

import OrdinaryDiffEqCore: isfsal, issplit,
    OrdinaryDiffEqNewtonAdaptiveAlgorithm,
    alg_adaptive_order,
    generic_solver_docstring,
    unwrap_alg, perform_step!,
    OrdinaryDiffEqMutableCache, OrdinaryDiffEqConstantCache,
    @cache, alg_cache, get_fsalfirstlast,
    constvalue, _fixup_ad, _ode_interpolant, _ode_interpolant!, _ode_addsteps!,
    hermite_interpolant, hermite_interpolant!, interpolation_differential_vars,
    @threaded, isthreaded, ODEIntegrator, isnewton
using OrdinaryDiffEqCore: step_end_time
import OrdinaryDiffEqCore
# `alg_order`, `full_cache`, `isadaptive` and `resize_non_user_cache!` are owned by
# SciMLBase and extended here, so they need `import`; `initialize!` is owned by DiffEqBase.
import SciMLBase: alg_order, full_cache, isadaptive, resize_non_user_cache!
import DiffEqBase: initialize!, calculate_residuals, calculate_residuals!
import FastBroadcast: @..
import MuladdMacro: @muladd
import LinearAlgebra
import RecursiveArrayTools: recursivefill!, recursivecopy!, copyat_or_push!
using OrdinaryDiffEqNonlinearSolve: build_nlsolver, nlsolve!, nlsolvefail,
    markfirststage!, refactorize_next_solve!, NLNewton
import ADTypes: AutoForwardDiff
using EnumX: @enumx

using Reexport: Reexport, @reexport
using SciMLBase: SciMLBase, _unwrap_val, SplitFunction
@reexport using SciMLBase

# Time of the stage at fraction `c` of the current step. A stage at the end of a step
# that lands on a tstop is evaluated at the tstop itself, which `t + dt` can miss by
# a rounding error.
@inline function _stage_time(integrator, t, c, dt)
    tstage = t + c * dt
    return isone(c) ? oftype(tstage, step_end_time(integrator, tstage)) : tstage
end

include("sdc_tableaus.jl")
include("min_sr_s_coefficients.jl")
include("algorithms.jl")
include("alg_utils.jl")
include("sdc_caches.jl")
include("sdc_perform_step.jl")
include("sdc_interpolants.jl")

export SDC, SDCNodes, SDCQuadrature, SDCSweeper, SDCStepUpdate

end
