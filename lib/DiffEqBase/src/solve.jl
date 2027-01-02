"""
    EvalFunc(f)

Callable wrapper used by DiffEqBase solve dispatch to pass an already-prepared
function object through interfaces that expect a function-like value.

# Fields
- `f`: Wrapped callable object.
"""
struct EvalFunc{F} <: Function
    f::F
end
(f::EvalFunc)(args...) = f.f(args...)

"""
    has_callbacks(kwargs)

Check if there are any callbacks in the kwargs. Returns `true` if callbacks are present.
"""
function has_callbacks(kwargs)
    cb = get(kwargs, :callback, nothing)
    cb === nothing && return false
    cb isa CallbackSet && return !isempty(cb)
    return true
end

"""
    merge_problem_kwargs(prob; merge_callbacks=true, erase_callbacks=nothing, kwargs…)

Merges kwargs stored in `prob.kwargs` with the provided `kwargs`, following
DiffEq's standard merging rules:
- Problem kwargs are merged first
- Passed kwargs take precedence (i.e., they override problem kwargs)
- If `merge_callbacks=true` and both prob and kwargs have callbacks, they are
  merged into a `CallbackSet` rather than one overriding the other

Returns the merged kwargs as a Base.pairs.

This function is intended for use by problem types that override `__solve` or `__init`
and need to manually handle kwargs merging that would normally be done by `solve_call`
or `init_call`.

# Callback specialization

Wrapper packages with fixed callback types can pass `erase_callbacks = false` to
`solve` or `init` to keep the merged callbacks specialized independently of the
problem function's specialization. This specializes the solver on all merged callback
types, including user callbacks. The default preserves the problem's usual callback
erasure behavior. `erase_callbacks = nothing` inherits from `prob.kwargs`,
or defaults to `true` when unset.

For an `AbstractJumpProblem{P}` wrapper, an explicit Boolean (passed or stored in
`prob.kwargs`) is kept in the returned kwargs as `erase_callbacks`, so the wrapper's
solver hook forwards it to the inner problem's `init` or `solve`, which then decides
whether its own specialization erases callbacks. The inner problem is never read while
merging. When `P <: SciMLBase.AbstractDiscreteProblem` the keyword is consumed instead,
so solvers that reject unknown keywords (e.g. `SSAStepper`) never receive it.
Jump wrapper merges resolve the setting using the algorithm selected by `solve` or
`init`, or the `alg` keyword for a standalone merge. With no algorithm context, a
standalone jump wrapper merge preserves the keyword using ordinary kwargs precedence.

An algorithm that lists `:erase_callbacks` in [`solver_specific_kwargs`](@ref) owns the
name. The value is then neither validated nor interpreted here: it is returned as is,
with passed kwargs taking precedence over `prob.kwargs` (including a passed `nothing`),
and callback erasure follows the default. The `alg` keyword can be passed or stored
in `prob.kwargs`.
"""
function merge_problem_kwargs(prob; merge_callbacks = true, kwargs...)
    alg = _selected_alg(prob, (), kwargs)
    return _merge_problem_kwargs(prob, alg; merge_callbacks, kwargs...)
end

function merge_problem_kwargs(prob::AbstractJumpProblem; merge_callbacks = true, kwargs...)
    context = get(task_local_storage(), :DiffEqBase_jump_algorithm, nothing)
    if context !== nothing && first(context) === prob
        alg = _selected_alg(prob, last(context), kwargs)
        return _merge_problem_kwargs(prob, alg; merge_callbacks, kwargs...)
    end
    alg = _selected_alg(prob, (), kwargs)
    return _merge_problem_kwargs(prob, alg, alg !== nothing; merge_callbacks, kwargs...)
end

function _merge_problem_kwargs(prob, alg, resolve_erasure = true; merge_callbacks, kwargs...)
    explicit_erase = resolve_erasure ? _explicit_callback_erasure(prob, kwargs, alg) : nothing
    supports_erasure = _erases_callback_types(prob)
    erases = explicit_erase !== false && supports_erasure

    # Special handling for callback merging
    if has_kwargs(prob)
        if merge_callbacks && haskey(prob.kwargs, :callback) && haskey(kwargs, :callback)
            pcb = prob.kwargs[:callback]
            kwargs_temp = NamedTuple{
                Base.diff_names(
                    Base._nt_names(values(kwargs)),
                    (:callback,)
                ),
            }(values(kwargs))
            merged_callback = if erases && pcb isa CallbackSet{Vector{Any}, Vector{Any}}
                _merge_erased_callbacks(pcb, values(kwargs).callback)
            else
                CallbackSet(pcb, values(kwargs).callback)
            end
            kwargs = merge(kwargs_temp, NamedTuple{(:callback,)}((merged_callback,)))
        end
        kwargs = isempty(prob.kwargs) ? kwargs : merge(values(prob.kwargs), kwargs)
    end

    if resolve_erasure && !_solver_owns_erase_callbacks(alg) && haskey(kwargs, :erase_callbacks)
        kwargs = Base.structdiff((; kwargs...), (; erase_callbacks = nothing))
    end
    if explicit_erase !== nothing && !supports_erasure && _forwards_callback_erasure(prob)
        kwargs = merge((; kwargs...), (; erase_callbacks = explicit_erase))
    end
    if erases
        callback = haskey(kwargs, :callback) ? kwargs[:callback] : nothing
        kwargs = merge(
            (; kwargs...),
            (; callback = _erase_callback_types(callback))
        )
    end

    return kwargs
end

function _resolve_erase_callbacks_value(val)
    val === nothing && return nothing
    val isa Bool && return val
    throw(ArgumentError("`erase_callbacks` must be a `Bool` or `nothing`, got $(repr(val))"))
end

_solver_owns_erase_callbacks(alg) = :erase_callbacks in solver_specific_kwargs(alg)

function _callback_erasure_option(prob, kwargs)
    value = get(kwargs, :erase_callbacks, nothing)
    if value === nothing && has_kwargs(prob)
        return get(prob.kwargs, :erase_callbacks, nothing)
    end
    return value
end

function _explicit_callback_erasure(prob, kwargs, alg)
    _solver_owns_erase_callbacks(alg) && return nothing
    return _resolve_erase_callbacks_value(_callback_erasure_option(prob, kwargs))
end

function _callback_erasure_enabled(prob, kwargs, alg)
    resolved = _explicit_callback_erasure(prob, kwargs, alg)
    return resolved === nothing ? true : resolved
end

_forwards_callback_erasure(prob) = false
function _forwards_callback_erasure(::SciMLBase.AbstractJumpProblem{P}) where {P}
    return !(P <: SciMLBase.AbstractDiscreteProblem)
end

# Erasure rewrites `prob.kwargs`, which rebuilds the problem through
# `ConstructionBase.setproperties`. That works for these families but not for
# `RODEProblem` or `BVProblem`, which SciMLBase gives no constructor it can use, so
# those keep their callbacks as given.
const _ERASABLE_CALLBACK_PROBLEMS = Union{
    SciMLBase.AbstractODEProblem, SciMLBase.AbstractSDEProblem,
    SciMLBase.AbstractDAEProblem, SciMLBase.AbstractDDEProblem,
    SciMLBase.AbstractSDDEProblem,
}

# Restricted to Julia >= 1.12. On older versions Enzyme's forward mode is exercised
# through continuous callbacks (see test/AD), and it aborts LLVM verification on the
# erased vector's dynamic dispatch instead of throwing a catchable error; 1.11+ gates
# Enzyme off, so erasure is enabled only where it has been validated.
function _erases_callback_types(prob)
    VERSION >= v"1.12" || return false
    prob isa _ERASABLE_CALLBACK_PROBLEMS || return false
    prob isa SciMLBase.AbstractBVProblem && return false
    hasfield(typeof(prob), :f) || return false
    specialize = SciMLBase.specialization(prob.f)
    return specialize === SciMLBase.AutoSpecialize ||
        specialize === SciMLBase.AutoDespecialize ||
        specialize === SciMLBase.NoSpecialize
end

function _erase_problem_callback_types(prob)
    if !_erases_callback_types(prob) || !has_kwargs(prob)
        return prob
    end
    # Always write an erased callback kwarg — including an empty set when the
    # problem had none — so Auto/NoSpecialize problems share one concrete type
    # (and therefore one integrator type) as callbacks change.
    callback = haskey(prob.kwargs, :callback) ? prob.kwargs[:callback] : nothing
    callback = _erase_callback_types(callback)
    return @set prob.kwargs = merge((; prob.kwargs...), (; callback))
end

"""
    solver_specific_kwargs(alg) -> Tuple{Vararg{Symbol}}

Return the names of the keyword arguments that `alg` consumes beyond the common solver
keywords. `solve` and `init` exempt these names from the `kwargshandle` keyword check
only when `alg` is the selected algorithm. The fallback returns `()`; solver packages
specialize it for their algorithm types.
"""
solver_specific_kwargs(alg) = ()

const ORDINARYDIFFEQ_LIMITER_KWARGS = (:stage_limiter, :step_limiter, :erase_callbacks)

function _selected_alg(prob, args, kwargs)
    isempty(args) || return first(args)
    haskey(kwargs, :alg) && return kwargs[:alg]
    return has_kwargs(prob) ? get(prob.kwargs, :alg, nothing) : nothing
end

function checkkwargs_for_alg(kwargshandle, alg; kwargs...)
    exempt = NamedTuple{(ORDINARYDIFFEQ_LIMITER_KWARGS..., solver_specific_kwargs(alg)...)}
    return checkkwargs(kwargshandle; Base.structdiff(values(kwargs), exempt)...)
end

function init_call(
        _prob, args...; merge_callbacks = true, kwargshandle = nothing,
        kwargs...
    )
    kwargshandle = kwargshandle === nothing ? SciMLBase.KeywordArgError : kwargshandle
    kwargshandle = has_kwargs(_prob) && haskey(_prob.kwargs, :kwargshandle) ?
        _prob.kwargs[:kwargshandle] : kwargshandle

    # Merge problem kwargs with passed kwargs
    alg = _selected_alg(_prob, args, kwargs)
    kwargs = _merge_problem_kwargs(_prob, alg; merge_callbacks, kwargs...)

    checkkwargs_for_alg(kwargshandle, alg; kwargs...)

    return if _prob isa Union{ODEProblem, DAEProblem} && isnothing(_prob.u0) &&
            !has_callbacks(kwargs)
        build_null_integrator(_prob, args...; kwargs...)
    elseif hasfield(typeof(_prob), :f) && hasfield(typeof(_prob.f), :f) &&
            _prob.f.f isa EvalFunc
        Base.invokelatest(__init, _prob, args...; kwargs...) #::T
    else
        __init(_prob, args...; kwargs...) #::T
    end
end

Base.@constprop :aggressive function init(
        prob::AbstractDEProblem, args...; sensealg = nothing,
        u0 = nothing, p = nothing, verbose = DEFAULT_VERBOSE, kwargs...
    )
    if sensealg === nothing && has_kwargs(prob) && haskey(prob.kwargs, :sensealg)
        sensealg = prob.kwargs[:sensealg]
    end

    u0 = u0 !== nothing ? u0 : prob.u0
    p = p !== nothing ? p : prob.p

    return init_up(prob, sensealg, u0, p, args...; verbose, kwargs...)
end

function init(prob::AbstractJumpProblem, args...; kwargs...)
    return _with_jump_algorithm(prob, args, kwargs) do
        init_call(prob, args...; kwargs...)
    end
end

Base.@constprop :aggressive function init_up(prob::AbstractDEProblem, sensealg, u0, p, args...; kwargs...)
    alg = extract_alg(args, kwargs, has_kwargs(prob) ? prob.kwargs : kwargs)
    if isnothing(alg) && (isempty(args) || first(args) === nothing)
        alg = prepare_alg(alg, u0, p, prob)
    end
    return if isnothing(alg) || !(alg isa AbstractDEAlgorithm) # Default algorithm handling
        _prob = get_concrete_problem(
            prob, !(prob isa DiscreteProblem); alg, u0,
            p, kwargs...
        )
        init_call(_prob, args...; kwargs...)
    else
        tstops = get(kwargs, :tstops, nothing)
        if tstops === nothing && has_kwargs(prob)
            tstops = get(prob.kwargs, :tstops, nothing)
        end
        if !(tstops isa Union{Nothing, AbstractArray, Tuple, Real}) &&
                !SciMLBase.allows_late_binding_tstops(alg)
            throw(LateBindingTstopsNotSupportedError())
        end
        _prob, _alg = _prepare_alg_and_problem(prob, alg, u0, p; kwargs...)
        check_prob_alg_pairing(_prob, alg) # alg for improved inference
        if length(args) > 1
            init_call(_prob, _alg, Base.tail(args)...; kwargs...)
        else
            init_call(_prob, _alg; kwargs...)
        end
    end
end

function solve_call(
        _prob, args...; merge_callbacks = true, kwargshandle = nothing,
        kwargs...
    )
    kwargshandle = kwargshandle === nothing ? SciMLBase.KeywordArgError : kwargshandle
    kwargshandle = has_kwargs(_prob) && haskey(_prob.kwargs, :kwargshandle) ?
        _prob.kwargs[:kwargshandle] : kwargshandle

    # Merge problem kwargs with passed kwargs
    alg = _selected_alg(_prob, args, kwargs)
    kwargs = _merge_problem_kwargs(_prob, alg; merge_callbacks, kwargs...)

    checkkwargs_for_alg(kwargshandle, alg; kwargs...)
    if isdefined(_prob, :u0)
        if _prob.u0 isa Array
            if !isconcretetype(RecursiveArrayTools.recursive_unitless_eltype(_prob.u0))
                throw(NonConcreteEltypeError(RecursiveArrayTools.recursive_unitless_eltype(_prob.u0)))
            end

            if !(eltype(_prob.u0) <: Number) && !(eltype(_prob.u0) <: Enum) &&
                    !(_prob.u0 isa AbstractVector{<:AbstractArray} && _prob isa AbstractBVProblem)
                # Allow Enums for FunctionMaps, make into a trait in the future
                # BVPs use Vector of Arrays for initial guesses
                throw(NonNumberEltypeError(eltype(_prob.u0)))
            end
        end

        if _prob.u0 === nothing && !has_callbacks(kwargs)
            return build_null_solution(_prob, args...; kwargs...)
        end
    end

    return if hasfield(typeof(_prob), :f) && hasfield(typeof(_prob.f), :f) &&
            _prob.f.f isa EvalFunc
        Base.invokelatest(__solve, _prob, args...; kwargs...) #::T
    else
        __solve(_prob, args...; kwargs...) #::T
    end
end

mutable struct NullODEIntegrator{IIP, ProbType, T, SolType, F, P} <:
    AbstractODEIntegrator{Nothing, IIP, Nothing, T}
    du::Vector{Float64}
    u::Vector{Float64}
    t::T
    prob::ProbType
    sol::SolType
    f::F
    p::P
end
function build_null_integrator(
        prob::AbstractDEProblem, args...;
        kwargs...
    )
    sol = solve(prob, args...; kwargs...)
    # The DAE initialization in `build_null_solution` may change the parameter
    # object `prob.p` via `@reset`, hence use the "new" prob instead of the "old" one.
    prob = sol.prob
    return NullODEIntegrator{
        isinplace(prob), typeof(prob), eltype(prob.tspan), typeof(sol),
        typeof(prob.f), typeof(prob.p),
    }(
        Float64[],
        Float64[],
        prob.tspan[1],
        prob,
        sol,
        prob.f,
        prob.p
    )
end
function solve!(integ::NullODEIntegrator)
    integ.t = integ.sol.t[end]
    return nothing
end
function step!(integ::NullODEIntegrator, dt = nothing, stop_at_tdt = false)
    if !isnothing(dt)
        integ.t += dt
    else
        integ.t = integ.sol.t[end]
    end
    return nothing
end
function SciMLBase.derivative_discontinuity!(integ::NullODEIntegrator, u) end
SciMLBase.check_error(integ::NullODEIntegrator) = integ.sol.retcode

function hack_null_solution_init(prob)
    if SciMLBase.has_initialization_data(prob.f)
        initializeprob = prob.f.initialization_data.initializeprob
        nlsol = solve(initializeprob)
        success = SciMLBase.successful_retcode(nlsol)
        if prob.f.initialization_data.initializeprobpmap !== nothing
            @reset prob.p = prob.f.initializeprobpmap(prob, nlsol)
        end
    else
        success = true
    end
    return prob, success
end

function build_null_solution(
        prob::AbstractDEProblem, args...;
        saveat = (),
        save_everystep = true,
        save_on = true,
        save_start = save_everystep || isempty(saveat) ||
            saveat isa Number || prob.tspan[1] in saveat,
        save_end = true,
        kwargs...
    )
    ts = if saveat === ()
        if save_start && save_end
            [prob.tspan[1], prob.tspan[2]]
        elseif save_start && !save_end
            [prob.tspan[1]]
        elseif !save_start && save_end
            [prob.tspan[2]]
        else
            eltype(prob.tspan)[]
        end
    elseif saveat isa Number
        prob.tspan[1]:saveat:prob.tspan[2]
    else
        saveat
    end

    timeseries = [Float64[] for i in 1:length(ts)]

    prob, success = hack_null_solution_init(prob)
    retcode = success ? ReturnCode.Success : ReturnCode.InitialFailure
    return build_solution(prob, nothing, ts, timeseries; dense = true, retcode)
end

"""
```julia
solve(prob::AbstractDEProblem, alg::Union{AbstractDEAlgorithm, Nothing}; kwargs...)
```

## Arguments

The only positional argument is `alg` which is optional. By default, `alg = nothing`.
If `alg = nothing`, then `solve` dispatches to the DifferentialEquations.jl automated
algorithm selection (if `using DifferentialEquations` was done, otherwise it will
error with a `MethodError`).

## Keyword Arguments

The DifferentialEquations.jl universe has a large set of common arguments available
for the `solve` function. These arguments apply to `solve` on any problem type and
are only limited by limitations of the specific implementations.

Many of the defaults depend on the algorithm or the package the algorithm derives
from. Not all of the interface is provided by every algorithm.
For more detailed information on the defaults and the available options
for specific algorithms / packages, see the manual pages for the solvers of specific
problems. To see whether a specific package is compatible with the use of a
given option, see the [Solver Compatibility Chart](https://docs.sciml.ai/DiffEqDocs/stable/basics/compatibility_chart/#Solver-Compatibility-Chart)

### Default Algorithm Hinting

To help choose the default algorithm, the keyword argument `alg_hints` is
provided to `solve`. `alg_hints` is a `Vector{Symbol}` which describe the
problem at a high level to the solver. The options are:

* `:auto` vs `:nonstiff` vs `:stiff` - Denotes the equation as nonstiff/stiff.
  `:auto` allow the default handling algorithm to choose stiffness detection
  algorithms. The default handling defaults to using `:auto`.

Currently unused options include:

* `:interpolant` - Denotes that a high-precision interpolation is important.
* `:memorybound` - Denotes that the solver will be memory bound.

This functionality is derived via the benchmarks in
[SciMLBenchmarks.jl](https://github.com/SciML/SciMLBenchmarks.jl)

#### SDE Specific Alghints

* `:additive` - Denotes that the underlying SDE has additive noise.
* `:stratonovich` - Denotes that the solution should adhere to the Stratonovich
  interpretation.

### Output Control

These arguments control the output behavior of the solvers. It defaults to maximum
output to give the best interactive user experience, but can be reduced all the
way to only saving the solution at the final timepoint.

The following options are all related to output control. See the "Examples"
section at the end of this page for some example usage.

* `dense`: Denotes whether to save the extra pieces required for dense (continuous)
  output. Default is `save_everystep && isempty(saveat)` for algorithms which have
  the ability to produce dense output, i.e. by default it's `true` unless the user
  has turned off saving on steps or has chosen a `saveat` value. If `dense=false`,
  the solution still acts like a function, and `sol(t)` is a linear interpolation
  between the saved time points.
* `saveat`: Denotes specific times to save the solution at, during the solving
  phase. The solver will save at each of the timepoints in this array in the
  most efficient manner available to the solver. If only `saveat` is given, then
  the arguments `save_everystep` and `dense` are `false` by default.
  If `saveat` is given a number, then it will automatically expand to
  `tspan[1]:saveat:tspan[2]`. For methods where interpolation is not possible,
  `saveat` may be equivalent to `tstops`. The default value is `[]`.
* `save_idxs`: Denotes the indices for the components of the equation to save.
  Defaults to saving all indices. For example, if you are solving a 3-dimensional ODE,
  and given `save_idxs = [1, 3]`, only the first and third components of the
  solution will be outputted.
  Notice that of course in this case the outputted solution will be two-dimensional.
* `tstops`: Denotes *extra* times that the timestepping algorithm must step to.
  This should be used to help the solver deal with discontinuities and
  singularities, since stepping exactly at the time of the discontinuity will
  improve accuracy. If a method cannot change timesteps (fixed timestep
  multistep methods), then `tstops` will use an interpolation,
  matching the behavior of `saveat`. If a method cannot change timesteps and
  also cannot interpolate, then `tstops` must be a multiple of `dt` or else an
  error will be thrown. `tstops` may also be a function `tstops(p, tspan)`, accepting the parameter
  object and `tspan`, returning the vector of time points to stop at. Default is `[]`.
* `d_discontinuities`: Denotes locations of discontinuities in low-order derivatives
  of the vector field `f`. Each entry `t_d` is added as a tstop, and when the
  integrator lands on `t_d` it advances `t` by one ULP in the integration direction
  and re-evaluates the FSAL cache on the post-discontinuity side. The convention
  is *right-continuous*: `f` evaluated at `t_d` is the "old" regime and `f` at
  `nextfloat(t_d)` is the "new" regime, so user code should be written as
  ```julia
  if t > t_d
      # new regime
  else
      # old regime
  end
  ```
  Writing `t >= t_d` also works but means the solver takes one step of post-regime
  integration with a pre-regime-evaluated FSAL, which is less efficient and can
  reduce step acceptance near the discontinuity. A `d_discontinuities` entry at
  `tspan[1]` is supported (the starting-time case), in which case the first step
  begins at `nextfloat(tspan[1])`; this is useful for callbacks that need to
  activate immediately. The default is `[]`.
* `save_everystep`: Saves the result at every step.
  Default is true if `isempty(saveat)`.
* `save_on`: Denotes whether intermediate solutions are saved. This overrides the
  settings of `dense`, `saveat` and `save_everystep` and is used by some applications
  to manually turn off saving temporarily. Everyday use of the solvers should leave
  this unchanged. Defaults to `true`.
* `save_start`: Denotes whether the initial condition should be included in the solution
  type as the first timepoint. This setting overrides `saveat` when set to `false`.
  Defaults to
  `save_everystep || isempty(saveat) || saveat isa Number || prob.tspan[1] in saveat`.
* `save_end`: Denotes whether the final condition should be included in the solution type
  as the final timepoint. This setting is overridden by other saving settings when set to
  `false`. Defaults to
  `save_everystep || isempty(saveat) || saveat isa Number || prob.tspan[2] in saveat`.
* `initialize_save`: Denotes whether to save after the callback initialization
  phase (when `derivative_discontinuity=true`). Defaults to `true`.

Note that `dense` requires `save_everystep=true` and `saveat=false`. If you need
additional saving while keeping dense output, see
[the SavingCallback in the Callback Library](https://docs.sciml.ai/DiffEqCallbacks/stable/output_saving/#DiffEqCallbacks.SavingCallback).

### Stepsize Control

These arguments control the timestepping routines.

#### Basic Stepsize Control

These are the standard options for controlling stepping behavior. Error estimates
do the comparison

```math
err_{scaled} = err/(abstol + max(uprev,u)*reltol)
```

The scaled error is guaranteed to be `<1` for a given local error estimate
(note: error estimates are local unless the method specifies otherwise). `abstol`
controls the non-scaling error and thus can be thought of as the error around zero.
`reltol` scales with the size of the dependent variables and so one can interpret
`reltol=1e-3` as roughly being (locally) correct to 3 digits. Note tolerances can
be specified element-wise by passing a vector whose size matches `u0`.

* `adaptive`: Turns on adaptive timestepping for appropriate methods. Default
  is true.
* `abstol`: Absolute tolerance in adaptive timestepping. This is the tolerance
  on local error estimates, not necessarily the global error (though these quantities
  are related). Defaults to `1e-6` on deterministic equations (ODEs/DDEs/DAEs) and `1e-2`
  on stochastic equations (SDEs/RODEs).
* `reltol`: Relative tolerance in adaptive timestepping.  This is the tolerance
  on local error estimates, not necessarily the global error (though these quantities
  are related). Defaults to `1e-3` on deterministic equations (ODEs/DDEs/DAEs) and `1e-2`
  on stochastic equations (SDEs/RODEs).
* `dt`: Sets the initial stepsize. This is also the stepsize for fixed
  timestep methods. Defaults to an automatic choice if the method is adaptive.
* `dtmax`: Maximum dt for adaptive timestepping. Defaults are
  package-dependent.
* `dtmin`: Minimum dt for adaptive timestepping. Defaults are
  package-dependent.
* `force_dtmin`: Declares whether to continue, forcing the minimum `dt` usage.
  Default is `false`, which has the solver throw a warning and exit early when
  encountering the minimum `dt`. Setting this true allows the solver to continue,
  never letting `dt` go below `dtmin` (and ignoring error tolerances in those
  cases). Note that `true` is not compatible with most interop packages.

#### Fixed Stepsize Usage

Note that if a method does not have adaptivity, the following rules apply:

* If `dt` is set, then the algorithm will step with size `dt` each iteration.
* If `tstops` and `dt` are both set, then the algorithm will step with either a
  size `dt`, or use a smaller step to hit the `tstops` point.
* If `tstops` is set without `dt`, then the algorithm will step directly to
  each value in `tstops`
* If neither `dt` nor `tstops` are set, the solver will throw an error.

#### [Advanced Adaptive Stepsize Control](https://docs.sciml.ai/DiffEqDocs/stable/extras/timestepping/)

These arguments control more advanced parts of the internals of adaptive timestepping
and are mostly used to make it more efficient on specific problems. For detailed
explanations of the timestepping algorithms, see the
[timestepping descriptions](https://docs.sciml.ai/DiffEqDocs/stable/extras/timestepping/#timestepping)

* `internalnorm`: The norm function `internalnorm(u,t)` which error estimates
  are calculated. Required are two dispatches: one dispatch for the state variable
  and the other on the elements of the state variable (scalar norm).
  Defaults are package-dependent.
* `controller`: Possible examples are [`IController`](https://docs.sciml.ai/DiffEqDocs/stable/extras/timestepping/#OrdinaryDiffEq.IController),
  [`PIController`](https://docs.sciml.ai/DiffEqDocs/stable/extras/timestepping/#OrdinaryDiffEq.PIController),
  [`PIDController`](https://docs.sciml.ai/DiffEqDocs/stable/extras/timestepping/#OrdinaryDiffEq.PIDController),
  [`PredictiveController`](https://docs.sciml.ai/DiffEqDocs/stable/extras/timestepping/#OrdinaryDiffEq.PredictiveController).
  Default is algorithm-dependent.
* `gamma`: The risk-factor γ in the q equation for adaptive timestepping
  of the controllers using it.
  Default is algorithm-dependent.
* `beta1`: The Lund stabilization α parameter.
  Default is algorithm-dependent.
* `beta2`: The Lund stabilization β parameter.
  Default is algorithm-dependent.
* `qmax`: Defines the maximum value possible for the adaptive q.
  Default is algorithm-dependent.
* `qmin`: Defines the minimum value possible for the adaptive q.
  Default is algorithm-dependent.
* `qsteady_min`: Defines the minimum for the range around 1 where the timestep
  is held constant. Default is algorithm-dependent.
* `qsteady_max`: Defines the maximum for the range around 1 where the timestep
  is held constant. Default is algorithm-dependent.
* `qoldinit`: The initial `qold` in stabilization stepping.
  Default is algorithm-dependent.
* `failfactor`: The amount to decrease the timestep by if the Newton iterations
  of an implicit method fail. Default is 2.

### Memory Optimizations

* `calck`: Turns on and off the internal ability for intermediate
  interpolations (also known as intermediate density). Not the same as `dense`, which is post-solution interpolation.
  This defaults to `dense || !isempty(saveat) ||  "no custom callback is given"`.
  This can be used to turn off interpolations
  (to save memory) if one isn't using interpolations when a custom callback is
  used. Another case where this may be used is to turn on interpolations for
  usage in the integrator interface even when interpolations are used nowhere else.
  Note that this is only required if the algorithm doesn't have
  a free or lazy interpolation (`DP8()`). If `calck = false`, `saveat` cannot be used.
  The rare keyword `calck` can be useful in event handling.
* `alias`: an `AbstractAliasSpecifier` object that holds fields specifying which variables to alias
  when solving. For example, to tell an ODE solver to alias the `u0` array, you can use an `ODEAliases` object,
  and the `alias_u0` keyword argument, e.g. `solve(prob,alias = ODEAliases(alias_u0 = true))`.
  For more information on what can be aliased for each problem type, see the documentation for the `AbstractAliasSpecifier`
  associated with that problem type. Set to `true` to alias every variable possible, or to `false` to disable aliasing.
  Defaults to an `AbstractAliasSpecifier` instance with `nothing` for all fields, which tells the solver to use the default behavior.

### Miscellaneous

* `maxiters`: Maximum number of iterations before stopping. Defaults to 1e5.
* `callback`: Specifies a callback. Defaults to a callback function which
  performs the saving routine. For more information, see the
  [Event Handling and Callback Functions manual page](https://docs.sciml.ai/DiffEqCallbacks/stable/).
* `initializealg`: The initialization algorithm for DAEs and ODEs with constraints.
  Available options include:
  - `DefaultInit()` (default): Automatically chooses the best initialization algorithm
  - `CheckInit()`: Only checks that initial conditions are consistent, errors if not
  - `NoInit()`: Skip initialization completely (for when you know conditions are consistent)
  - `OverrideInit()`: Use problem's initialization_data (typically from ModelingToolkit)
  - `BrownBasicInit()`: Brown's basic initialization algorithm for index-1 DAEs
  - `ShampineCollocationInit()`: Shampine's collocation initialization for general DAEs
  See the [DAE initialization documentation](https://docs.sciml.ai/DiffEqDocs/stable/features/dae_initialization/)
  for more details.
* `isoutofdomain`: Specifies a function `isoutofdomain(u,p,t)` where, when it
  returns true, it will reject the timestep. Disabled by default.
* `unstable_check`: Specifies a function `unstable_check(dt,u,p,t)` where, when
  it returns true, it will cause the solver to exit and throw a warning. Defaults
  to `any(isnan,u)`, i.e. checking if any value is a NaN.
* `verbose`: Toggles whether warnings are thrown when the solver exits early.
  Defaults to true.
* `merge_callbacks`: Toggles whether to merge `prob.callback` with the `solve` keyword
  argument `callback`. Defaults to `true`.
* `erase_callbacks`: Controls callback type erasure for despecializing function
  specializations on Julia 1.12 and later. `false` keeps merged callbacks specialized.
  Defaults to the problem setting, or `true` when unset.
* `wrap`: Toggles whether to wrap the solution if `prob.problem_type` has a preferred
  alternate wrapper type for the solution. Useful when speed, but not shape of solution
  is important. Defaults to `Val(true)`. `Val(false)` will cancel wrapping the solution.
* `u0`: The initial condition, overrides the one defined in the problem struct.
  Defaults to `nothing` (no override, use the `u0` defined in `prob`).
* `p`: The parameters, overrides the one defined in the problem struct.
  Defaults to `nothing` (no override, use the `p` defined in `prob`).

### Progress Monitoring

These arguments control the usage of the progressbar in ProgressLogging.jl compatible environments.
For information on setting up progress bars in VS Code and other environments, see the
[progress bar documentation](https://docs.sciml.ai/DiffEqDocs/stable/features/progress_bar/#Using-Progress-Bars-with-VS-Code).

* `progress`: Turns on/off the Juno progressbar. Default is false.
* `progress_steps`: Numbers of steps between updates of the progress bar.
  Default is 1000.
* `progress_name`: Controls the name of the progressbar. Default is the name
  of the problem type.
* `progress_message`: Controls the message with the progressbar. Defaults to
  showing `dt`, `t`, the maximum of `u`.
* `progress_id`: Controls the ID of the progress log message to distinguish simultaneous simulations.

### Error Calculations

If you are using the test problems (ex: `ODETestProblem`), then the following
options control the errors which are calculated:

* `timeseries_errors`: Turns on and off the calculation of errors at the steps
  which were taken, such as the `l2` error. Default is true.
* `dense_errors`: Turns on and off the calculation of errors at the steps which
  require dense output and calculate the error at 100 evenly-spaced points
  throughout `tspan`. An example is the `L2` error. Default is false.

### Sensitivity Algorithms (`sensealg`)

`sensealg` is used for choosing the way the automatic differentiation is performed.
For more information, see the documentation for SciMLSensitivity:
https://docs.sciml.ai/SciMLSensitivity/stable/

## Examples

The following lines are examples of how one could use the configuration of
`solve()`. For these examples a 3-dimensional ODE problem is assumed, however
the extension to other types is straightforward.

1. `solve(prob, AlgorithmName())` : The "default" setting, with a user-specified
   algorithm (given by `AlgorithmName()`). All parameters get their default values.
   This means that the solution is saved at the steps the Algorithm stops internally
   and dense output is enabled if the chosen algorithm allows for it.

   All other integration parameters (e.g. stepsize) are chosen automatically.
2. `solve(prob, saveat = 0.01, abstol = 1e-9, reltol = 1e-9)` : Standard setting
   for accurate output at specified (and equidistant) time intervals, used for
   e.g. Fourier Transform. The solution is given every 0.01 time units,
   starting from `tspan[1]`. The solver used is `Tsit5()` since no keyword
   `alg_hints` is given.

3. `solve(prob, maxiters = 1e7, progress = true, save_idxs = [1])` : Using longer
   maximum number of solver iterations can be useful when a given `tspan` is very
   long. This example only saves the first of the variables of the system, either
   to save size or because the user does not care about the others. Finally, with
   `progress = true` you are enabling the progress bar.
"""
Base.@constprop :aggressive function solve(
        prob::AbstractDEProblem, args...; sensealg = nothing,
        u0 = nothing, p = nothing, wrap = Val(true), verbose = DEFAULT_VERBOSE, kwargs...
    )
    if sensealg === nothing && haskey(prob.kwargs, :sensealg)
        sensealg = prob.kwargs[:sensealg]
    end

    u0 = u0 !== nothing ? u0 : prob.u0
    p = p !== nothing ? p : prob.p

    return if wrap isa Val{true}
        wrap_sol(
            solve_up(
                prob, sensealg, u0, p, args...;
                originator = SciMLBase.set_mooncakeoriginator_if_mooncake(SciMLBase.ChainRulesOriginator()),
                verbose, kwargs...
            )
        )
    else
        solve_up(
            prob, sensealg, u0, p, args...;
            originator = SciMLBase.set_mooncakeoriginator_if_mooncake(SciMLBase.ChainRulesOriginator()),
            verbose, kwargs...
        )
    end
end

Base.@constprop :aggressive function solve_up(
        prob::AbstractDEProblem, sensealg, u0, p,
        args...; originator = SciMLBase.ChainRulesOriginator(),
        kwargs...
    )
    alg = extract_alg(args, kwargs, has_kwargs(prob) ? prob.kwargs : kwargs)
    if isnothing(alg) && (isempty(args) || first(args) === nothing)
        alg = prepare_alg(alg, u0, p, prob)
    end
    return if isnothing(alg) || !(alg isa AbstractDEAlgorithm) # Default algorithm handling
        _prob = get_concrete_problem(
            prob, !(prob isa DiscreteProblem); alg, u0,
            p, kwargs...
        )
        solve_call(_prob, args...; kwargs...)
    else
        tstops = get(kwargs, :tstops, nothing)
        if tstops === nothing && has_kwargs(prob)
            tstops = get(prob.kwargs, :tstops, nothing)
        end
        if !(tstops isa Union{Nothing, AbstractArray, Tuple, Real}) &&
                !SciMLBase.allows_late_binding_tstops(alg)
            throw(LateBindingTstopsNotSupportedError())
        end
        _prob, _alg = _prepare_alg_and_problem(prob, alg, u0, p; kwargs...)
        check_prob_alg_pairing(_prob, alg) # use alg for improved inference
        if length(args) > 1
            solve_call(_prob, _alg, Base.tail(args)...; kwargs...)
        else
            solve_call(_prob, _alg; kwargs...)
        end
    end
end

function solve(prob::AbstractNoiseProblem, args...; kwargs...)
    return __solve(prob, args...; kwargs...)
end

function solve(prob::AbstractJumpProblem, args...; kwargs...)
    return _with_jump_algorithm(prob, args, kwargs) do
        __solve(prob, args...; kwargs...)
    end
end

function _with_jump_algorithm(f, prob, args, kwargs)
    alg_args = isempty(args) && haskey(kwargs, :alg) ? (kwargs[:alg],) : args
    # Wrapper hooks can merge their kwargs without passing their positional algorithm.
    return task_local_storage(f, :DiffEqBase_jump_algorithm, (prob, alg_args))
end

function _prepare_alg_and_problem(prob, alg, u0, p; kwargs...)
    isadapt = isadaptive(alg)
    if prob isa DDEProblem
        # DDE concretization leaves callback erasure to the final keyword merge.
        concrete = get_concrete_problem(prob, isadapt; alg, u0, p, kwargs...)
        return concrete, prepare_alg(alg, concrete.u0, concrete.p, concrete)
    end
    concrete = get_concrete_problem(prob, isadapt; alg, u0, p, kwargs..., defer_callback_erasure = Val(true))
    # A raw false leaves callback erasure to the keyword merge with the prepared algorithm.
    if _callback_erasure_option(concrete, kwargs) !== false
        concrete = _erase_problem_callback_types(concrete)
    end
    prepared = prepare_alg(alg, concrete.u0, concrete.p, concrete)
    _explicit_callback_erasure(concrete, kwargs, prepared)
    return concrete, prepared
end

function get_concrete_problem(prob::AbstractJumpProblem, isadapt; kwargs...)
    return get_updated_symbolic_problem(SciMLBase.get_root_indp(prob), prob; kwargs...)
end

function get_concrete_problem(prob::AbstractEnsembleProblem, isadapt; kwargs...)
    return prob
end

function solve(
        prob::PDEProblem, alg::AbstractDEAlgorithm, args...;
        kwargs...
    )
    return solve(prob.prob, alg, args...; kwargs...)
end

function init(
        prob::PDEProblem, alg::AbstractDEAlgorithm, args...;
        kwargs...
    )
    return init(prob.prob, alg, args...; kwargs...)
end

# The types of `f` and its subfunctions are hidden here, so everything after this method is compiled
# once and not for every new function. `observed` keeps its type, symbolic indexing looks at its
# methods.
function get_concrete_problem(
        prob::ODEProblem{<:Any, <:Any, true, <:Any, <:ODEFunction{true, SciMLBase.AutoDespecialize}},
        isadapt; kwargs...
    )
    return _get_concrete_problem(_despecialize_functions(prob), isadapt; kwargs...)
end

# The type of the rebuilt problem is not always inferred, and `invoke` would then look up its
# method at every call.
_get_concrete_problem(prob, isadapt; kwargs...) =
    @invoke get_concrete_problem(prob::Any, isadapt::Any; kwargs...)

function get_concrete_problem(prob, isadapt; alg = nothing, defer_callback_erasure = Val(false), kwargs...)
    oldprob = prob
    prob = get_updated_symbolic_problem(SciMLBase.get_root_indp(prob), prob; kwargs...)
    if prob !== oldprob
        kwargs = (; kwargs..., u0 = SII.state_values(prob), p = SII.parameter_values(prob))
    end
    p = get_concrete_p(prob, kwargs)
    tspan = get_concrete_tspan(prob, isadapt, kwargs, p)
    u0 = get_concrete_u0(prob, isadapt, tspan[1], kwargs)
    tspan = promote_tspan_tstops(tspan, effective_tstops(prob, kwargs), kwargs)
    u0_promote = promote_u0(u0, p, tspan[1])
    tspan_promote = promote_tspan(u0_promote, p, tspan, prob, kwargs)
    f_promote, p_promote = _promote_f(
        prob, prob.f, Val(SciMLBase.specialization(prob.f)), u0_promote, p,
        tspan_promote[1], Val(_uses_forwarddiff(alg)),
        _forwarddiff_chunksize(alg)
    )
    # Erase last: the promotions above read `prob.kwargs[:callback]`, and an erased set
    # only answers "any continuous callbacks?" at run time, which would cost inference.
    if isconcreteu0(prob, tspan[1], kwargs) && prob.u0 === u0 &&
            typeof(u0_promote) === typeof(prob.u0) &&
            prob.tspan == tspan && typeof(prob.tspan) === typeof(tspan_promote) &&
            p === prob.p && p_promote === prob.p && f_promote === prob.f
        return !(defer_callback_erasure isa Val{true}) && _callback_erasure_enabled(prob, kwargs, alg) ?
            _erase_problem_callback_types(prob) : prob
    else
        promoted_prob = _remake_with_promoted_function(
            prob, f_promote; u0 = u0_promote, p = p_promote, tspan = tspan_promote
        )
        return !(defer_callback_erasure isa Val{true}) && _callback_erasure_enabled(prob, kwargs, alg) ?
            _erase_problem_callback_types(promoted_prob) : promoted_prob
    end
end

function _remake_with_promoted_function(prob, f; kwargs...)
    return remake(prob; f, kwargs...)
end

function _remake_with_promoted_function(prob::Union{SDEProblem, SDDEProblem}, f; kwargs...)
    return remake(prob; f, g = f.g, kwargs...)
end

function _promote_f(prob, f, specialize, u0, p, t, uses_forwarddiff, chunksize)
    return promote_f(f, specialize, u0, p, t, uses_forwarddiff, chunksize)
end

function _promote_f(
        prob::SDEProblem, f, specialize, u0, p, t, uses_forwarddiff, chunksize
    )
    return promote_f(
        f, specialize, u0, p, t, uses_forwarddiff, chunksize,
        prob.noise_rate_prototype
    )
end

function get_concrete_problem(prob::DAEProblem, isadapt; alg = nothing, defer_callback_erasure = Val(false), kwargs...)
    oldprob = prob
    prob = get_updated_symbolic_problem(SciMLBase.get_root_indp(prob), prob; kwargs...)
    if prob !== oldprob
        kwargs = (; kwargs..., u0 = SII.state_values(prob), p = SII.parameter_values(prob))
    end
    p = get_concrete_p(prob, kwargs)
    tspan = get_concrete_tspan(prob, isadapt, kwargs, p)
    u0 = get_concrete_u0(prob, isadapt, tspan[1], kwargs)
    du0 = get_concrete_du0(prob, isadapt, tspan[1], kwargs)

    tspan = promote_tspan_tstops(tspan, effective_tstops(prob, kwargs), kwargs)
    u0_promote = promote_u0(u0, p, tspan[1])
    du0_promote = promote_u0(du0, p, tspan[1])
    tspan_promote = promote_tspan(u0_promote, p, tspan, prob, kwargs)

    f_promote, p_promote = promote_f(
        prob.f, Val(SciMLBase.specialization(prob.f)), u0_promote, p,
        tspan_promote[1], Val(_uses_forwarddiff(alg)),
        _forwarddiff_chunksize(alg); du0 = du0_promote
    )
    if isconcreteu0(prob, tspan[1], kwargs) && typeof(u0_promote) === typeof(prob.u0) &&
            isconcretedu0(prob, tspan[1], kwargs) && typeof(du0_promote) === typeof(prob.du0) &&
            prob.tspan == tspan && typeof(prob.tspan) === typeof(tspan_promote) &&
            p === prob.p && p_promote === prob.p && f_promote === prob.f
        return !(defer_callback_erasure isa Val{true}) && _callback_erasure_enabled(prob, kwargs, alg) ?
            _erase_problem_callback_types(prob) : prob
    else
        promoted_prob = remake(
            prob; f = f_promote, du0 = du0_promote, u0 = u0_promote, p = p_promote,
            tspan = tspan_promote
        )
        return !(defer_callback_erasure isa Val{true}) && _callback_erasure_enabled(prob, kwargs, alg) ?
            _erase_problem_callback_types(promoted_prob) : promoted_prob
    end
end

function get_concrete_problem(prob::DDEProblem, isadapt; kwargs...)
    oldprob = prob
    prob = get_updated_symbolic_problem(SciMLBase.get_root_indp(prob), prob; kwargs...)
    if prob !== oldprob
        kwargs = (; kwargs..., u0 = SII.state_values(prob), p = SII.parameter_values(prob))
    end
    p = get_concrete_p(prob, kwargs)
    tspan = get_concrete_tspan(prob, isadapt, kwargs, p)
    u0 = get_concrete_u0(prob, isadapt, tspan[1], kwargs)

    if prob.constant_lags isa Function
        constant_lags = prob.constant_lags(p)
    else
        constant_lags = prob.constant_lags
    end

    u0 = promote_u0(u0, p, tspan[1])
    tspan = promote_tspan(u0, p, tspan, prob, kwargs)

    p = _promote_parameters(Val(SciMLBase.specialization(prob.f)), p)
    return remake(prob; u0, tspan, p, constant_lags)
end

# Most are extensions
promote_tspan(u0, p, tspan, prob, kwargs) = _promote_tspan(tspan, kwargs)
promote_tspan_tstops(tspan, tstops, kwargs) = tspan

function effective_tstops(prob, kwargs)
    haskey(kwargs, :tstops) && return kwargs[:tstops]
    has_kwargs(prob) && haskey(prob.kwargs, :tstops) && return prob.kwargs[:tstops]
    return nothing
end

function _promote_tspan(tspan, kwargs)
    if (dt = get(kwargs, :dt, nothing)) !== nothing
        tspan1, tspan2, _ = promote(tspan..., dt)
        return (tspan1, tspan2)
    else
        return tspan
    end
end

# Helper to get the effective ForwardDiff chunk size from the algorithm.
# Returns Val{CS}(). Defaults to Val(1) when algorithm is not known or unspecified.
_forwarddiff_chunksize(::Nothing) = Val(1)
_forwarddiff_chunksize(alg) = _resolve_chunksize(SciMLBase.forwarddiff_chunksize(alg))
_resolve_chunksize(::Val{0}) = Val(1)
_resolve_chunksize(v::Val) = v

# Helper to determine if we need ForwardDiff-aware function wrapping.
# Default to true (full wrapping) when algorithm is not known.
_uses_forwarddiff(::Nothing) = true
function _uses_forwarddiff(alg)
    fd = SciMLBase.forwarddiffs_model(alg)
    # forwarddiffs_model returns Bool for OrdinaryDiffEq algorithms, but may return
    # an AD type (e.g. AutoFiniteDiff()) for StochasticDiffEq algorithms.
    # Only use simple path when it explicitly returns false.
    fd !== false && return true
    # For composite algorithms that contain sub-algorithms (e.g. AutoTsit5(Rosenbrock23())),
    # check if any sub-algorithm uses ForwardDiff.
    if hasfield(typeof(alg), :algs)
        return any(_uses_forwarddiff, alg.algs)
    end
    return false
end

struct ParameterDespecializationWrapper{F}
    f::F
end

ParameterDespecializationWrapper(wrapper::ParameterDespecializationWrapper) = wrapper

SciMLBase.unwrapped_f(wrapper::ParameterDespecializationWrapper) =
    SciMLBase.unwrapped_f(wrapper.f)

Base.@noinline _invoke_parameter_despecialization(f, args...) = f(args...)

Base.@inline @generated function _invoke_parameter_despecialization(
        f, args::Tuple{Vararg{Any, N}}
    ) where {N}
    parameter_indices = findall(T -> T <: SciMLBase.DespecializedParameters, args.parameters)
    length(parameter_indices) <= 1 ||
        error("a parameter-despecialization barrier requires at most one parameter wrapper")
    # Nested AutoDespecialize calls can re-enter after an inner NonlinearFunction has
    # already unwrapped the parameters.
    isempty(parameter_indices) && return :(_invoke_parameter_despecialization(f, args...))
    parameter_index = only(parameter_indices)
    call_args = [
        i == parameter_index ? :(SciMLBase.unwrap_parameters(args[$i])) : :(args[$i])
            for i in 1:N
    ]
    return :(_invoke_parameter_despecialization(f, $(call_args...)))
end

function (wrapper::ParameterDespecializationWrapper)(args...)
    return _invoke_parameter_despecialization(wrapper.f, args)
end

# With an untyped field all wrappers have one type, and code that takes one is compiled once.
# The type of the parameters is only known at run time, so the call is dynamic either way.
(wrapper::ParameterDespecializationWrapper{Any})(out, u, p, t) =
    wrapper.f(out, u, SciMLBase.unwrap_parameters(p), t)

# That call unwraps the parameters itself, a second barrier in front of it only costs time.
(f::ODEFunction{true, <:Any, ParameterDespecializationWrapper{Any}})(
    du, u, p::SciMLBase.DespecializedParameters, t
) = f.f(du, u, p, t)

# `jvp` and `vjp` take the parameters fourth, `Wfact` and `Wfact_t` third.
(wrapper::ParameterDespecializationWrapper{Any})(out, v, u, p, t) =
    wrapper.f(out, v, SciMLBase.unwrap_parameters(u), SciMLBase.unwrap_parameters(p), t)

# Whether `promote_f` already wrapped `f` on an earlier concretization. The auxiliary
# despecialization widens the bounded type parameters, which only the `@set`s of the
# wrapping step narrow back, and that step is skipped for a wrapped `f`. So an `f` that
# is already wrapped must not be despecialized again, or concretizing a concretized
# problem would change its type.
# Functions without an `f` field (e.g. `DynamicalODEFunction`, which stores `f1`/`f2`)
# are never wrapped here.
_is_concretized(f) = hasfield(typeof(f), :f) &&
    getfield(f, :f) isa FunctionWrappersWrappers.FunctionWrappersWrapper
# An `SDEFunction` is only wrapped by the non-ForwardDiff path, and it counts as wrapped
# when both the drift and the diffusion are, matching the skip condition of the wrapping
# step below.
_is_concretized(f::SDEFunction) =
    f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper &&
    f.g isa FunctionWrappersWrappers.FunctionWrappersWrapper

# Packages that differentiate through a function can tell only from its type whether it holds data.
# So a function is hidden if it holds none, like the generated functions of ModelingToolkit.
_despecialize_function(f) =
    Base.issingletontype(typeof(f)) ? ParameterDespecializationWrapper{Any}(f) : f
_despecialize_function(::Nothing) = nothing

function _despecialize_functions(prob)
    f = prob.f
    if !Base.issingletontype(typeof(f.f)) || f.f isa AbstractSciMLOperator || islinear(f.f)
        return prob
    end
    despecialized = setproperties(
        f, (;
            f = _despecialize_function(f.f), jac = _despecialize_function(f.jac),
            tgrad = _despecialize_function(f.tgrad), analytic = _despecialize_function(f.analytic),
            jvp = _despecialize_function(f.jvp), vjp = _despecialize_function(f.vjp),
            vjp_p = _despecialize_function(f.vjp_p), Wfact = _despecialize_function(f.Wfact),
            Wfact_t = _despecialize_function(f.Wfact_t),
            paramjac = _despecialize_function(f.paramjac),
        )
    )
    # The rebuild narrows the types of the metadata, and `remake` restores the wide ones only from
    # `prob.f`. A concrete `Nothing` for absent metadata keeps it inferable.
    if fieldtype(typeof(f), :initialization_data) !== Nothing ||
            fieldtype(typeof(f), :nlstep_data) !== Nothing
        despecialized = _despecialize_auxiliary_functions(despecialized)
    end
    return @set prob.f = despecialized
end

function _despecialize_auxiliary_functions(f)
    if isdefined(f, :g) && f.g !== nothing &&
            !(f.g isa ParameterDespecializationWrapper)
        f = @set f.g = ParameterDespecializationWrapper(f.g)
    end
    f = SciMLBase.widen_bounded_type_params(f)
    return _widen_type_parameter(f, Val(:ID))
end

function _despecialize_auxiliary_functions(f::SDEFunction)
    g = if f.g isa Union{
            ParameterDespecializationWrapper,
            FunctionWrappersWrappers.FunctionWrappersWrapper,
        }
        f.g
    else
        ParameterDespecializationWrapper(f.g)
    end
    f = unwrapped_f(f, f.f, g)
    f = SciMLBase.widen_bounded_type_params(f)
    return _widen_type_parameter(f, Val(:ID))
end

@generated function _widen_type_parameter(f::F, ::Val{name}) where {F, name}
    wrapper = F.name.wrapper
    typevars = TypeVar[]
    body = wrapper
    while body isa UnionAll
        push!(typevars, body.var)
        body = body.body
    end
    index = findfirst(typevar -> typevar.name === name, typevars)
    index === nothing && return :(f)
    typevars[index].ub === Any || return :(f)
    params = collect(F.parameters)
    params[index] = Any
    NewType = wrapper{params...}
    fields = [:(getfield(f, $i)) for i in 1:fieldcount(NewType)]
    return :($NewType($(fields...)))
end

function _replace_dae_residual(f::DAEFunction{iip, specialize}, residual) where {iip, specialize}
    replaced = DAEFunction{iip, specialize}(
        residual;
        f.analytic,
        f.tgrad,
        f.jac,
        f.jac_u,
        f.jac_du,
        f.jvp,
        f.vjp,
        f.jac_prototype,
        f.sparsity,
        f.Wfact,
        f.Wfact_t,
        f.paramjac,
        f.observed,
        f.colorvec,
        f.sys,
        f.initialization_data,
        f.nlstep_data
    )
    if specialize === SciMLBase.AutoDespecialize
        return _widen_type_parameter(SciMLBase.widen_bounded_type_params(replaced), Val(:ID))
    end
    # A concrete Nothing for absent metadata keeps DAEProblem's remake inferable.
    return replaced.nlstep_data === nothing ? replaced : SciMLBase.widen_bounded_type_params(replaced)
end

_promote_parameters(::Val{SciMLBase.AutoDespecialize}, p) =
    SciMLBase.DespecializedParameters(p)
_promote_parameters(::Val, p) = p

function _promote_jac_prototype(f, uElType, despecialize)
    if isdefined(f, :jac_prototype) && f.jac_prototype isa AbstractArray
        f = @set f.jac_prototype = similar(f.jac_prototype, uElType)
        if despecialize && f isa DAEFunction && _is_concretized(f)
            # The rebuild narrows DAE metadata that residual wrapping normally widens.
            return _despecialize_auxiliary_functions(f)
        end
    end
    return f
end

function _dae_wrap_path(f, specialize, u0, du0, t)
    return f isa DAEFunction && isinplace(f) &&
        (
        specialize === SciMLBase.AutoSpecialize ||
            specialize === SciMLBase.AutoDespecialize ||
            specialize === AutoDePSpecialize ||
            specialize === SciMLBase.FunctionWrapperSpecialize
    ) &&
        !(f.f isa AbstractSciMLOperator) && !_is_concretized(f) &&
        # DAE solver work arrays may use either the state or derivative prototype.
        typeof(du0) === typeof(u0) && !(u0 isa SubArray) &&
        eltype(u0) !== Any &&
        RecursiveArrayTools.recursive_unitless_eltype(u0) === eltype(u0) &&
        one(t) === oneunit(t)
end

# Full path for algorithms that use ForwardDiff internally (e.g. Rosenbrock).
# These algorithms precompile AFTER the ForwardDiff extension loads, so
# backedges to hasdualpromote/wrapfun_iip don't cause invalidation issues.
function promote_f(
        f::F, ::Val{specialize}, u0, p, t, ::Val{true},
        ::Val{CS} = Val(1), noise_rate_prototype = nothing; du0 = u0
    ) where {F, specialize, CS}
    despecialize = specialize === SciMLBase.AutoDespecialize
    p_out = _promote_parameters(Val(specialize), p)
    uElType = u0 === nothing ? Float64 : eltype(u0)
    f = _promote_jac_prototype(f, uElType, despecialize)
    despecialize && !_is_concretized(f) && (f = _despecialize_auxiliary_functions(f))
    # Stochastic implicit methods use function-derived ForwardDiff tags that cannot be
    # represented by the fixed dual signatures installed below.
    f isa SDEFunction && return (f, p_out)

    if _dae_wrap_path(f, specialize, u0, du0, t) && hasdualpromote(u0, t)
        residual = despecialize ? ParameterDespecializationWrapper(f.f) : f.f
        wrapped = wrapfun_dae_iip(residual, (u0, du0, u0, p_out, t), Val(CS))
        return (_replace_dae_residual(f, wrapped), p_out)
    end

    wrap_path = f isa Union{ODEFunction, SDEFunction} && isinplace(f) &&
        !(f.f isa AbstractSciMLOperator) &&
        # Opt-out SubArrays since they would create type mismatches with the integrator's internal Arrays
        !(u0 isa SubArray) &&
        (
        (
            (
                specialize === SciMLBase.AutoSpecialize ||
                    specialize === SciMLBase.AutoDespecialize ||
                    specialize === AutoDePSpecialize
            ) &&
                eltype(u0) !== Any &&
                RecursiveArrayTools.recursive_unitless_eltype(u0) === eltype(u0) &&
                one(t) === oneunit(t) &&
                hasdualpromote(u0, t)
        ) ||
            (
            specialize === SciMLBase.FunctionWrapperSpecialize &&
                !(f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper)
        )
    )

    if !wrap_path ||
            (
            despecialize && !(f isa SDEFunction) &&
                f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper
        ) ||
            (
            f isa SDEFunction &&
                f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper &&
                f.g isa FunctionWrappersWrappers.FunctionWrappersWrapper
        )
        return (f, p_out)
    end

    # Opaque-p path (AutoDePSpecialize only): when p is an isbits
    # non-NullParameters payload, route the wrapped Void through OpaqueVoid so
    # the wrapper's signature has `OpaqueParams` in the p slot. The packed p is
    # returned alongside f and is plumbed into prob.p by `get_concrete_problem`.
    # Idempotency: never re-wrap an already function-wrapped `f` (e.g. when a
    # sensitivity adjoint re-concretizes a problem whose `f.f` is already an
    # opaque wrapper) — doing so would nest `OpaqueVoid` around the wrapper.
    # Symbolic systems (`has_sys`, e.g. ModelingToolkit): decline. Their `p`
    # (MTKParameters) must stay concrete for the initialization pipeline and
    # symbolic parameter indexing; an opaque container makes `solve` error in
    # `promote_u0_p` and breaks `getp`/observed. They also gain nothing here
    # (MTKParameters is non-isbits and already type-uniform), so falling back to
    # the normal specialization is the correct no-op.
    opaque = specialize === AutoDePSpecialize && should_opaque_p(p) &&
        !SciMLBase.has_sys(f) &&
        !(f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper)
    P = typeof(p)
    sig_p = opaque ? RespecializeParams.opaque_container_type(P) : typeof(p_out)

    # tgrad: same (dT, u, p, t) shape as the RHS.
    if f.tgrad !== nothing && !(f.tgrad isa FunctionWrappersWrappers.FunctionWrappersWrapper)
        if opaque
            tgrad_sig = Tuple{typeof(u0), typeof(u0), RespecializeParams.OpaqueParams, typeof(t)}
            f = @set f.tgrad = RespecializeParams.wrap_void_opaque(f.tgrad, P, (tgrad_sig,))
        else
            tgrad = despecialize ? ParameterDespecializationWrapper(f.tgrad) : f.tgrad
            f = @set f.tgrad = wrapfun_jac_iip(tgrad, (u0, u0, p_out, t))
        end
    end

    # Jacobian: (J, u, p, t).
    if f.jac !== nothing && !(f.jac isa FunctionWrappersWrappers.FunctionWrappersWrapper)
        if f.jac_prototype !== nothing && !(f.jac_prototype isa AbstractSciMLOperator)
            J_T = Base.promote_op(similar, typeof(f.jac_prototype), Type{uElType})
            sig = Tuple{J_T, typeof(u0), sig_p, typeof(t)}
            f = if opaque
                @set f.jac = RespecializeParams.wrap_void_opaque(f.jac, P, (sig,))
            else
                jac = despecialize ? ParameterDespecializationWrapper(f.jac) : f.jac
                @set f.jac = wrapfun_jac_iip(jac, sig)
            end
        elseif isdefined(f, :sparsity) && f.sparsity isa AbstractMatrix &&
                !(f.sparsity isa Matrix)
            # The sparsity pattern is a non-dense matrix (e.g. SparseMatrixCSC).
            # The solver may call the Jacobian with either a dense or sparse matrix.
            dense_sig = Tuple{Matrix{uElType}, typeof(u0), sig_p, typeof(t)}
            sparse_J_T = Base.promote_op(similar, typeof(f.sparsity), Type{uElType})
            sparse_sig = Tuple{sparse_J_T, typeof(u0), sig_p, typeof(t)}
            f = if opaque
                @set f.jac = RespecializeParams.wrap_void_opaque(f.jac, P, (dense_sig, sparse_sig))
            else
                jac = despecialize ? ParameterDespecializationWrapper(f.jac) : f.jac
                @set f.jac = wrapfun_jac_iip(jac, dense_sig, sparse_sig)
            end
        else
            # No `jac_prototype` and no non-dense sparsity pattern. Derive the wrapper
            # signature from `u0` rather than hardcoding `Matrix` so GPU arrays
            # (e.g. `CuArray`) and other non-`Array` storage types still work.
            J_T = Base.promote_op(ArrayInterface.zeromatrix, typeof(u0))
            sig = Tuple{J_T, typeof(u0), sig_p, typeof(t)}
            f = if opaque
                @set f.jac = RespecializeParams.wrap_void_opaque(f.jac, P, (sig,))
            else
                jac = despecialize ? ParameterDespecializationWrapper(f.jac) : f.jac
                @set f.jac = wrapfun_jac_iip(jac, sig)
            end
        end
    end

    wrapped_iip = if opaque
        wrapfun_iip_opaque(f.f, P, (u0, u0, p, t), Val(CS))
    else
        rhs = despecialize ? ParameterDespecializationWrapper(f.f) : f.f
        wrapfun_iip(rhs, (u0, u0, p_out, t), Val(CS))
    end
    promoted_p = opaque ? RespecializeParams.pack_auto(p) : p_out
    if f isa SDEFunction
        g_output = noise_rate_prototype === nothing ? u0 : noise_rate_prototype
        wrapped_g = if opaque
            wrapfun_iip_opaque(f.g, P, (g_output, u0, p, t), Val(CS))
        else
            diffusion = despecialize && !(f.g isa ParameterDespecializationWrapper) ?
                ParameterDespecializationWrapper(f.g) : f.g
            wrapfun_iip(diffusion, (g_output, u0, p_out, t), Val(CS))
        end
        return (unwrapped_f(f, wrapped_iip, wrapped_g), promoted_p)
    end
    return (unwrapped_f(f, wrapped_iip), promoted_p)
end

# Simple path for algorithms that do NOT use ForwardDiff internally (e.g. Tsit5, Verner).
# Avoids calling hasdualpromote/wrapfun_iip which have extension overrides in
# DiffEqBaseForwardDiffExt that would create invalidating method table backedges.
# Uses a simple single-signature FunctionWrapper instead.
function promote_f(
        f::F, ::Val{specialize}, u0, p, t, ::Val{false},
        ::Val{CS} = Val(1), noise_rate_prototype = nothing; du0 = u0
    ) where {F, specialize, CS}
    despecialize = specialize === SciMLBase.AutoDespecialize
    p_out = _promote_parameters(Val(specialize), p)
    uElType = u0 === nothing ? Float64 : eltype(u0)
    f = _promote_jac_prototype(f, uElType, despecialize)
    despecialize && !_is_concretized(f) && (f = _despecialize_auxiliary_functions(f))

    if _dae_wrap_path(f, specialize, u0, du0, t)
        residual = despecialize ? ParameterDespecializationWrapper(f.f) : f.f
        wrapped = wrapfun_dae_iip(residual, (u0, du0, u0, p_out, t))
        return (_replace_dae_residual(f, wrapped), p_out)
    end

    wrap_path = f isa Union{ODEFunction, SDEFunction} && isinplace(f) &&
        !(f.f isa AbstractSciMLOperator) &&
        f.jac === nothing &&
        !(u0 isa SubArray) &&
        (
        (
            (
                specialize === SciMLBase.AutoSpecialize ||
                    specialize === SciMLBase.AutoDespecialize ||
                    specialize === AutoDePSpecialize
            ) &&
                eltype(u0) !== Any &&
                RecursiveArrayTools.recursive_unitless_eltype(u0) === eltype(u0) &&
                one(t) === oneunit(t)
        ) ||
            (
            specialize === SciMLBase.FunctionWrapperSpecialize &&
                !(f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper)
        )
    )

    if !wrap_path ||
            (
            despecialize && !(f isa SDEFunction) &&
                f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper
        ) ||
            (
            f isa SDEFunction &&
                f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper &&
                f.g isa FunctionWrappersWrappers.FunctionWrappersWrapper
        )
        return (f, p_out)
    end

    if specialize === AutoDePSpecialize && should_opaque_p(p) &&
            !SciMLBase.has_sys(f) &&
            !(f.f isa FunctionWrappersWrappers.FunctionWrappersWrapper)
        P = typeof(p)
        sig = Tuple{typeof(u0), typeof(u0), P, typeof(t)}
        wrapped = RespecializeParams.wrap_void_opaque(f.f, P, (sig,))
        if f isa SDEFunction
            g_output = noise_rate_prototype === nothing ? u0 : noise_rate_prototype
            g_sig = Tuple{typeof(g_output), typeof(u0), P, typeof(t)}
            wrapped_g = RespecializeParams.wrap_void_opaque(f.g, P, (g_sig,))
            return (
                unwrapped_f(f, wrapped, wrapped_g), RespecializeParams.pack_auto(p),
            )
        end
        return (unwrapped_f(f, wrapped), RespecializeParams.pack_auto(p))
    end

    rhs = despecialize ? ParameterDespecializationWrapper(f.f) : f.f
    wrapped = FunctionWrappersWrappers.FunctionWrappersWrapper(
        Void(rhs), (typeof((u0, u0, p_out, t)),), (Nothing,)
    )
    if f isa SDEFunction
        g_output = noise_rate_prototype === nothing ? u0 : noise_rate_prototype
        diffusion = despecialize && !(f.g isa ParameterDespecializationWrapper) ?
            ParameterDespecializationWrapper(f.g) : f.g
        wrapped_g = FunctionWrappersWrappers.FunctionWrappersWrapper(
            Void(diffusion), (typeof((g_output, u0, p_out, t)),), (Nothing,)
        )
        return (unwrapped_f(f, wrapped, wrapped_g), p_out)
    end
    return (unwrapped_f(f, wrapped), p_out)
end

hasdualpromote(u0, t) = true

function promote_f(
        f::SplitFunction, ::Val{specialize}, u0, p, t, ::Val{true},
        ::Val{CS} = Val(1)
    ) where {specialize, CS}
    f_out = if isnothing(f._func_cache)
        f
    else
        # Copy the cache to ensure it's properly initialized
        remake(f, _func_cache = copy(f._func_cache))
    end
    return (f_out, _promote_parameters(Val(specialize), p))
end
function promote_f(
        f::SplitFunction, ::Val{specialize}, u0, p, t, ::Val{false},
        ::Val{CS} = Val(1)
    ) where {specialize, CS}
    f_out = if isnothing(f._func_cache)
        f
    else
        remake(f, _func_cache = copy(f._func_cache))
    end
    return (f_out, _promote_parameters(Val(specialize), p))
end
"""
    prepare_alg(alg, u0, p, prob) -> alg

Return the algorithm object used for a solve after problem-dependent preparation.

This fallback returns `alg` unchanged. Solver packages specialize it when an
algorithm needs to inspect the initial condition, parameters, or problem before
dispatch reaches `solve`.
"""
prepare_alg(alg, u0, p, f) = alg

function get_concrete_tspan(prob, isadapt, kwargs, p)
    if prob.tspan isa Function
        tspan = prob.tspan(p)
    elseif haskey(kwargs, :tspan)
        tspan = kwargs[:tspan]
    elseif prob.tspan === (nothing, nothing)
        throw(NoTspanError())
    else
        tspan = prob.tspan
    end

    isadapt && eltype(tspan) <: Integer && (tspan = float.(tspan))

    any(isnan, tspan) && throw(NaNTspanError())

    return tspan
end

function __solve(
        prob::AbstractDEProblem, args...; default_set = false, second_time = false,
        kwargs...
    )
    return if second_time
        throw(NoDefaultAlgorithmError())
    elseif length(args) > 0 && !(
            first(args) isa
                Union{Nothing, AbstractDEAlgorithm, AbstractNonlinearAlgorithm}
        )
        throw(NonSolverError())
    else
        __solve(prob, nothing, args...; default_set = false, second_time = true, kwargs...)
    end
end

function __init(
        prob::AbstractDEProblem, args...; default_set = false, second_time = false,
        kwargs...
    )
    return if second_time
        throw(NoDefaultAlgorithmError())
    elseif length(args) > 0 && !(
            first(args) isa
                Union{Nothing, AbstractDEAlgorithm, AbstractNonlinearAlgorithm}
        )
        throw(NonSolverError())
    else
        __init(prob, nothing, args...; default_set = false, second_time = true, kwargs...)
    end
end

"""
    check_prob_alg_pairing(prob, alg) -> nothing

Validate that `alg` is compatible with the problem type `prob`.

The check catches common dispatch mistakes before solver construction, including
ODE algorithms passed to non-ODE problems, direct AD with algorithms that are not
AD-compatible, and SDE noise-size mismatches.

# Throws
- `ProblemSolverPairingError`: If the problem and algorithm families do not match.
- `DirectAutodiffError`: If the initial condition uses dual numbers but `alg` is
  not autodifferentiable.
- `NoiseSizeIncompatibilityError`: If SDE noise dimensions are inconsistent.
"""
function check_prob_alg_pairing(prob, alg)
    if prob isa ODEProblem && !(alg isa AbstractODEAlgorithm) ||
            prob isa SDEProblem && !(alg isa AbstractSDEAlgorithm) ||
            prob isa SDDEProblem && !(alg isa AbstractSDEAlgorithm) ||
            prob isa DDEProblem && !(alg isa AbstractDDEAlgorithm) ||
            prob isa DAEProblem && !(alg isa AbstractDAEAlgorithm) ||
            prob isa BVProblem && !(alg isa AbstractBVPAlgorithm) ||
            prob isa SteadyStateProblem && !(alg isa AbstractSteadyStateAlgorithm)
        throw(ProblemSolverPairingError(prob, alg))
    end

    if isdefined(prob, :u0) && eltypedual(prob.u0) &&
            !SciMLBase.isautodifferentiable(alg)
        throw(DirectAutodiffError())
    end

    if prob isa SDEProblem && prob.noise_rate_prototype !== nothing &&
            prob.noise !== nothing &&
            size(prob.noise_rate_prototype, 2) != length(prob.noise.W[1])
        throw(
            NoiseSizeIncompatibilityError(
                size(prob.noise_rate_prototype, 2),
                length(prob.noise.W[1])
            )
        )
    end

    # Complex number support comes before arbitrary number support for a more direct
    # error message.
    if !SciMLBase.allowscomplex(alg)
        if isdefined(prob, :u0) &&
                RecursiveArrayTools.recursive_unitless_eltype(prob.u0) <: Complex
            throw(ComplexSupportError(alg))
        end
    end

    if isdefined(prob, :tspan) && eltype(prob.tspan) <: Complex
        throw(ComplexTspanError())
    end

    # Check for concrete element type so that the non-concrete case throws a better error
    return if !SciMLBase.allows_arbitrary_number_types(alg)
        if isdefined(prob, :u0)
            uType = RecursiveArrayTools.recursive_unitless_eltype(prob.u0)
            u0_as_initial_guess = (prob isa BVProblem) && (uType <: Vector)
            if Base.isconcretetype(uType) &&
                    !(uType <: Union{Float32, Float64, ComplexF32, ComplexF64}) &&
                    !u0_as_initial_guess
                throw(
                    GenericNumberTypeError(
                        alg,
                        isdefined(prob, :u0) ? typeof(prob.u0) :
                            nothing,
                        isdefined(prob, :tspan) ? typeof(prob.tspan) :
                            nothing
                    )
                )
            end
        end

        if isdefined(prob, :tspan)
            tType = eltype(prob.tspan)
            if Base.isconcretetype(tType) &&
                    !(tType <: Union{Float32, Float64, ComplexF32, ComplexF64})
                throw(
                    GenericNumberTypeError(
                        alg,
                        isdefined(prob, :u0) ? typeof(prob.u0) :
                            nothing,
                        isdefined(prob, :tspan) ? typeof(prob.tspan) :
                            nothing
                    )
                )
            end
        end
    end
end

################### Differentiation

"""
Ignores all adjoint definitions (i.e. `sensealg`) and proceeds to do standard
AD through the `solve` functions. Generally only used internally for implementing
discrete sensitivity algorithms.
"""
struct SensitivityADPassThrough <: AbstractDEAlgorithm end

###
### Legacy Dispatches to be Non-Breaking
###


function _solve_adjoint(
        prob, sensealg, u0, p, originator, args...; merge_callbacks = true,
        kwargs...
    )
    alg = extract_alg(args, kwargs, prob.kwargs)
    if isnothing(alg) || !(alg isa AbstractDEAlgorithm) # Default algorithm handling
        _prob = get_concrete_problem(
            prob, !(prob isa DiscreteProblem); alg, u0,
            p, kwargs...
        )
    else
        _prob = get_concrete_problem(prob, isadaptive(alg); alg, u0, p, kwargs...)
    end

    explicit_erase = _explicit_callback_erasure(prob, kwargs, alg)
    kwargs = _merge_problem_kwargs(_prob, alg; merge_callbacks, kwargs...)
    if explicit_erase !== nothing
        kwargs = merge((; kwargs...), (; erase_callbacks = explicit_erase))
    end

    return if length(args) > 1
        _concrete_solve_adjoint(
            _prob, alg, sensealg, u0, p, originator,
            Base.tail(args)...; kwargs...
        )
    else
        _concrete_solve_adjoint(_prob, alg, sensealg, u0, p, originator; kwargs...)
    end
end

function _solve_forward(
        prob, sensealg, u0, p, originator, args...; merge_callbacks = true,
        kwargs...
    )
    alg = extract_alg(args, kwargs, prob.kwargs)
    if isnothing(alg) || !(alg isa AbstractDEAlgorithm) # Default algorithm handling
        _prob = get_concrete_problem(
            prob, !(prob isa DiscreteProblem); alg, u0,
            p, kwargs...
        )
    else
        _prob = get_concrete_problem(prob, isadaptive(alg); alg, u0, p, kwargs...)
    end

    explicit_erase = _explicit_callback_erasure(prob, kwargs, alg)
    kwargs = _merge_problem_kwargs(_prob, alg; merge_callbacks, kwargs...)
    if explicit_erase !== nothing
        kwargs = merge((; kwargs...), (; erase_callbacks = explicit_erase))
    end

    return if length(args) > 1
        _concrete_solve_forward(
            _prob, alg, sensealg, u0, p, originator,
            Base.tail(args)...; kwargs...
        )
    else
        _concrete_solve_forward(_prob, alg, sensealg, u0, p, originator; kwargs...)
    end
end
