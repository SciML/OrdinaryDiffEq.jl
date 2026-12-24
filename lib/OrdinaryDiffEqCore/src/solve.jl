Base.@constprop :aggressive function SciMLBase.__solve(
        prob::Union{
            SciMLBase.AbstractODEProblem,
            SciMLBase.AbstractDAEProblem,
        },
        alg::Union{OrdinaryDiffEqAlgorithm, DAEAlgorithm}, args...;
        kwargs...
    )
    integrator = SciMLBase.__init(prob, alg, args...; kwargs...)
    return ReactantCore.within_compile() ? solve!(integrator) : (solve!(integrator); integrator.sol)
end

determine_controller_datatype(u::AbstractVector{<:Number}, internalnorm, ts::Tuple{<:Number, <:Number}) = promote_type(typeof(SciMLBase.value(internalnorm(u, ts[1]))), typeof(SciMLBase.value(internalnorm(u, ts[2]))), eltype(SciMLBase.value.(ts)))
determine_controller_datatype(u, internalnorm, ts::Tuple{<:Number, <:Number}) = promote_type(typeof(SciMLBase.value(ts[1])), typeof(SciMLBase.value(ts[2]))) # This seems to be an assumption implicitly taken somewhere
determine_controller_datatype(u::AbstractVector{<:Number}, internalnorm, ts::Tuple{<:Integer, <:Integer}) = promote_type(typeof(SciMLBase.value(internalnorm(u, ts[1]))), typeof(SciMLBase.value(internalnorm(u, ts[2]))), eltype(float.(SciMLBase.value(ts))))
determine_controller_datatype(u, internalnorm, ts::Tuple{<:Integer, <:Integer}) = promote_type(typeof(float(SciMLBase.value(ts[1]))), typeof(float(SciMLBase.value(ts[2])))) # This seems to be an assumption implicitly taken somewhere

mutable struct zero_func_struct{u1Type, uType, tType, kType, CacheType, idxsType, varsType, callbackType, outType, outCacheType, FunctionType, tType2, ParameterType}
    u₁::u1Type
    callback::callbackType
    dt::tType
    uprev::uType
    u::uType
    k::kType
    cache::CacheType
    idxs::idxsType
    differential_vars::varsType
    ind::Int
    out::outType
    out_low::outCacheType
    out_high::outCacheType
    f::FunctionType
    tprev::tType2
    p::ParameterType
end

parameter_values(z::zero_func_struct) = z.p

# The zero function may be reached through a `FunctionWrapper`, whose payload is untyped;
# loading the step state through one typed call keeps the field writes off the
# dynamic `setproperty!` path.
function _load_disco_state!(z::zero_func_struct, dt, uprev, u, k, tprev, p)
    z.dt = dt
    z.uprev = uprev
    z.u = u
    z.k = k
    z.tprev = tprev
    z.p = p
    return nothing
end
_set_disco_index!(z::zero_func_struct, ind) = (z.ind = ind; nothing)

_disco_zero(prob::IntervalNonlinearProblem) = _disco_zero(prob.f.f)
_disco_zero(z::zero_func_struct) = z
_disco_zero(w::FunctionWrapper) = w.obj.x

function _disco_problem(::Type{F}, ::Type{T}, i, u, _dt, uprev, k, cache, save_idxs, differential_vars, f, tprev, p) where {F, T}
    u₁ = (u isa AbstractArray) ? similar(u) : zero(u)
    out, out_low, out_high = if i isa VectorContinuousCallback
        arr = (u isa AbstractArray) ? similar(u, i.len) : zeros(typeof(u), i.len)
        arr, similar(arr), similar(arr)
    else
        nothing, zeros(Float64, 1), zeros(Float64, 1)
    end
    zero_func = zero_func_struct(u₁, i, _dt, uprev, u, k, cache, save_idxs, differential_vars, 1, out, out_low, out_high, f, tprev, p)
    return IntervalNonlinearProblem{false}(F(zero_func), [zero(one(T)), one(T)], SciMLBase.NullParameters())
end

# One problem type per callback type in the set: `maybe_discontinuity` is a run-time field, so this
# also covers ineligible callbacks; a few callback types give a small `Union` that calls split on.
# A callback vector gives its element type's problem type when that is concrete; other sets give
# the abstract type, and their problems keep the `FunctionWrapper`.
_disco_problem_type(::Type{F}, ::Type{T}, cbs::Tuple, args) where {F, T} =
    Union{map(cb -> Base.promote_op(_disco_problem, Type{F}, Type{T}, typeof(cb), map(typeof, args)...), cbs)...}
_disco_problem_type(::Type{F}, ::Type{T}, ::AbstractVector{C}, args) where {F, T, C} =
    isconcretetype(C) ? Base.promote_op(_disco_problem, Type{F}, Type{T}, C, map(typeof, args)...) :
    IntervalNonlinearProblem
_disco_problem_type(F, T, cbs, args) = IntervalNonlinearProblem

# The problems `find_discontinuity` solves, one per continuous callback with
# `maybe_discontinuity`; built at init and held by the controller cache.
function _disco_problems(
        callbacks, ::Type{tType}, u, _dt, uprev, k, cache, save_idxs, differential_vars, f, tprev, p
    ) where {tType}
    num_probs = 0
    for i in callbacks.continuous_callbacks
        if i.maybe_discontinuity::Bool
            num_probs += 1
        end
    end
    # Concrete even when empty: the erased callback vector means the discontinuity loop
    # is compiled whether or not a callback uses it, and an abstract problem type there
    # would leave abstract call edges into the bracketing solver. The type is inferred
    # rather than built, so no problem is constructed for a solve that has no use for it.
    # The zero function reads everything, `p` included, from its own state, so the
    # problem carries no parameters and its type does not depend on `p`.
    # The bracket holds the step fraction θ, which has the unitless type of `one(tType)`.
    disco_zero_wrapper = FunctionWrapper{Float64, Tuple{Float64, SciMLBase.NullParameters}}
    disco_prob_type = Base.promote_op(
        IntervalNonlinearProblem{false}, disco_zero_wrapper, Vector{typeof(one(tType))},
        SciMLBase.NullParameters
    )
    # Under `FullSpecialize` the problems hold the zero function itself, typed by its callback,
    # when the callback types give a concrete problem type or a small `Union`; otherwise they keep
    # the wrapper, so the storage stays concrete.
    cbs = callbacks.continuous_callbacks
    direct_f = SciMLBase.IntervalNonlinearFunction{false, SciMLBase.FullSpecialize}
    args = (u, _dt, uprev, k, cache, save_idxs, differential_vars, f, tprev, p)
    direct = !(cbs isa Tuple{}) && f isa SciMLBase.AbstractSciMLFunction &&
        SciMLBase.specialization(f) === SciMLBase.FullSpecialize
    if direct
        direct_prob_type = _disco_problem_type(direct_f, tType, cbs, args)
        direct = isconcretetype(direct_prob_type) || direct_prob_type isa Union
        direct && (disco_prob_type = direct_prob_type)
    end
    make_f = direct ? direct_f : disco_zero_wrapper
    isconcretetype(disco_prob_type) || disco_prob_type isa Union || (disco_prob_type = IntervalNonlinearProblem)
    disco_probs = Vector{disco_prob_type}(undef, num_probs)
    idx = 1
    for i in callbacks.continuous_callbacks
        if i.maybe_discontinuity::Bool
            disco_probs[idx] = _disco_problem(make_f, tType, i, args...)
            idx += 1
        end
    end
    return disco_probs
end

# Float64 in and out, as through the `FunctionWrapper`, also when a problem holds the zero function directly.
(z::zero_func_struct)(θ, p) = convert(Float64, _disco_zero_value(z, convert(Float64, θ)))

function _disco_zero_value(z::zero_func_struct, θ)
    iszero(θ) && return z.out_low[z.ind]
    isone(θ) && return z.out_high[z.ind]
    u = _disco_interpolant(z, θ)
    return zero_condition(z.callback, z.out, u, z.tprev + θ * z.dt, z, z.ind)
end

function _disco_interpolant(z::zero_func_struct, θ)
    ArrayInterface.ismutable(z.u₁) || return ode_interpolant(
        θ, z.dt, z.uprev, z.u, z.k, z.cache, z.idxs, Val{0}, z.differential_vars
    )
    ode_interpolant!(z.u₁, θ, z.dt, z.uprev, z.u, z.k, z.cache, z.idxs, Val{0}, z.differential_vars)
    return z.u₁
end

@inline zero_condition(cb::ContinuousCallback, out::Nothing, u, t, z, ind) = cb.condition(u, t, z)
@inline function zero_condition(cb::VectorContinuousCallback, out, u, t, z, ind)
    cb.condition(out, u, t, z)
    return out[ind]
end

"""
    _despecialize_callbacks!(integrator)

Wrap the condition and affect functions of the callbacks that `AutoSpecialize` and
`AutoDespecialize` store type-erased, so that `find_callback_time`,
`apply_discrete_callback!` and the rest of the callback machinery compile once per
integrator type instead of once per callback closure type. This is the callback
counterpart of what `DiffEqBase.promote_f` does to the right-hand side; `NoSpecialize`
leaves callbacks as plain `Any` entries, as it leaves `f`.

Each wrapper is a `FunctionWrappersWrapper` whose listed signatures are the argument
types the integrator passes on its usual paths, with a cached typed fallback for any
other combination, so every call site stays correct while the common ones stay static.
Callbacks with a non-default `initialize` or `finalize` are left as they are: those
hooks treat `affect!` as an object, reading its fields or dispatching on its type,
which no wrapper can preserve.
"""
function _despecialize_callbacks!(integrator)
    specialize = SciMLBase.specialization(integrator.f)
    specialize === SciMLBase.AutoSpecialize || specialize === SciMLBase.AutoDespecialize ||
        return nothing
    callbacks = integrator.opts.callback
    callbacks isa CallbackSet{<:AbstractVector, <:AbstractVector} || return nothing
    integrator.opts.callback = CallbackSet(
        Any[_despecialize_callback(cb, integrator) for cb in callbacks.continuous_callbacks],
        Any[_despecialize_callback(cb, integrator) for cb in callbacks.discrete_callbacks]
    )
    return nothing
end

function _despecialize_callback(callback::ContinuousCallback, integrator)
    _has_default_callback_hooks(callback) || return callback
    I = typeof(integrator)
    signatures = _condition_signatures(callback.idxs, integrator)
    callback = @reset callback.condition = _wrap_calls(
        callback.condition, signatures,
        map(sig -> _condition_return_type(callback.condition, sig), signatures)
    )
    callback = @reset callback.affect! = _wrap_affect(callback.affect!, (Tuple{I},))
    return @reset callback.affect_neg! = _wrap_affect(callback.affect_neg!, (Tuple{I},))
end

function _despecialize_callback(callback::VectorContinuousCallback, integrator)
    _has_default_callback_hooks(callback) || return callback
    I = typeof(integrator)
    cache = integrator.callback_cache
    # `get_condition` hands the condition a view into the cache; `find_discontinuity`
    # hands it a freshly allocated vector.
    outs = unique(
        (
            typeof(@view cache.tmp_condition[1:(callback.len)]),
            typeof(similar(cache.tmp_condition, callback.len)),
        )
    )
    signatures = Tuple(
        Tuple{O, sig.parameters...} for O in outs
            for sig in _condition_signatures(callback.idxs, integrator)
    )
    callback = @reset callback.condition = _wrap_calls(
        SciMLBase.Void(callback.condition), signatures, map(_ -> Nothing, signatures)
    )
    events = typeof(@view cache.simultaneous_events[1:(callback.len)])
    return @reset callback.affect! = _wrap_affect(callback.affect!, (Tuple{I, events},))
end

function _despecialize_callback(callback::SciMLBase.DiscreteCallback, integrator)
    _has_default_callback_hooks(callback) || return callback
    I = typeof(integrator)
    signatures = (Tuple{typeof(integrator.u), typeof(integrator.t), I},)
    callback = @reset callback.condition = _wrap_calls(
        callback.condition, signatures, map(_ -> Bool, signatures)
    )
    return @reset callback.affect! = _wrap_affect(callback.affect!, (Tuple{I},))
end

_despecialize_callback(callback, integrator) = callback

# The default hooks are read off a callback built with none given, since SciMLBase does
# not expose them by name.
const _DEFAULT_CALLBACK_HOOKS = let cb = SciMLBase.DiscreteCallback(Returns(false), identity)
    (initialize = cb.initialize, finalize = cb.finalize)
end

function _has_default_callback_hooks(callback)
    return callback.initialize === _DEFAULT_CALLBACK_HOOKS.initialize &&
        callback.finalize === _DEFAULT_CALLBACK_HOOKS.finalize
end

function _wrap_calls(f, signatures, return_types)
    return FunctionWrappersWrappers.FunctionWrappersWrapper(
        f, signatures, return_types;
        cache = FunctionWrappersWrappers.DictCache(),
        policy = FunctionWrappersWrappers.AllowAll()
    )
end

_wrap_affect(::Nothing, signatures) = nothing
function _wrap_affect(affect!, signatures)
    return _wrap_calls(SciMLBase.Void(affect!), signatures, map(_ -> Nothing, signatures))
end

# The states a continuous condition receives: `u` or `uprev`, the interpolation scratch
# from `get_tmp_cache`, and either restricted to `idxs`.
function _condition_signatures(idxs, integrator)
    states = Any[integrator.u]
    tmp = get_tmp_cache(integrator)
    tmp === nothing || push!(states, first(tmp))
    if idxs isa Number
        states = Any[state[idxs] for state in states]
    elseif idxs !== nothing
        states = Any[view(state, idxs) for state in states]
    end
    return Tuple(
        Tuple{S, typeof(integrator.t), typeof(integrator)} for S in unique(map(typeof, states))
    )
end

# A concrete return type keeps the residual type-stable inside root finding; anything
# inference cannot pin down is boxed rather than guessed.
function _condition_return_type(condition, signature)
    T = Base.promote_op(condition, signature.parameters...)
    return isconcretetype(T) ? T : Any
end

function _build_callback_cache(u, max_len, ::Val{true}, ::Type{uBottomEltype}) where {uBottomEltype}
    T = real(uBottomEltype)
    return DiffEqBase.CallbackCache(u, max_len, T, T)
end
function _build_callback_cache(u, max_len, ::Val{false}, ::Type{uBottomEltype}) where {uBottomEltype}
    T = real(uBottomEltype)
    return DiffEqBase.CallbackCache(max_len, T, T)
end

DiffEqBase.solver_specific_kwargs(::Union{OrdinaryDiffEqAlgorithm, DAEAlgorithm}) =
    (:resume_dt_after_tstop,)

Base.@constprop :aggressive function SciMLBase.__init(
        prob::Union{
            SciMLBase.AbstractODEProblem,
            SciMLBase.AbstractDAEProblem,
            SciMLBase.AbstractRODEProblem,
            SciMLBase.AbstractJumpProblem,
        },
        alg::Union{
            OrdinaryDiffEqAlgorithm,
            DAEAlgorithm,
            StochasticDiffEqAlgorithm,
            StochasticDiffEqRODEAlgorithm,
        },
        timeseries_init = (),
        ts_init = (),
        ks_init = ();
        abstol = nothing,
        reltol = nothing,
        kwargs...
    )
    # Resolve before the heavy `_ode_init` keyword body so `solve`/`init` always
    # specialize that body on concrete types (TTFX). StochasticDiffEqCore applies
    # SDE defaults + `real.(...)` then calls public `_ode_init` the same way.
    # A nothing state dispatches on `Nothing` (scalar Float64 defaults).
    abstol, reltol = resolve_ode_tolerances(prob, prob.u0, abstol, reltol)
    return _ode_init(
        prob, alg, timeseries_init, ts_init, ks_init; abstol, reltol, kwargs...
    )
end

"""
    resolve_stage_step_limiters(alg, stage_limiter, step_limiter, verbose_spec)

Resolve the effective `(stage_limiter!, step_limiter!)` from the solve-level
`stage_limiter`/`step_limiter` keywords. A non-trivial per-algorithm
`stage_limiter!`/`step_limiter!` field is still honored (with a deprecation
warning) when the matching keyword is not supplied. `alg` should be the concrete
method (e.g. unwrapped from `MethodOfSteps`). Supplying `stage_limiter` to a
method for which [`has_stage_limiter`](@ref) is `false` triggers the
`stage_limiter_unused` verbosity toggle, which defaults to `ErrorLevel` (it
errors) and can be lowered to `WarnLevel`/`Silent` to allow it.
"""
function resolve_stage_step_limiters(alg, stage_limiter, step_limiter, verbose_spec)
    stage_limiter! = stage_limiter
    step_limiter! = step_limiter
    if stage_limiter === trivial_limiter!
        if has_stage_limiter(alg) && hasproperty(alg, :stage_limiter!) &&
                alg.stage_limiter! !== trivial_limiter!
            Base.depwarn(
                "Passing `stage_limiter!` to the algorithm constructor is deprecated; " *
                    "pass `stage_limiter` as a keyword argument to `solve`/`init` instead.",
                :stage_limiter,
            )
            stage_limiter! = alg.stage_limiter!
        end
    elseif !has_stage_limiter(alg)
        @SciMLMessage(
            "`stage_limiter` was supplied, but $(nameof(typeof(alg))) does not apply stage " *
                "limiters (it does not opt into `OrdinaryDiffEqCore.has_stage_limiter`). This " *
                "errors by default; set the `stage_limiter_unused` verbosity toggle to " *
                "`WarnLevel()` or `Silent()` to allow it. Use `step_limiter` for a limiter " *
                "applied once per accepted step, which every method supports.",
            verbose_spec, :stage_limiter_unused
        )
    end
    if step_limiter === trivial_limiter! && hasproperty(alg, :step_limiter!) &&
            alg.step_limiter! !== trivial_limiter!
        Base.depwarn(
            "Passing `step_limiter!` to the algorithm constructor is deprecated; " *
                "pass `step_limiter` as a keyword argument to `solve`/`init` instead.",
            :step_limiter,
        )
        step_limiter! = alg.step_limiter!
    end
    return stage_limiter!, step_limiter!
end

"""
    resolve_ode_tolerances(prob, u, abstol, reltol) -> (abstol, reltol)

Internal: replace `nothing` absolute/relative tolerances with the concrete
defaults used by OrdinaryDiffEq (`1 // 10^6` / `1 // 10^3` in
the state eltype, or `false` for discrete problems). A `nothing` state uses
the scalar `Float64` defaults. User-supplied values are
passed through `real.(...)` so complex tolerances (including from SDE callers)
become real for residual calculations.
"""
function resolve_ode_tolerances(prob, ::Nothing, abstol, reltol)
    if prob isa SciMLBase.AbstractDiscreteProblem && abstol === nothing
        abstol_out = false
    elseif abstol === nothing
        abstol_out = unitfulvalue(
            real(convert(Float64, oneunit(Float64) * 1 // 10^6))
        )
    else
        abstol_out = real.(abstol)
    end

    if prob isa SciMLBase.AbstractDiscreteProblem && reltol === nothing
        reltol_out = false
    elseif reltol === nothing
        reltol_out = unitfulvalue(
            real(convert(Float64, oneunit(Float64) * 1 // 10^3))
        )
    else
        reltol_out = real.(reltol)
    end

    return abstol_out, reltol_out
end

function resolve_ode_tolerances(prob, u, abstol, reltol)
    uBottomEltype = recursive_bottom_eltype(u)
    uBottomEltypeNoUnits = recursive_unitless_bottom_eltype(u)
    scalar_type_tol =
        uBottomEltypeNoUnits == uBottomEltype &&
        uBottomEltype <: Union{Real, Complex}

    if prob isa SciMLBase.AbstractDiscreteProblem && abstol === nothing
        abstol_out = false
    elseif abstol === nothing
        if scalar_type_tol
            abstol_out = unitfulvalue(
                real(
                    convert(
                        uBottomEltype, oneunit(uBottomEltype) * 1 // 10^6
                    )
                )
            )
        else
            abstol_out = unitfulvalue.(real.(oneunit.(u) .* 1 // 10^6))
        end
    else
        abstol_out = real.(abstol)
    end

    if prob isa SciMLBase.AbstractDiscreteProblem && reltol === nothing
        reltol_out = false
    elseif reltol === nothing
        if scalar_type_tol
            reltol_out = unitfulvalue(
                real(
                    convert(
                        uBottomEltype, oneunit(uBottomEltype) * 1 // 10^3
                    )
                )
            )
        else
            reltol_out = unitfulvalue.(real.(oneunit.(u) .* 1 // 10^3))
        end
    else
        reltol_out = real.(reltol)
    end

    return abstol_out, reltol_out
end

"""
    _ode_init(prob, alg, timeseries_init = (), ts_init = (), ks_init = (); kwargs...)

Public entry for ODE/DAE/SDE/RODE integrator construction. Accepts optional
`abstol`/`reltol` (default `nothing`): missing/`nothing` become the problem's
concrete defaults, and supplied values are normalized with `real.(...)`.
Prefer `init`/`solve` for normal use. `SciMLBase.__init` and
StochasticDiffEqCore pre-resolve tolerances to concrete types before calling so
the heavy keyword body does not specialize on `Nothing` (TTFX); direct callers
that omit tolerances still get the defaults via the resolve near the top of
this function.
"""
Base.@constprop :aggressive function _ode_init(
        prob,
        alg,
        timeseries_init = (),
        ts_init = (),
        ks_init = ();
        saveat = (),
        tstops = (),
        d_discontinuities = (),
        save_idxs = nothing,
        save_everystep = isempty(saveat),
        save_on = true,
        save_discretes = true,
        save_start = save_everystep || isempty(saveat) ||
            saveat isa Number || prob.tspan[1] in saveat,
        save_end = nothing,
        callback = nothing,
        dense = save_everystep && isempty(saveat) &&
            !default_linear_interpolation(prob, alg),
        calck = (callback !== nothing && !isempty(callback)) ||
            (dense) || !isempty(saveat), # and no dense output
        dt = nothing,
        # For runtime-unit quantities (DynamicQuantities), eltype(prob.tspan)(0) would
        # drop units; use a value-based zero to preserve units.
        dtmin = zero(prob.tspan[1]),
        dtmax = (prob.tspan[end] - prob.tspan[1]),
        force_dtmin = false,
        adaptive = anyadaptive(alg),
        abstol = nothing,
        reltol = nothing,
        controller = nothing,
        fullnormalize = true,
        failfactor = 2,
        maxiters = anyadaptive(alg) ? 1000000 : typemax(Int),
        internalnorm = ODE_DEFAULT_NORM,
        internalopnorm = opnorm,
        stage_limiter = trivial_limiter!,
        step_limiter = trivial_limiter!,
        isoutofdomain = ODE_DEFAULT_ISOUTOFDOMAIN,
        unstable_check = ODE_DEFAULT_UNSTABLE_CHECK,
        verbose = Standard(),
        timeseries_errors = true,
        dense_errors = false,
        advance_to_tstop = false,
        stop_at_next_tstop = false,
        resume_dt_after_tstop = false,
        initialize_save = true,
        progress = false,
        progress_steps = 1000,
        progress_name = "ODE",
        progress_message = ODE_DEFAULT_PROG_MESSAGE,
        progress_id = :OrdinaryDiffEq,
        userdata = nothing,
        allow_extrapolation = alg_extrapolates(alg),
        initialize_integrator = true,
        alias = ODEAliasSpecifier(),
        initializealg = DefaultInit(),
        rng = nothing,
        # SDE/RODE fields: accepted here so that SDE packages can delegate to
        # _ode_init and construct an ODEIntegrator with noise populated.
        save_noise = false,
        delta = nothing,
        W = nothing,
        P = nothing,
        sqdt = nothing,
        noise = nothing,
        c = nothing,
        rate_constants = nothing,
        # Pre-built cache for SDE delegation (skip alg_cache call)
        _cache = nothing,
        # Pre-built u/uprev for SDE delegation (cache holds references to these)
        _u = nothing,
        _uprev = nothing,
        seed = UInt64(0),
        kwargs...
    )
    if ReactantCore.within_compile()
        prob isa SciMLBase.AbstractODEProblem ||
            throw(ArgumentError("only ODEProblem is supported inside Reactant compilation"))
        # Rosenbrock and Newton-based (S/ESDIRK, ...) families have a traced
        # linear-solve/Jacobian/Newton path (see OrdinaryDiffEqDifferentiation and
        # OrdinaryDiffEqNonlinearSolve); other implicit families do not.
        isimplicit(alg) && !(
            alg isa Union{
                OrdinaryDiffEqRosenbrockAlgorithm,
                OrdinaryDiffEqRosenbrockAdaptiveAlgorithm,
                OrdinaryDiffEqNewtonAlgorithm,
                OrdinaryDiffEqNewtonAdaptiveAlgorithm,
            }
        ) &&
            throw(ArgumentError("implicit algorithms of this family are not supported inside Reactant compilation"))
        isimplicit(alg) && !adaptive &&
            throw(ArgumentError("fixed-step implicit algorithms are not supported inside Reactant compilation"))
        isimplicit(alg) && !isinplace(prob) &&
            throw(ArgumentError("out-of-place implicit algorithms are not supported inside Reactant compilation"))
        isimplicit(alg) && !_is_identity_massmatrix(prob.f.mass_matrix) &&
            throw(ArgumentError("mass-matrix problems are not supported with implicit algorithms inside Reactant compilation"))
        !adaptive && isnothing(dt) &&
            throw(ArgumentError("dt is required for fixed-step solves inside Reactant compilation"))
        isempty(saveat) || throw(ArgumentError("saveat is not supported inside Reactant compilation"))
        ((tstops isa Union{AbstractArray, Tuple}) && isempty(tstops)) ||
            throw(ArgumentError("tstops are not supported inside Reactant compilation"))
        isempty(d_discontinuities) || throw(ArgumentError("d_discontinuities are not supported inside Reactant compilation"))
        DiffEqBase.has_callbacks((; callback)) &&
            throw(ArgumentError("callbacks are not supported inside Reactant compilation"))
        isnothing(save_idxs) || throw(ArgumentError("save_idxs is not supported inside Reactant compilation"))
        isoutofdomain === ODE_DEFAULT_ISOUTOFDOMAIN ||
            throw(ArgumentError("isoutofdomain is not supported inside Reactant compilation"))
        unstable_check === ODE_DEFAULT_UNSTABLE_CHECK ||
            throw(ArgumentError("unstable_check is not supported inside Reactant compilation"))
        force_dtmin && throw(ArgumentError("force_dtmin is not supported inside Reactant compilation"))
        progress && throw(ArgumentError("progress is not supported inside Reactant compilation"))
        save_on = false
        save_everystep = false
        save_start = false
        save_end = true
        dense = false
        calck = false
    end
    check_mm = _mass_matrix_for_init(prob.f)
    # ODE/DAE-specific validation (skip for RODE/SDE problems)
    if !(prob isa SciMLBase.AbstractRODEProblem)
        if prob isa SciMLBase.AbstractDAEProblem && alg isa OrdinaryDiffEqAlgorithm
            error("You cannot use an ODE Algorithm with a DAEProblem")
        end

        if prob isa SciMLBase.AbstractODEProblem && alg isa DAEAlgorithm
            error("You cannot use an DAE Algorithm with a ODEProblem")
        end

        if prob isa SciMLBase.ODEProblem
            if !(prob.f isa SciMLBase.DynamicalODEFunction) && alg isa PartitionedAlgorithm
                error("You can not use a solver designed for partitioned ODE with this problem. Please choose a solver suitable for your problem")
            end
        end

        if prob.f isa DynamicalODEFunction && check_mm isa Tuple
            if any(!_is_identity_massmatrix, check_mm)
                error("This solver is not able to use mass matrices. For compatible solvers see https://docs.sciml.ai/DiffEqDocs/stable/solvers/dae_solve/")
            end
        elseif !(prob isa SciMLBase.AbstractDiscreteProblem) &&
                !(prob isa SciMLBase.AbstractDAEProblem) &&
                !is_mass_matrix_alg(alg) &&
                !_is_identity_massmatrix(check_mm)
            error("This solver is not able to use mass matrices. For compatible solvers see https://docs.sciml.ai/DiffEqDocs/stable/solvers/dae_solve/")
        end
    end

    verbose_spec = _process_verbose_param(verbose)

    # `stage_limiter`/`step_limiter` are solver-level options stored in `opts`: the
    # stage limiter is threaded through `opts` and applied per stage inside
    # `perform_step!`, while the step limiter is applied centrally on each accepted
    # step from the loop footer. The per-algorithm `stage_limiter!`/`step_limiter!`
    # constructor fields are deprecated in favor of these keywords.
    stage_limiter!, step_limiter! = resolve_stage_step_limiters(
        alg, stage_limiter, step_limiter, verbose_spec
    )
    if ReactantCore.within_compile()
        step_limiter! === trivial_limiter! ||
            throw(ArgumentError("step_limiter is not supported inside Reactant compilation"))
        _check_traced_time_grid(prob, dt, dtmax, adaptive, stage_limiter!)
    end

    if alg isa OrdinaryDiffEqRosenbrockAdaptiveAlgorithm &&
            # https://github.com/SciML/OrdinaryDiffEq.jl/pull/2079 fixes this for Rosenbrock23 and 32
            !only_diagonal_mass_matrix(alg) &&
            check_mm isa AbstractMatrix &&
            _is_zero_massmatrix(check_mm)
        # technically this should also warn for zero operators but those are hard to check for
        if (dense || !isempty(saveat))
            @SciMLMessage(
                "Rosenbrock methods on equations without differential states do not bound the error on interpolations.",
                verbose_spec, :rosenbrock_no_differential_states
            )
        end
    end

    if only_diagonal_mass_matrix(alg) &&
            check_mm isa AbstractMatrix &&
            !isdiag(check_mm)
        throw(ArgumentError("$(typeof(alg).name.name) only works with diagonal mass matrices. Please choose a solver suitable for your problem (e.g. Rodas5P)"))
    end

    if !isempty(saveat) && dense
        @SciMLMessage(
            "Dense output is incompatible with saveat. Please use the SavingCallback from the Callback Library to mix the two behaviors.",
            verbose_spec, :dense_output_saveat
        )
    end

    progress && @logmsg(LogLevel(-1), progress_name, _id = progress_id, progress = 0)

    tType = eltype(prob.tspan)
    tspan = prob.tspan
    tdir = sign(tspan[end] - tspan[1])

    t = tspan[1]

    if (!isadaptive(alg) || !adaptive) &&
            isnothing(dt) && isempty(tstops) && dt_required(alg)
        throw(ArgumentError("Fixed timestep methods require a choice of dt or choosing the tstops"))
    end
    if !isadaptive(alg) && adaptive
        throw(ArgumentError("Fixed timestep methods can not be run with adaptive=true"))
    end

    isdae = if !isnothing(W)
        false # RODE/SDE — never DAE
    else
        alg isa DAEAlgorithm || (
            !(prob isa SciMLBase.AbstractDiscreteProblem) &&
                !_is_identity_massmatrix(check_mm) &&
                !(check_mm isa Tuple) &&
                ArrayInterface.issingular(check_mm)
        )
    end
    if alg isa CompositeAlgorithm && alg.choice_function isa AutoSwitch
        auto = alg.choice_function
        _alg = CompositeAlgorithm(
            alg.algs,
            AutoSwitchCache(
                0, 0,
                auto.nonstiffalg,
                auto.stiffalg,
                auto.stiffalgfirst,
                auto.maxstiffstep,
                auto.maxnonstiffstep,
                auto.nonstifftol,
                auto.stifftol,
                auto.dtfac,
                auto.stiffalgfirst,
                auto.switch_max, 0
            )
        )
    else
        _alg = alg
    end

    alias
    if !(alias isa ODEAliasSpecifier)
        throw(ArgumentError("alias kwarg must be an ODEAliasSpecifier"))
    end
    if ReactantCore.within_compile() && alias.alias_u0 === true
        throw(ArgumentError("alias_u0 = true is not supported inside Reactant compilation"))
    end

    f = alias.alias_f === false ? deepcopy(prob.f) : prob.f

    if isnothing(alias.alias_p) || alias.alias_p
        p = prob.p
    else
        p = recursivecopy(prob.p)
    end

    if !isnothing(alias.alias_u0) && alias.alias_u0
        u = prob.u0
    else
        u = recursivecopy(prob.u0)
    end

    # Null u0 (e.g., MTK systems with only callbacks and no state variables).
    # Most solvers' caches are built with zero(u)/similar(u) and can't ingest `nothing`,
    # so coerce to Float64[] to let them limp through. Solvers that can handle the
    # `nothing` signal directly (e.g., IDSolve bypasses NonlinearSolve entirely)
    # opt in via allows_null_u0 and keep the richer signal.
    if u === nothing && !allows_null_u0(_alg)
        u = Float64[]
    end

    # SDE delegation: use pre-built u if provided (cache holds references to it)
    if _u !== nothing
        u = _u
    end

    if _alg isa DAEAlgorithm
        if !isnothing(alias.alias_du0) && alias.alias_du0
            du = prob.du0
        else
            du = recursivecopy(prob.du0)
        end
        duprev = recursivecopy(du)
    else
        du = nothing
        duprev = nothing
    end

    uType = typeof(u)
    uBottomEltype = recursive_bottom_eltype(u)
    uBottomEltypeNoUnits = recursive_unitless_bottom_eltype(u)

    uEltypeNoUnits = recursive_unitless_eltype(u)
    tTypeNoUnits = typeof(DiffEqBase.stripunits(oneunit(first(tspan))))

    # Resolve missing/`nothing` tolerances and normalize supplied values with
    # `real.(...)`. Callers that already passed concrete tolerances
    # (`SciMLBase.__init`, StochasticDiffEqCore) are unchanged; public direct
    # callers that omit tolerances get the concrete defaults here.
    u_for_tol = _u !== nothing ? _u : prob.u0
    abstol, reltol = resolve_ode_tolerances(prob, u_for_tol, abstol, reltol)
    abstol_internal, reltol_internal = abstol, reltol

    dtmax > zero(dtmax) && tdir < 0 && (dtmax *= tdir) # Allow positive dtmax, but auto-convert
    # dtmin is all abs => does not care about sign already.

    if !isdae && isinplace(prob) && u isa AbstractArray && eltype(u) <: Number &&
            uBottomEltypeNoUnits == uBottomEltype && tType == tTypeNoUnits # Could this be more efficient for other arrays?
        # SDE delegation provides `_cache` and a non-nothing `W`. In that case
        # `rate_prototype`'s value is unused: only its type is taken downstream,
        # the alg_cache calls are skipped (cache is provided), get_fsalfirstlast
        # is short-circuited, and the [rate_prototype] push is gated by
        # `isnothing(W)` which is false for SDE. Alias instead of allocating.
        rate_prototype = (_cache !== nothing && W !== nothing) ? u : recursivecopy(u)
    elseif prob isa DAEProblem
        rate_prototype = prob.du0
    else
        if (uBottomEltypeNoUnits == uBottomEltype && tType == tTypeNoUnits) ||
                eltype(u) <: Enum
            rate_prototype = u
        else # has units!
            rate_prototype = u / oneunit(first(tspan))
        end
    end
    rateType = typeof(rate_prototype) ## Can be different if united

    res_prototype = nothing
    if isdae
        if uBottomEltype == uBottomEltypeNoUnits
            res_prototype = u
        else
            res_prototype = one(u)
        end
        resType = typeof(res_prototype)
    end

    if isnothing(alias.alias_tstops) || alias.alias_tstops
        tstops = tstops
    else
        tstops = recursivecopy(tstops)
    end

    if tstops isa AbstractArray || tstops isa Tuple || tstops isa Number
        _tstops_cache = tstops
    else
        _tstops_cache = tstops
        tstops = ()
    end
    tstops_internal = initialize_tstops(tType, tstops, d_discontinuities, tspan)
    saveat_internal = initialize_saveat(tType, saveat, tspan)
    d_discontinuities_internal = initialize_d_discontinuities(
        tType, d_discontinuities,
        tspan
    )

    callbacks_internal = callback isa CallbackSet ? callback : CallbackSet(callback)

    max_len_cb = DiffEqBase.max_vector_callback_length_int(callbacks_internal)
    callback_cache = max_len_cb === nothing ? nothing :
        _build_callback_cache(u, max_len_cb, Val(isinplace(prob)), uBottomEltype)
    # Whether an erased callback set holds a vector callback is not visible in its type,
    # so there the field admits both states and the integrator type stays fixed. The
    # cache type is inferred, not built: a callback-free solve constructs nothing.
    callback_cache_type = if callbacks_internal isa CallbackSet{<:AbstractVector, <:AbstractVector}
        Union{
            Nothing,
            Base.promote_op(
                _build_callback_cache, typeof(u), Int, Val{isinplace(prob)}, Type{uBottomEltype}
            ),
        }
    else
        typeof(callback_cache)
    end

    ### Algorithm-specific defaults ###
    save_idxs,
        saved_subsystem = SciMLBase.get_save_idxs_and_saved_subsystem(
        prob, save_idxs
    )

    ks_prototype = nothing
    if save_idxs === nothing
        ksEltype = Vector{rateType}
    else
        ks_prototype = rate_prototype[save_idxs]
        ksEltype = Vector{typeof(ks_prototype)}
    end

    # Have to convert in case passed in wrong.
    if save_idxs === nothing
        timeseries = timeseries_init === () ? uType[] :
            convert(Vector{uType}, timeseries_init)
    else
        u_initial = u[save_idxs]
        timeseries = timeseries_init === () ? typeof(u_initial)[] :
            convert(Vector{uType}, timeseries_init)
    end

    ts = ts_init === () ? tType[] : convert(Vector{tType}, ts_init)
    ks = ks_init === () ? ksEltype[] : convert(Vector{ksEltype}, ks_init)
    alg_choice = (
            _alg isa CompositeAlgorithm ||
            _alg isa StochasticDiffEqCompositeAlgorithm ||
            _alg isa StochasticDiffEqRODECompositeAlgorithm
        ) ? Int[] : nothing

    if (!adaptive || !isadaptive(_alg)) && save_everystep && tspan[2] - tspan[1] != Inf
        if isnothing(dt)
            steps = length(tstops)
        else
            # For fixed dt, the only time dtmin makes sense is if it's smaller than eps().
            # Therefore user specified dtmin doesn't matter, but we need to ensure dt>=eps()
            # to prevent infinite loops.
            abs(dt) < dtmin &&
                throw(ArgumentError("Supplied dt is smaller than dtmin"))
            steps = ceil(Int, internalnorm((tspan[2] - tspan[1]) / dt, tspan[1]))
        end
        sizehint!(timeseries, steps + 1)
        sizehint!(ts, steps + 1)
        sizehint!(ks, steps + 1)
    elseif save_everystep
        sizehint!(timeseries, 50)
        sizehint!(ts, 50)
        sizehint!(ks, 50)
    elseif !isempty(saveat_internal)
        savelength = length(saveat_internal) + 1
        if save_start == false
            savelength -= 1
        end
        if save_end == false && prob.tspan[2] in saveat_internal.valtree
            savelength -= 1
        end
        sizehint!(timeseries, savelength)
        sizehint!(ts, savelength)
        sizehint!(ks, savelength)
    else
        sizehint!(timeseries, 2)
        sizehint!(ts, 2)
        sizehint!(ks, 2)
    end

    k = rateType[]

    if _uprev !== nothing
        # SDE delegation provides a pre-built uprev (cache holds references to it).
        # Use it directly instead of allocating a recursivecopy(u) that would
        # immediately be discarded.
        uprev = _uprev
    elseif uses_uprev(_alg, adaptive) || calck
        uprev = recursivecopy(u)
    else
        # Some algorithms do not use `uprev` explicitly. In that case, we can save
        # some memory by aliasing `uprev = u`, e.g. for "2N" low storage methods.
        uprev = u
    end
    if allow_extrapolation
        uprev2 = recursivecopy(u)
    else
        uprev2 = uprev
    end

    _dt = if isnothing(dt)
        isdiscretealg(alg) && isempty(tstops) ?
            eltype(prob.tspan)(1) : eltype(prob.tspan)(0)
    else
        tType(dt)
    end
    t_cache = ReactantCore.within_compile() && isimplicit(_alg) ? _maybe_traced(t) : t
    dt_cache = ReactantCore.within_compile() && isimplicit(_alg) ? _maybe_traced(_dt) : _dt
    if _cache !== nothing
        cache = _cache
    elseif prob isa DAEProblem
        cache = alg_cache(
            _alg, du, u, res_prototype, rate_prototype, uEltypeNoUnits,
            uBottomEltypeNoUnits, tTypeNoUnits, uprev, uprev2, f, t_cache, dt_cache,
            reltol_internal, p, calck, Val(isinplace(prob)), verbose_spec
        )
    else
        cache = alg_cache(
            _alg, u, rate_prototype, uEltypeNoUnits, uBottomEltypeNoUnits,
            tTypeNoUnits, uprev, uprev2, f, t_cache, dt_cache, reltol_internal, p, calck,
            Val(isinplace(prob)), verbose_spec
        )
    end

    QT = determine_controller_datatype(u, internalnorm, tspan)

    if controller === nothing
        controller = default_controller(QT, alg)
    end

    EEstT = if tTypeNoUnits <: Integer
        QT
    elseif prob isa SciMLBase.AbstractDiscreteProblem
        constvalue(tTypeNoUnits)
    else
        typeof(internalnorm(u, t))
    end

    save_end_user = save_end
    save_end = save_end === nothing ?
        save_everystep || isempty(saveat) || saveat isa Number ||
        prob.tspan[2] in saveat : save_end

    opts = DEOptions{
        typeof(abstol_internal), typeof(reltol_internal),
        QT, tType,
        typeof(internalnorm), typeof(internalopnorm),
        typeof(save_end_user),
        typeof(callbacks_internal),
        typeof(isoutofdomain),
        typeof(progress_message), typeof(unstable_check),
        typeof(tstops_internal),
        typeof(d_discontinuities_internal), typeof(userdata),
        typeof(save_idxs),
        typeof(maxiters), typeof(_tstops_cache),
        typeof(saveat), typeof(d_discontinuities), typeof(verbose_spec),
        typeof(delta), typeof(stage_limiter!), typeof(step_limiter!),
    }(
        maxiters, save_everystep,
        adaptive, abstol_internal,
        reltol_internal,
        QT(failfactor),
        tType(dtmax), tType(dtmin),
        internalnorm,
        internalopnorm,
        save_idxs, tstops_internal,
        saveat_internal,
        d_discontinuities_internal,
        _tstops_cache, saveat,
        d_discontinuities,
        userdata, progress,
        progress_steps,
        progress_name,
        progress_message,
        progress_id,
        timeseries_errors,
        dense_errors, delta, stage_limiter!, step_limiter!, dense,
        save_on, save_start,
        save_end, save_noise, save_discretes, save_end_user,
        callbacks_internal,
        isoutofdomain,
        unstable_check,
        verbose_spec, calck, force_dtmin,
        advance_to_tstop,
        stop_at_next_tstop
    )

    stats = SciMLBase.DEStats(0)
    differential_vars = if prob isa DAEProblem
        prob.differential_vars
    elseif !isnothing(W)
        nothing
    elseif check_mm isa AbstractMatrix && check_mm !== prob.f.mass_matrix
        _differential_vars_from_mass_matrix(check_mm, u)
    else
        get_differential_vars(f, u)
    end

    # SDE/RODE solvers never populate derivative stages (ks) — RODESolution has
    # no .k field, so _has_ks returns false and save_dense_at_t! is a no-op.
    # Force dense=false so ode_interpolation uses linear interpolation instead
    # of trying to access the empty ks vector.
    if !isnothing(W)
        dense = false
    end

    # Select the interval-search strategy for scalar interpolation from what
    # the solve options already guarantee about the saved time grid: fixed-dt
    # stepping and pure range-`saveat` saving produce (near-)uniform grids
    # where interpolation search is optimal and no re-probing is needed.
    # Fully adaptive grids start on the robust hinted gallop and re-select on
    # grid growth and at the ending phase (`_finalize_ts_hint!`).
    ts_hint = if !adaptive || (saveat isa AbstractRange && length(saveat) > 1 && !save_everystep)
        TsSearchHint(ts, 0, KIND_INTERPOLATION_SEARCH, typemax(Int))
    else
        TsSearchHint(ts)
    end
    id = InterpolationData(
        f, timeseries, ts, ks, alg_choice, dense, cache, differential_vars, false,
        ts_hint
    )

    _sol_kwargs = if !isnothing(W)
        (;
            W, seed, interp = id, dense, alg_choice,
            calculate_error = false, stats, saved_subsystem,
        )
    else
        (;
            dense, k = ks, interp = id, alg_choice,
            calculate_error = false, stats, saved_subsystem,
        )
    end
    sol = SciMLBase.build_solution(prob, _alg, ts, timeseries; _sol_kwargs...)

    FType = typeof(f)
    SolType = typeof(sol)
    cacheType = typeof(cache)

    # rate/state = (state/time)/state = 1/t units, internalnorm drops units
    # we don't want to differentiate through eigenvalue estimation
    eigen_est = inv(one(tType))
    t = _maybe_traced(t)
    tprev = t
    dtcache = _maybe_traced(tType(_dt))
    dtpropose = _maybe_traced(tType(_dt))
    iter = _maybe_traced(0)
    kshortsize = 0
    reeval_fsal = false
    derivative_discontinuity = false
    EEst = oneunit(EEstT) # https://github.com/JuliaPhysics/Measurements.jl/pull/135
    just_hit_tstop = false
    next_step_tstop = _maybe_traced(false)
    tstop_target = zero(t)
    dt_before_tstop = _maybe_traced(tType(_dt))
    isout = false
    accept_step = _maybe_traced(false)
    force_stepfail = _maybe_traced(false)
    last_stepfail = _maybe_traced(false)
    singular_stepfail = false
    do_error_check = true
    event_last_time = 0
    vector_event_last_time = 1
    last_event_error = prob isa SciMLBase.AbstractDiscreteProblem ? false :
        (
            Base.isbitstype(uBottomEltypeNoUnits) ? zero(uBottomEltypeNoUnits) :
            0.0
        )
    dtchangeable = isdtchangeable(_alg)
    success_iter = _maybe_traced(0)
    reinitialize = true
    saveiter = 0 # Starts at 0 so first save is at 1
    saveiter_dense = 0
    fsalfirst, fsallast = _cache !== nothing ? (nothing, nothing) :
        get_fsalfirstlast(cache, rate_prototype)

    _rng = rng === nothing ? Random.default_rng() : rng

    disco_probs = _disco_problems(
        callbacks_internal, tType, u, _dt, uprev, k, cache, save_idxs, differential_vars, f, tprev, p
    )

    controller_cache = setup_controller_cache(_alg, cache, controller, EEstT, disco_probs)

    is_disco_step = false
    disco_checkpoint = zero(t)
    # Seed the initial EEst on the controller cache (was previously
    # `integrator.EEst = oneunit(EEstT)`).
    set_EEst!(controller_cache, EEst)

    # Keep the integrator field concrete for forward-over-reverse AD. Only
    # providers whose initialization can change clock storage need a cache.
    # The numerical buffers themselves are allocated on the first restart.
    restart_buffers = if (
            isdae || SciMLBase.has_initializeprob(prob.f) ||
                prob isa SciMLBase.ImplicitDiscreteProblem
        ) && may_have_discrete_storage(sol, p, tspan)
        RestartBuffers(uType[], Array[], 0)
    end

    integrator = ODEIntegrator{
        typeof(_alg), isinplace(prob), uType, typeof(du),
        typeof(t), typeof(p), typeof(eigen_est),
        typeof(tdir), typeof(k), SolType,
        FType, cacheType,
        typeof(opts), typeof(fsalfirst),
        typeof(last_event_error), callback_cache_type,
        typeof(initializealg), typeof(differential_vars),
        typeof(controller_cache), typeof(_rng),
        typeof(W), typeof(P), typeof(sqdt),
        typeof(noise), typeof(c), typeof(rate_constants), typeof(restart_buffers),
        typeof(iter), typeof(accept_step),
    }(
        sol, u, du, k, t, dtcache, f, p,
        uprev, uprev2, duprev, tprev, _maybe_traced(tType(tspan[end])),
        _saveat_allows_endpoint(saveat),
        _alg, dtcache, dtchangeable, false, 0,
        dtpropose, tdir, eigen_est,
        controller_cache,
        success_iter,
        iter, saveiter, saveiter_dense, cache,
        callback_cache,
        kshortsize, force_stepfail,
        last_stepfail, singular_stepfail,
        just_hit_tstop, next_step_tstop, tstop_target, dt_before_tstop,
        resume_dt_after_tstop, do_error_check,
        event_last_time,
        vector_event_last_time,
        last_event_error, accept_step,
        isout, reeval_fsal,
        derivative_discontinuity, reinitialize, isdae,
        opts, stats, initializealg, differential_vars,
        fsalfirst, fsallast, _rng, is_disco_step, disco_checkpoint,
        W, P, sqdt,
        noise, c, rate_constants, restart_buffers
    )

    _despecialize_callbacks!(integrator)

    return _finish_init_with_callback_cleanup!(
        integrator, prob, initialize_integrator, initialize_save,
        save_start, save_idxs, ts, timeseries, ks, rate_prototype, ks_prototype,
        alg_choice, _tstops_cache, dt
    )
end

function finish_init!(
        integrator, prob, initialize_integrator, initialize_save, save_start,
        save_idxs, ts, timeseries, ks, rate_prototype, ks_prototype,
        alg_choice, _tstops_cache, dt
    )
    t = integrator.t
    W = integrator.W
    _alg = integrator.alg
    isdae = integrator.isdae
    if initialize_integrator
        if isdae || SciMLBase.has_initializeprob(prob.f) ||
                prob isa SciMLBase.ImplicitDiscreteProblem
            SciMLBase.initialize_dae!(integrator)
            !isnothing(integrator.u) && update_uprev!(integrator)
        end

        if save_start
            integrator.saveiter += 1 # Starts at 1 so first save is at 2
            integrator.saveiter_dense += 1
            copyat_or_push!(ts, 1, t)
            # N.B.: integrator.u can be modified by initialized_dae!
            if save_idxs === nothing
                copyat_or_push!(timeseries, 1, integrator.u)
                if isnothing(W)
                    copyat_or_push!(ks, 1, [rate_prototype])
                end
            else
                copyat_or_push!(timeseries, 1, integrator.u[save_idxs], Val{false})
                if isnothing(W)
                    copyat_or_push!(ks, 1, [ks_prototype])
                end
            end
        else
            integrator.saveiter = 0 # Starts at 0 so first save is at 1
            integrator.saveiter_dense = 0
        end

        initialize_callbacks!(integrator, initialize_save)
        initialize!(integrator, integrator.cache)

        if _alg isa OrdinaryDiffEqCompositeAlgorithm
            # in case user mixes adaptive and non-adaptive algorithms
            ensure_behaving_adaptivity!(integrator, integrator.cache)
        end
        if alg_choice !== nothing && save_start
            # Loop to get all of the extra possible saves in callback initialization
            for i in 1:(integrator.saveiter)
                copyat_or_push!(alg_choice, i, integrator.cache.current)
            end
        end
    end

    if !(_tstops_cache isa AbstractArray || _tstops_cache isa Tuple || _tstops_cache isa Number)
        # Match initialize_tstops / reinit_tstops!: drop endpoints so a callable
        # that returns tspan[1] cannot zero dt via the SDE init modify_dt_for_tstops!
        # path (SciML/OrdinaryDiffEq.jl#3165).
        t0, tf = prob.tspan
        tdir = sign(tf - t0)
        tdir_t0 = tdir * t0
        tdir_tf = tdir * tf
        tstops = _tstops_cache(parameter_values(integrator), prob.tspan)
        for tstop in tstops
            tdir_t = tdir * tstop
            if tdir_t0 < tdir_t < tdir_tf
                add_tstop!(integrator, tstop)
            end
        end
    end

    handle_dt!(integrator, dt)

    # Noise process initialization for SDE/RODE integrators
    if !isnothing(integrator.W)
        modify_dt_for_tstops!(integrator)
        integrator.sqdt = integrator.tdir * sqrt(abs(integrator.dt))
        integrator.W.dt = integrator.dt
        !isnothing(integrator.P) && (integrator.P.dt = integrator.dt)
    end

    # Starting-time discontinuity: if `d_discontinuities` names `t0`, advance
    # past it so the first step's RHS evaluations are on the post-discontinuity
    # side of `t`-dependent branches in `f` (e.g. `if t > t0`). The regular
    # `update_fsal!` mechanism only fires at iter > 0, so handle the iter==0
    # case explicitly here. Interior/end discontinuities are handled normally
    # via the tstops heap and `update_fsal!`. Gated on `initialize_integrator`
    # because otherwise the FSAL cache is not yet populated.
    if initialize_integrator
        handle_starting_time_discontinuity!(integrator)
    end

    return integrator
end

"""
    handle_starting_time_discontinuity!(integrator)

If `integrator.opts.d_discontinuities` has an entry at exactly `integrator.t`
(i.e. at `t0`), pop it, shift `t` by one ULP in the `tdir` direction, and
re-evaluate the FSAL cache on the post-discontinuity side. No-op otherwise.
"""
function handle_starting_time_discontinuity!(integrator)
    if has_discontinuity(integrator) &&
            first_discontinuity(integrator) == integrator.tdir * integrator.t
        handle_discontinuities!(integrator)
        shift_past_discontinuity!(integrator)
        get_current_isfsal(integrator.alg, integrator.cache) &&
            reset_fsal!(integrator)
    end
    return nothing
end

function SciMLBase.solve!(integrator::ODEIntegrator)
    if ReactantCore.within_compile()
        solution = _solve_loop!(integrator)
        solution === true || return solution
    else
        _solve_loop_with_callback_cleanup!(integrator) || return integrator.sol
    end
    postamble!(integrator)

    f = integrator.sol.prob.f
    # SDE split problems may store f as a Tuple; unwrap to check for analytic solution
    f = f isa Tuple ? f[1] : f

    if SciMLBase.has_analytic(f)
        SciMLBase.calculate_solution_errors!(
            integrator.sol;
            integrator.opts.timeseries_errors,
            integrator.opts.dense_errors
        )
    end
    if integrator.sol.retcode != ReturnCode.Default
        return integrator.sol
    end
    return integrator.sol = SciMLBase.solution_new_retcode(integrator.sol, ReturnCode.Success)
end

function _finish_init_with_callback_cleanup!(
        integrator, prob, initialize_integrator, initialize_save, save_start,
        save_idxs, ts, timeseries, ks, rate_prototype, ks_prototype,
        alg_choice, _tstops_cache, dt
    )
    try
        return finish_init!(
            integrator, prob, initialize_integrator, initialize_save, save_start,
            save_idxs, ts, timeseries, ks, rate_prototype, ks_prototype,
            alg_choice, _tstops_cache, dt
        )
    catch
        if !integrator.callback_finalization_started
            finalize_callbacks_on_exception!(integrator)
        end
        rethrow()
    end
end

function _solve_loop_with_callback_cleanup!(integrator::ODEIntegrator)
    try
        return _solve_loop!(integrator)
    catch
        if !integrator.callback_finalization_started
            finalize_callbacks_on_exception!(integrator)
        end
        rethrow()
    end
end

function finalize_callbacks_on_exception!(integrator::ODEIntegrator)
    integrator.callback_finalization_started = true
    index = 0
    for callbacks in (
            integrator.opts.callback.continuous_callbacks,
            integrator.opts.callback.discrete_callbacks,
        )
        for callback in callbacks
            index += 1
            index > integrator.callback_initialization_count && return nothing
            try
                callback.finalize(callback, integrator.u, integrator.t, integrator)
            catch err
                @error "Callback finalization failed while handling a solve exception" exception = (err, catch_backtrace())
            end
        end
    end
    return nothing
end

function _solve_loop!(integrator::ODEIntegrator)
    step_completed = true
    while !isempty(integrator.opts.tstops)
        first_tstop = first(integrator.opts.tstops)
        stop = _maybe_traced(false)
        errored = _maybe_traced(false)
        _dealias_traced!(integrator)
        ReactantCore.@trace track_numbers = false while (integrator.tdir * integrator.t < first_tstop) & !stop & !errored
            stop, errored, step_completed = _solve_step!(integrator, step_completed)
            _dealias_traced!(integrator)
        end
        if ReactantCore.within_compile()
            return _traced_finalize_solution(integrator, _traced_retcode(integrator, errored))
        end
        errored && return false
        handle_tstop!(integrator)
    end
    return true
end

# The host's `solve!` returns an existing failure code in every case, and otherwise the code
# of the error check that stopped the loop. The loop does not carry the code, since a traced
# enum cannot be loop-carried; the check is repeated on the unchanged stopped state instead.
function _traced_retcode(integrator, errored)
    _, code = DiffEqBase.staged_check_error(integrator)
    ReactantCore.@trace track_numbers = false if !integrator.accept_step
        integrator.u = integrator.uprev
    end
    DiffEqBase.check_error_failed_retcode(integrator) && return integrator.sol.retcode
    return ifelse(errored, code, ReturnCode.Success)
end

# Compiled solves perform every step, so `step_completed` stays a host `Bool` there.
function _solve_step!(integrator, step_completed)
    # Downstream packages specialize the one-argument `loopheader!`, `loopfooter!`
    # and `_loopfooter!`, so only a clock-only advance passes `step_completed`.
    if step_completed
        loopheader!(integrator)
    else
        loopheader!(integrator, false)
    end
    if !ReactantCore.within_compile()
        if integrator.do_error_check && check_error!(integrator) != ReturnCode.Success
            return true, true, step_completed
        end
        clear_singular_stepfail!(integrator)
        step_completed = if integrator.next_step_tstop
            handle_tstop_step!(integrator)
        else
            perform_step!(integrator, integrator.cache)
            true
        end
        should_exit = integrator.next_step_tstop
        if step_completed
            loopfooter!(integrator)
        else
            _loopfooter!(integrator, false)
        end
        return isempty(integrator.opts.tstops) || should_exit, false, step_completed
    end
    return _traced_solve_step!(integrator)
end

function _traced_solve_step!(integrator)
    failed = _maybe_traced(false)
    if integrator.do_error_check
        failed, _ = DiffEqBase.staged_check_error(integrator)
    end
    ReactantCore.@trace track_numbers = false if !failed & integrator.next_step_tstop
        handle_tstop_step!(integrator)
    elseif !failed
        perform_step!(integrator, integrator.cache)
    end
    ReactantCore.@trace track_numbers = false if !failed
        loopfooter!(integrator)
    end
    should_exit = integrator.next_step_tstop
    return (isempty(integrator.opts.tstops) | (should_exit & integrator.accept_step) | failed),
        failed, true
end

# Helpers

function handle_dt!(integrator)
    # 1-arg form is used by DelayDiffEq; ODE init uses the 2-arg form below.
    # During Reactant compilation, skip the traced `iszero(dt)` gate and only apply
    # the host-side tdir sign fix (auto-dt reset is handled by the 2-arg ODE path).
    if ReactantCore.within_compile()
        if integrator.opts.adaptive && integrator.tdir < 0
            integrator.dt = abs(integrator.dt) * integrator.tdir
        end
        return nothing
    end
    if iszero(integrator.dt) && integrator.opts.adaptive
        auto_dt_reset!(integrator)
        if sign(integrator.dt) != integrator.tdir && !iszero(integrator.dt) &&
                !isnan(integrator.dt)
            error("Automatic dt setting has the wrong sign. Exiting. Please report this error.")
        end
        if isnan(integrator.dt)
            @SciMLMessage(
                "Automatic dt set the starting dt as NaN, causing instability. Exiting.",
                integrator.opts.verbose, :dt_NaN
            )
        end
    elseif integrator.opts.adaptive && integrator.tdir < 0
        integrator.dt = abs(integrator.dt) * integrator.tdir
    end
    return nothing
end
function handle_dt!(integrator, dt)
    # Always run auto_dt_reset! and the tdir sign fix; only skip host diagnostics during
    # Reactant compilation (traced comparisons cannot drive ordinary `if`).
    if isnothing(dt) && integrator.opts.adaptive &&
            (ReactantCore.within_compile() || iszero(integrator.dt))
        auto_dt_reset!(integrator)
        if !ReactantCore.within_compile()
            if sign(integrator.dt) != integrator.tdir && !iszero(integrator.dt) &&
                    !isnan(integrator.dt)
                error("Automatic dt setting has the wrong sign. Exiting. Please report this error.")
            end
            if isnan(integrator.dt)
                @SciMLMessage(
                    "Automatic dt set the starting dt as NaN, causing instability. Exiting.",
                    integrator.opts.verbose, :dt_NaN
                )
            end
        end
    elseif integrator.opts.adaptive && integrator.tdir < 0
        integrator.dt = abs(integrator.dt) * integrator.tdir
    end
    return nothing
end

"""
    initialize_tstops(::Type{T}, tstops, d_discontinuities, tspan) -> BinaryHeap{T}

Build the internal directional time-stop queue for a solver integrator.

# Arguments

- `T::Type`: Element type of the queue.
- `tstops`: Iterable of requested stopping times.
- `d_discontinuities`: Iterable of derivative-discontinuity times.
- `tspan::Tuple`: Integration start and end times.

# Returns

- `BinaryHeap{T}`: Directional times strictly inside `tspan`, followed by the final time.

# Rules

- Times are stored multiplied by the integration direction, so `pop!` visits the next
  physical time for both forward and reverse integrations.
- Entries at or outside the initial and final bounds are discarded; the final bound is
  inserted exactly once.
- Solver authors implementing a custom `init` path must use this helper so `tstops`
  and derivative discontinuities preserve the standard ordering semantics.

!!! warning "Developer API, not user API"
    Application code should pass `tstops` and `d_discontinuities` to `solve` or
    `init`; it must not construct this queue directly.

# Example
```julia
tstops_internal = initialize_tstops(Float64, (0.25, 0.75), (), (0.0, 1.0))
```
"""
@inline function initialize_tstops(::Type{T}, tstops, d_discontinuities, tspan) where {T}
    tstops_internal = BinaryHeap{T}(FasterForward())

    t0, tf = tspan
    tdir = sign(tf - t0)
    tdir_t0 = tdir * t0
    tdir_tf = tdir * tf

    for t in tstops
        tdir_t = tdir * t
        tdir_t0 < tdir_t < tdir_tf && push!(tstops_internal, tdir_t)
    end
    for t in d_discontinuities
        tdir_t = tdir * t
        tdir_t0 < tdir_t < tdir_tf && push!(tstops_internal, tdir_t)
    end
    push!(tstops_internal, tdir_tf)

    return tstops_internal
end

function reinit_tstops!(
        ::Type{T}, tstops_internal, tstops, d_discontinuities, tspan; p = nothing
    ) where {T}
    empty!(tstops_internal)

    # Evaluate callable tstops
    _tstops = if tstops isa AbstractArray || tstops isa Tuple || tstops isa Number
        tstops
    elseif p !== nothing
        tstops(p, tspan)
    else
        ()
    end

    t0, tf = tspan
    tdir = sign(tf - t0)
    tdir_t0 = tdir * t0
    tdir_tf = tdir * tf

    for t in _tstops
        tdir_t = tdir * t
        tdir_t0 < tdir_t < tdir_tf && push!(tstops_internal, tdir_t)
    end
    for t in d_discontinuities
        tdir_t = tdir * t
        tdir_t0 < tdir_t < tdir_tf && push!(tstops_internal, tdir_t)
    end
    return push!(tstops_internal, tdir_tf)
end

"""
    initialize_saveat(::Type{T}, saveat, tspan) -> BinaryHeap{T}

Build the internal directional queue of output times for a solver integrator.

# Arguments

- `T::Type`: Element type of the queue.
- `saveat`: A positive output interval or iterable of requested output times.
- `tspan::Tuple`: Integration start and end times.

# Returns

- `BinaryHeap{T}`: Directional output times accepted by the standard `saveat` rules.

# Rules

- A scalar `saveat` is treated as a positive interval in the integration direction.
- An iterable `saveat` contributes only times strictly after the initial bound and at or
  before the final bound.
- Solver authors implementing a custom `init` path must use this helper to preserve
  forward and reverse integration semantics.

!!! warning "Developer API, not user API"
    Application code should set the `saveat` keyword on `solve` or `init`.

# Example
```julia
saveat_internal = initialize_saveat(Float64, 0.1, (0.0, 1.0))
```
"""
function initialize_saveat(::Type{T}, saveat, tspan) where {T}
    saveat_internal = BinaryHeap{T}(FasterForward())

    t0, tf = tspan
    tdir = sign(tf - t0)
    tdir_t0 = tdir * t0
    tdir_tf = tdir * tf

    if saveat isa Number
        directional_saveat = tdir * abs(saveat)
        for t in (t0 + directional_saveat):directional_saveat:tf
            push!(saveat_internal, tdir * t)
        end
    elseif !isempty(saveat)
        for t in saveat
            tdir_t = tdir * t
            tdir_t0 < tdir_t ≤ tdir_tf && push!(saveat_internal, tdir_t)
        end
    end

    return saveat_internal
end

function reinit_saveat!(::Type{T}, saveat_internal, saveat, tspan) where {T}
    empty!(saveat_internal)

    t0, tf = tspan
    tdir = sign(tf - t0)
    tdir_t0 = tdir * t0
    tdir_tf = tdir * tf

    return if saveat isa Number
        directional_saveat = tdir * abs(saveat)
        for t in (t0 + directional_saveat):directional_saveat:tf
            push!(saveat_internal, tdir * t)
        end
    elseif !isempty(saveat)
        for t in saveat
            tdir_t = tdir * t
            tdir_t0 < tdir_t ≤ tdir_tf && push!(saveat_internal, tdir_t)
        end
    end
end

"""
    initialize_d_discontinuities(::Type{T}, d_discontinuities, tspan) -> BinaryHeap{T}

Build the internal directional queue of derivative-discontinuity times.

# Arguments

- `T::Type`: Element type of the queue.
- `d_discontinuities`: Iterable of derivative-discontinuity times.
- `tspan::Tuple`: Integration start and end times; its direction determines queue order.

# Returns

- `BinaryHeap{T}`: Requested discontinuities at or after the initial time in the
  integration direction, stored directionally.

# Rules

- Entries before the initial time in the integration direction are discarded. Entries
  at the initial time and beyond the final time are retained.
- Solver authors use this queue only when their initialization path supports the
  `d_discontinuities` solve keyword.

!!! warning "Developer API, not user API"
    Application code should supply `d_discontinuities` to `solve` or `init`.

# Example
```julia
discontinuities = initialize_d_discontinuities(Float64, (0.5,), (0.0, 1.0))
```
"""
function initialize_d_discontinuities(::Type{T}, d_discontinuities, tspan) where {T}
    d_discontinuities_internal = BinaryHeap{T}(FasterForward())
    sizehint!(d_discontinuities_internal, length(d_discontinuities))
    reinit_d_discontinuities!(T, d_discontinuities_internal, d_discontinuities, tspan)
    return d_discontinuities_internal
end

function reinit_d_discontinuities!(::Type{T}, d_discontinuities_internal, d_discontinuities, tspan) where {T}
    empty!(d_discontinuities_internal)

    t0, tf = tspan
    tdir = sign(tf - t0)
    tdir_t0 = tdir * t0

    for t in d_discontinuities
        tdir_t = tdir * t
        tdir_t0 ≤ tdir_t && push!(d_discontinuities_internal, tdir_t)
    end
    return
end

function initialize_callbacks!(integrator, initialize_save = true)
    t = integrator.t
    u = integrator.u
    callbacks = integrator.opts.callback
    integrator.derivative_discontinuity = true

    integrator.callback_initialization_count = 0
    integrator.callback_finalization_started = false
    derivative_discontinuity = initialize_callbacks_tracked!(
        integrator, u, t, false, callbacks.continuous_callbacks
    )
    derivative_discontinuity = initialize_callbacks_tracked!(
        integrator, u, t, derivative_discontinuity, callbacks.discrete_callbacks
    )

    # if the user modifies u, we need to fix previous values before initializing
    # FSAL in order for the starting derivatives to be correct
    if derivative_discontinuity
        if isinplace(integrator.sol.prob)
            recursivecopy!(integrator.uprev, integrator.u)
        else
            integrator.uprev = integrator.u
        end

        if alg_extrapolates(integrator.alg)
            if isinplace(integrator.sol.prob)
                recursivecopy!(integrator.uprev2, integrator.uprev)
            else
                integrator.uprev2 = integrator.uprev
            end
        end

        if initialize_save &&
                (
                any((c) -> c.save_positions[2]::Bool, callbacks.discrete_callbacks) ||
                    any((c) -> c.save_positions[2]::Bool, callbacks.continuous_callbacks)
            )
            savevalues!(integrator, true)
        end
    end

    # reset this as it is now handled so the integrators should proceed as normal
    integrator.derivative_discontinuity = false

    return save_initial_discretes!(integrator, initialize_save)
end

# A collection may accept more indices than it returns from eachindex.
# In particular a named tuple has both field names and positional indices.
has_clock_partition(collection, idx) = idx in eachindex(collection)
has_clock_partition(collection::NamedTuple, idx) = idx isa Union{Int, Symbol} && haskey(collection, idx)
has_clock_partition(collection::AbstractArray, idx) = idx isa Union{Integer, CartesianIndex} && checkbounds(Bool, collection, idx)

# The callback set survives reinit!, but its clock partitions may be inactive
# on the new span. Check before projecting a saved subsystem, including saves
# from events and finalizers.
function save_callback_partitions!(integ, partitions, skip_duplicates; phase = :event)
    isempty(partitions) && return
    sol = SciMLBase.get_sol(integ)
    hasfield(typeof(sol), :discretes) && sol.discretes !== nothing || return
    for idx in partitions
        has_clock_partition(parent(sol.discretes), idx) || continue
        can_save_discrete(sol.discretes[idx], integ, phase) || continue
        SciMLBase.save_discretes!(integ, idx; skip_duplicates)
    end
    return nothing
end

function SciMLBase.save_discretes!(
        integ::ODEIntegrator, cb::Union{ContinuousCallback, SciMLBase.DiscreteCallback};
        skip_duplicates = false
    )
    return save_callback_partitions!(integ, cb.saved_clock_partitions, skip_duplicates)
end

function SciMLBase.save_discretes!(
        integ::ODEIntegrator, cb::VectorContinuousCallback, i; skip_duplicates = false
    )
    isempty(cb.saved_clock_partitions) && return
    return save_callback_partitions!(integ, cb.saved_clock_partitions[i], skip_duplicates)
end

function can_save_discrete(partition, integ, phase)
    times = current_time(partition)
    times isa AbstractRange || return true
    # SciMLBase validates explicit event saves on an active schedule, including
    # duplicate suppression and rounding. An empty schedule has no active tick.
    phase === :event && return !isempty(times)
    i = length(state_values(partition)) + 1
    i <= length(times) || return false
    tick = times[i]
    # Automatic boundary saves must leave a future tick for the event.
    t = integ.t
    tick ≈ t || return false
    scheduled = t isa AbstractFloat ? oftype(t, tick) : tick
    (integ.tdir > 0 ? scheduled <= t : scheduled >= t) && return true
    # A decimal start can round one representable time short of the first
    # tick. Only initialization may publish it, and only if a stop (including
    # the end time) does not already own it. At coarse precision a single
    # representable step can span half a clock period or more.
    phase === :initialize && i == 1 && t isa AbstractFloat || return false
    scheduled == nextfloat(t, Int(integ.tdir)) || return false
    2 * abs(scheduled - t) < abs(step(times)) || return false
    return isempty(integ.opts.tstops) || first(integ.opts.tstops) != integ.tdir * scheduled
end

# Apply the boundary rule at the two automatic save sites. Explicit event
# saves can also request duplicate suppression, including vector events.
const ClockCallback = Union{ContinuousCallback, VectorContinuousCallback, SciMLBase.DiscreteCallback}

function save_boundary_discretes!(integ, cb, skip_duplicates, phase)
    if cb isa VectorContinuousCallback
        for partitions in cb.saved_clock_partitions
            save_callback_partitions!(integ, partitions, true; phase)
        end
        return nothing
    end
    return save_callback_partitions!(integ, cb.saved_clock_partitions, skip_duplicates; phase)
end

function SciMLBase.save_discretes_if_enabled!(integ::ODEIntegrator, cb::ClockCallback; skip_duplicates = false)
    cb.save_positions[2] && cb.initialize_save_discretes || return
    return save_boundary_discretes!(integ, cb, skip_duplicates, :initialize)
end

function SciMLBase.save_final_discretes!(integ::ODEIntegrator, cb::ClockCallback)
    cb.finalize === _DEFAULT_CALLBACK_HOOKS.finalize && return
    cb.save_positions[2] || return
    return save_boundary_discretes!(integ, cb, true, :finalize)
end

function save_initial_discretes!(integrator, initialize_save)
    initialize_save || return
    isdefined(integrator.opts, :save_discretes) && !integrator.opts.save_discretes && return
    return SciMLBase.save_discretes_if_enabled!(integrator, integrator.opts.callback; skip_duplicates = true)
end

function initialize_callbacks_tracked!(integrator, u, t, modified, callbacks::Tuple)
    callback = first(callbacks)
    # Arm cleanup before entry: an initializer can acquire a resource and then throw.
    integrator.callback_initialization_count += 1
    callback.initialize(callback, u, t, integrator)
    return initialize_callbacks_tracked!(
        integrator, u, t, modified || integrator.derivative_discontinuity, Base.tail(callbacks)
    )
end

initialize_callbacks_tracked!(integrator, u, t, modified, ::Tuple{}) = modified

function initialize_callbacks_tracked!(integrator, u, t, modified, callbacks::AbstractVector)
    for callback in callbacks
        integrator.callback_initialization_count += 1
        callback.initialize(callback, u, t, integrator)
        modified |= integrator.derivative_discontinuity
    end
    return modified
end
