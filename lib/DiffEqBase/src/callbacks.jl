"""
    initialize!(cb::CallbackSet, u, t, integrator::DEIntegrator)

Recursively apply `initialize!` and return whether any modified u
"""
function initialize!(cb::CallbackSet, u, t, integrator::DEIntegrator)
    return initialize!(
        u, t, integrator, false, cb.continuous_callbacks...,
        cb.discrete_callbacks...
    )
end

function initialize!(
        cb::CallbackSet{<:AbstractVector, <:AbstractVector},
        u, t, integrator::DEIntegrator
    )
    any_modified = false
    for callbacks in (cb.continuous_callbacks, cb.discrete_callbacks)
        for callback in callbacks
            callback.initialize(callback, u, t, integrator)
            any_modified |= integrator.derivative_discontinuity
        end
    end
    return any_modified
end
initialize!(cb::CallbackSet{Tuple{}, Tuple{}}, u, t, integrator::DEIntegrator) = false
function initialize!(
        u, t, integrator::DEIntegrator, any_modified::Bool,
        c::DECallback, cs::DECallback...
    )
    c.initialize(c, u, t, integrator)
    return initialize!(u, t, integrator, any_modified || integrator.derivative_discontinuity, cs...)
end
function initialize!(
        u, t, integrator::DEIntegrator, any_modified::Bool,
        c::DECallback
    )
    c.initialize(c, u, t, integrator)
    return any_modified || integrator.derivative_discontinuity
end

"""
    finalize!(cb::CallbackSet, u, t, integrator::DEIntegrator)

Recursively apply `finalize!` and return whether any modified u
"""
function finalize!(cb::CallbackSet, u, t, integrator::DEIntegrator)
    return finalize!(u, t, integrator, false, cb.continuous_callbacks..., cb.discrete_callbacks...)
end

function finalize!(
        cb::CallbackSet{<:AbstractVector, <:AbstractVector},
        u, t, integrator::DEIntegrator
    )
    any_modified = false
    for callbacks in (cb.continuous_callbacks, cb.discrete_callbacks)
        for callback in callbacks
            callback.finalize(callback, u, t, integrator)
            any_modified |= integrator.derivative_discontinuity
        end
    end
    return any_modified
end
finalize!(cb::CallbackSet{Tuple{}, Tuple{}}, u, t, integrator::DEIntegrator) = false
function finalize!(
        u, t, integrator::DEIntegrator, any_modified::Bool,
        c::DECallback, cs::DECallback...
    )
    c.finalize(c, u, t, integrator)
    return finalize!(u, t, integrator, any_modified || integrator.derivative_discontinuity, cs...)
end
function finalize!(
        u, t, integrator::DEIntegrator, any_modified::Bool,
        c::DECallback
    )
    c.finalize(c, u, t, integrator)
    return any_modified || integrator.derivative_discontinuity
end

# Helpers
function Base.isempty(cb::CallbackSet)
    return isempty(cb.continuous_callbacks) && isempty(cb.discrete_callbacks)
end
Base.isempty(cb::AbstractContinuousCallback) = false
Base.isempty(cb::AbstractDiscreteCallback) = false

has_continuous_callback(cb::DiscreteCallback) = false
has_continuous_callback(cb::ContinuousCallback) = true
has_continuous_callback(cb::VectorContinuousCallback) = true
has_continuous_callback(cb::CallbackSet) = !isempty(cb.continuous_callbacks)
has_continuous_callback(cb::Nothing) = false

_erase_callback_types(cb::CallbackSet{Vector{Any}, Vector{Any}}) = cb
function _erase_callback_types(callback)
    Base.@nospecialize callback
    callbacks = callback isa CallbackSet ? callback : CallbackSet(callback)
    return CallbackSet(
        collect(Any, callbacks.continuous_callbacks),
        collect(Any, callbacks.discrete_callbacks)
    )
end

function _merge_erased_callbacks(
        pcb::CallbackSet{Vector{Any}, Vector{Any}},
        callback
    )
    Base.@nospecialize callback
    erased = _erase_callback_types(callback)
    return CallbackSet(
        vcat(pcb.continuous_callbacks, erased.continuous_callbacks),
        vcat(pcb.discrete_callbacks, erased.discrete_callbacks)
    )
end

rightfloat(t, tdir) = isone(tdir) ? nextfloat(t) : prevfloat(t)

# Callback handling

function get_tmp(integrator::DEIntegrator, callback)
    _tmp = get_tmp_cache(integrator)
    _tmp === nothing && return nothing
    _cache = first(_tmp)
    if callback.idxs === nothing
        tmp = _cache
    elseif !(callback.idxs isa Number)
        tmp = @view _cache[callback.idxs]
    else
        tmp = nothing
    end
    return tmp
end

"""
    get_condition(integrator, callback, abst)

Evaluate a continuous `callback`'s condition function for `integrator` at the absolute time
`abst`, interpolating the state when `abst != integrator.t` and respecting the callback's
`idxs`/cache so the evaluation is allocation-free where possible. Used by the rootfinding
that locates continuous-callback event times.
"""
function get_condition(integrator::DEIntegrator, callback, abst)
    tmp = _callback_state(integrator, callback, abst)
    integrator.sol.stats.ncondition += 1
    if callback isa VectorContinuousCallback
        callback.condition(
            @view(integrator.callback_cache.tmp_condition[1:(callback.len)]),
            tmp, abst, integrator
        )
        return @view(integrator.callback_cache.tmp_condition[1:(callback.len)])
    else
        return callback.condition(tmp, abst, integrator)
    end
end

"""
    _callback_state(integrator, callback, abst)

Return the state that `callback`'s condition receives at the absolute time `abst`:
`integrator.u` or `integrator.uprev` at the step ends, otherwise the interpolated state,
restricted to `callback.idxs`.
"""
@inline function _callback_state(integrator::DEIntegrator, callback, abst)
    tmp = get_tmp(integrator, callback)
    ismutable = !(tmp === nothing)
    if abst == integrator.t
        if callback.idxs === nothing
            tmp = integrator.u
        elseif callback.idxs isa Number
            tmp = integrator.u[callback.idxs]
        else
            tmp = @view integrator.u[callback.idxs]
        end
    elseif abst == integrator.tprev
        if callback.idxs === nothing
            tmp = integrator.uprev
        elseif callback.idxs isa Number
            tmp = integrator.uprev[callback.idxs]
        else
            tmp = @view integrator.uprev[callback.idxs]
        end
    else
        if ismutable
            if callback.idxs === nothing
                integrator(tmp, abst, Val{0})
            else
                integrator(tmp, abst, Val{0}, idxs = callback.idxs)
            end
        else
            if callback.idxs === nothing
                tmp = integrator(abst, Val{0})
            else
                tmp = integrator(abst, Val{0}, idxs = callback.idxs)
            end
        end
        # ismutable && !(callback.idxs isa Number) ? integrator(tmp,abst,Val{0},idxs=callback.idxs) :
        #                                                 tmp = integrator(abst,Val{0},idxs=callback.idxs)
    end
    return tmp
end

# `sign_at_zero` hook support. Each helper reads the hook from `callback`, in the same way that
# `apply_callback!` reads `callback.affect!`. The type of the field is a type parameter of the
# callback, so `hook === nothing` is known at compile time, and the hook code compiles away for
# a callback without a hook. Do not pass the hook to a helper as a separate argument:
# Julia does not specialize a method on a function argument that the method only passes on, and
# each hook call is then a dynamic dispatch.

# Read the field this way so that a SciMLBase without the field keeps working.
@inline function _sign_at_zero(callback)
    return hasfield(typeof(callback), :sign_at_zero) ? callback.sign_at_zero : nothing
end

function _call_sign_hook(integrator, callback, abst, idx...)
    return _sign_from_hook(_callback_state(integrator, callback, abst), integrator, callback, abst, idx...)
end

# The only function that calls the hook. `state` is what `_callback_state` returns at `abst`, so
# that a `VectorContinuousCallback` can compute it once for all its entries.
function _sign_from_hook(state, integrator, callback, abst, idx...)
    hook = _sign_at_zero(callback)
    return sign(hook(state, abst, integrator, idx...))
end

# The zero band: at the sample points of event detection (the step ends and the
# interpolation points), the hook gives the sign of every condition value within
# `callback.abstol` of zero, not only of an exact zero. The root search does not use it.
@inline _in_zero_band(callback, c) = abs(c) <= callback.abstol

"""
    _sign_at(integrator, callback, abst, c[, idx])

Return the sign of the condition value `c` that was evaluated at `abst`. With a
`sign_at_zero` hook, a `c` within `callback.abstol` of zero takes the sign that the hook
returns, unless the hook returns `0`.
"""
@inline function _sign_at(integrator, callback, abst, c, idx...)
    (_sign_at_zero(callback) === nothing || !_in_zero_band(callback, c)) && return sign(c)
    return _hook_sign(integrator, callback, abst, c, idx...)
end
# Out of line, so that the inlined `_sign_at` is only the band test in the common case
@noinline function _hook_sign(integrator, callback, abst, c, idx...)
    s = _call_sign_hook(integrator, callback, abst, idx...)
    return iszero(s) ? sign(c) : oftype(sign(c), s)
end

"""
    _signs_at_zero!(signs, conditions, integrator, callback, abst)

For a `VectorContinuousCallback`, give each entry of `conditions` within `callback.abstol` of
zero the sign that the hook returns (unless it is `0`), in `signs`. Return `true` if the
callback has a hook and an entry of `conditions` is in that band (only then can `signs` differ
from `sign.(conditions)`).
"""
function _signs_at_zero!(signs, conditions, integrator, callback, abst)
    _sign_at_zero(callback) === nothing && return false
    first_zero = 0
    for idx in 1:(callback.len)
        if _in_zero_band(callback, ArrayInterface.allowed_getindex(conditions, idx))
            first_zero = idx
            break
        end
    end
    first_zero == 0 && return false
    # One state for all the entries
    state = _callback_state(integrator, callback, abst)
    for idx in first_zero:(callback.len)
        c = ArrayInterface.allowed_getindex(conditions, idx)
        _in_zero_band(callback, c) || continue
        s = _sign_from_hook(state, integrator, callback, abst, idx)
        iszero(s) || ArrayInterface.allowed_setindex!(signs, oftype(sign(c), s), idx)
    end
    return true
end

"""
    _post_event_sign(integrator, callback, in_band[, idx])

In the step after `callback` fired, with the condition at `tprev` still near the event
residual (`in_band`, the case where `nudge_tprev` nudges), return the sign that the hook gives
at `tprev`. Return `nothing` if there is no hook, if not `in_band`, or if the hook returns `0`;
the caller then uses the nudge.
"""
function _post_event_sign(integrator, callback, in_band, idx...)
    (_sign_at_zero(callback) === nothing || !in_band) && return nothing
    s = _call_sign_hook(integrator, callback, integrator.tprev, idx...)
    return iszero(s) ? nothing : s
end

"""
    _post_event_signs!(signs, fired, integrator, callback, in_band)

The vector form of [`_post_event_sign`](@ref): for each entry that fired in the previous step
(`fired`), write the sign that the hook gives at `tprev` into `signs`, unless it is `0`.
"""
function _post_event_signs!(signs, fired, integrator, callback, in_band)
    (_sign_at_zero(callback) === nothing || !in_band) && return nothing
    # One state for all the entries
    state = _callback_state(integrator, callback, integrator.tprev)
    for idx in 1:(callback.len)
        fired[idx] || continue
        s = _sign_from_hook(state, integrator, callback, integrator.tprev, idx)
        iszero(s) || ArrayInterface.allowed_setindex!(signs, s, idx)
    end
    return nothing
end

"""
    _root_value(integrator, callback, abst, c, start_t, start_sign[, idx])

Return the value that the root finder gets for the condition value `c` at `abst`. With a
hook, the value at the bracket start `start_t` has the sign `start_sign` (for a
`VectorContinuousCallback`, the vector of signs, read at `idx`), and an exactly-zero value
elsewhere has the sign that the hook returns, both as `±floatmin`. The root is then the time
where the condition leaves the side that the hook gave, not the bracket start. The zero band
of `_sign_at` does not apply here: a value near zero keeps its own sign, so that the root is
where the condition crosses zero. Without a hook, return `c`.
"""
function _root_value(integrator, callback, abst, c, start_t, start_sign, idx...)
    _sign_at_zero(callback) === nothing && return c
    s = if abst == start_t
        _start_sign(start_sign, idx...)
    else
        iszero(c) ? _hook_sign(integrator, callback, abst, c, idx...) : sign(c)
    end
    sign(c) == s && return c
    return oftype(c, s * floatmin(typeof(value(c))))
end

_start_sign(s::Number) = s
_start_sign(signs, idx) = ArrayInterface.allowed_getindex(signs, idx)

"""
    _hook_in_band(integrator, callback, c)

Return whether `c` is near the previous event's residual (see [`nudge_tprev`](@ref)), for a
callback with a hook. Without a hook, return `false` with no work.
"""
@inline function _hook_in_band(integrator, callback, c)
    return _sign_at_zero(callback) !== nothing && _near_last_event(integrator, callback, c)
end

_near_last_event(integrator, callback, c) =
    abs(c - integrator.last_event_error) <= callback.abstol

# Use a generated function for type stability even when many callbacks are given
"""
    find_first_continuous_callback(integrator, callbacks...)
    find_first_continuous_callback(integrator, callbacks::AbstractVector, concrete::Val = Val(false))

Scan the given continuous `callbacks` and return the bookkeeping for the one whose event
fires earliest in the current step: the event time, crossing sign, whether an event occurred,
the (vector-callback) event index, the identified callback index, and the number of callbacks.
A generated method keeps the result type-stable for an arbitrary number of callbacks.

For an `AbstractVector`, `Val(false)` preserves the callback's crossing sign and event
index types, including a sign view for vector callbacks, and returns the number of callbacks
in the type of `length(callbacks)`. `Val(true)` returns a concrete
`Tuple{typeof(integrator.t), Int8, Bool, Int, Int, Int}`: scalar crossing signs are
normalized to -1, 0 or 1 (unordered values map to 0), and vector crossing signs are 0.
Vector event directions are stored in `integrator.callback_cache.simultaneous_events`.
"""
@inline function find_first_continuous_callback(
        integrator,
        callbacks::Vararg{
            AbstractContinuousCallback,
            N,
        }
    ) where {N}
    return find_first_continuous_callback(integrator, tuple(callbacks...))
end
@generated function find_first_continuous_callback(
        integrator,
        callbacks::NTuple{
            N,
            AbstractContinuousCallback,
        }
    ) where {N}
    is_vcc = ntuple(i -> callbacks.parameters[i] <: VectorContinuousCallback, N)
    any_vcc = any(is_vcc)

    snapshot_winner(i) = is_vcc[i] ? quote
            copyto!(
                integrator.callback_cache.winning_simultaneous_events,
                integrator.callback_cache.simultaneous_events
            )
        end : :()

    setup = any_vcc ? quote
            cache = integrator.callback_cache
            @. cache.prev_simultaneous_events = !iszero(cache.simultaneous_events)
            fill!(cache.winning_simultaneous_events, Int8(0))
        end : :()

    ex = quote
        $setup
        tmin, upcrossing,
            event_occurred, event_idx, residual = find_callback_time(
            integrator,
            callbacks[1], 1
        )
        identified_idx = 1
        if event_occurred
            $(snapshot_winner(1))
        end
    end
    for i in 2:N
        ex = quote
            $ex
            tmin2, upcrossing2,
                event_occurred2, event_idx2, residual2 = find_callback_time(
                integrator,
                callbacks[$i],
                $i
            )
            if event_occurred2 && (!event_occurred || integrator.tdir * tmin2 < integrator.tdir * tmin)
                tmin = tmin2
                upcrossing = upcrossing2
                event_occurred = true
                event_idx = event_idx2
                identified_idx = $i
                residual = residual2
                $(snapshot_winner(i))
            end
        end
    end
    finalize = any_vcc ? quote
            if event_occurred
                copyto!(
                    integrator.callback_cache.simultaneous_events,
                    integrator.callback_cache.winning_simultaneous_events
                )
        end
        end : :()
    ex = quote
        $ex
        $finalize
        if event_occurred
            integrator.last_event_error = value(residual)
        end
        return tmin, upcrossing, event_occurred, event_idx, identified_idx, $N
    end
    return ex
end


@inline function _crossing_int8(s)
    return s < 0 ? Int8(-1) : s > 0 ? Int8(1) : Int8(0)
end

# A type-erased callback is called through `Base.invokelatest`, so the compiled loop holds
# a plain dynamic dispatch instead of a method instance specialised on `Any` whose
# abstract call edges a later-loaded extension (such as `value(::Dual)`) would invalidate.
function _find_callback_time_erased(integrator, callback, callback_idx, ::Val{C}) where {C}
    tmin, upcrossing, event_occurred, event_idx, residual =
        find_callback_time(integrator, callback, callback_idx)
    if C
        upcrossing = upcrossing isa Number ? _crossing_int8(value(upcrossing)) : Int8(0)
        event_idx = Int(event_idx)
    end
    return (
        convert(typeof(integrator.t), tmin), upcrossing, event_occurred::Bool, event_idx,
        convert(typeof(integrator.last_event_error), value(residual)),
    )
end

function find_first_continuous_callback(
        integrator, callbacks::AbstractVector, concrete::Val{C} = Val(false)
    ) where {C}
    callback_count = length(callbacks)
    callback_count > 0 || throw(ArgumentError("at least one continuous callback is required"))
    tType = typeof(integrator.t)
    errType = typeof(integrator.last_event_error)
    crossingType = C ? Int8 : Any
    indexType = C ? Int : Any

    has_vector_callback = any(callback -> callback isa VectorContinuousCallback, callbacks)
    if has_vector_callback
        cache = integrator.callback_cache
        @. cache.prev_simultaneous_events = !iszero(cache.simultaneous_events)
        fill!(cache.winning_simultaneous_events, Int8(0))
    end

    tmin, upcrossing, event_occurred, event_idx, residual =
        Base.invokelatest(_find_callback_time_erased, integrator, callbacks[1], 1, concrete)::Tuple{tType, crossingType, Bool, indexType, errType}
    identified_idx = 1
    if has_vector_callback && event_occurred && callbacks[1] isa VectorContinuousCallback
        copyto!(
            integrator.callback_cache.winning_simultaneous_events,
            integrator.callback_cache.simultaneous_events
        )
    end

    for callback_idx in 2:callback_count
        callback = callbacks[callback_idx]
        tmin2, upcrossing2, event_occurred2, event_idx2, residual2 =
            Base.invokelatest(_find_callback_time_erased, integrator, callback, callback_idx, concrete)::Tuple{tType, crossingType, Bool, indexType, errType}
        if event_occurred2 &&
                (!event_occurred || integrator.tdir * tmin2 < integrator.tdir * tmin)
            tmin = tmin2
            upcrossing = upcrossing2
            event_occurred = true
            event_idx = event_idx2
            identified_idx = callback_idx
            residual = residual2
            if has_vector_callback && callback isa VectorContinuousCallback
                copyto!(
                    integrator.callback_cache.winning_simultaneous_events,
                    integrator.callback_cache.simultaneous_events
                )
            end
        end
    end

    if has_vector_callback && event_occurred
        copyto!(
            integrator.callback_cache.simultaneous_events,
            integrator.callback_cache.winning_simultaneous_events
        )
    end
    if event_occurred
        integrator.last_event_error = residual
    end
    result = (tmin, upcrossing, event_occurred, event_idx, identified_idx, callback_count)
    C || return result
    return (
        tmin, upcrossing, event_occurred, event_idx, Int(identified_idx), Int(callback_count),
    )::Tuple{tType, Int8, Bool, Int, Int, Int}
end

"""
    find_callback_time(integrator, callback, callback_idx)

Locate, within the current step, the time at which a single continuous `callback`'s event
occurs. Returns the event time together with the crossing sign, whether an event occurred,
and the relevant event indices; for a `VectorContinuousCallback` it also records the
per-component event mask. The event time is found by rootfinding on the callback condition.
"""
@inline function find_callback_time(
        integrator, callback::VectorContinuousCallback,
        callback_idx
    )
    if callback.interp_points != 0
        addsteps!(integrator)
    end

    # Compute previous sign
    bottom_sign = @view(integrator.callback_cache.prev_sign[1:(callback.len)])
    bottom_t = integrator.tprev
    bottom_condition = get_condition(integrator, callback, integrator.tprev)
    @. bottom_sign = sign(bottom_condition)
    _signs_at_zero!(bottom_sign, bottom_condition, integrator, callback, bottom_t)
    in_band = false

    prev_simultaneous_events = integrator.callback_cache.prev_simultaneous_events
    (; simultaneous_events) = integrator.callback_cache
    # `prev_simultaneous_events` is populated once per step by `find_first_continuous_callback`
    # from the prior step's winning mask, before any `find_callback_time` runs. It is only
    # read here under the `event_last_time == callback_idx` guard, so its content matters
    # only for the callback that actually fired last step (= the prior winner). The shared
    # `simultaneous_events` buffer, however, must be zeroed per-call: each VCC writes a
    # candidate mask, and the generated body of `find_first_continuous_callback` snapshots
    # it into `winning_simultaneous_events` when the new tmin winner is identified.
    simultaneous_events .= Int8(0)

    if integrator.event_last_time == callback_idx
        # If there was a previous event, nudge tprev on the right
        # side of the root (if necessary) to avoid repeat detection

        if callback.interp_points == 0
            addsteps!(integrator)
        end

        # Find the condition value closest to zero across all triggered events
        min_condition_val = zero(eltype(bottom_condition))
        min_abs_condition = typemax(eltype(bottom_condition))
        for idx in 1:callback.len
            if prev_simultaneous_events[idx]
                cond_val = ArrayInterface.allowed_getindex(bottom_condition, idx)
                if abs(cond_val) < min_abs_condition
                    min_abs_condition = abs(cond_val)
                    min_condition_val = cond_val
                end
            end
        end

        # Evaluate condition slightly in future
        nudged_t = nudge_tprev(integrator, callback, min_condition_val)
        tmp_condition = get_condition(integrator, callback, nudged_t)

        for idx in 1:callback.len
            if prev_simultaneous_events[idx]
                ArrayInterface.allowed_setindex!(
                    bottom_sign,
                    _sign_at(
                        integrator, callback, nudged_t,
                        ArrayInterface.allowed_getindex(tmp_condition, idx), idx
                    ), idx
                )
            end
        end
        # Near the previous event's root, a `sign_at_zero` hook gives the sign in place of the nudge
        in_band = _hook_in_band(integrator, callback, min_condition_val)
        _post_event_signs!(bottom_sign, prev_simultaneous_events, integrator, callback, in_band)
    else
        nudged_t = bottom_t
    end

    # Check if an event occurred
    event_occurred, event_idx, top_t, top_sign =
        check_event_occurrence(integrator, callback, bottom_sign)

    # Find callback time if occurrence
    if !event_occurred
        callback_t = integrator.t
        min_event_idx = 1
        residual = zero(eltype(bottom_condition))
    elseif isdiscrete(integrator.alg) || callback.rootfind == SciMLBase.NoRootFind
        callback_t = top_t
        min_event_idx = -1
        for i in 1:length(event_idx)
            if ArrayInterface.allowed_getindex(event_idx, i) == 1
                if min_event_idx < 0
                    min_event_idx = i
                end
                simultaneous_events[i] = -_crossing_int8(value(ArrayInterface.allowed_getindex(bottom_sign, i)))
            end
        end
        residual = zero(eltype(bottom_condition))
    else
        callback_t = rightfloat(top_t, integrator.tdir)
        min_event_idx = -1
        dropped_repeat = false
        for idx in 1:length(event_idx)
            if ArrayInterface.allowed_getindex(event_idx, idx) != 0
                fired_last = integrator.event_last_time == callback_idx &&
                    prev_simultaneous_events[idx]
                # `true` if the hook gave this event's sign in place of the nudge
                band_hooked = fired_last &&
                    _post_event_sign(integrator, callback, in_band, idx) !== nothing
                start_t = fired_last && !band_hooked ? nudged_t : bottom_t
                function cond_func(abst)
                    return ArrayInterface.allowed_getindex(
                        get_condition(
                            integrator,
                            callback,
                            abst
                        ), idx
                    )
                end
                function zero_func(abst, p = nothing)
                    return _root_value(
                        integrator, callback, abst, cond_func(abst), start_t,
                        bottom_sign, idx
                    )
                end
                if iszero(ArrayInterface.allowed_getindex(top_sign, idx))
                    cbi_t = top_t
                else
                    cbi_t = find_root(zero_func, (start_t, top_t), callback.rootfind; root_verbosity(integrator)...)
                end
                if band_hooked && cbi_t == start_t
                    # The hook put the state on the side it came from before the previous
                    # event, at the same time: the event would repeat with no progress. Drop it.
                    dropped_repeat = true
                    continue
                end
                if integrator.tdir * cbi_t < integrator.tdir * callback_t
                    simultaneous_events .= Int8(0)
                end
                if integrator.tdir * cbi_t <= integrator.tdir * callback_t
                    min_event_idx = idx
                    callback_t = cbi_t
                    residual = cond_func(cbi_t)
                    simultaneous_events[idx] = -_crossing_int8(value(ArrayInterface.allowed_getindex(bottom_sign, idx)))
                end
            end
        end

        if min_event_idx < 0
            dropped_repeat ||
                error("Callback handling failed. Please file an issue with code to reproduce.")
            # Only dropped repeats: no event in this step
            event_occurred = false
            callback_t = integrator.t
            min_event_idx = 1
            residual = zero(eltype(bottom_condition))
            simultaneous_events .= Int8(0)
        end
    end

    # We still pass around the min_event_idx for now because some stuff in OrdinaryDiffEqCore expects it to be an Int
    return callback_t, bottom_sign,
        event_occurred::Bool, min_event_idx::Int, residual
end

@inline function find_callback_time(
        integrator, callback::ContinuousCallback,
        callback_idx
    )
    if callback.interp_points != 0
        addsteps!(integrator)
    end

    # Compute previous sign
    bottom_t = integrator.tprev
    bottom_condition = get_condition(integrator, callback, bottom_t)
    # Near the previous event's root, a `sign_at_zero` hook gives the sign in place of the nudge
    hook_sign = _post_event_sign(
        integrator, callback,
        integrator.event_last_time == callback_idx &&
            _hook_in_band(integrator, callback, bottom_condition)
    )
    if hook_sign === nothing
        if integrator.event_last_time == callback_idx
            # If there was a previous event, nudge tprev on the right
            # side of the root (if necessary) to avoid repeat detection

            if callback.interp_points == 0
                addsteps!(integrator)
            end

            bottom_t = nudge_tprev(integrator, callback, bottom_condition)
            bottom_condition = get_condition(integrator, callback, bottom_t)
        end
        bottom_sign = _sign_at(integrator, callback, bottom_t, bottom_condition)
    else
        bottom_sign = oftype(sign(bottom_condition), hook_sign)
    end

    # Check if an event occurred
    event_occurred, event_idx, top_t, top_sign =
        check_event_occurrence(integrator, callback, bottom_sign)

    if !event_occurred
        callback_t = integrator.t
        residual = zero(bottom_condition)
    elseif isdiscrete(integrator.alg) || callback.rootfind == SciMLBase.NoRootFind || iszero(top_sign)
        callback_t = top_t
        residual = zero(bottom_condition)
    else
        # Find callback time
        cond_func(abst) = get_condition(integrator, callback, abst)
        # Single-assignment copies: the closure would box `bottom_t` and `bottom_sign`,
        # which are assigned more than once above, and allocate on each call
        start_t, start_sign = bottom_t, bottom_sign
        function zero_func(abst, p = nothing)
            return _root_value(
                integrator, callback, abst, cond_func(abst), start_t, start_sign
            )
        end
        callback_t = find_root(zero_func, (bottom_t, top_t), callback.rootfind; root_verbosity(integrator)...)
        residual = cond_func(callback_t)
        if hook_sign !== nothing && callback_t == bottom_t
            # The hook put the state on the side it came from before the previous event, at the
            # same time: the event would repeat with no progress. Drop it.
            event_occurred = false
            callback_t = integrator.t
            residual = zero(bottom_condition)
        end
    end

    return callback_t, bottom_sign, event_occurred, event_idx, residual
end

"""
Return a nudged (if necessary) value of `integrator.tprev` to avoid repeat event detection
- `integrator`
- `callback`: Last occurring callback
- `condition_tprev`: Condition of last occurring callback evaluated at `integrator.tprev`
"""
function nudge_tprev(integrator, callback, condition_tprev)
    # Assume the previous event might affect the condition/root
    if _near_last_event(integrator, callback, condition_tprev)
        # We are still close to the root
        right_t = integrator.tprev + integrator.dt * callback.repeat_nudge
    else
        # We are far away from the root, keep the current sign
        right_t = integrator.tprev
    end
    return right_t
end

"""
Determine if an event occurred in the integration time step
"""
function check_event_occurrence(integrator, callback, bottom_sign)
    top_t = integrator.t
    event_occurred, event_idx, top_sign =
        check_event_occurrence_upto(integrator, callback, bottom_sign, top_t)

    if callback.interp_points != 0 && !isdiscrete(integrator.alg) &&
            any(iszero, event_idx)
        # Use the interpolants for safety checking
        ts = range(
            integrator.tprev,
            stop = integrator.t,
            length = Int64(callback.interp_points)
        )  # Int64: avoid i686 _linspace InexactError
        for i in 2:length(ts)
            top_t = ts[i]
            event_occurred, event_idx, top_sign =
                check_event_occurrence_upto(integrator, callback, bottom_sign, top_t)
            if event_occurred
                break
            end
        end
    end

    return event_occurred, event_idx, top_t, top_sign
end

"""
Determine if an event occurred before `top_t``
"""
function check_event_occurrence_upto(integrator, callback::ContinuousCallback, bottom_sign, top_t)
    top_condition = get_condition(integrator, callback, top_t)
    top_sign = _sign_at(integrator, callback, top_t, top_condition)
    event_occurred = is_event_occurrence(bottom_sign, top_sign, callback.affect!, callback.affect_neg!)
    event_idx = event_occurred ? 1.0 : 0.0
    return event_occurred, event_idx, top_sign
end

function check_event_occurrence_upto(integrator, callback::VectorContinuousCallback, bottom_sign, top_t)
    event_idx = top_condition = @views(integrator.callback_cache.next_condition[1:(callback.len)])
    top_sign = @view(integrator.callback_cache.next_sign[1:(callback.len)])
    copyto!(top_condition, get_condition(integrator, callback, top_t))
    @. top_sign = sign(top_condition)
    if _signs_at_zero!(top_sign, top_condition, integrator, callback, top_t)
        # `findall_events!` reads `top_condition`; give it the signs, which hold the hook's
        # sign where the condition is in the zero band.
        copyto!(top_condition, top_sign)
    end

    # Determine event occurrence
    event_occurred = findall_events!(top_condition, bottom_sign)
    return event_occurred, event_idx, top_sign
end

"""
Find either exact or floating point precision root of `f`.
If the exact root cannot be represented, return closest floating point number depending on `rootfind`

Assumes that:
 - `tup[1] < tup[2]` for a forward integration
 - `tup[1] > tup[2]` for a backward integration
 - The nonlinear solver return left/right roots in the same order as `tup[1]`/`tup[2]`
"""
function find_root(f::F, tup, rootfind::SciMLBase.RootfindOpt; kwargs...) where {F}
    sol = solve(
        IntervalNonlinearProblem{false}(f, tup),
        ModAB(); abstol = 0.0, reltol = 0.0, kwargs...
    )
    if rootfind == SciMLBase.LeftRootFind
        return sol.left
    else
        return sol.right
    end
end

"""
    root_verbosity(integrator)

Keyword arguments giving a callback's root solve the integrator's nonlinear verbosity:
`(; verbose = NonlinearVerbosity(integrator.opts.verbose.nonlinear_verbosity))` when the
integrator's options hold a `DEVerbosity` whose `nonlinear_verbosity` is a preset or a
`NonlinearVerbosity` (passed through as is), otherwise none (the root solver's default).
"""
function root_verbosity(integrator)
    v = _options_verbose(integrator)
    v isa DEVerbosity || return (;)
    nv = _nonlinear_verbosity(v.nonlinear_verbosity)
    return nv === nothing ? (;) : (; verbose = nv)
end
_nonlinear_verbosity(v::NonlinearVerbosity) = v
_nonlinear_verbosity(v::AbstractVerbosityPreset) = NonlinearVerbosity(v)
_nonlinear_verbosity(_) = nothing
_options_verbose(integrator) = hasproperty(integrator, :opts) ? _verbose_field(integrator.opts) : nothing
_verbose_field(opts) = hasproperty(opts, :verbose) ? opts.verbose : nothing

"""
findall_events!(next_sign, prev_sign)

Modifies `next_sign` to be an array of booleans for if there is a sign change
in the interval between prev_sign and next_sign.
Return `true` if any event occurred.
"""
function findall_events!(next_sign, prev_sign)
    map!(is_event_occurrence, next_sign, prev_sign, next_sign)
    return any(isone, next_sign)
end

"""
Return `true` if an event occurred.
"""
function is_event_occurrence(prev_sign::Number, next_sign::Number, affect!::F1, affect_neg!::F2) where {F1, F2}
    return (
        (prev_sign < 0 && affect! !== nothing) ||
            (prev_sign > 0 && affect_neg! !== nothing)
    ) && prev_sign * next_sign <= 0
end

# `VectorContinuousCallback` only has `affect!` (no `affect_neg!`) and
# `apply_callback!` invokes it with the `simultaneous_events` mask, so
# detection only needs to fire on any sign change away from a non-zero
# `prev_sign`.
#
# The `prev_sign != 0` guard is load-bearing: state-machine callbacks
# (conditions of the form `(state == X) * (expr)`) snap other-state
# condition values to exactly 0 the instant the affect changes state.
# Without the guard, `prev_sign * next_sign <= 0` would fire on every
# subsequent step (0 * ±1 = 0 ≤ 0) and the rootfinder would re-fire the
# just-handled callback indefinitely. The 4-argument method already
# excludes `prev_sign == 0` via its direction checks.
function is_event_occurrence(prev_sign::Number, next_sign::Number)
    return prev_sign != 0 && prev_sign * next_sign <= 0
end

"""
    apply_callback!(integrator, callback, cb_time, prev_sign, event_idx)

Apply a continuous callback at the determined event time.

For `ContinuousCallback`, the `affect!` or `affect_neg!` function is called based on the
crossing direction (`prev_sign`):
  - `prev_sign < 0` (upcrossing): `callback.affect!(integrator)` is called
  - `prev_sign > 0` (downcrossing): `callback.affect_neg!(integrator)` is called

For `VectorContinuousCallback`, `callback.affect!` is called once with a length-`callback.len`
view into the `simultaneous_events::Vector{Int8}` buffer from the callback cache:

    callback.affect!(integrator, simultaneous_events)

Each element of `simultaneous_events` encodes both whether the event triggered and
its crossing direction:
  - `0`: event did not trigger
  - `+1`: event triggered via upcrossing (condition went from negative to positive)
  - `-1`: event triggered via downcrossing (condition went from positive to negative)

Multiple events may be nonzero simultaneously when they occur at the same time.
The `affect_neg!` field is not called for `VectorContinuousCallback`; the user's
`affect!` function should handle both crossing directions using the sign information.
"""
function apply_callback!(
        integrator,
        callback::Union{ContinuousCallback, VectorContinuousCallback},
        cb_time, prev_sign, event_idx
    )
    if isadaptive(integrator)
        set_proposed_dt!(
            integrator,
            integrator.tdir * max(
                nextfloat(integrator.opts.dtmin),
                integrator.tdir * callback.dtrelax * integrator.dt
            )
        )
    end

    change_t_via_interpolation!(
        integrator, cb_time, Val{:false}, callback.initializealg
    )

    # handle saveat
    _, savedexactly = savevalues!(integrator)
    saved_in_cb = true

    @inbounds if callback.save_positions[1]
        # if already saved then skip saving
        savedexactly || savevalues!(integrator, true)
    end

    # Assume the affect! introduces a derivative discontinuity unless it says
    # otherwise via derivative_discontinuity!(integrator, false). A `nothing`
    # affect! makes no modification.
    integrator.derivative_discontinuity = true

    if callback isa VectorContinuousCallback
        if callback.affect! === nothing
            integrator.derivative_discontinuity = false
        else
            callback.affect!(
                integrator,
                @view(integrator.callback_cache.simultaneous_events[1:(callback.len)])
            )
        end
    else
        if prev_sign < 0
            if callback.affect! === nothing
                integrator.derivative_discontinuity = false
            else
                callback.affect!(integrator)
            end
        elseif prev_sign > 0
            if callback.affect_neg! === nothing
                integrator.derivative_discontinuity = false
            else
                callback.affect_neg!(integrator)
            end
        end
    end

    if integrator.derivative_discontinuity
        reeval_internals_due_to_modification!(
            integrator, callback_initializealg = callback.initializealg
        )

        @inbounds if callback.save_positions[2]
            savevalues!(integrator, true)
            if !isdefined(integrator.opts, :save_discretes) || integrator.opts.save_discretes
                if callback isa VectorContinuousCallback
                    @inbounds for i in 1:callback.len
                        iszero(integrator.callback_cache.simultaneous_events[i]) && continue
                        SciMLBase.save_discretes!(integrator, callback, i)
                    end
                else
                    SciMLBase.save_discretes!(integrator, callback)
                end
            end
            saved_in_cb = true
        end
        return true, saved_in_cb
    end
    return false, saved_in_cb
end

#Base Case: Just one
"""
    apply_discrete_callback!(integrator, callback...)

Apply discrete `callback`(s) to `integrator`: for each `DiscreteCallback` whose condition is
true at the current `(u, t)`, run its `affect!` and handle any `saveat`/save bookkeeping.
Returns whether the discrete-callback set modified the integrator and whether a save was
performed inside a callback, recursing over multiple callbacks while staying type-stable.
"""
@inline function apply_discrete_callback!(integrator, callback::DiscreteCallback)
    saved_in_cb = false
    did_modify = false
    if callback.condition(integrator.u, integrator.t, integrator)
        # handle saveat
        _, savedexactly = savevalues!(integrator)
        saved_in_cb = true
        @inbounds if callback.save_positions[1]
            # if already saved then skip saving
            savedexactly || savevalues!(integrator, true)
        end

        # Assume a derivative discontinuity unless the affect! clears it.
        integrator.derivative_discontinuity = true
        callback.affect!(integrator)
        # Capture this callback's verdict BEFORE reeval_internals_due_to_modification!
        # resets derivative_discontinuity to false. Returning the captured value (rather
        # than re-reading the field) is what makes the OR-fold across simultaneous
        # callbacks order independent: a true-flagging callback that triggers a reeval
        # still reports true to the fold in handle_callbacks!.
        did_modify = integrator.derivative_discontinuity
        if did_modify
            reeval_internals_due_to_modification!(
                integrator, false, callback_initializealg = callback.initializealg
            )
        end

        @inbounds if callback.save_positions[2]
            savevalues!(integrator, true)
            if !isdefined(integrator.opts, :save_discretes) || integrator.opts.save_discretes
                SciMLBase.save_discretes!(integrator, callback)
            end
            saved_in_cb = true
        end
    end
    integrator.sol.stats.ncondition += 1
    return did_modify, saved_in_cb
end

#Starting: Get bool from first and do next
@inline function apply_discrete_callback!(integrator, callback::DiscreteCallback, args...)
    return apply_discrete_callback!(
        integrator, apply_discrete_callback!(integrator, callback)...,
        args...
    )
end

@inline function apply_discrete_callback!(
        integrator, discrete_modified::Bool,
        saved_in_cb::Bool, callback::DiscreteCallback,
        args...
    )
    bool,
        saved_in_cb2 = apply_discrete_callback!(
        integrator,
        apply_discrete_callback!(
            integrator,
            callback
        )...,
        args...
    )
    return discrete_modified || bool, saved_in_cb || saved_in_cb2
end

@inline function apply_discrete_callback!(
        integrator, discrete_modified::Bool,
        saved_in_cb::Bool, callback::DiscreteCallback
    )
    bool, saved_in_cb2 = apply_discrete_callback!(integrator, callback)
    return discrete_modified || bool, saved_in_cb || saved_in_cb2
end


function _apply_discrete_packed(integrator, callback)
    m, sv = apply_discrete_callback!(integrator, callback)
    return UInt8(m) | (UInt8(sv) << 1)
end
function apply_discrete_callback!(integrator, callbacks::AbstractVector)
    discrete_modified = false
    saved_in_cb = false
    for callback in callbacks
        packed = Base.invokelatest(_apply_discrete_packed, integrator, callback)::UInt8
        modified = (packed & 0x01) != 0x00
        saved = (packed & 0x02) != 0x00
        discrete_modified |= modified
        saved_in_cb |= saved
    end
    return discrete_modified, saved_in_cb
end

"""
    max_vector_callback_length_int(cs::CallbackSet)
    max_vector_callback_length_int(callbacks...)

Return the largest `len` among vector continuous callbacks.

Returns `nothing` when no vector continuous callback is present.
"""
function max_vector_callback_length_int(cs::CallbackSet)
    continuous_callbacks = cs.continuous_callbacks
    all(cb -> cb isa ContinuousCallback, continuous_callbacks) && return nothing
    maxlen = -1
    for callback in continuous_callbacks
        if callback isa VectorContinuousCallback && callback.len > maxlen
            maxlen = callback.len
        end
    end
    return maxlen
end
max_vector_callback_length_int() = nothing
function max_vector_callback_length_int(continuous_callbacks...)
    all(cb -> cb isa ContinuousCallback, continuous_callbacks) && return nothing
    maxlen = -1
    for cb in continuous_callbacks
        if cb isa VectorContinuousCallback && cb.len > maxlen
            maxlen = cb.len
        end
    end
    return maxlen
end

"""
    max_vector_callback_length(cs::CallbackSet)

Return the `VectorContinuousCallback` in the callback set `cs` with the largest `len`, or
`nothing` if the set contains none. Integrators use this to size the per-step
[`CallbackCache`](@ref) buffers large enough for every vector callback.
"""
function max_vector_callback_length(cs::CallbackSet)
    continuous_callbacks = cs.continuous_callbacks
    maxlen_cb = nothing
    maxlen = -1
    for cb in continuous_callbacks
        if cb isa VectorContinuousCallback && cb.len > maxlen
            maxlen = cb.len
            maxlen_cb = cb
        end
    end
    return maxlen_cb
end

"""
$(TYPEDEF)

Preallocated scratch buffers used by the continuous-callback machinery. It holds the
condition values and crossing signs evaluated during a step plus the per-component event
masks for vector callbacks, so that locating and applying continuous-callback events is
allocation-free. Integrators construct one (sized via [`max_vector_callback_length`](@ref))
when a problem has continuous callbacks.
"""
mutable struct CallbackCache{conditionType, signType}
    tmp_condition::conditionType
    next_condition::conditionType
    next_sign::signType
    prev_sign::signType
    simultaneous_events::Vector{Int8}
    prev_simultaneous_events::Vector{Bool}
    # Snapshot of the winning VCC's `simultaneous_events` mask. `find_callback_time`
    # writes its candidate mask into `simultaneous_events` and zeros it on entry, so
    # later VCCs in the same step would otherwise clobber an earlier VCC's mask. The
    # generated body of `find_first_continuous_callback` copies the candidate into
    # this buffer when a new tmin winner is identified, then restores it back into
    # `simultaneous_events` after the loop so `apply_callback!` sees the winner's mask.
    winning_simultaneous_events::Vector{Int8}
end

function CallbackCache(
        u, max_len, ::Type{conditionType},
        ::Type{signType}
    ) where {conditionType, signType}
    tmp_condition = similar(u, conditionType, max_len)
    next_condition = similar(u, conditionType, max_len)
    next_sign = similar(u, signType, max_len)
    prev_sign = similar(u, signType, max_len)
    simultaneous_events = zeros(Int8, max_len)
    prev_simultaneous_events = zeros(Bool, max_len)
    winning_simultaneous_events = zeros(Int8, max_len)
    return CallbackCache(
        tmp_condition, next_condition, next_sign, prev_sign,
        simultaneous_events, prev_simultaneous_events,
        winning_simultaneous_events
    )
end

function CallbackCache(
        max_len, ::Type{conditionType},
        ::Type{signType}
    ) where {conditionType, signType}
    tmp_condition = zeros(conditionType, max_len)
    next_condition = zeros(conditionType, max_len)
    next_sign = zeros(signType, max_len)
    prev_sign = zeros(signType, max_len)
    simultaneous_events = zeros(Int8, max_len)
    prev_simultaneous_events = zeros(Bool, max_len)
    winning_simultaneous_events = zeros(Int8, max_len)
    return CallbackCache(
        tmp_condition, next_condition, next_sign, prev_sign,
        simultaneous_events, prev_simultaneous_events,
        winning_simultaneous_events
    )
end
