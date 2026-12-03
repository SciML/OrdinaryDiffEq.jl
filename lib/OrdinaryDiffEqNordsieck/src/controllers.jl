# JVODE

"""
    JVODEController(;
        qmin, qmax, qsteady_min, qsteady_max, gamma,
        qmax_first_step, failfactor
    )

Step-size controller for the variable-order Nordsieck-form `JVODE` family.
Composes the standard step-size knobs via [`CommonControllerOptions`](@ref); the
adaptive logic is integrated into the algorithm itself, so the controller
cache falls through to alg-level dispatch but the knobs are exposed as a
real, settable controller (instead of being hard-wired on the algorithm
struct as before).

The cache uses the discontinuity problems from the current solve.
"""
struct JVODEController{B <: Union{NamedTuple, CommonControllerOptions}} <: AbstractController
    basic::B
end

JVODEController(; kwargs...) = JVODEController(NamedTuple(kwargs))

JVODEController(alg; kwargs...) = JVODEController(Float64, alg; kwargs...)
JVODEController(::Type{QT}, alg; kwargs...) where {QT} =
    JVODEController(resolve_basic(NamedTuple(kwargs), alg, QT))

mutable struct JVODEControllerCache{J <: JVODEController, C, E} <: AbstractControllerCache
    controller::J
    cache::C
    EEst::E
end

_resolve_jvode_options(basic, alg, disco_probs) =
    resolve_basic(basic, alg, _resolved_QT(basic); disco_probs)

function _resolve_jvode_options(basic::NamedTuple, alg, disco_probs)
    knobs = (:qmin, :qmax, :qsteady_min, :qsteady_max, :qmax_first_step, :gamma, :failfactor)
    supplied = filter(key -> haskey(basic, key) && getproperty(basic, key) !== nothing, knobs)
    QT = _fit_jvode_defaults(_resolved_QT(basic[supplied]))
    return resolve_basic(basic, alg, QT; disco_probs)
end

# The JVODE defaults are `Rational{Int}` or `Int` values (`qmax_first_step = 10000`).
_fit_jvode_defaults(::Type{QT}) where {QT} = QT
_fit_jvode_defaults(::Type{QT}) where {QT <: Rational} = promote_type(QT, Rational{Int})

function setup_controller_cache(
        alg::JVODE, cache, controller::JVODEController, ::Type{E}, disco_probs,
    ) where {E}
    resolved = JVODEController(_resolve_jvode_options(controller.basic, alg, disco_probs))
    return JVODEControllerCache{typeof(resolved), typeof(cache), E}(resolved, cache, oneunit(E))
end

function post_newton_controller!(integrator, cache::DummyControllerCache, ::JVODE)
    integrator.dt = _jvode_failed_dt(integrator.dt, get_failfactor(integrator, cache))
    return nothing
end

function post_newton_controller!(integrator, cache::JVODEControllerCache, ::JVODE)
    integrator.dt = _jvode_failed_dt(integrator.dt, get_failfactor(integrator, cache))
    return nothing
end

_jvode_failed_dt(dt, factor) = dt / factor

function _jvode_failed_dt(dt::Rational{I}, factor::AbstractFloat) where {I}
    if isfinite(factor)
        # Rescaling raises the ratio of successive steps to powers of the method order.
        divisor = isinteger(factor) ? BigInt(factor) : rationalize(BigInt, factor)
        if convert(typeof(factor), divisor) == factor
            quotient = big(dt) / divisor
            if I === BigInt || (
                    typemin(I) <= numerator(quotient) <= typemax(I) &&
                        denominator(quotient) <= typemax(I)
                )
                return oftype(dt, quotient)
            end
        else
            native_retry = dt / factor
            if isfinite(native_retry) && !iszero(native_retry)
                candidate = rationalize(I, native_retry; tol = 0)
                oftype(native_retry, candidate) == native_retry && return candidate
            end
        end
    end
    # Take the simplest rational within one ulp; `rationalize` stops short on overflow.
    T = promote_type(Float64, float(typeof(dt)), typeof(factor))
    retry = T(dt) / T(factor)
    isfinite(retry) || return oftype(dt, retry)
    candidate = rationalize(typeof(numerator(dt)), retry; tol = eps(retry))
    return abs(T(candidate) - retry) <= eps(retry) ? candidate : oftype(dt, retry)
end

# The controller cache delegates step-size selection to the algorithm.
@inline stepsize_controller!(integrator, ::JVODEControllerCache, alg) =
    stepsize_controller!(integrator, alg)
@inline step_accept_controller!(integrator, ::JVODEControllerCache, alg, q) =
    step_accept_controller!(integrator, alg, q)
@inline step_reject_controller!(integrator, ::JVODEControllerCache, alg) =
    step_reject_controller!(integrator, alg)
@inline accept_step_controller(
    integrator, cache::JVODEControllerCache, alg,
) = get_EEst(cache) <= 1

function stepsize_controller!(integrator, alg::JVODE)
    if iszero(get_EEst(integrator))
        η = get_qmax(integrator)
    else
        η = integrator.cache.η
        integrator.cache.ηold = η
    end
    return η
end

function step_accept_controller!(integrator, alg::JVODE, η)
    q = inv(η)
    if q <= get_qsteady_max(integrator) && q >= get_qsteady_min(integrator)
        q = one(q)
    end
    return integrator.dt / q  # dtnew
end

function step_reject_controller!(integrator, alg::JVODE)
    return integrator.dt *= integrator.cache.η
end
