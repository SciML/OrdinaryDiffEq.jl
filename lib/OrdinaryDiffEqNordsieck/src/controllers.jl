# JVODE

"""
    JVODEController(;
        qmin, qmax, dt_deadband_min, dt_deadband_max, gamma,
        qmax_first_step, failfactor
    )

Step-size controller for the variable-order Nordsieck-form `JVODE` family.
Composes the standard step-size knobs via [`CommonControllerOptions`](@ref); the
adaptive logic is integrated into the algorithm itself, so the controller
cache falls through to alg-level dispatch but the knobs are exposed as a
real, settable controller (instead of being hard-wired on the algorithm
struct as before).
"""
struct JVODEController{B <: Union{NamedTuple, CommonControllerOptions}} <: AbstractController
    basic::B
end

JVODEController(; kwargs...) = JVODEController(NamedTuple(kwargs))

JVODEController(alg; kwargs...) = JVODEController(Float64, alg; kwargs...)
JVODEController(::Type{QT}, alg; kwargs...) where {QT} =
    JVODEController(resolve_basic(NamedTuple(kwargs), alg, QT))

mutable struct JVODEControllerCache{T, E, C, NLPType} <: AbstractControllerCache
    controller::JVODEController{CommonControllerOptions{T, NLPType}}
    cache::C
    EEst::E
end

function setup_controller_cache(
        alg::JVODE, cache, controller::JVODEController, ::Type{E}, disco_probs,
    ) where {E}
    QT = _resolved_QT(controller.basic)
    basic = resolve_basic(controller.basic, alg, QT; disco_probs)
    resolved = JVODEController(basic)
    return JVODEControllerCache{QT, E, typeof(cache), eltype(disco_probs)}(resolved, cache, oneunit(E))
end

# Algorithm owns the stepsize logic; controller cache delegates back to
# alg-level dispatch (mirroring how DummyControllerCache used to behave).
@inline stepsize_controller!(integrator, ::JVODEControllerCache, alg) =
    stepsize_controller!(integrator, alg)
@inline step_accept_controller!(integrator, ::JVODEControllerCache, alg) =
    step_accept_controller!(integrator, alg)
@inline step_reject_controller!(integrator, ::JVODEControllerCache, alg) =
    step_reject_controller!(integrator, alg)
@inline post_newton_controller!(integrator, ::JVODEControllerCache, alg) =
    post_newton_controller!(integrator, alg)
@inline accept_step_controller(
    integrator, cache::JVODEControllerCache, alg,
) = get_EEst(cache) <= 1

function stepsize_controller!(integrator, alg::JVODE)
    if !iszero(get_EEst(integrator))
        integrator.cache.ηold = integrator.cache.η
    end
    return nothing
end

function step_accept_controller!(integrator, alg::JVODE)
    η = iszero(get_EEst(integrator)) ? get_qmax(integrator) : integrator.cache.η
    if get_dt_deadband_min(integrator) <= η <= get_dt_deadband_max(integrator)
        η = one(η)
    end
    return integrator.dt * η  # dtnew
end

function step_reject_controller!(integrator, alg::JVODE)
    return integrator.dt *= integrator.cache.η
end

function post_newton_controller!(integrator, ::JVODE)
    integrator.dt *= get_failfactor(integrator)
    return nothing
end
