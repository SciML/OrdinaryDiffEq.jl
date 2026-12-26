function resize_bdf_buffers!(buffers, i)
    for buffer in buffers
        buffer isa AbstractArray && ArrayInterface.ismutable(buffer) && resize!(buffer, i)
    end
    return nothing
end

const FBDFLikeCache = Union{FBDFCache, DFBDFCache}

function extra_state_buffers(integrator::OrdinaryDiffEqCore.ODEIntegrator, cache::FBDFLikeCache)
    return Iterators.filter(
        buffer -> buffer isa AbstractArray && ArrayInterface.ismutable(buffer),
        Iterators.flatten(
            (
                (integrator.du, integrator.duprev),
                cache.u_history, cache.u_corrector, cache.dense,
            )
        )
    )
end

function resize_bdf_buffers_zeroed!(buffers, i)
    for buffer in buffers
        buffer isa AbstractArray && ArrayInterface.ismutable(buffer) || continue
        last = lastindex(buffer)
        resize!(buffer, i)
        fill!(view(buffer, (last + 1):lastindex(buffer)), zero(eltype(buffer)))
    end
    return nothing
end

function resize_non_user_cache!(
        integrator::OrdinaryDiffEqCore.ODEIntegrator,
        cache::FBDFLikeCache, i::Int
    )
    # The Jacobian and history rebuild need the resized state buffers.
    length(integrator.u) == length(integrator.uprev) == i || return nothing
    length(cache.nlsolver.z) == i || resize_nlsolver!(integrator, cache, i)
    resize_bdf_buffers!(cache.u_history, i)
    resize_bdf_buffers!(cache.u_corrector, i)
    resize_bdf_buffers!(cache.dense, i)
    cache.order = 1
    cache.prev_order = 1
    cache.nconsteps = 0
    cache.consfailcnt = 0
    cache.qwait = 3
    cache.iters_from_event = 0
    cache isa FBDFCache && stald_reset!(cache.stald)
    # A resize invalidates multistep history, including when called outside a callback.
    integrator.derivative_discontinuity = true
    return nothing
end

function resize_non_user_cache!(
        integrator::OrdinaryDiffEqCore.ODEIntegrator, cache::QNDFCache, i::Int
    )
    resize_bdf_buffers_zeroed!(cache.D, i)
    resize_bdf_buffers_zeroed!(cache.Dtmp, i)
    resize_bdf_buffers_zeroed!(cache.prevD, i)
    resize_bdf_buffers!(cache.dense, i)
    cache.order = 1
    cache.prevorder = 1
    cache.nconsteps = 0
    cache.consfailcnt = 0
    integrator.derivative_discontinuity = true
    return nothing
end

function resize_non_user_cache!(
        integrator::OrdinaryDiffEqCore.ODEIntegrator,
        cache::SBDFCache, i::Int
    )
    integrator.derivative_discontinuity = true
    return nothing
end
