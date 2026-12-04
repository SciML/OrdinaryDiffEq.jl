function resize_bdf_buffers!(buffers, i)
    for buffer in buffers
        buffer isa AbstractArray && ArrayInterface.ismutable(buffer) && resize!(buffer, i)
    end
    return nothing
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

function full_cache(integrator::OrdinaryDiffEqCore.ODEIntegrator{<:FBDF, true})
    return (integrator.u, integrator.uprev, full_cache(integrator.cache)...)
end

function resize_non_user_cache!(
        integrator::OrdinaryDiffEqCore.ODEIntegrator,
        cache::FBDFCache, i::Int
    )
    # A composite's registered cache buffers may omit the shared state.
    resize!(integrator.u, i)
    resize!(integrator.uprev, i)
    resize_nlsolver!(integrator, i)
    resize_bdf_buffers!(cache.u_history, i)
    resize_bdf_buffers!(cache.u_corrector, i)
    resize_bdf_buffers!(cache.dense, i)
    return restart_fbdf_after_resize!(integrator, cache)
end

function restart_fbdf_after_resize!(integrator, cache)
    cache.order = 1
    cache.prev_order = 1
    cache.nconsteps = 0
    cache.consfailcnt = 0
    cache.qwait = 3
    cache.iters_from_event = 0
    stald_reset!(cache.stald)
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

function edit_fbdf_history!(edit!, integrator, cache)
    seen = Any[integrator.fsalfirst, integrator.fsallast]
    append!(seen, full_cache(integrator))
    for a in Iterators.flatten((cache.u_history, cache.u_corrector, cache.dense))
        (a isa AbstractArray && ArrayInterface.ismutable(a)) || continue
        any(s -> s === a, seen) && continue
        push!(seen, a)
        edit!(a)
    end
    return nothing
end

function deleteat_non_user_cache!(integrator::OrdinaryDiffEqCore.ODEIntegrator{<:FBDF, true}, idxs)
    resize_nlsolver!(integrator, length(integrator.u))
    return deleteat_non_user_cache!(integrator, integrator.cache, idxs)
end

function deleteat_non_user_cache!(
        integrator::OrdinaryDiffEqCore.ODEIntegrator{<:FBDF},
        cache::FBDFCache, idxs
    )
    edit_fbdf_history!(a -> deleteat!(a, idxs), integrator, cache)
    return restart_fbdf_after_resize!(integrator, cache)
end

function addat_non_user_cache!(integrator::OrdinaryDiffEqCore.ODEIntegrator{<:FBDF, true}, idxs)
    resize_nlsolver!(integrator, length(integrator.u))
    return addat_non_user_cache!(integrator, integrator.cache, idxs)
end

function addat_non_user_cache!(
        integrator::OrdinaryDiffEqCore.ODEIntegrator{<:FBDF},
        cache::FBDFCache, idxs
    )
    edit_fbdf_history!(a -> SciMLBase.addat!(a, idxs), integrator, cache)
    return restart_fbdf_after_resize!(integrator, cache)
end
