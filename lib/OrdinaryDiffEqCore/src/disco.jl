"""
    set_discontinuity(integrator) -> dt

Return the sub-step `Δt` at which a continuous callback's root lies within the
current step (a discontinuity to stop at), or a negative value if there is none in
`(0, 1)·dt`.
"""
function set_discontinuity(integrator)
    breakpointθ = find_discontinuity(integrator)
    dt = integrator.dt
    if breakpointθ < one(breakpointθ)
        # below formula is equivalent to (0.5 + 0.4 * sin(π * (breakpointθ - 0.5))) * dt
        return (0.5 + 1.2372 * (breakpointθ - 0.5) - 1.7487 * (breakpointθ - 0.5)^3) * dt
    end
    return -one(dt)
end

get_disco_probs(cache::AbstractControllerCache) = cache.controller.basic.disco_probs
get_disco_probs(cache::DummyControllerCache) = cache.disco_probs
get_disco_probs(cache::CompositeControllerCache) = get_disco_probs(first(cache.caches))

_discontinuity_detection_enabled(cache::AbstractControllerCache) =
    cache.controller.basic.discontinuity_detection
_discontinuity_detection_enabled(cache::DummyControllerCache) =
    cache.discontinuity_detection
_discontinuity_detection_enabled(cache::CompositeControllerCache) =
    _discontinuity_detection_enabled(first(cache.caches))

# Only isbits values leave the solve, so a `Union` of problem types does not box the solution.
_disco_solve(prob) = (sol = solve(prob); (sol[], sol.retcode))

# A composite cache completes the stages and interpolates with the member that took the
# step, as `ode_addsteps!` and `ode_interpolant` do for the integrator.
_with_step_cache(f::F, cache, args...) where {F} = f(cache, args...)
function _with_step_cache(f::F, cache::CompositeCache, args...) where {F}
    return _eval_index(f, cache.caches, cache.current, args...)
end
function _with_step_cache(f::F, cache::DefaultCache, args::Vararg{Any, N}) where {F, N}
    current = cache.current
    current == 1 && return f(cache.cache1, args...)
    current == 2 && return f(cache.cache2, args...)
    current == 3 && return f(cache.cache3, args...)
    current == 4 && return f(cache.cache4, args...)
    current == 5 && return f(cache.cache5, args...)
    current == 6 && return f(cache.cache6, args...)
    return error("DefaultCache invalid alg_choice. File an issue.")
end

_disco_addsteps!(z) = _with_step_cache(_disco_addsteps!, z.cache, z)
# Forced: an eager method reserves its extra stages but fills them only on acceptance.
function _disco_addsteps!(cache, z)
    return _ode_addsteps!(z.k, z.tprev, z.uprev, z.u, z.dt, z.f, z.p, cache, false, true, true)
end

function find_discontinuity(integrator)
    cb = integrator.opts.callback
    dt = integrator.dt
    u = integrator.u
    uprev = integrator.uprev
    integrator.is_disco_step = false
    cb === nothing && return one(dt)
    isempty(cb.continuous_callbacks) && return one(dt)
    p = integrator.p
    t = integrator.t
    k = integrator.k
    breakpointθ = one(dt)
    disco_probs = get_disco_probs(integrator.controller_cache)
    idx = 1
    addsteps_called = false
    for i in cb.continuous_callbacks
        if (!(i.maybe_discontinuity::Bool))
            continue
        end
        disco_prob = disco_probs[idx]
        disco_zero = _disco_zero(disco_prob)
        _load_disco_state!(disco_zero, dt, uprev, u, k, t, p)
        if (i isa VectorContinuousCallback)
            len_cb = i.len::Int
            i.condition(disco_zero.out_low, uprev, t, integrator)
            i.condition(disco_zero.out_high, u, t + dt, integrator)
            for j in 1:len_cb
                if (disco_zero.out_low[j] * disco_zero.out_high[j] < zero(disco_zero.out_low[j]))
                    if (!addsteps_called)
                        addsteps_called = true
                        _disco_addsteps!(disco_zero)
                    end
                    _set_disco_index!(disco_zero, j)
                    disco_prob.tspan[2] = breakpointθ
                    tmp, retcode = _disco_solve(disco_prob)
                    if (retcode != ReturnCode.InitialFailure && !isnan(tmp) && tmp < breakpointθ)
                        breakpointθ = tmp
                        integrator.is_disco_step = true
                        integrator.disco_checkpoint = integrator.t + dt #our prev rejected step, we shouldn't step too far past this
                    end
                end
            end
        else
            disco_zero.out_low[1] = i.condition(uprev, t, integrator)
            disco_zero.out_high[1] = i.condition(u, t + dt, integrator)
            if (disco_zero.out_low[1] * disco_zero.out_high[1] < zero(disco_zero.out_low[1]))
                if (!addsteps_called)
                    addsteps_called = true
                    _disco_addsteps!(disco_zero)
                end
                disco_prob.tspan[2] = breakpointθ
                tmp, retcode = _disco_solve(disco_prob)
                if (retcode != ReturnCode.InitialFailure && !isnan(tmp) && tmp < breakpointθ)
                    breakpointθ = tmp
                    integrator.is_disco_step = true
                    integrator.disco_checkpoint = integrator.t + dt #our prev rejected step, we shouldn't step past this
                end
            end
        end
        idx += 1
    end
    # The stages the scan added belong to the rejected step; the retry recomputes them.
    addsteps_called && resize!(integrator.k, integrator.kshortsize)
    return breakpointθ
end
