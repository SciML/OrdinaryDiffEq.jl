@inline function initialize!(integrator, cache::StochasticCompositeCache)
    cache.current = cache.choice_function(integrator)
    if cache.current == 1
        initialize!(integrator, @inbounds(cache.caches[1]))
    elseif cache.current == 2
        initialize!(integrator, @inbounds(cache.caches[2]))
    else
        initialize!(integrator, @inbounds(cache.caches[cache.current]))
    end
    return
end

@inline function perform_step!(integrator, cache::StochasticCompositeCache, repeat_step = false)
    if cache.current == 1
        perform_step!(integrator, @inbounds(cache.caches[1]), repeat_step)
    elseif cache.current == 2
        perform_step!(integrator, @inbounds(cache.caches[2]), repeat_step)
    else
        perform_step!(integrator, @inbounds(cache.caches[cache.current]), repeat_step)
    end
    return
end

# choose_algorithm!, reset_alg_dependent_opts!, and transfer_cache! are now
# provided by OrdinaryDiffEqCore's generic composite infrastructure.
# The generic choose_algorithm!(integrator, cache) fallback in ODE uses the
# is_composite_cache trait to handle StochasticCompositeCache.
