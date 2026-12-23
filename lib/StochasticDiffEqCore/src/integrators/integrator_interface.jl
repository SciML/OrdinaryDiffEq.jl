# Newton adaptive get_tmp_cache (SDE-specific nlsolver fields):
@inline DiffEqBase.get_tmp_cache(
    integrator, alg::StochasticDiffEqNewtonAdaptiveAlgorithm,
    cache::StochasticDiffEqMutableCache
) = (cache.nlsolver.tmp, cache.nlsolver.ztmp)
@inline DiffEqBase.get_tmp_cache(
    integrator, alg::StochasticCompositeAlgorithm,
    cache::StochasticCompositeCache
) = get_tmp_cache(integrator, alg.algs[1], cache.caches[1])

function full_cache(integrator::StochasticCompositeCache)
    return Iterators.flatten(full_cache(c) for c in integrator.caches)
end

ratenoise_cache(integrator::SDEIntegrator) = ratenoise_cache(integrator.cache)
function ratenoise_cache(integrator::StochasticCompositeCache)
    return Iterators.flatten(ratenoise_cache(c) for c in integrator.caches)
end

rand_cache(integrator::SDEIntegrator) = rand_cache(integrator.cache)
function rand_cache(integrator::StochasticCompositeCache)
    return Iterators.flatten(rand_cache(c) for c in integrator.caches)
end

jac_iter(integrator::SDEIntegrator) = jac_iter(integrator.cache)
function jac_iter(integrator::StochasticCompositeCache)
    return Iterators.flatten(jac_iter(c) for c in integrator.caches)
end

"""
    resize_noise!(integrator, cache, bot_idx, i) -> nothing

Resize the noise process of `integrator` to length `i` after the state was resized.

All of the noise process's buffers (`dW`, `dWtilde`, `dWtmp`, `curW`, the `dZ` family
when [`alg_needs_extra_process`](@ref) holds, and the cached increments in the
interpolation stacks `S₁`/`S₂`) are grown or shrunk together. New entries from
`bot_idx` up to `i` are filled with freshly sampled increments via
[`fill_new_noise_caches!`](@ref) so the process stays consistent with the already
generated path.

This is called from the `resize!` integrator interface; see
[`deleteat_noise!`](@ref) and [`addat_noise!`](@ref) for the index-wise variants.
"""
function resize_noise!(integrator, cache, bot_idx, i)
    resize!(integrator.W.dW, i)
    resize!(integrator.W.dWtilde, i)
    resize!(integrator.W.dWtmp, i)
    resize!(integrator.W.curW, i)
    if i > 0
        integrator.W.dW[end] = zero(eltype(integrator.u))
        integrator.W.dWtilde[end] = zero(eltype(integrator.u))
        integrator.W.dWtmp[end] = zero(eltype(integrator.u))
        integrator.W.curW[end] = zero(eltype(integrator.u))
    end

    if alg_needs_extra_process(integrator.alg)
        resize!(integrator.W.dZ, i)
        resize!(integrator.W.dZtilde, i)
        resize!(integrator.W.dZtmp, i)
        resize!(integrator.W.curZ, i)
        if i > 0
            integrator.W.dZ[end] = zero(eltype(integrator.u))
            integrator.W.dZtilde[end] = zero(eltype(integrator.u))
            integrator.W.dZtmp[end] = zero(eltype(integrator.u))
            integrator.W.curZ[end] = zero(eltype(integrator.u))
        end
    end
    if i >= bot_idx # fill in rands
        fill!(@view(integrator.W.dW[bot_idx:i]), zero(eltype(integrator.u)))
        fill!(@view(integrator.W.dWtilde[bot_idx:i]), zero(eltype(integrator.u)))
        fill!(@view(integrator.W.dWtmp[bot_idx:i]), zero(eltype(integrator.u)))
        fill!(@view(integrator.W.curW[bot_idx:i]), zero(eltype(integrator.u)))
        if alg_needs_extra_process(integrator.alg)
            fill!(@view(integrator.W.dZ[bot_idx:i]), zero(eltype(integrator.u)))
            fill!(@view(integrator.W.dZtilde[bot_idx:i]), zero(eltype(integrator.u)))
            fill!(@view(integrator.W.dZtmp[bot_idx:i]), zero(eltype(integrator.u)))
            fill!(@view(integrator.W.curZ[bot_idx:i]), zero(eltype(integrator.u)))
        end
    end
    DiffEqNoiseProcess.resize_stack!(integrator.W, i)

    for c in integrator.W.S₁
        resize!(c[2], i)
        if alg_needs_extra_process(integrator.alg)
            resize!(c[3], i)
        end
        if i >= bot_idx && isinplace(integrator.W) # fill in rands
            fill_new_noise_caches!(integrator, c, c[1], bot_idx:i)
        end
    end
    for c in integrator.W.S₂
        resize!(c[2], i)
        if alg_needs_extra_process(integrator.alg)
            resize!(c[3], i)
        end
        if i >= bot_idx && isinplace(integrator.W) # fill in rands
            fill_new_noise_caches!(integrator, c, c[1], bot_idx:i)
        end
    end
    return nothing
end

"""
    fill_new_noise_caches!(integrator, c, scaling_factor, idxs) -> nothing

Sample fresh noise increments into positions `idxs` of a cached noise entry `c`.

`c` is one entry of the noise process's interpolation stacks (`W.S₁`/`W.S₂`), a tuple
whose first element is the step's scaling factor and whose remaining elements hold the
cached `ΔW` and, when [`alg_needs_extra_process`](@ref) holds, `ΔZ` values. The new
values are drawn from the process's own distribution so that the extended path has
the correct law.

Used by [`resize_noise!`](@ref) and [`addat_noise!`](@ref) whenever the state grows.
"""
@inline function fill_new_noise_caches!(integrator, c, scaling_factor, idxs)
    return if isinplace(integrator.W)
        tmp = zero(c[2])
        integrator.W.dist(
            tmp, integrator.W, scaling_factor,
            integrator.u, integrator.p, integrator.t, integrator.W.rng
        )
        @views c[2][idxs] .= tmp[idxs]
        if alg_needs_extra_process(integrator.alg)
            tmpZ = zero(c[3])
            integrator.W.dist(
                tmpZ, integrator.W, scaling_factor,
                integrator.u, integrator.p, integrator.t, integrator.W.rng
            )
            @views c[3][idxs] .= tmpZ[idxs]
        end
    else
        c[2][idxs] .= integrator.noise(length(idxs), integrator, scaling_factor)
        if alg_needs_extra_process(integrator.alg)
            c[3][idxs] .= integrator.noise(length(idxs), integrator, scaling_factor)
        end
    end
end

const APPEND_WIENER_DIST = WienerProcess(0.0, 0.0).dist
const APPEND_WIENER_DIST_IIP = WienerProcess!(0.0, [0.0]).dist

function fill_appended_noise!(integrator, buffer, idxs, dt, pending)
    W = integrator.W
    added = view(buffer, idxs)
    # A custom distribution has no way to extend an already sampled increment
    # conditionally on its existing coordinates.
    if pending && W.dist === APPEND_WIENER_DIST_IIP
        W.dist(added, W, dt, integrator.u, integrator.p, integrator.t, W.rng)
    elseif pending && W.dist === APPEND_WIENER_DIST
        added .= W.dist(added, W, dt, integrator.u, integrator.p, W.curt, W.rng)
    else
        fill!(added, zero(eltype(added)))
    end
    return nothing
end

function resize_non_user_cache!(integrator::SDEIntegrator, cache, i)
    if is_diagonal_noise(integrator.sol.prob)
        # `u` is already resized here, so `W.dW` holds the old noise dimension
        bot_idx = length(integrator.W.dW) + 1
        resize_noise!(integrator, cache, bot_idx, i)
        for c in rand_cache(integrator)
            c !== nothing && resize!(c, i)
        end
    end
    for c in ratenoise_cache(integrator)
        resize!(c, i)
    end
    return
end

function resize_non_user_cache!(integrator::SDEIntegrator, cache::CompositeCache, i)
    for _cache in cache.caches
        resize_non_user_cache!(integrator, _cache, i)
    end
    return
end

function deleteat_non_user_cache!(integrator::SDEIntegrator, cache, idxs)
    if is_diagonal_noise(integrator.sol.prob)
        deleteat_noise!(integrator, cache, idxs)
        for c in rand_cache(integrator)
            c !== nothing && deleteat!(c, idxs)
        end
    end
    for c in ratenoise_cache(integrator)
        deleteat!(c, idxs)
    end
    return
end

function deleteat_non_user_cache!(integrator::SDEIntegrator, cache::CompositeCache, idxs)
    for _cache in cache.caches
        deleteat_non_user_cache!(integrator, _cache, idxs)
    end
    return
end

function addat_non_user_cache!(integrator::SDEIntegrator, cache, idxs)
    if is_diagonal_noise(integrator.sol.prob)
        addat_noise!(integrator, cache, idxs)
        for c in rand_cache(integrator)
            c !== nothing && addat!(c, idxs)
        end
    end
    for c in ratenoise_cache(integrator)
        addat!(c, idxs)
    end
    return
end

function addat_non_user_cache!(integrator::SDEIntegrator, cache::CompositeCache, idxs)
    for _cache in cache.caches
        addat_non_user_cache!(integrator, _cache, idxs)
    end
    return
end

"""
    deleteat_noise!(integrator, cache, idxs) -> nothing

Delete the components `idxs` from the noise process of `integrator`.

The counterpart of [`addat_noise!`](@ref), called from `deleteat!` on the integrator:
the same components are removed from every noise buffer and from the cached
increments in the interpolation stacks, keeping the process dimension in step with
the shrunken state.
"""
function deleteat_noise!(integrator, cache, idxs)
    for c in integrator.W.S₁
        deleteat!(c[2], idxs)
        if alg_needs_extra_process(integrator.alg)
            deleteat!(c[3], idxs)
        end
    end
    for c in integrator.W.S₂
        deleteat!(c[2], idxs)
        if alg_needs_extra_process(integrator.alg)
            deleteat!(c[3], idxs)
        end
    end
    deleteat!(integrator.W.dW, idxs)
    deleteat!(integrator.W.dWtilde, idxs)
    deleteat!(integrator.W.dWtmp, idxs)
    deleteat!(integrator.W.curW, idxs)
    DiffEqNoiseProcess.resize_stack!(integrator.W, length(integrator.u))

    return if alg_needs_extra_process(integrator.alg)
        deleteat!(integrator.W.curZ, idxs)
        deleteat!(integrator.W.dZtmp, idxs)
        deleteat!(integrator.W.dZtilde, idxs)
        deleteat!(integrator.W.dZ, idxs)
    end
end

"""
    addat_noise!(integrator, cache, idxs) -> nothing

Insert new components at positions `idxs` in the noise process of `integrator`.

The counterpart of [`deleteat_noise!`](@ref), called from `addat!` on the integrator.
Extend pending Wiener increments with independent samples and extend elapsed increments
with zeros. Custom processes keep their existing increments and generate full-sized
increments during normal noise setup.
"""
function addat_noise!(integrator, cache, idxs)
    # Accepted-step callbacks run before the noise process accepts the elapsed increment.
    pending = integrator.t == integrator.W.curt
    addat!(integrator.W.dW, idxs)
    fill_appended_noise!(integrator, integrator.W.dW, idxs, integrator.W.dt, pending)
    addat!(integrator.W.curW, idxs)
    integrator.W.curW[idxs] .= zero(eltype(integrator.u))
    if alg_needs_extra_process(integrator.alg)
        addat!(integrator.W.dZ, idxs)
        fill_appended_noise!(integrator, integrator.W.dZ, idxs, integrator.W.dt, pending)
        addat!(integrator.W.curZ, idxs)
        integrator.W.curZ[idxs] .= zero(eltype(integrator.u))
    end

    for c in integrator.W.S₁
        addat!(c[2], idxs)
        if alg_needs_extra_process(integrator.alg)
            addat!(c[3], idxs)
        end
        fill_new_noise_caches!(integrator, c, c[1], idxs)
    end
    for c in integrator.W.S₂
        addat!(c[2], idxs)
        if alg_needs_extra_process(integrator.alg)
            addat!(c[3], idxs)
        end
        fill_new_noise_caches!(integrator, c, c[1], idxs)
    end

    i = length(integrator.u)
    resize!(integrator.W.dWtilde, i)
    resize!(integrator.W.dWtmp, i)
    DiffEqNoiseProcess.resize_stack!(integrator.W, i)
    if alg_needs_extra_process(integrator.alg)
        resize!(integrator.W.dZtmp, i)
        resize!(integrator.W.dZtilde, i)
    end

    # fill in rands
    fill!(@view(integrator.W.curW[idxs]), zero(eltype(integrator.u)))
    return if alg_needs_extra_process(integrator.alg)
        fill!(@view(integrator.W.curZ[idxs]), zero(eltype(integrator.u)))
    end
end
