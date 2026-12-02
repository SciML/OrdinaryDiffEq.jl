################################################################################
# Ihat2 methods for weak-order cache types
# These extend StochasticDiffEqCore.Ihat2 with cache-type-specific dispatch.

function Ihat2(cache::Union{DRI1ConstantCache, DRI1Cache}, _dW, _dZ, sqdt, k, l)
    # compute elements of I^_(k,l) which is a mxm matrix
    if k < l
        return (_dW[k] * _dW[l] - sqdt * _dZ[k]) / 2
    elseif l < k
        return (_dW[k] * _dW[l] + sqdt * _dZ[l]) / 2
    else
        # l == k
        return (_dW[k]^2 - sqdt^2) / 2
    end
end

function Ihat2(cache::Union{RSConstantCache, RSCache}, _dW, _dZ, sqdt, k, l)
    # compute elements of I^_(k,l) which is a mxm matrix
    if k < l
        return -_dW[k] * _dZ[l]
    elseif l < k
        return _dW[k] * _dZ[l]
    else
        # l == k
        return zero(_dW[k])
    end
end

pl1wm_pair_index(i, j) = (j - 1) * (j - 2) ÷ 2 + i

function Ihat2(cache::Union{PL1WMConstantCache, PL1WMCache}, _dW, _dZ, sqdt, k, l)
    # compute elements of I^_(k,l) which is a mxm matrix
    if k < l
        return -_dZ[pl1wm_pair_index(k, l)]
    elseif l < k
        return _dZ[pl1wm_pair_index(l, k)]
    else
        # l == k
        return -sqdt^2
    end
end

function Ihat2(cache::Union{NONConstantCache, NONCache}, _dW, _dZ, sqdt, k, l)
    # compute elements of I^_(k,l) which is a mxm matrix
    if k < l
        return _dZ[k]
    elseif l < k
        return _dW[l]
    else
        # l == k
        return _dW[k]
    end
end

# With diagonal noise these per-noise-dimension vectors track the state length. Their
# elements are scratch that `perform_step!` overwrites, so only lengths are fixed.

noise_stage_vectors(c::Union{DRI1Cache, IRI1Cache}) =
    (c.g2, c.g3, c.H12, c.H13, c.H22, c.H23)
noise_stage_vectors(c::RSCache) = (c.g2, c.g3, c.g4, c.H12, c.H13, c.H14, c.H22, c.H23)
noise_stage_vectors(c::W2Ito1Cache) = (c.H12, c.H13)
noise_stage_vectors(c::PL1WMCache) = (c.Yp, c.Ym)

const NoiseStageCache = Union{DRI1Cache, IRI1Cache, RSCache, W2Ito1Cache, PL1WMCache}

function fit_stage_vector!(v, n)
    isempty(v) && return v
    while length(v) > n
        pop!(v)
    end
    while length(v) < n
        push!(v, similar(v[1]))
    end
    for x in v
        length(x) == n || resize!(x, n)
        fill!(x, zero(eltype(x)))
    end
    return v
end

function fit_noise_stages!(integrator, cache::NoiseStageCache)
    is_diagonal_noise(integrator.sol.prob) || return nothing
    n = length(integrator.u)
    foreach(v -> fit_stage_vector!(v, n), noise_stage_vectors(cache))
    return nothing
end

for f in (:resize_non_user_cache!, :deleteat_non_user_cache!, :addat_non_user_cache!)
    @eval function SciMLBase.$f(integrator::SDEIntegrator, cache::NoiseStageCache, i)
        invoke(SciMLBase.$f, Tuple{SDEIntegrator, Any, Any}, integrator, cache, i)
        return fit_noise_stages!(integrator, cache)
    end
end

const NonIndexedZCache = Union{PL1WMCache, W2Ito1Cache}

z_noise_length(::PL1WMCache, n::Int) = (n * (n - 1)) ÷ 2
z_noise_length(::W2Ito1Cache, n::Int) = 2

function resize_noise_buffer!(buffer, n)
    old_n = length(buffer)
    resize!(buffer, n)
    return (old_n + 1):n
end

function sample_noise_slots!(buffer, idxs, integrator, dt)
    isempty(idxs) && return nothing
    (; W, u, p, t) = integrator
    prototype = similar(buffer)
    sample = if SciMLBase.isinplace(W)
        W.dist(prototype, W, dt, u, p, t, W.rng)
        prototype
    else
        W.dist(prototype, W, dt, u, p, t, W.rng)
    end
    view(buffer, idxs) .= view(sample, idxs)
    return nothing
end

function extend_pending_noise!(integrator, w_idxs, z_idxs)
    isempty(w_idxs) && isempty(z_idxs) && return nothing
    (; W, t) = integrator
    w_slots, z_slots = view(W.dW, w_idxs), view(W.dZ, z_idxs)
    fill!(w_slots, zero(eltype(w_slots)))
    fill!(z_slots, zero(eltype(z_slots)))
    # An accepted step can still be waiting for its noise to be committed.
    (W.curt == t && !iszero(W.dt)) || return nothing

    remaining_dt = W.dt - sum(first, W.S₂; init = zero(W.dt))
    if isempty(W.S₂) || sign(W.dt) * remaining_dt > W.rswm.discard_length
        sample_noise_slots!(W.dW, w_idxs, integrator, remaining_dt)
        sample_noise_slots!(W.dZ, z_idxs, integrator, remaining_dt)
    end
    for (_, dw, dz) in W.S₂
        w_slots .+= view(dw, w_idxs)
        z_slots .+= view(dz, z_idxs)
    end
    return nothing
end

function separate_noise_buffers!(W)
    claimed = Base.IdSet{Any}()
    function claim(buffer)
        buffer in claimed && return copy(buffer)
        push!(claimed, buffer)
        return buffer
    end
    # Pending sums, current values and workspace each need independent storage.
    for field in (:curW, :curZ, :dW, :dZ, :dWtilde, :dZtilde, :dWtmp, :dZtmp)
        setproperty!(W, field, claim(getproperty(W, field)))
    end
    # Stack entries may share an increment, but W and Z have different channel mappings.
    w_increments, z_increments = IdDict{Any, Any}(), IdDict{Any, Any}()
    for stack in (W.S₁, W.S₂), (j, (dt, dw, dz)) in enumerate(stack.data)
        w = get!(() -> claim(dw), w_increments, dw)
        z = get!(() -> claim(dz), z_increments, dz)
        stack.data[j] = (dt, w, z)
    end
    return nothing
end

function mutate_nonindexed_noise!(mutate!, integrator, cache::NonIndexedZCache; deleted = nothing)
    seen = Base.IdSet{Any}()
    function mutate_once!(f, buffer)
        buffer in seen && return 1:0
        push!(seen, buffer)
        return f(buffer)
    end
    if is_diagonal_noise(integrator.sol.prob)
        (; W) = integrator
        n = length(integrator.u)
        nz = z_noise_length(cache, n)
        pair_slots = if cache isa PL1WMCache && deleted !== nothing
            keep = deleteat!(collect(eachindex(W.curW)), deleted)
            [pl1wm_pair_index(keep[i], keep[j]) for j in eachindex(keep) for i in 1:(j - 1)]
        end
        function resize_z!(z)
            pair_slots === nothing && return resize_noise_buffer!(z, nz)
            for (dest, src) in enumerate(pair_slots)
                z[dest] = z[src]
            end
            resize!(z, nz)
            return 1:0
        end
        separate_noise_buffers!(W)
        for (cur, change!) in ((W.curW, mutate!), (W.curZ, resize_z!))
            idxs = mutate_once!(change!, cur)
            fill!(view(cur, idxs), zero(eltype(cur)))
        end
        for stack in (W.S₁, W.S₂), (dt, dw, dz) in stack
            sample_noise_slots!(dw, mutate_once!(mutate!, dw), integrator, dt)
            sample_noise_slots!(dz, mutate_once!(resize_z!, dz), integrator, dt)
        end
        for stack in (W.S₁, W.S₂), j in (length(stack) + 1):length(stack.data)
            _, dw, dz = stack.data[j]
            mutate_once!(v -> resize!(v, n), dw)
            mutate_once!(resize_z!, dz)
        end

        extend_pending_noise!(integrator, mutate_once!(mutate!, W.dW), mutate_once!(resize_z!, W.dZ))
        for w in (W.dWtilde, W.dWtmp)
            idxs = mutate_once!(mutate!, w)
            fill!(view(w, idxs), zero(eltype(w)))
        end
        for z in (W.dZtilde, W.dZtmp, cache._dZ)
            idxs = mutate_once!(resize_z!, z)
            fill!(view(z, idxs), zero(eltype(z)))
        end
        for c in rand_cache(integrator)
            c !== nothing && mutate_once!(mutate!, c)
        end
    end
    foreach(c -> mutate_once!(mutate!, c), ratenoise_cache(integrator))
    return fit_noise_stages!(integrator, cache)
end

function SciMLBase.resize_non_user_cache!(integrator::SDEIntegrator, cache::NonIndexedZCache, n)
    return mutate_nonindexed_noise!(v -> resize_noise_buffer!(v, n), integrator, cache)
end

function SciMLBase.deleteat_non_user_cache!(integrator::SDEIntegrator, cache::NonIndexedZCache, idxs)
    return mutate_nonindexed_noise!(integrator, cache; deleted = idxs) do v
        deleteat!(v, idxs)
        return 1:0
    end
end

function SciMLBase.addat_non_user_cache!(integrator::SDEIntegrator, cache::NonIndexedZCache, idxs)
    return mutate_nonindexed_noise!(integrator, cache) do v
        SciMLBase.addat!(v, idxs)
        return idxs
    end
end
