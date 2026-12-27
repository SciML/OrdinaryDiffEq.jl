# This function calculates the largest eigenvalue
# (absolute value wise) by power iteration.
const RKCAlgs = Union{RKC, TSRKC2, TSRKC3, ESERK4, ESERK5, SERK2, ROCK2, ROCK4, RKL1, RKL2, RKG1, RKG2, DUMKA3}

function maxeig!(integrator, cache::OrdinaryDiffEqConstantCache)
    isfirst = integrator.iter == 1 || integrator.derivative_discontinuity
    (; t, dt, uprev, u, f, p, fsalfirst) = integrator
    maxiter = (integrator.alg isa Union{ESERK4, ESERK5, SERK2}) ? 100 : 50

    T = typeof(integrator.eigen_est)
    safe = (integrator.alg isa RKCAlgs) ? one(T) : T(1.2)
    # Initial guess for eigenvector `z`
    if isfirst
        if integrator.alg isa RKCAlgs
            z = fsalfirst
        else
            fz = fsalfirst
            z = f(fz, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        end
    else
        z = cache.zprev
    end
    # Perturbation
    u_norm = integrator.opts.internalnorm(uprev, t)
    z_norm = integrator.opts.internalnorm(z, t)
    pert = eps(u_norm)
    sqrt_pert = sqrt(pert)
    is_u_zero = u_norm == zero(u_norm)
    is_z_zero = z_norm == zero(z_norm)
    # Normalize `z` such that z-u lie in a circle
    if (!is_u_zero && !is_z_zero)
        dz_u = u_norm * sqrt_pert
        quot = dz_u / z_norm
        z = uprev + quot * z
    elseif !is_u_zero
        dz_u = u_norm * sqrt_pert
        z = uprev + uprev * dz_u
    elseif !is_z_zero
        dz_u = pert
        quot = dz_u / z_norm
        z *= quot
    else
        dz_u = pert
        z = dz_u * one.(z)
    end # endif
    # Start power iteration
    integrator.eigen_est = 0
    for iter in 1:maxiter
        fz = f(z, p, t)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        tmp = fz - fsalfirst
        Δ = integrator.opts.internalnorm(tmp, t)
        eig_prev = integrator.eigen_est
        integrator.eigen_est = Δ / dz_u * safe
        # Convergence
        if integrator.alg isa RKCAlgs # To match the constants given in the paper
            if iter >= 2 &&
                    abs(eig_prev - integrator.eigen_est) <
                    max(integrator.eigen_est, inv(abs(integrator.opts.dtmax))) * T(0.01)
                integrator.eigen_est *= T(1.2)
                # Store the eigenvector
                cache.zprev = z - uprev
                return true
            end
        else
            if iter >= 2 &&
                    abs(eig_prev - integrator.eigen_est) < integrator.eigen_est * T(0.05)
                # Store the eigenvector
                cache.zprev = z - uprev
                return true
            end
        end

        # Next `z`
        if Δ != zero(Δ)
            quot = dz_u / Δ
            z = uprev + quot * tmp
        else
            # An arbitrary change on `z`
            nind = length(z)
            if (nind != 1)
                ind = 1 + iter % nind
                # val = (uprev[ind] - (z[ind] - uprev[ind]))*one(eltype(z))*2
                _vec(z) .= _vec(z) .* (1 .- 2 .* ((1:length(z)) .== ind))
            else
                z = -z
            end
        end
    end
    return false
end

function maxeig!(integrator, cache::OrdinaryDiffEqMutableCache)
    isfirst = integrator.iter == 1 || integrator.derivative_discontinuity
    (; t, dt, uprev, u, f, p, fsalfirst) = integrator
    fz, z, atmp = cache.k, cache.tmp, cache.atmp
    ccache = cache.constantcache
    maxiter = (integrator.alg isa Union{ESERK4, ESERK5, SERK2}) ? 100 : 50
    T = typeof(integrator.eigen_est)
    safe = (integrator.alg isa RKCAlgs) ? one(T) : T(1.2)
    # Initial guess for eigenvector `z`
    if isfirst
        if integrator.alg isa RKCAlgs
            @.. z = fsalfirst
        else
            @.. fz = fsalfirst
            f(z, fz, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        end
    else
        @..  z = ccache.zprev
    end
    # Perturbation
    u_norm = integrator.opts.internalnorm(uprev, t)
    z_norm = integrator.opts.internalnorm(z, t)
    pert = eps(u_norm)
    sqrt_pert = sqrt(pert)
    is_u_zero = u_norm == zero(u_norm)
    is_z_zero = z_norm == zero(z_norm)
    # Normalize `z` such that z-u lie in a circle
    if (!is_u_zero && !is_z_zero)
        dz_u = u_norm * sqrt_pert
        quot = dz_u / z_norm
        @..  z = uprev + quot * z
    elseif !is_u_zero
        dz_u = u_norm * sqrt_pert
        @..  z = uprev + uprev * dz_u
    elseif !is_z_zero
        dz_u = pert
        quot = dz_u / z_norm
        @..  z *= quot
    else
        dz_u = pert
        @..  z = dz_u * one(eltype(z))
    end # endif
    # Start power iteration
    integrator.eigen_est = 0
    for iter in 1:maxiter
        f(fz, z, p, t)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        @..  atmp = fz - fsalfirst
        Δ = integrator.opts.internalnorm(atmp, t)
        eig_prev = integrator.eigen_est
        integrator.eigen_est = Δ / dz_u * safe
        # Convergence
        if integrator.alg isa RKCAlgs # To match the constants given in the paper
            if iter >= 2 &&
                    abs(eig_prev - integrator.eigen_est) <
                    max(integrator.eigen_est, inv(abs(integrator.opts.dtmax))) * T(0.01)
                integrator.eigen_est *= T(1.2)
                # Store the eigenvector
                @..  ccache.zprev = z - uprev
                return true
            end
        else
            if iter >= 2 &&
                    abs(eig_prev - integrator.eigen_est) < integrator.eigen_est * T(0.05)
                # Store the eigenvector
                @..  ccache.zprev = z - uprev
                return true
            end
        end
        # Next `z`
        if Δ != zero(Δ)
            quot = dz_u / Δ
            @..  z = uprev + quot * atmp
        else
            # An arbitrary change on `z`
            nind = length(uprev)
            if (nind != 1)
                ind = 1 + iter % nind
                # val = (uprev[ind] - (z[ind] - uprev[ind]))*one(eltype(z))
                _vec(z) .= _vec(z) .* (1 .- 2 .* ((1:length(z)) .== ind))
            else
                z = -z
            end
        end
    end
    return false
end

"""
    maybe_maxeig!(integrator, cache, alg) -> nothing

Update `integrator.eigen_est`. Uses `alg.eigen_est` when provided; otherwise
runs the power iteration (`maxeig!`), skipping it when the previous estimate is
still fresh: with `alg.eigen_est_interval > 1` the estimate is only recomputed
every `eigen_est_interval` steps, plus always on the first step, after step
rejections, and at discontinuities.
"""
function maybe_maxeig!(integrator, cache, alg)
    if alg.eigen_est !== nothing
        alg.eigen_est(integrator)
        return nothing
    end
    ccache = cache isa OrdinaryDiffEqConstantCache ? cache : cache.constantcache
    EEst = OrdinaryDiffEqCore.get_EEst(integrator)
    if ccache.eig_age >= alg.eigen_est_interval || integrator.iter <= 1 ||
            integrator.derivative_discontinuity || EEst > one(EEst)
        maxeig!(integrator, cache)
        ccache.eig_age = 1
    else
        ccache.eig_age += 1
    end
    return nothing
end

"""
    choosedeg!(cache) -> nothing

Calculate `mdeg = ms[deg_index]` (the degree of the Chebyshev polynomial)
and `cache.start` (the start index of recurrence parameters for that
degree), where `recf` are the `μ,κ` pairs
for the `mdeg` degree method. The `κ` for `stage-1` for every degree
is 0 therefore it's not included in `recf`
"""
function choosedeg!(cache::T) where {T}
    isconst = T <: OrdinaryDiffEqConstantCache
    isconst || (cache = cache.constantcache)
    start = 1
    @inbounds for i in 1:size(cache.ms, 1)
        if cache.ms[i] >= cache.mdeg
            cache.deg_index = i
            cache.mdeg = cache.ms[i]
            cache.start = start
            break
        end
        start += cache.ms[i] * 2 - 1
    end
    return nothing
end

function choosedeg_SERK!(integrator, cache::T) where {T}
    isconst = T <: OrdinaryDiffEqConstantCache
    isconst || (cache = cache.constantcache)
    (; ms) = cache
    start = 1
    @inbounds for i in 1:size(ms, 1)
        if ms[i] < cache.mdeg
            start += ms[i] + 1
        else
            cache.start = start
            cache.mdeg = ms[i]
            break
        end
    end
    if integrator.alg isa ESERK5
        if cache.mdeg <= 20
            cache.internal_deg = 2
        elseif cache.mdeg <= 50
            cache.internal_deg = 5
        elseif cache.mdeg <= 100
            cache.internal_deg = 10
        elseif cache.mdeg <= 500
            cache.internal_deg = 50
        elseif cache.mdeg <= 1000
            cache.internal_deg = 100
        elseif cache.mdeg <= 2000
            cache.internal_deg = 200
        end
    end

    if integrator.alg isa ESERK4
        if cache.mdeg <= 20
            cache.internal_deg = 2
        elseif cache.mdeg <= 100
            cache.internal_deg = 10
        elseif cache.mdeg <= 500
            cache.internal_deg = 25
        elseif cache.mdeg <= 1000
            cache.internal_deg = 100
        elseif cache.mdeg <= 4000
            cache.internal_deg = 200
        end
    end

    if integrator.alg isa SERK2
        cache.internal_deg = cache.mdeg ÷ 10
    end
    return nothing
end

"""
    choosedeg_DUMKA3!(integrator, cache) -> nothing

Set `deg_index` to the smallest allowed tabulated DUMKA3 degree whose real stability
interval covers `abs(dt) * eigen_est`. Oversize adaptive attempts are rejected before
stages (see `dumka3_reject_oversize!`); `dtnew_modification` caps accepted proposals.
"""
function choosedeg_DUMKA3!(integrator, cache::T) where {T}
    isconst = T <: OrdinaryDiffEqConstantCache
    isconst || (cache = cache.constantcache)
    z = abs(integrator.dt) * integrator.eigen_est
    i = cache.min_index
    while i < cache.max_index && z > DUMKA3_stab_reg[i]
        i += 1
    end
    cache.deg_index = i
    return nothing
end

"""
Reject an adaptive step that exceeds the max-degree stability bound, or throw for a
fixed oversize step. Returns `true` when the attempt should be aborted before stages.
"""
function dumka3_reject_oversize!(integrator, alg::DUMKA3)
    dtlim = _dumka3_stability_bound(alg) / integrator.eigen_est
    if abs(integrator.dt) <= dtlim
        return false
    end
    if !integrator.opts.adaptive
        throw(
            ArgumentError(
                "DUMKA3: |dt| * eigen_est = $(abs(integrator.dt) * integrator.eigen_est) exceeds the stability bound $(_dumka3_stability_bound(alg)) for the allowed stage range; reduce dt or increase max_stages"
            )
        )
    end
    # Prefactor so handle_force_stepfail! / post_newton_controller! lands on the signed bound.
    integrator.dt = integrator.tdir * dtlim * OrdinaryDiffEqCore.get_failfactor(integrator)
    integrator.force_stepfail = true
    return true
end
