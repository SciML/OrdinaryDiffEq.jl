# Core source trees before the rejection fix do not provide this hook.
@static if isdefined(OrdinaryDiffEqCore, :_singular_retry_overflows)
    _firk_retry_scale_overflows(dt, c) = !isfinite(constvalue(c) / constvalue(dt))

    function OrdinaryDiffEqCore._singular_retry_overflows(
            dt, cache::Union{RadauIIA3Cache, RadauIIA3ConstantCache}
        )
        (; α, β) = cache.tab
        return any(c -> _firk_retry_scale_overflows(dt, c), (α, β))
    end

    function OrdinaryDiffEqCore._singular_retry_overflows(
            dt, cache::Union{RadauIIA5Cache, RadauIIA5ConstantCache}
        )
        (; γ, α, β) = cache.tab
        return any(c -> _firk_retry_scale_overflows(dt, c), (γ, α, β))
    end

    function OrdinaryDiffEqCore._singular_retry_overflows(
            dt, cache::Union{RadauIIA9Cache, RadauIIA9ConstantCache}
        )
        (; γ, α1, β1, α2, β2) = cache.tab
        return any(c -> _firk_retry_scale_overflows(dt, c), (γ, α1, β1, α2, β2))
    end

    function OrdinaryDiffEqCore._singular_retry_overflows(
            dt, cache::AdaptiveRadauConstantCache
        )
        (; γ, α, β) = cache.tabs[cache.index]
        return _firk_retry_scale_overflows(dt, γ) ||
            any(c -> _firk_retry_scale_overflows(dt, c), α) ||
            any(c -> _firk_retry_scale_overflows(dt, c), β)
    end

    function OrdinaryDiffEqCore._singular_retry_overflows(dt, cache::AdaptiveRadauCache)
        (; γ, α, β) = cache.tabs[cache.index]
        # The in-place method stores the real and imaginary scales in time precision.
        dt_val = constvalue(dt)
        scale_type = typeof(constvalue(zero(eltype(cache.αdt))))
        overflows(c) = !isfinite(convert(scale_type, constvalue(c) / dt_val))
        return _firk_retry_scale_overflows(dt_val, γ) || any(overflows, α) || any(overflows, β)
    end
end

# Matches the Newton solve, which does not treat a `Default` retcode as a failure.
_linsolve_failed(linres) = !SciMLBase.successful_retcode(linres.retcode) &&
    linres.retcode != SciMLBase.ReturnCode.Default

# Inspect every result in a batch so a later solve can still record singularity.
function _linsolve_failed(integrator, linres)
    if _linsolve_failed(linres)
        linres.retcode === SciMLBase.ReturnCode.Singular &&
            OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        return true
    end
    return false
end

const FIRK_MEASURE_EVERY = 16 #oldest the θ measurement can be
const FIRK_JAGE_MAX = 50 #oldest the jac can be (backstop only)
# tuned on vdp/rober/orego/hires/bruss.
const FIRK_REUSE_FACTOR = 5

# Reuse J only when a fresh measurement shows contraction FIRK_REUSE_FACTOR times
# better than the stopping threshold κ.
firk_reuse_cutoff(cache, alg, κ) = κ / FIRK_REUSE_FACTOR

firk_jage(cache) = 0 #jac age
function firk_jage(cache::Union{RadauIIA3Cache, RadauIIA5Cache, RadauIIA9Cache, AdaptiveRadauCache})
    return cache.jage
end

"""
    firk_initial_η(cache, dt, κ, operator_changed)

The contraction estimate a step starts with

In the stiff limit the simplified-Newton iteration matrix is `W⁻¹(J - J_true)` with
`W = J - (γ/dt)M`, so `‖W⁻¹‖ ≈ (dt/γ)‖M⁻¹‖` and θ scales linearly with dt for a
fixed Jacobian error. So carry the last measurement rescaled by `dt/dt_meas`.
"""
function firk_initial_η(cache, dt, κ, operator_changed)
    T = typeof(cache.ηold)
    # `value` strips Dual/Measurement wrappers off the step sizes. θ is a convergence
    # diagnostic that steers control flow, not a differentiated quantity, and `ηold` is
    # a plain real — under ForwardDiff with a Dual `dt` the ratio would otherwise be a
    # Dual and fail to convert.
    θ = if operator_changed || iszero(cache.θ_meas) || iszero(cache.dt_meas)
        one(T)
    else
        convert(T, cache.θ_meas * abs(value(dt) / value(cache.dt_meas)))
    end
    θ = min(θ, convert(T, 0.99))
    return max(θ / (1 - θ), convert(T, κ))
end

function do_newJ(integrator, alg, cache, repeat_step)::Bool # for FIRK
    integrator.iter <= 1 && return true
    repeat_step && return false
    if cache isa AdaptiveRadauCache && !integrator.opts.adaptive
        f = integrator.f
        return !(
            !integrator.derivative_discontinuity &&
                f isa SciMLBase.ODEFunction && f.W_prototype === nothing &&
                cache.J isa SciMLOperators.MatrixOperator && SciMLOperators.isconstant(cache.J) &&
                SciMLOperators.isconstant(f.mass_matrix)
        )
    end
    first(islinearfunction(integrator)) && return false
    integrator.opts.adaptive || return true
    alg_can_repeat_jac(alg) || return true
    integrator.derivative_discontinuity && return true
    # below is Newton specific logic, so we return non-Newton algs here
    alg isa NewtonAlgorithm || return true
    firk_jage(cache) >= FIRK_JAGE_MAX && return true
    nlstatus = cache.status
    Int8(nlstatus) < 0 && return true
    # no reuse when the cutoff is 0
    fast_convergence_cutoff = alg.fast_convergence_cutoff
    iszero(fast_convergence_cutoff) && return true
    # reuse J when there is fast convergence
    fastconvergence = nlstatus === FastConvergence
    return !fastconvergence
end

function do_newW(integrator, nlsolver, new_jac, W_dt)::Bool # for FIRK
    nlsolver === nothing && return true
    new_jac && return true
    # reuse W when the change in stepsize is small enough
    dt = integrator.dt
    smallstepchange = abs((dt - W_dt) / W_dt) <= get_new_W_γdt_cutoff(nlsolver)
    return !smallstepchange
end

function firk_W!(W, J, mass_matrix, scale)
    @inbounds for II in CartesianIndices(J)
        W[II] = muladd(scale, mass_matrix[Tuple(II)...], J[II])
    end
    return W
end

# Sparse W: merge J's stored pattern with the mass matrix's contribution column by
# column. Positions in J's pattern are always kept (matching entrywise setindex!,
# which stores the computed value even when it is zero); positions only in the mass
# pattern are kept when `v !== zero(v)`, the same predicate `setindex!` uses to
# insert into an unstored position (`-0.0` counts as nonzero). Values use the same
# `muladd` formula as the entrywise loop.
function firk_W!(
        W::SparseMatrixCSC, J::SparseMatrixCSC,
        mass_matrix::Union{UniformScaling, Diagonal}, scale
    )
    m, n = size(J)
    jr = rowvals(J)
    jv = nonzeros(J)
    colptr = Vector{Int}(undef, n + 1)
    rowval = Vector{Int}(undef, nnz(J) + n)
    nzval = Vector{eltype(W)}(undef, nnz(J) + n)
    idx = 1
    @inbounds for col in 1:n
        colptr[col] = idx
        mval = mass_matrix[col, col]
        emitted = false
        for k in nzrange(J, col)
            row = jr[k]
            if !emitted && row > col
                v = muladd(scale, mval, zero(eltype(J)))
                if v !== zero(v)
                    rowval[idx] = col
                    nzval[idx] = v
                    idx += 1
                end
                emitted = true
            end
            rowval[idx] = row
            nzval[idx] = muladd(scale, mass_matrix[row, col], jv[k])
            emitted |= row == col
            idx += 1
        end
        if !emitted
            v = muladd(scale, mval, zero(eltype(J)))
            if v !== zero(v)
                rowval[idx] = col
                nzval[idx] = v
                idx += 1
            end
        end
    end
    colptr[n + 1] = idx
    return copyto!(
        W,
        SparseMatrixCSC(m, n, colptr, resize!(rowval, idx - 1), resize!(nzval, idx - 1))
    )
end

function firk_W!(W::SparseMatrixCSC, J::SparseMatrixCSC, mass_matrix::SparseMatrixCSC, scale)
    m, n = size(J)
    jr = rowvals(J)
    jv = nonzeros(J)
    mr = rowvals(mass_matrix)
    mv = nonzeros(mass_matrix)
    colptr = Vector{Int}(undef, n + 1)
    rowval = Vector{Int}(undef, nnz(J) + nnz(mass_matrix))
    nzval = Vector{eltype(W)}(undef, nnz(J) + nnz(mass_matrix))
    idx = 1
    @inbounds for col in 1:n
        colptr[col] = idx
        j = first(nzrange(J, col))
        jend = last(nzrange(J, col))
        a = first(nzrange(mass_matrix, col))
        aend = last(nzrange(mass_matrix, col))
        while j <= jend || a <= aend
            if a > aend || (j <= jend && jr[j] < mr[a])
                rowval[idx] = jr[j]
                nzval[idx] = muladd(scale, zero(eltype(mass_matrix)), jv[j])
                idx += 1
                j += 1
            elseif j > jend || mr[a] < jr[j]
                v = muladd(scale, mv[a], zero(eltype(J)))
                if v !== zero(v)
                    rowval[idx] = mr[a]
                    nzval[idx] = v
                    idx += 1
                end
                a += 1
            else
                rowval[idx] = jr[j]
                nzval[idx] = muladd(scale, mv[a], jv[j])
                idx += 1
                j += 1
                a += 1
            end
        end
    end
    colptr[n + 1] = idx
    return copyto!(
        W,
        SparseMatrixCSC(m, n, colptr, resize!(rowval, idx - 1), resize!(nzval, idx - 1))
    )
end

function initialize!(integrator, cache::RadauIIA3ConstantCache)
    integrator.kshortsize = 4
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t) # Pre-start fsal
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    # Avoid undefined entries if k is an array of arrays
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.k[3] = zero(integrator.fsalfirst)
    integrator.k[4] = zero(integrator.fsalfirst)
    cache.cont1 = cache.cont2 = zero(integrator.u)
    return nothing
end

function initialize!(integrator, cache::RadauIIA3Cache)
    integrator.kshortsize = 4 #2 for fsalfirst and fsallast and 3 for the collocation terms
    resize!(integrator.k, integrator.kshortsize)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.k[3] = zero(integrator.fsallast)
    integrator.k[4] = zero(integrator.fsallast)
    recursivefill!(cache.cont1, false)
    recursivefill!(cache.cont2, false)
    integrator.f(integrator.fsalfirst, integrator.uprev, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    if integrator.opts.adaptive
        (; abstol, reltol) = integrator.opts
        if reltol isa Number
            cache.rtol = reltol^(3 / 4) / 10
            cache.atol = cache.rtol * (abstol / reltol)
        else
            @.. cache.rtol = reltol^(3 / 4) / 10
            @.. cache.atol = cache.rtol * (abstol / reltol)
        end
    end
    return nothing
end

function initialize!(integrator, cache::RadauIIA5ConstantCache)
    integrator.kshortsize = 5
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t) # Pre-start fsal
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    # Avoid undefined entries if k is an array of arrays
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.k[3] = zero(integrator.fsalfirst)
    integrator.k[4] = zero(integrator.fsalfirst)
    integrator.k[5] = zero(integrator.fsalfirst)
    cache.cont1 = cache.cont2 = cache.cont3 = zero(integrator.u)
    return nothing
end

function initialize!(integrator, cache::RadauIIA5Cache)
    integrator.kshortsize = 5 #2 for fsalfirst and fsallast and 3 for the collocation terms
    resize!(integrator.k, integrator.kshortsize)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.k[3] = zero(integrator.fsallast)
    integrator.k[4] = zero(integrator.fsallast)
    integrator.k[5] = zero(integrator.fsallast)
    recursivefill!(cache.cont1, false)
    recursivefill!(cache.cont2, false)
    recursivefill!(cache.cont3, false)
    integrator.f(integrator.fsalfirst, integrator.uprev, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    if integrator.opts.adaptive
        (; abstol, reltol) = integrator.opts
        if reltol isa Number
            cache.rtol = reltol^(2 / 3) / 10
            cache.atol = cache.rtol * (abstol / reltol)
        else
            @.. cache.rtol = reltol^(2 / 3) / 10
            @.. cache.atol = cache.rtol * (abstol / reltol)
        end
    end
    return nothing
end

function initialize!(integrator, cache::RadauIIA9ConstantCache)
    integrator.kshortsize = 7
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t) # Pre-start fsal
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    # Avoid undefined entries if k is an array of arrays
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.k[3] = zero(integrator.fsalfirst)
    integrator.k[4] = zero(integrator.fsalfirst)
    integrator.k[5] = zero(integrator.fsalfirst)
    integrator.k[6] = zero(integrator.fsalfirst)
    integrator.k[7] = zero(integrator.fsalfirst)
    cache.cont1 = cache.cont2 = cache.cont3 = cache.cont4 = cache.cont5 = zero(integrator.u)
    return nothing
end

function initialize!(integrator, cache::RadauIIA9Cache)
    integrator.kshortsize = 7
    resize!(integrator.k, integrator.kshortsize)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.k[3] = similar(integrator.fsallast)
    integrator.k[4] = similar(integrator.fsallast)
    integrator.k[5] = similar(integrator.fsallast)
    integrator.k[6] = similar(integrator.fsallast)
    integrator.k[7] = similar(integrator.fsallast)
    for c in (cache.cont1, cache.cont2, cache.cont3, cache.cont4, cache.cont5)
        recursivefill!(c, false)
    end
    integrator.f(integrator.fsalfirst, integrator.uprev, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    if integrator.opts.adaptive
        (; abstol, reltol) = integrator.opts
        if reltol isa Number
            cache.rtol = reltol^(3 / 5) / 10
            cache.atol = cache.rtol * (abstol / reltol)
        else
            @.. cache.rtol = reltol^(3 / 5) / 10
            @.. cache.atol = cache.rtol * (abstol / reltol)
        end
    end
    return nothing
end


function newton_tolerance(κ, rtol, num_stages)
    r = rtol isa Number ? rtol : minimum(rtol)
    fnewt = max(10 * eps(one(r)) / r, min(3 // 100, r^((num_stages - 1) / (num_stages + 1))))
    return convert(typeof(κ), fnewt)
end

function initialize!(integrator, cache::AdaptiveRadauConstantCache)
    # `integrator.alg` is the `CompositeAlgorithm` when this method is a composite
    # member, and that has no `max_order`.
    max_stages = (unwrap_alg(integrator, true).max_order - 1) ÷ 4 * 2 + 1
    integrator.kshortsize = max_stages + 2
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t) # Pre-start fsal
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    # Avoid undefined entries if k is an array of arrays
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    for i in 3:(max_stages + 2)
        integrator.k[i] = zero(integrator.fsallast)
        cache.cont[i - 2] = zero(integrator.u)
    end
    return nothing
end

function initialize!(integrator, cache::AdaptiveRadauCache)
    # See the constant-cache `initialize!` above: unwrap before reading `max_order`.
    max_stages = (unwrap_alg(integrator, true).max_order - 1) ÷ 4 * 2 + 1
    integrator.kshortsize = max_stages + 2
    resize!(integrator.k, integrator.kshortsize)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    # zero, not `similar`: the stage-value slots above the starting `num_stages` are read
    # by the extrapolated initial guess as soon as the controller raises the stage count,
    # before anything has written them
    for i in 3:(max_stages + 2)
        integrator.k[i] = zero(integrator.fsallast)
        recursivefill!(cache.cont[i - 2], false)
    end
    integrator.f(integrator.fsalfirst, integrator.uprev, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    return nothing
end

@muladd function perform_step!(integrator, cache::RadauIIA3ConstantCache)
    (; t, dt, uprev, u, f, p, k) = integrator
    (; T11, T12, T21, T22, TI11, TI12, TI21, TI22) = cache.tab
    (; c1, c2, α, β, e1, e2) = cache.tab
    (; κ) = cache
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)
    (; maxiters) = alg
    mass_matrix = integrator.f.mass_matrix

    # precalculations
    rtol = @. reltol^(3 / 4) / 10
    atol = @. rtol * (abstol / reltol)
    αdt, βdt = α / dt, β / dt
    J = calc_J(integrator, cache)

    c1m1 = c1 - 1
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        uzero = map(zero, u)
        z1 = @.. uzero
        z2 = @.. uzero
        w1 = @.. uzero
        w2 = @.. uzero
        integrator.k[3] = uzero
        integrator.k[4] = uzero
        cache.cont1 = cache.cont2 = uzero
    else
        c2′ = dt / cache.dtprev
        c1′ = c1 * c2′
        k3 = (cache.cont1 - cache.cont2) / c1m1
        k4 = k3 - (cache.cont1 / c1)
        z1 = @.. c1′ * (k3 + (c1′ - c1m1) * k4)
        z2 = @.. c2′ * (k3 + (c2′ - c1m1) * k4)
        w1 = @.. TI11 * z1 + TI12 * z2
        w2 = @.. TI21 * z1 + TI22 * z2
    end

    if u isa Number
        LU1 = -(αdt + βdt * im) * mass_matrix + J
    else
        LU1 = lu(-(αdt + βdt * im) * mass_matrix + J; check = false)
    end
    integrator.stats.nw += 1
    if !issuccess_W(LU1)
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        cache.status = Divergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end

    # Newton iteration
    # Initialize variables for JET
    ndw = one(eltype(u))
    ff1 = zero(u)
    ff2 = zero(u)
    η = firk_initial_η(cache, dt, κ, false)
    must_measure = cache.nomeas >= FIRK_MEASURE_EVERY
    fail_convergence = true
    iter = 0
    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1
        # evaluate function
        ff1 = f(uprev + z1, p, t + c1 * dt)
        ff2 = f(uprev + z2, p, t + c2 * dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 2)

        fw1 = @. TI11 * ff1 + TI12 * ff2
        fw2 = @. TI21 * ff1 + TI22 * ff2

        if mass_matrix isa UniformScaling
            Mw1 = @. mass_matrix.λ * w1
            Mw2 = @. mass_matrix.λ * w2
        else
            Mw1 = mass_matrix * w1
            Mw2 = mass_matrix * w2
        end

        rhs1 = @. fw1 - αdt * Mw1 + βdt * Mw2
        rhs2 = @. fw2 - βdt * Mw1 - αdt * Mw2
        dw12 = _reshape(LU1 \ _vec(@. rhs1 + rhs2 * im), axes(u))
        integrator.stats.nsolve += 1
        dw1 = real(dw12)
        dw2 = imag(dw12)

        # compute norm of residuals
        ndwprev = ndw
        atmp1 = calculate_residuals(dw1, uprev, u, atol, rtol, internalnorm, t)
        atmp2 = calculate_residuals(dw2, uprev, u, atol, rtol, internalnorm, t)
        ndw = internalnorm(atmp1, t) + internalnorm(atmp2, t)

        # check divergence (not in initial step)
        if iter > 1
            θ = ndw / ndwprev
            (diverge = θ > 1) && (cache.status = Divergence)
            (veryslowconvergence = ndw * θ^(maxiters - iter) > κ * (1 - θ)) &&
                (cache.status = VerySlowConvergence)
            if diverge || veryslowconvergence
                break
            end
            η = θ / (1 - θ)
            cache.θ_meas = θ
            cache.dt_meas = dt
            cache.nomeas = 0
        end

        w1 = @. w1 - dw1
        w2 = @. w2 - dw2

        # transform `w` to `z`
        z1 = @. T11 * w1 + T12 * w2
        z2 = @. T21 * w1 + T22 * w2

        # check stopping criterion
        if η * ndw < κ && (iter > 1 || iszero(ndw) || !must_measure)
            # Newton method converges
            cache.status = η < firk_reuse_cutoff(cache, alg, κ) ? FastConvergence :
                Convergence
            fail_convergence = false
            break
        end
    end

    cache.ηold = η
    cache.iter = iter
    cache.iter == 1 && (cache.nomeas += 1)
    cache.jage += 1

    u = @. uprev + z2

    if adaptive
        utilde = @. dt * (e1 * ff1 + e2 * ff2)
        atmp = calculate_residuals(utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
    end

    # dense output, also of a rejected step; the next initial guess reads `cont`
    integrator.k[3] = z1
    integrator.k[4] = z2
    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        cache.cont1 = z1
        cache.cont2 = z2
    end

    integrator.fsallast = f(u, p, t + dt)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.u = u
    return
end

@muladd function perform_step!(integrator, cache::RadauIIA3Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p, fsallast, fsalfirst, k) = integrator
    (; T11, T12, T21, T22, TI11, TI12, TI21, TI22) = cache.tab
    (; c1, c2, α, β, e1, e2) = cache.tab
    (; κ) = cache
    (; z1, z2, w1, w2, dw12, cubuff, k, k2, fw1, fw2, J, W1, tmp, atmp, jac_config, rtol, atol) = cache
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)
    (; maxiters) = alg
    mass_matrix = integrator.f.mass_matrix
    # precalculations
    αdt, βdt = α / dt, β / dt
    (new_jac = do_newJ(integrator, alg, cache, repeat_step)) &&
        (firk_new_J!(J, W1, integrator, cache); cache.W_γdt = dt; cache.jage = 0)
    new_W = do_newW(integrator, alg, new_jac, cache.W_γdt)
    new_W && (cache.W_γdt = dt)
    operator_changed = new_jac || new_W
    if is_lazy_W(W1)
        set_W_gamma!(W1, αdt + βdt * im)
        integrator.stats.nw += 1
    elseif new_W
        firk_W!(W1, J, mass_matrix, -(αdt + βdt * im))
        integrator.stats.nw += 1
    end

    c1m1 = c1 - 1
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        uzero = zero(eltype(u))
        @.. z1 = uzero
        @.. z2 = uzero
        @.. w1 = uzero
        @.. w2 = uzero
        @.. integrator.k[3] = uzero
        @.. integrator.k[4] = uzero
        @.. cache.cont1 = uzero
        @.. cache.cont2 = uzero
    else
        c2′ = dt / cache.dtprev
        c1′ = c1 * c2′
        k3 = (cache.cont1 - cache.cont2) / c1m1
        k4 = k3 - (cache.cont1 / c1)
        @.. z1 = c1′ * (k3 + (c1′ - c1m1) * k4)
        @.. z2 = c2′ * (k3 + (c2′ - c1m1) * k4)
        @.. w1 = TI11 * z1 + TI12 * z2
        @.. w2 = TI21 * z1 + TI22 * z2
    end

    # Newton iteration
    # Initialize variables for JET
    ndw = one(eltype(u))
    η = firk_initial_η(cache, dt, κ, operator_changed)
    must_measure = cache.nomeas >= FIRK_MEASURE_EVERY
    fail_convergence = true
    iter = 0
    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1
        # evaluate function
        @. tmp = uprev + z1
        f(fsallast, tmp, p, t + c1 * dt)
        @. tmp = uprev + z2
        f(k2, tmp, p, t + c2 * dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 2)

        @. fw1 = TI11 * fsallast + TI12 * k2
        @. fw2 = TI21 * fsallast + TI22 * k2

        if mass_matrix === I
            Mw1 = w1
            Mw2 = w2
        elseif mass_matrix isa UniformScaling
            mul!(z1, mass_matrix.λ, w1)
            mul!(z2, mass_matrix.λ, w2)
            Mw1 = z1
            Mw2 = z2
        else
            mul!(z1, mass_matrix, w1)
            mul!(z2, mass_matrix, w2)
            Mw1 = z1
            Mw2 = z2
        end

        @. cubuff = complex(fw1 - αdt * Mw1 + βdt * Mw2, fw2 - βdt * Mw1 - αdt * Mw2)
        # Only hand `A = W1` to the linear solver when W was actually rebuilt this
        # step; otherwise W1 still holds the factorization from the previous step
        # and re-factorizing it corrupts the solve.  Matches RadauIIA5/9 and
        # AdaptiveRadau.
        needfactor = iter == 1 && new_W

        linsolve = cache.linsolve

        if needfactor
            linres = dolinsolve(
                integrator, linsolve; A = W1, b = _vec(cubuff),
                linu = _vec(dw12)
            )
        else
            linres = dolinsolve(
                integrator, linsolve; A = nothing, b = _vec(cubuff),
                linu = _vec(dw12)
            )
        end

        drain_jvp_count!(integrator, alg, W1)
        integrator.stats.nsolve += 1
        if _linsolve_failed(integrator, linres)
            cache.status = Divergence
            break
        end
        dw1 = real(dw12)
        dw2 = imag(dw12)

        # compute norm of residuals
        ndwprev = ndw
        calculate_residuals!(atmp, dw1, uprev, u, atol, rtol, internalnorm, t)
        ndw1 = internalnorm(atmp, t)
        calculate_residuals!(atmp, dw2, uprev, u, atol, rtol, internalnorm, t)
        ndw2 = internalnorm(atmp, t)
        ndw = ndw1 + ndw2

        # check divergence (not in initial step)
        if iter > 1
            θ = ndw / ndwprev
            (diverge = θ > 2) && (cache.status = Divergence)
            if diverge
                break
            end
            η = θ / (1 - θ)
            cache.θ_meas = θ
            cache.dt_meas = dt
            cache.nomeas = 0
        end

        @. w1 = w1 - dw1
        @. w2 = w2 - dw2

        # transform `w` to `z`
        @. z1 = T11 * w1 + T12 * w2
        @. z2 = T21 * w1 + T22 * w2

        # check stopping criterion
        if η * ndw < κ && (iter > 1 || iszero(ndw) || !must_measure)
            # Newton method converges
            cache.status = η < firk_reuse_cutoff(cache, alg, κ) ? FastConvergence :
                Convergence
            fail_convergence = false
            break
        end
    end
    if fail_convergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end
    cache.ηold = η
    cache.iter = iter
    cache.iter == 1 && (cache.nomeas += 1)
    cache.jage += 1

    @. u = uprev + z2

    if adaptive
        utilde = w2
        @. utilde = dt * (e1 * fsallast + e2 * k2)
        calculate_residuals!(atmp, utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
    end

    # dense output, also of a rejected step; the next initial guess reads `cont`
    integrator.k[3] .= z1
    integrator.k[4] .= z2
    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        @.. cache.cont1 = z1
        @.. cache.cont2 = z2
    end

    f(fsallast, u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    return
end

@muladd function perform_step!(
        integrator, cache::RadauIIA5ConstantCache,
        repeat_step = false
    )
    (; t, dt, uprev, u, f, p, k) = integrator
    (;
        T11, T12, T13, T21, T22, T23, T31, TI11, TI12, TI13,
        TI21, TI22, TI23, TI31, TI32, TI33,
    ) = cache.tab
    (; c1, c2, γ, α, β, e1, e2, e3) = cache.tab
    (; κ, cont1, cont2, cont3) = cache
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)
    (; maxiters) = alg
    mass_matrix = integrator.f.mass_matrix

    # precalculations
    rtol = @.. reltol^(2 / 3) / 10
    atol = @.. rtol * (abstol / reltol)
    c1m1 = c1 - 1
    c2m1 = c2 - 1
    c1mc2 = c1 - c2
    γdt, αdt, βdt = γ / dt, α / dt, β / dt
    J = calc_J(integrator, cache)
    if u isa Number
        LU1 = -γdt * mass_matrix + J
        LU2 = -(αdt + βdt * im) * mass_matrix + J
    else
        LU1 = lu(-γdt * mass_matrix + J; check = false)
        LU2 = lu(-(αdt + βdt * im) * mass_matrix + J; check = false)
    end
    integrator.stats.nw += 1
    if !issuccess_W(LU1) || !issuccess_W(LU2)
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        cache.status = Divergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end

    # TODO better initial guess
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        uzero = map(zero, u)
        z1 = @.. uzero
        z2 = @.. uzero
        z3 = @.. uzero
        w1 = @.. uzero
        w2 = @.. uzero
        w3 = @.. uzero
        integrator.k[3] = uzero
        integrator.k[4] = uzero
        integrator.k[5] = uzero
        cache.cont1 = cache.cont2 = cache.cont3 = uzero
    else
        c3′ = dt / cache.dtprev
        c1′ = c1 * c3′
        c2′ = c2 * c3′
        z1 = cache.cont1
        z2 = cache.cont2
        z3 = cache.cont3
        k1 = (z2 - z3) / c2m1 #first derivative on [c2, 1]
        tmp = (z1 - z2) / c1mc2 #first derivative on [c1, c2]
        k2 = (tmp - k1) / c1m1 #second derivative on [c1, 1]
        k3 = k2 - (tmp - z1 / c1) / c2 #third derivative on [0, c2]

        z1 = @.. c1′ * (
            k1 +
                (c1′ - c2m1) * (k2 + (c1′ - c1m1) * k3)
        )
        z2 = @.. c2′ * (
            k1 +
                (c2′ - c2m1) * (k2 + (c2′ - c1m1) * k3)
        )
        z3 = @.. c3′ * (
            k1 +
                (c3′ - c2m1) * (k2 + (c3′ - c1m1) * k3)
        )
        w1 = @.. TI11 * z1 + TI12 * z2 + TI13 * z3
        w2 = @.. TI21 * z1 + TI22 * z2 + TI23 * z3
        w3 = @.. TI31 * z1 + TI32 * z2 + TI33 * z3
    end

    # Newton iteration
    # Initialize variables for JET
    ndw = one(eltype(u))
    η = firk_initial_η(cache, dt, κ, false)
    must_measure = cache.nomeas >= FIRK_MEASURE_EVERY
    fail_convergence = true
    iter = 0
    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1

        # evaluate function
        ff1 = f(uprev + z1, p, t + c1 * dt)
        ff2 = f(uprev + z2, p, t + c2 * dt)
        ff3 = f(uprev + z3, p, t + dt) # c3 = 1
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 3)

        fw1 = @.. TI11 * ff1 + TI12 * ff2 + TI13 * ff3
        fw2 = @.. TI21 * ff1 + TI22 * ff2 + TI23 * ff3
        fw3 = @.. TI31 * ff1 + TI32 * ff2 + TI33 * ff3

        if mass_matrix isa UniformScaling # `UniformScaling` doesn't play nicely with broadcast
            Mw1 = @.. mass_matrix.λ * w1
            Mw2 = @.. mass_matrix.λ * w2
            Mw3 = @.. mass_matrix.λ * w3
        else
            Mw1 = mass_matrix * w1
            Mw2 = mass_matrix * w2
            Mw3 = mass_matrix * w3
        end

        rhs1 = @.. fw1 - γdt * Mw1
        rhs2 = @.. fw2 - αdt * Mw2 + βdt * Mw3
        rhs3 = @.. fw3 - βdt * Mw2 - αdt * Mw3
        dw1 = _reshape(LU1 \ _vec(rhs1), axes(u))
        dw23 = _reshape(LU2 \ _vec(@.. rhs2 + rhs3 * im), axes(u))
        integrator.stats.nsolve += 2
        dw2 = real(dw23)
        dw3 = imag(dw23)

        # compute norm of residuals
        ndwprev = ndw
        atmp1 = calculate_residuals(dw1, uprev, u, atol, rtol, internalnorm, t)
        atmp2 = calculate_residuals(dw2, uprev, u, atol, rtol, internalnorm, t)
        atmp3 = calculate_residuals(dw3, uprev, u, atol, rtol, internalnorm, t)
        ndw = internalnorm(atmp1, t) + internalnorm(atmp2, t) + internalnorm(atmp3, t)
        # check divergence (not in initial step)
        if iter > 1
            θ = ndw / ndwprev
            (diverge = θ > 1) && (cache.status = Divergence)
            (veryslowconvergence = ndw * θ^(maxiters - iter) > κ * (1 - θ)) &&
                (cache.status = VerySlowConvergence)
            if diverge || veryslowconvergence
                break
            end
            η = θ / (1 - θ)
            cache.θ_meas = θ
            cache.dt_meas = dt
            cache.nomeas = 0
        end

        w1 = @.. w1 - dw1
        w2 = @.. w2 - dw2
        w3 = @.. w3 - dw3

        # transform `w` to `z`
        z1 = @.. T11 * w1 + T12 * w2 + T13 * w3
        z2 = @.. T21 * w1 + T22 * w2 + T23 * w3
        z3 = @.. T31 * w1 + w2           # T32 = 1, T33 = 0

        # check stopping criterion
        if η * ndw < κ && (iter > 1 || iszero(ndw) || !must_measure)
            # Newton method converges
            cache.status = η < firk_reuse_cutoff(cache, alg, κ) ? FastConvergence :
                Convergence
            fail_convergence = false
            break
        end
    end
    if fail_convergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end
    cache.ηold = η
    cache.iter = iter
    cache.iter == 1 && (cache.nomeas += 1)
    cache.jage += 1

    u = @.. uprev + z3

    if adaptive
        e1dt, e2dt, e3dt = e1 / dt, e2 / dt, e3 / dt
        tmp = @.. e1dt * z1 + e2dt * z2 + e3dt * z3
        !_is_identity_massmatrix(mass_matrix) && (tmp = mass_matrix * tmp)
        utilde = @.. integrator.fsalfirst + tmp
        if alg.smooth_est
            utilde = _reshape(LU1 \ _vec(utilde), axes(u))
            integrator.stats.nsolve += 1
        end
        # RadauIIA5 needs a transformed rtol and atol see
        # https://github.com/luchr/ODEInterface.jl/blob/0bd134a5a358c4bc13e0fb6a90e27e4ee79e0115/src/radau5.f#L399-L421
        atmp = calculate_residuals(utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))

        if !(OrdinaryDiffEqCore.get_EEst(integrator) < oneunit(OrdinaryDiffEqCore.get_EEst(integrator))) && integrator.iter == 1 ||
                integrator.derivative_discontinuity
            f0 = f(uprev .+ utilde, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            utilde = @.. f0 + tmp
            alg.smooth_est && (utilde = LU1 \ utilde; integrator.stats.nsolve += 1)
            atmp = calculate_residuals(utilde, uprev, u, atol, rtol, internalnorm, t)
            OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
        end
    end

    # dense output, also of a rejected step; the next initial guess reads `cont`
    integrator.k[3] = z1
    integrator.k[4] = z2
    integrator.k[5] = z3
    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        cache.cont1 = z1
        cache.cont2 = z2
        cache.cont3 = z3
    end

    integrator.fsallast = f(u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.u = u
    return
end

@muladd function perform_step!(integrator, cache::RadauIIA5Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p, fsallast, fsalfirst, k) = integrator
    (;
        T11, T12, T13, T21, T22, T23, T31, TI11, TI12, TI13,
        TI21, TI22, TI23, TI31, TI32, TI33,
    ) = cache.tab
    (; c1, c2, γ, α, β, e1, e2, e3) = cache.tab
    (; κ) = cache
    linres1 = nothing
    (; z1, z2, z3, w1, w2, w3, dw1, ubuff, dw23, cubuff, k, k1, k2, k3, fw1, fw2, fw3, J, W1, W2, tmp, atmp, jac_config, linsolve1, linsolve2, rtol, atol) = cache
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)
    (; maxiters) = alg
    mass_matrix = integrator.f.mass_matrix

    # precalculations
    c1m1 = c1 - 1
    c2m1 = c2 - 1
    c1mc2 = c1 - c2
    γdt, αdt, βdt = γ / dt, α / dt, β / dt
    (new_jac = do_newJ(integrator, alg, cache, repeat_step)) &&
        (firk_new_J!(J, W1, integrator, cache, W2); cache.W_γdt = dt; cache.jage = 0)
    new_W = do_newW(integrator, alg, new_jac, cache.W_γdt)
    new_W && (cache.W_γdt = dt)
    operator_changed = new_jac || new_W
    if is_lazy_W(W1)
        set_W_gamma!(W1, γdt)
        set_W_gamma!(W2, αdt + βdt * im)
        integrator.stats.nw += 1
    elseif new_W
        firk_W!(W1, J, mass_matrix, -γdt)
        firk_W!(W2, J, mass_matrix, -(αdt + βdt * im))
        integrator.stats.nw += 1
    end

    # TODO better initial guess
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        uzero = zero(eltype(u))
        @.. z1 = uzero
        @.. z2 = uzero
        @.. z3 = uzero
        @.. w1 = uzero
        @.. w2 = uzero
        @.. w3 = uzero
        @.. integrator.k[3] = uzero
        @.. integrator.k[4] = uzero
        @.. integrator.k[5] = uzero
        @.. cache.cont1 = uzero
        @.. cache.cont2 = uzero
        @.. cache.cont3 = uzero
    else
        c3′ = dt / cache.dtprev
        c1′ = c1 * c3′
        c2′ = c2 * c3′
        @.. z1 = cache.cont1
        @.. z2 = cache.cont2
        @.. z3 = cache.cont3
        @.. k1 = (z2 - z3) / c2m1 #first derivative on [c2, 1]
        @.. tmp = (z1 - z2) / c1mc2 #first derivative on [c1, c2]
        @.. k2 = (tmp - k1) / c1m1 #second derivative on [c1, 1]
        @.. k3 = k2 - (tmp - z1 / c1) / c2 #third derivative on [0, c2]

        @.. z1 = c1′ * (
            k1 +
                (c1′ - c2m1) * (k2 + (c1′ - c1m1) * k3)
        )
        @.. z2 = c2′ * (
            k1 +
                (c2′ - c2m1) * (k2 + (c2′ - c1m1) * k3)
        )
        @.. z3 = c3′ * (
            k1 +
                (c3′ - c2m1) * (k2 + (c3′ - c1m1) * k3)
        )
        @.. w1 = TI11 * z1 + TI12 * z2 + TI13 * z3
        @.. w2 = TI21 * z1 + TI22 * z2 + TI23 * z3
        @.. w3 = TI31 * z1 + TI32 * z2 + TI33 * z3
    end

    # Newton iteration
    # Initialize variables for JET
    ndw = one(eltype(u))
    η = firk_initial_η(cache, dt, κ, operator_changed)
    must_measure = cache.nomeas >= FIRK_MEASURE_EVERY
    fail_convergence = true
    iter = 0
    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1

        # evaluate function
        @.. tmp = uprev + z1
        f(fsallast, tmp, p, t + c1 * dt)
        @.. tmp = uprev + z2
        f(k2, tmp, p, t + c2 * dt)
        @.. tmp = uprev + z3
        f(k3, tmp, p, t + dt) # c3 = 1
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 3)

        @.. fw1 = TI11 * fsallast + TI12 * k2 + TI13 * k3
        @.. fw2 = TI21 * fsallast + TI22 * k2 + TI23 * k3
        @.. fw3 = TI31 * fsallast + TI32 * k2 + TI33 * k3

        if mass_matrix === I
            Mw1 = w1
            Mw2 = w2
            Mw3 = w3
        elseif mass_matrix isa UniformScaling
            mul!(z1, mass_matrix.λ, w1)
            mul!(z2, mass_matrix.λ, w2)
            mul!(z3, mass_matrix.λ, w3)
            Mw1 = z1
            Mw2 = z2
            Mw3 = z3
        else
            mul!(z1, mass_matrix, w1)
            mul!(z2, mass_matrix, w2)
            mul!(z3, mass_matrix, w3)
            Mw1 = z1
            Mw2 = z2
            Mw3 = z3
        end

        @.. ubuff = fw1 - γdt * Mw1
        needfactor = iter == 1 && new_W

        linsolve1 = cache.linsolve1

        if needfactor
            linres1 = dolinsolve(
                integrator, linsolve1; A = W1, b = _vec(ubuff),
                linu = _vec(dw1)
            )
        else
            linres1 = dolinsolve(
                integrator, linsolve1; A = nothing, b = _vec(ubuff),
                linu = _vec(dw1)
            )
        end

        @.. cubuff = complex(
            fw2 - αdt * Mw2 + βdt * Mw3,
            fw3 - βdt * Mw2 - αdt * Mw3
        )

        linsolve2 = cache.linsolve2

        if needfactor
            linres2 = dolinsolve(
                integrator, linsolve2; A = W2, b = _vec(cubuff),
                linu = _vec(dw23)
            )
        else
            linres2 = dolinsolve(
                integrator, linsolve2; A = nothing, b = _vec(cubuff),
                linu = _vec(dw23)
            )
        end

        drain_jvp_count!(integrator, alg, W2)
        integrator.stats.nsolve += 2
        if _linsolve_failed(integrator, linres1) | _linsolve_failed(integrator, linres2)
            cache.status = Divergence
            break
        end
        dw2 = z2
        dw3 = z3
        @.. dw2 = real(dw23)
        @.. dw3 = imag(dw23)

        # compute norm of residuals
        ndwprev = ndw
        calculate_residuals!(atmp, dw1, uprev, u, atol, rtol, internalnorm, t)
        ndw1 = internalnorm(atmp, t)
        calculate_residuals!(atmp, dw2, uprev, u, atol, rtol, internalnorm, t)
        ndw2 = internalnorm(atmp, t)
        calculate_residuals!(atmp, dw3, uprev, u, atol, rtol, internalnorm, t)
        ndw3 = internalnorm(atmp, t)
        ndw = ndw1 + ndw2 + ndw3

        # check divergence (not in initial step)
        if iter > 1
            θ = ndw / ndwprev
            (diverge = θ > 1) && (cache.status = Divergence)
            (veryslowconvergence = ndw * θ^(maxiters - iter) > κ * (1 - θ)) &&
                (cache.status = VerySlowConvergence)
            if diverge || veryslowconvergence
                break
            end
            η = θ / (1 - θ)
            cache.θ_meas = θ
            cache.dt_meas = dt
            cache.nomeas = 0
        end

        @.. w1 = w1 - dw1
        @.. w2 = w2 - dw2
        @.. w3 = w3 - dw3

        # transform `w` to `z`
        @.. z1 = T11 * w1 + T12 * w2 + T13 * w3
        @.. z2 = T21 * w1 + T22 * w2 + T23 * w3
        @.. z3 = T31 * w1 + w2           # T32 = 1, T33 = 0

        # check stopping criterion
        if η * ndw < κ && (iter > 1 || iszero(ndw) || !must_measure)
            # Newton method converges
            cache.status = η < firk_reuse_cutoff(cache, alg, κ) ? FastConvergence :
                Convergence
            fail_convergence = false
            break
        end
    end
    if fail_convergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end
    cache.ηold = η
    cache.iter = iter
    cache.iter == 1 && (cache.nomeas += 1)
    cache.jage += 1

    @.. u = uprev + z3

    if adaptive
        utilde = w2
        e1dt, e2dt, e3dt = e1 / dt, e2 / dt, e3 / dt
        @.. tmp = e1dt * z1 + e2dt * z2 + e3dt * z3
        !_is_identity_massmatrix(mass_matrix) && (mul!(w1, mass_matrix, tmp); copyto!(tmp, w1))
        @.. ubuff = integrator.fsalfirst + tmp

        if alg.smooth_est
            linres1 = dolinsolve(
                integrator, cache.linsolve1; b = _vec(ubuff),
                linu = _vec(utilde)
            )
            integrator.stats.nsolve += 1
        end

        # RadauIIA5 needs a transformed rtol and atol see
        # https://github.com/luchr/ODEInterface.jl/blob/0bd134a5a358c4bc13e0fb6a90e27e4ee79e0115/src/radau5.f#L399-L421
        calculate_residuals!(atmp, utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))

        if !(OrdinaryDiffEqCore.get_EEst(integrator) < oneunit(OrdinaryDiffEqCore.get_EEst(integrator))) && integrator.iter == 1 ||
                integrator.derivative_discontinuity
            @.. utilde = uprev + utilde
            f(fsallast, utilde, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            @.. ubuff = fsallast + tmp

            if alg.smooth_est
                linres1 = dolinsolve(
                    integrator, cache.linsolve1; b = _vec(ubuff),
                    linu = _vec(utilde)
                )
                integrator.stats.nsolve += 1
            end

            calculate_residuals!(atmp, utilde, uprev, u, atol, rtol, internalnorm, t)
            OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
        end
    end

    # dense output, also of a rejected step; the next initial guess reads `cont`
    integrator.k[3] .= z1
    integrator.k[4] .= z2
    integrator.k[5] .= z3
    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        @.. cache.cont1 = z1
        @.. cache.cont2 = z2
        @.. cache.cont3 = z3
    end

    f(fsallast, u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    return
end

@muladd function perform_step!(
        integrator, cache::RadauIIA9ConstantCache,
        repeat_step = false
    )
    (; t, dt, uprev, u, f, p, k) = integrator
    (;
        T11, T12, T13, T14, T15, T21, T22, T23, T24, T25, T31, T32,
        T33, T34, T35, T41, T42, T43, T44, T45, T51,
    ) = cache.tab #= T52 = 1, T53 = 0, T54 = 1, T55 = 0=#
    (;
        TI11,
        TI12, TI13, TI14, TI15, TI21, TI22, TI23, TI24, TI25, TI31, TI32, TI33, TI34,
        TI35, TI41, TI42, TI43, TI44, TI45, TI51, TI52, TI53, TI54, TI55,
    ) = cache.tab
    (; c1, c2, c3, c4, γ, α1, β1, α2, β2, e1, e2, e3, e4, e5) = cache.tab
    (; κ) = cache
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)
    (; maxiters) = alg
    mass_matrix = integrator.f.mass_matrix

    # precalculations rtol pow is (num stages + 1)/(2*num stages)
    rtol = @.. reltol^(3 / 5) / 10
    atol = @.. rtol * (abstol / reltol)
    c1m1 = c1 - 1
    c2m1 = c2 - 1
    c3m1 = c3 - 1
    c4m1 = c4 - 1
    c1mc2 = c1 - c2
    c1mc3 = c1 - c3
    c1mc4 = c1 - c4
    c2mc3 = c2 - c3
    c2mc4 = c2 - c4
    c3mc4 = c3 - c4

    γdt, α1dt, β1dt, α2dt, β2dt = γ / dt, α1 / dt, β1 / dt, α2 / dt, β2 / dt
    J = calc_J(integrator, cache)
    if u isa Number
        LU1 = -γdt * mass_matrix + J
        LU2 = -(α1dt + β1dt * im) * mass_matrix + J
        LU3 = -(α2dt + β2dt * im) * mass_matrix + J
    else
        LU1 = lu(-γdt * mass_matrix + J; check = false)
        LU2 = lu(-(α1dt + β1dt * im) * mass_matrix + J; check = false)
        LU3 = lu(-(α2dt + β2dt * im) * mass_matrix + J; check = false)
    end
    integrator.stats.nw += 1
    if !issuccess_W(LU1) || !issuccess_W(LU2) || !issuccess_W(LU3)
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        cache.status = Divergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end

    # TODO better initial guess
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        z1 = map(zero, u)
        z2 = map(zero, u)
        z3 = map(zero, u)
        z4 = map(zero, u)
        z5 = map(zero, u)
        w1 = map(zero, u)
        w2 = map(zero, u)
        w3 = map(zero, u)
        w4 = map(zero, u)
        w5 = map(zero, u)
        integrator.k[3] = map(zero, u)
        integrator.k[4] = map(zero, u)
        integrator.k[5] = map(zero, u)
        integrator.k[6] = map(zero, u)
        integrator.k[7] = map(zero, u)
        cache.cont1 = cache.cont2 = cache.cont3 = cache.cont4 = cache.cont5 = map(zero, u)
    else
        c5′ = dt / cache.dtprev
        c1′ = c1 * c5′
        c2′ = c2 * c5′
        c3′ = c3 * c5′
        c4′ = c4 * c5′
        z1 = cache.cont1
        z2 = cache.cont2
        z3 = cache.cont3
        z4 = cache.cont4
        z5 = cache.cont5
        k3 = @.. (z4 - z5) / c4m1 # first derivative on [c4, 1]
        tmp1 = @.. (z3 - z4) / c3mc4 # first derivative on [c3, c4]
        k4 = @.. (tmp1 - k3) / c3m1 # second derivative on [c3, 1]
        tmp2 = @.. (z2 - z3) / c2mc3 # first derivative on [c2, c3]
        tmp3 = @.. (tmp2 - tmp1) / c2mc4 # second derivative on [c2, c4]
        k5 = @.. (tmp3 - k4) / c2m1 # third derivative on [c2, 1]
        tmp4 = @.. (z1 - z2) / c1mc2 # first derivative on [c1, c2]
        tmp5 = @.. (tmp4 - tmp2) / c1mc3 # second derivative on [c1, c3]
        tmp6 = @.. (tmp5 - tmp3) / c1mc4 # third derivative on [c1, c4]
        k6 = @.. (tmp6 - k5) / c1m1 #fourth derivative on [c1, 1]
        tmp7 = @.. z1 / c1 #first derivative on [0, c1]
        tmp8 = @.. (tmp4 - tmp7) / c2 #second derivative on [0, c2]
        tmp9 = @.. (tmp5 - tmp8) / c3 #third derivative on [0, c3]
        tmp10 = @.. (tmp6 - tmp9) / c4 #fourth derivative on [0,c4]
        k7 = @.. k6 - tmp10 #fifth derivative on [0,1]
        z1 = @.. c1′ * (
            k3 +
                (c1′ - c4m1) * (
                k4 +
                    (c1′ - c3m1) * (
                    k5 +
                        (c1′ - c2m1) * (k6 + (c1′ - c1m1) * k7)
                )
            )
        )
        z2 = @.. c2′ * (
            k3 +
                (c2′ - c4m1) * (
                k4 +
                    (c2′ - c3m1) * (
                    k5 +
                        (c2′ - c2m1) * (k6 + (c2′ - c1m1) * k7)
                )
            )
        )
        z3 = @.. c3′ * (
            k3 +
                (c3′ - c4m1) * (
                k4 +
                    (c3′ - c3m1) * (
                    k5 +
                        (c3′ - c2m1) * (k6 + (c3′ - c1m1) * k7)
                )
            )
        )
        z4 = @.. c4′ * (
            k3 +
                (c4′ - c4m1) * (
                k4 +
                    (c4′ - c3m1) * (
                    k5 +
                        (c4′ - c2m1) * (k6 + (c4′ - c1m1) * k7)
                )
            )
        )
        z5 = @.. c5′ * (
            k3 +
                (c5′ - c4m1) * (
                k4 +
                    (c5′ - c3m1) * (k5 + (c5′ - c2m1) * (k6 + (c5′ - c1m1) * k7))
            )
        )
        w1 = @.. TI11 * z1 + TI12 * z2 + TI13 * z3 + TI14 * z4 + TI15 * z5
        w2 = @.. TI21 * z1 + TI22 * z2 + TI23 * z3 + TI24 * z4 + TI25 * z5
        w3 = @.. TI31 * z1 + TI32 * z2 + TI33 * z3 + TI34 * z4 + TI35 * z5
        w4 = @.. TI41 * z1 + TI42 * z2 + TI43 * z3 + TI44 * z4 + TI45 * z5
        w5 = @.. TI51 * z1 + TI52 * z2 + TI53 * z3 + TI54 * z4 + TI55 * z5
    end

    # Newton iteration
    # Initialize variables for JET
    ndw = one(eltype(u))
    η = firk_initial_η(cache, dt, κ, false)
    must_measure = cache.nomeas >= FIRK_MEASURE_EVERY
    fail_convergence = true
    iter = 0
    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1

        # evaluate function
        ff1 = f(uprev + z1, p, t + c1 * dt)
        ff2 = f(uprev + z2, p, t + c2 * dt)
        ff3 = f(uprev + z3, p, t + c3 * dt)
        ff4 = f(uprev + z4, p, t + c4 * dt)
        ff5 = f(uprev + z5, p, t + dt) # c5 = 1
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 5)

        fw1 = @.. TI11 * ff1 + TI12 * ff2 + TI13 * ff3 + TI14 * ff4 + TI15 * ff5
        fw2 = @.. TI21 * ff1 + TI22 * ff2 + TI23 * ff3 + TI24 * ff4 + TI25 * ff5
        fw3 = @.. TI31 * ff1 + TI32 * ff2 + TI33 * ff3 + TI34 * ff4 + TI35 * ff5
        fw4 = @.. TI41 * ff1 + TI42 * ff2 + TI43 * ff3 + TI44 * ff4 + TI45 * ff5
        fw5 = @.. TI51 * ff1 + TI52 * ff2 + TI53 * ff3 + TI54 * ff4 + TI55 * ff5

        if mass_matrix isa UniformScaling # `UniformScaling` doesn't play nicely with broadcast
            Mw1 = @.. mass_matrix.λ * w1
            Mw2 = @.. mass_matrix.λ * w2
            Mw3 = @.. mass_matrix.λ * w3
            Mw4 = @.. mass_matrix.λ * w4
            Mw5 = @.. mass_matrix.λ * w5
        else
            Mw1 = mass_matrix * w1
            Mw2 = mass_matrix * w2
            Mw3 = mass_matrix * w3
            Mw4 = mass_matrix * w4
            Mw5 = mass_matrix * w5
        end

        rhs1 = @.. fw1 - γdt * Mw1
        rhs2 = @.. fw2 - α1dt * Mw2 + β1dt * Mw3
        rhs3 = @.. fw3 - β1dt * Mw2 - α1dt * Mw3
        rhs4 = @.. fw4 - α2dt * Mw4 + β2dt * Mw5
        rhs5 = @.. fw5 - β2dt * Mw4 - α2dt * Mw5
        dw1 = _reshape(LU1 \ _vec(rhs1), axes(u))
        dw23 = _reshape(LU2 \ _vec(@.. rhs2 + rhs3 * im), axes(u))
        dw45 = _reshape(LU3 \ _vec(@.. rhs4 + rhs5 * im), axes(u))
        integrator.stats.nsolve += 3
        dw2 = real(dw23)
        dw3 = imag(dw23)
        dw4 = real(dw45)
        dw5 = imag(dw45)

        # compute norm of residuals
        ndwprev = ndw
        atmp1 = calculate_residuals(dw1, uprev, u, atol, rtol, internalnorm, t)
        atmp2 = calculate_residuals(dw2, uprev, u, atol, rtol, internalnorm, t)
        atmp3 = calculate_residuals(dw3, uprev, u, atol, rtol, internalnorm, t)
        atmp4 = calculate_residuals(dw4, uprev, u, atol, rtol, internalnorm, t)
        atmp5 = calculate_residuals(dw5, uprev, u, atol, rtol, internalnorm, t)
        ndw = internalnorm(atmp1, t) + internalnorm(atmp2, t) + internalnorm(atmp3, t) +
            internalnorm(atmp4, t) + internalnorm(atmp5, t)

        # check divergence (not in initial step)

        if iter > 1
            θ = ndw / ndwprev
            (diverge = θ > 1) && (cache.status = Divergence)
            (veryslowconvergence = ndw * θ^(maxiters - iter) > κ * (1 - θ)) &&
                (cache.status = VerySlowConvergence)
            if diverge || veryslowconvergence
                break
            end
            η = θ / (1 - θ)
            cache.θ_meas = θ
            cache.dt_meas = dt
            cache.nomeas = 0
        end

        w1 = @.. w1 - dw1
        w2 = @.. w2 - dw2
        w3 = @.. w3 - dw3
        w4 = @.. w4 - dw4
        w5 = @.. w5 - dw5

        # transform `w` to `z`
        z1 = @.. T11 * w1 + T12 * w2 + T13 * w3 + T14 * w4 + T15 * w5
        z2 = @.. T21 * w1 + T22 * w2 + T23 * w3 + T24 * w4 + T25 * w5
        z3 = @.. T31 * w1 + T32 * w2 + T33 * w3 + T34 * w4 + T35 * w5
        z4 = @.. T41 * w1 + T42 * w2 + T43 * w3 + T44 * w4 + T45 * w5
        z5 = @.. T51 * w1 + w2 + w4 #= T52=1, T53=0, T54=1, T55=0 =#

        # check stopping criterion
        if η * ndw < κ && (iter > 1 || iszero(ndw) || !must_measure)
            # Newton method converges
            cache.status = η < firk_reuse_cutoff(cache, alg, κ) ? FastConvergence :
                Convergence
            fail_convergence = false
            break
        end
    end

    if fail_convergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end
    cache.ηold = η
    cache.iter = iter
    cache.iter == 1 && (cache.nomeas += 1)
    cache.jage += 1

    u = @.. uprev + z5

    if adaptive
        e1dt, e2dt, e3dt, e4dt, e5dt = e1 / dt, e2 / dt, e3 / dt, e4 / dt, e5 / dt
        tmp = @.. e1dt * z1 + e2dt * z2 + e3dt * z3 + e4dt * z4 + e5dt * z5
        !_is_identity_massmatrix(mass_matrix) && (tmp = mass_matrix * tmp)
        utilde = @.. integrator.fsalfirst + tmp
        if alg.smooth_est
            utilde = _reshape(LU1 \ _vec(utilde), axes(u))
            integrator.stats.nsolve += 1
        end
        atmp = calculate_residuals(utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))

        if !(OrdinaryDiffEqCore.get_EEst(integrator) < oneunit(OrdinaryDiffEqCore.get_EEst(integrator))) && integrator.iter == 1 ||
                integrator.derivative_discontinuity
            f0 = f(uprev .+ utilde, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            utilde = @.. f0 + tmp
            alg.smooth_est && (utilde = LU1 \ utilde; integrator.stats.nsolve += 1)
            atmp = calculate_residuals(utilde, uprev, u, atol, rtol, internalnorm, t)
            OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
        end
    end

    # dense output, also of a rejected step; the next initial guess reads `cont`
    integrator.k[3] = z1
    integrator.k[4] = z2
    integrator.k[5] = z3
    integrator.k[6] = z4
    integrator.k[7] = z5
    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        cache.cont1 = z1
        cache.cont2 = z2
        cache.cont3 = z3
        cache.cont4 = z4
        cache.cont5 = z5
    end

    integrator.fsallast = f(u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.u = u
    return
end

@muladd function perform_step!(integrator, cache::RadauIIA9Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p, fsallast, fsalfirst, k) = integrator
    (;
        T11, T12, T13, T14, T15, T21, T22, T23, T24, T25, T31, T32,
        T33, T34, T35, T41, T42, T43, T44, T45, T51,
    ) = cache.tab #= T52 = 1, T53 = 0, T54 = 1, T55 = 0=#
    (;
        TI11,
        TI12, TI13, TI14, TI15, TI21, TI22, TI23, TI24, TI25, TI31, TI32, TI33, TI34,
        TI35, TI41, TI42, TI43, TI44, TI45, TI51, TI52, TI53, TI54, TI55,
    ) = cache.tab
    (; c1, c2, c3, c4, γ, α1, β1, α2, β2, e1, e2, e3, e4, e5) = cache.tab
    (; κ) = cache
    linres1 = nothing
    (; z1, z2, z3, z4, z5, w1, w2, w3, w4, w5) = cache
    (; dw1, ubuff, dw23, dw45, cubuff1, cubuff2) = cache
    (; k, k1, k2, k3, k4, k5, fw1, fw2, fw3, fw4, fw5) = cache
    (; J, W1, W2, W3) = cache
    (; tmp, tmp2, tmp3, tmp4, tmp5, tmp6, tmp7, tmp8, tmp9, tmp10, atmp, jac_config, linsolve1, linsolve2, linsolve3, rtol, atol) = cache
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)
    (; maxiters) = alg
    mass_matrix = integrator.f.mass_matrix

    # precalculations
    c1m1 = c1 - 1
    c2m1 = c2 - 1
    c3m1 = c3 - 1
    c4m1 = c4 - 1
    c1mc2 = c1 - c2
    c1mc3 = c1 - c3
    c1mc4 = c1 - c4
    c2mc3 = c2 - c3
    c2mc4 = c2 - c4
    c3mc4 = c3 - c4

    γdt, α1dt, β1dt, α2dt, β2dt = γ / dt, α1 / dt, β1 / dt, α2 / dt, β2 / dt
    (new_jac = do_newJ(integrator, alg, cache, repeat_step)) &&
        (firk_new_J!(J, W1, integrator, cache, W2, W3); cache.W_γdt = dt; cache.jage = 0)
    new_W = do_newW(integrator, alg, new_jac, cache.W_γdt)
    new_W && (cache.W_γdt = dt)
    operator_changed = new_jac || new_W
    if is_lazy_W(W1)
        set_W_gamma!(W1, γdt)
        set_W_gamma!(W2, α1dt + β1dt * im)
        set_W_gamma!(W3, α2dt + β2dt * im)
        integrator.stats.nw += 1
    elseif new_W
        firk_W!(W1, J, mass_matrix, -γdt)
        firk_W!(W2, J, mass_matrix, -(α1dt + β1dt * im))
        firk_W!(W3, J, mass_matrix, -(α2dt + β2dt * im))
        integrator.stats.nw += 1
    end

    # TODO better initial guess
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        uzero = zero(eltype(u))
        @.. z1 = uzero
        @.. z2 = uzero
        @.. z3 = uzero
        @.. z4 = uzero
        @.. z5 = uzero
        @.. w1 = uzero
        @.. w2 = uzero
        @.. w3 = uzero
        @.. w4 = uzero
        @.. w5 = uzero
        integrator.k[3] = map(zero, u)
        integrator.k[4] = map(zero, u)
        integrator.k[5] = map(zero, u)
        integrator.k[6] = map(zero, u)
        integrator.k[7] = map(zero, u)
        for c in (cache.cont1, cache.cont2, cache.cont3, cache.cont4, cache.cont5)
            @.. c = uzero
        end
    else
        c5′ = dt / cache.dtprev
        c1′ = c1 * c5′
        c2′ = c2 * c5′
        c3′ = c3 * c5′
        c4′ = c4 * c5′
        @.. z1 = cache.cont1
        @.. z2 = cache.cont2
        @.. z3 = cache.cont3
        @.. z4 = cache.cont4
        @.. z5 = cache.cont5
        @.. k1 = (z4 - z5) / c4m1 # first derivative on [c4, 1]
        @.. tmp = (z3 - z4) / c3mc4 # first derivative on [c3, c4]
        @.. k2 = (tmp - k1) / c3m1 # second derivative on [c3, 1]
        @.. tmp2 = (z2 - z3) / c2mc3 # first derivative on [c2, c3]
        @.. tmp3 = (tmp2 - tmp) / c2mc4 # second derivative on [c2, c4]
        @.. k3 = (tmp3 - k2) / c2m1 # third derivative on [c2, 1]
        @.. tmp4 = (z1 - z2) / c1mc2 # first derivative on [c1, c2]
        @.. tmp5 = (tmp4 - tmp2) / c1mc3 # second derivative on [c1, c3]
        @.. tmp6 = (tmp5 - tmp3) / c1mc4 # third derivative on [c1, c4]
        @.. k4 = (tmp6 - k3) / c1m1 #fourth derivative on [c1, 1]
        @.. tmp7 = z1 / c1 #first derivative on [0, c1]
        @.. tmp8 = (tmp4 - tmp7) / c2 #second derivative on [0, c2]
        @.. tmp9 = (tmp5 - tmp8) / c3 #third derivative on [0, c3]
        @.. tmp10 = (tmp6 - tmp9) / c4 #fourth derivative on [0,c4]
        @.. k5 = k4 - tmp10 #fifth derivative on [0,1]
        @.. z1 = c1′ * (
            k1 +
                (c1′ - c4m1) * (
                k2 +
                    (c1′ - c3m1) * (
                    k3 +
                        (c1′ - c2m1) * (k4 + (c1′ - c1m1) * k5)
                )
            )
        )
        @.. z2 = c2′ * (
            k1 +
                (c2′ - c4m1) * (
                k2 +
                    (c2′ - c3m1) * (
                    k3 +
                        (c2′ - c2m1) * (k4 + (c2′ - c1m1) * k5)
                )
            )
        )
        @.. z3 = c3′ * (
            k1 +
                (c3′ - c4m1) * (
                k2 +
                    (c3′ - c3m1) * (
                    k3 +
                        (c3′ - c2m1) * (k4 + (c3′ - c1m1) * k5)
                )
            )
        )
        @.. z4 = c4′ * (
            k1 +
                (c4′ - c4m1) * (
                k2 +
                    (c4′ - c3m1) * (
                    k3 +
                        (c4′ - c2m1) * (k4 + (c4′ - c1m1) * k5)
                )
            )
        )
        @.. z5 = c5′ * (
            k1 +
                (c5′ - c4m1) * (
                k2 +
                    (c5′ - c3m1) * (k3 + (c5′ - c2m1) * (k4 + (c5′ - c1m1) * k5))
            )
        )
        @.. w1 = TI11 * z1 + TI12 * z2 + TI13 * z3 + TI14 * z4 + TI15 * z5
        @.. w2 = TI21 * z1 + TI22 * z2 + TI23 * z3 + TI24 * z4 + TI25 * z5
        @.. w3 = TI31 * z1 + TI32 * z2 + TI33 * z3 + TI34 * z4 + TI35 * z5
        @.. w4 = TI41 * z1 + TI42 * z2 + TI43 * z3 + TI44 * z4 + TI45 * z5
        @.. w5 = TI51 * z1 + TI52 * z2 + TI53 * z3 + TI54 * z4 + TI55 * z5
    end

    # Newton iteration
    # Initialize variables for JET
    ndw = one(eltype(u))
    η = firk_initial_η(cache, dt, κ, operator_changed)
    must_measure = cache.nomeas >= FIRK_MEASURE_EVERY
    fail_convergence = true
    iter = 0
    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1

        # evaluate function
        @.. tmp = uprev + z1
        f(fsallast, tmp, p, t + c1 * dt)
        @.. tmp = uprev + z2
        f(k2, tmp, p, t + c2 * dt)
        @.. tmp = uprev + z3
        f(k3, tmp, p, t + c3 * dt)
        @.. tmp = uprev + z4
        f(k4, tmp, p, t + c4 * dt)
        @.. tmp = uprev + z5
        f(k5, tmp, p, t + dt) # c5 = 1
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 5)

        @.. fw1 = TI11 * fsallast + TI12 * k2 + TI13 * k3 + TI14 * k4 +
            TI15 * k5
        @.. fw2 = TI21 * fsallast + TI22 * k2 + TI23 * k3 + TI24 * k4 +
            TI25 * k5
        @.. fw3 = TI31 * fsallast + TI32 * k2 + TI33 * k3 + TI34 * k4 +
            TI35 * k5
        @.. fw4 = TI41 * fsallast + TI42 * k2 + TI43 * k3 + TI44 * k4 +
            TI45 * k5
        @.. fw5 = TI51 * fsallast + TI52 * k2 + TI53 * k3 + TI54 * k4 +
            TI55 * k5

        if mass_matrix === I
            Mw1 = w1
            Mw2 = w2
            Mw3 = w3
            Mw4 = w4
            Mw5 = w5
        elseif mass_matrix isa UniformScaling
            mul!(z1, mass_matrix.λ, w1)
            mul!(z2, mass_matrix.λ, w2)
            mul!(z3, mass_matrix.λ, w3)
            mul!(z4, mass_matrix.λ, w4)
            mul!(z5, mass_matrix.λ, w5)
            Mw1 = z1
            Mw2 = z2
            Mw3 = z3
            Mw4 = z4
            Mw5 = z5
        else
            mul!(z1, mass_matrix, w1)
            mul!(z2, mass_matrix, w2)
            mul!(z3, mass_matrix, w3)
            mul!(z4, mass_matrix, w4)
            mul!(z5, mass_matrix, w5)
            Mw1 = z1
            Mw2 = z2
            Mw3 = z3
            Mw4 = z4
            Mw5 = z5
        end

        @.. ubuff = fw1 - γdt * Mw1
        needfactor = iter == 1 && new_W

        linsolve1 = cache.linsolve1

        if needfactor
            linres1 = dolinsolve(
                integrator, linsolve1; A = W1, b = _vec(ubuff), linu = _vec(dw1)
            )
        else
            linres1 = dolinsolve(
                integrator, linsolve1; A = nothing, b = _vec(ubuff), linu = _vec(dw1)
            )
        end

        @.. cubuff1 = complex(
            fw2 - α1dt * Mw2 + β1dt * Mw3, fw3 - β1dt * Mw2 - α1dt * Mw3
        )

        linsolve2 = cache.linsolve2

        if needfactor
            linres2 = dolinsolve(
                integrator, linsolve2; A = W2, b = _vec(cubuff1), linu = _vec(dw23)
            )
        else
            linres2 = dolinsolve(
                integrator, linsolve2; A = nothing, b = _vec(cubuff1), linu = _vec(dw23)
            )
        end

        @.. cubuff2 = complex(
            fw4 - α2dt * Mw4 + β2dt * Mw5, fw5 - β2dt * Mw4 - α2dt * Mw5
        )

        linsolve3 = cache.linsolve3

        if needfactor
            linres3 = dolinsolve(
                integrator, linsolve3; A = W3, b = _vec(cubuff2), linu = _vec(dw45)
            )
        else
            linres3 = dolinsolve(
                integrator, linsolve3; A = nothing, b = _vec(cubuff2), linu = _vec(dw45)
            )
        end
        drain_jvp_count!(integrator, alg, W2)
        drain_jvp_count!(integrator, alg, W3)
        integrator.stats.nsolve += 3
        if _linsolve_failed(integrator, linres1) | _linsolve_failed(integrator, linres2) |
                _linsolve_failed(integrator, linres3)
            cache.status = Divergence
            break
        end
        dw2 = z2
        dw3 = z3
        @.. dw2 = real(dw23)
        @.. dw3 = imag(dw23)
        dw4 = z4
        dw5 = z5
        @.. dw4 = real(dw45)
        @.. dw5 = imag(dw45)

        # compute norm of residuals
        ndwprev = ndw
        calculate_residuals!(atmp, dw1, uprev, u, atol, rtol, internalnorm, t)
        ndw1 = internalnorm(atmp, t)
        calculate_residuals!(atmp, dw2, uprev, u, atol, rtol, internalnorm, t)
        ndw2 = internalnorm(atmp, t)
        calculate_residuals!(atmp, dw3, uprev, u, atol, rtol, internalnorm, t)
        ndw3 = internalnorm(atmp, t)
        calculate_residuals!(atmp, dw4, uprev, u, atol, rtol, internalnorm, t)
        ndw4 = internalnorm(atmp, t)
        calculate_residuals!(atmp, dw5, uprev, u, atol, rtol, internalnorm, t)
        ndw5 = internalnorm(atmp, t)
        ndw = ndw1 + ndw2 + ndw3 + ndw4 + ndw5

        # check divergence (not in initial step)

        if iter > 1
            θ = ndw / ndwprev
            (diverge = θ > 1) && (cache.status = Divergence)
            (veryslowconvergence = ndw * θ^(maxiters - iter) > κ * (1 - θ)) &&
                (cache.status = VerySlowConvergence)
            if diverge || veryslowconvergence
                break
            end
            η = θ / (1 - θ)
            cache.θ_meas = θ
            cache.dt_meas = dt
            cache.nomeas = 0
        end

        @.. w1 = w1 - dw1
        @.. w2 = w2 - dw2
        @.. w3 = w3 - dw3
        @.. w4 = w4 - dw4
        @.. w5 = w5 - dw5

        # transform `w` to `z`
        @.. z1 = T11 * w1 + T12 * w2 + T13 * w3 + T14 * w4 + T15 * w5
        @.. z2 = T21 * w1 + T22 * w2 + T23 * w3 + T24 * w4 + T25 * w5
        @.. z3 = T31 * w1 + T32 * w2 + T33 * w3 + T34 * w4 + T35 * w5
        @.. z4 = T41 * w1 + T42 * w2 + T43 * w3 + T44 * w4 + T45 * w5
        @.. z5 = T51 * w1 + w2 + w4 #= T52=1, T53=0, T54=1, T55=0 =#

        # check stopping criterion
        if η * ndw < κ && (iter > 1 || iszero(ndw) || !must_measure)
            # Newton method converges
            cache.status = η < firk_reuse_cutoff(cache, alg, κ) ? FastConvergence :
                Convergence
            fail_convergence = false
            break
        end
    end
    if fail_convergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end

    cache.ηold = η
    cache.iter = iter
    cache.iter == 1 && (cache.nomeas += 1)
    cache.jage += 1

    @.. u = uprev + z5


    if adaptive
        utilde = w2
        e1dt, e2dt, e3dt, e4dt, e5dt = e1 / dt, e2 / dt, e3 / dt, e4 / dt, e5 / dt
        @.. tmp = e1dt * z1 + e2dt * z2 + e3dt * z3 + e4dt * z4 + e5dt * z5
        !_is_identity_massmatrix(mass_matrix) && (mul!(w1, mass_matrix, tmp); copyto!(tmp, w1))
        @.. ubuff = integrator.fsalfirst + tmp

        if alg.smooth_est
            linres1 = dolinsolve(
                integrator, cache.linsolve1; b = _vec(ubuff),
                linu = _vec(utilde)
            )
            integrator.stats.nsolve += 1
        end

        # RadauIIA5 needs a transformed rtol and atol see
        # https://github.com/luchr/ODEInterface.jl/blob/0bd134a5a358c4bc13e0fb6a90e27e4ee79e0115/src/radau5.f#L399-L421
        calculate_residuals!(atmp, utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))

        if !(OrdinaryDiffEqCore.get_EEst(integrator) < oneunit(OrdinaryDiffEqCore.get_EEst(integrator))) && integrator.iter == 1 ||
                integrator.derivative_discontinuity
            @.. utilde = uprev + utilde
            f(fsallast, utilde, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            @.. ubuff = fsallast + tmp

            if alg.smooth_est
                linres1 = dolinsolve(
                    integrator, cache.linsolve1; b = _vec(ubuff),
                    linu = _vec(utilde)
                )
                integrator.stats.nsolve += 1
            end

            calculate_residuals!(atmp, utilde, uprev, u, atol, rtol, internalnorm, t)
            OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
        end
    end

    # dense output, also of a rejected step; the next initial guess reads `cont`
    integrator.k[3] .= z1
    integrator.k[4] .= z2
    integrator.k[5] .= z3
    integrator.k[6] .= z4
    integrator.k[7] .= z5
    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        @.. cache.cont1 = z1
        @.. cache.cont2 = z2
        @.. cache.cont3 = z3
        @.. cache.cont4 = z4
        @.. cache.cont5 = z5
    end

    f(fsallast, u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    return
end

@muladd function perform_step!(
        integrator, cache::AdaptiveRadauConstantCache,
        repeat_step = false
    )
    (; t, dt, uprev, u, f, p, k) = integrator
    (; tabs, num_stages, index) = cache
    tab = tabs[index]
    (; T, TI, γ, α, β, c, e) = tab
    (; κ) = cache
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)
    (; maxiters) = alg
    mass_matrix = integrator.f.mass_matrix

    # precalculations rtol pow is (num stages + 1)/(2*num stages)
    rtol = @.. reltol^((num_stages + 1) / (num_stages * 2)) / 10
    atol = @.. rtol * (abstol / reltol)
    if alg.κ === nothing
        κ = newton_tolerance(κ, rtol, num_stages)
    end

    γdt, αdt, βdt = γ / dt, α ./ dt, β ./ dt

    J = calc_J(integrator, cache)
    if u isa Number
        LU1 = -γdt * mass_matrix + J
        tmp = -(αdt[1] + βdt[1] * im) * mass_matrix + J
    else
        LU1 = lu(-γdt * mass_matrix + J; check = false)
        tmp = lu(-(αdt[1] + βdt[1] * im) * mass_matrix + J; check = false)
    end
    if !issuccess_W(LU1) || !issuccess_W(tmp)
        integrator.stats.nw += 1
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        cache.status = Divergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end
    LU2 = Vector{typeof(tmp)}(undef, (num_stages - 1) ÷ 2)
    LU2[1] = tmp
    if u isa Number
        for i in 2:((num_stages - 1) ÷ 2)
            LU2[i] = -(αdt[i] + βdt[i] * im) * mass_matrix + J
        end
    else
        for i in 2:((num_stages - 1) ÷ 2)
            LU2[i] = lu(-(αdt[i] + βdt[i] * im) * mass_matrix + J; check = false)
            if !issuccess_W(LU2[i])
                integrator.stats.nw += 1
                OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
                cache.status = Divergence
                integrator.force_stepfail = true
                integrator.stats.nnonlinconvfail += 1
                return
            end
        end
    end

    integrator.stats.nw += 1
    z = Vector{typeof(u)}(undef, num_stages)
    w = Vector{typeof(u)}(undef, num_stages)
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        for i in 1:num_stages
            z[i] = @.. map(zero, u)
            w[i] = @.. map(zero, u)
            integrator.k[i + 2] = map(zero, u)
            cache.cont[i] = map(zero, u)
        end
    else
        c_prime = Vector{typeof(dt)}(undef, num_stages) #time stepping
        c_prime[num_stages] = dt / cache.dtprev
        derivatives = Matrix{typeof(u)}(undef, num_stages, num_stages)
        cmax = tabs[end].c
        for i in 1:num_stages
            weight = _stage_weight(cmax, 1, c[i])
            z[i] = @.. weight * cache.cont[1]
            for j in 2:length(cmax)
                weight = _stage_weight(cmax, j, c[i])
                z[i] = @.. z[i] + weight * cache.cont[j]
            end
        end
        derivatives[1, 1] = @.. z[1] / c[1]
        for j in 2:num_stages
            derivatives[1, j] = @.. (z[j - 1] - z[j]) / (c[j - 1] - c[j]) #first derivatives
        end
        for i in 2:num_stages
            derivatives[i, i] = @.. (
                derivatives[i - 1, i] -
                    derivatives[i - 1, i - 1]
            ) / c[i] #diagonal vals
            for j in (i + 1):num_stages
                derivatives[i, j] = @.. (
                    derivatives[i - 1, j - 1] -
                        derivatives[i - 1, j]
                ) / (c[j - i] - c[j]) #all others
            end
        end
        for i in 1:(num_stages - 1)
            c_prime[i] = c[i] * c_prime[num_stages]
        end
        for i in 1:num_stages # collocation polynomial
            z[i] = @.. derivatives[num_stages, num_stages]
            j = num_stages - 1
            while j > 0
                z[i] = @.. derivatives[j, num_stages] + z[i] * (c_prime[i] - c[num_stages - j] + 1)
                j = j - 1
            end
            z[i] = @.. z[i] * c_prime[i]
        end
        #w = TI*z
        for i in 1:num_stages
            w[i] = @.. zero(u)
            for j in 1:num_stages
                w[i] = @.. w[i] + TI[i, j] * z[j]
            end
        end
    end

    # Newton iteration
    # Initialize variables for JET
    ndw = one(eltype(u))
    η = firk_initial_η(cache, dt, κ, false)
    must_measure = cache.nomeas >= FIRK_MEASURE_EVERY
    fail_convergence = true
    iter = 0
    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1

        # evaluate function
        #ff = Vector{typeof(u)}(undef, num_stages)
        for i in 1:num_stages
            z[i] = f(uprev + z[i], p, t + c[i] * dt)
        end
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, num_stages)

        #fw = TI * ff
        fw = Vector{typeof(u)}(undef, num_stages)
        for i in 1:num_stages
            fw[i] = @.. zero(u)
            for j in 1:num_stages
                fw[i] = @.. fw[i] + TI[i, j] * z[j]
            end
        end

        #Mw = Vector{typeof(u)}(undef, num_stages)
        if mass_matrix isa UniformScaling # `UniformScaling` doesn't play nicely with broadcast
            for i in 1:num_stages
                z[i] = @.. mass_matrix.λ * w[i] #scaling by eigenvalue
            end
        else
            for i in 1:num_stages
                z[i] = mass_matrix * w[i]
            end
        end

        rhs = Vector{typeof(u)}(undef, num_stages)
        rhs[1] = @.. fw[1] - γdt * z[1]
        i = 2
        while i <= num_stages #block by block multiplication
            rhs[i] = @.. fw[i] - αdt[i ÷ 2] * z[i] + βdt[i ÷ 2] * z[i + 1]
            rhs[i + 1] = @.. fw[i + 1] - βdt[i ÷ 2] * z[i] - αdt[i ÷ 2] * z[i + 1]
            i += 2
        end

        #dw = Vector{typeof(u)}(undef, num_stages)
        z[1] = _reshape(LU1 \ _vec(rhs[1]), axes(u))
        for i in 2:((num_stages + 1) ÷ 2)
            tmp = _reshape(
                LU2[i - 1] \ _vec(@.. rhs[2 * i - 2] + rhs[2 * i - 1] * im), axes(u)
            )
            z[2 * i - 2] = @.. real(tmp)
            z[2 * i - 1] = @.. imag(tmp)
        end
        integrator.stats.nsolve += (num_stages + 1) ÷ 2

        # compute norm of residuals
        ndwprev = ndw
        ndw = 0.0
        for i in 1:num_stages
            ndw += internalnorm(
                calculate_residuals(z[i], uprev, u, atol, rtol, internalnorm, t), t
            )
        end

        # check divergence (not in initial step)

        if iter > 1
            θ = ndw / ndwprev
            (diverge = θ > 1) && (cache.status = Divergence)
            (veryslowconvergence = ndw * θ^(maxiters - iter) > κ * (1 - θ)) &&
                (cache.status = VerySlowConvergence)
            if diverge || veryslowconvergence
                break
            end
            η = iszero(ndw) ? η : θ / (1 - θ)
            cache.θ_meas = θ
            cache.dt_meas = dt
            cache.nomeas = 0
        end

        for i in 1:num_stages
            w[i] = @.. w[i] - z[i]
        end

        # transform `w` to `z`
        #z = T * w
        for i in 1:(num_stages - 1)
            z[i] = @.. zero(u)
            for j in 1:num_stages
                z[i] = @.. z[i] + T[i, j] * w[j]
            end
        end
        z[num_stages] = @.. T[num_stages, 1] * w[1]
        i = 2
        while i < num_stages
            z[num_stages] = @.. z[num_stages] + w[i]
            i += 2
        end

        # check stopping criterion
        if η * ndw < κ && (iter > 1 || iszero(ndw) || !must_measure)
            # Newton method converges
            cache.status = η < firk_reuse_cutoff(cache, alg, κ) ? FastConvergence :
                Convergence
            fail_convergence = false
            break
        end
    end

    if fail_convergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end
    cache.ηold = η
    cache.iter = iter
    cache.iter == 1 && (cache.nomeas += 1)
    cache.jage += 1

    u = @.. uprev + z[num_stages]

    if adaptive
        tmp = 0
        for i in 1:num_stages
            tmp = @.. tmp + e[i] / dt * z[i]
        end
        !_is_identity_massmatrix(mass_matrix) && (tmp = mass_matrix * tmp)
        #utilde = @..  1 / γ * dt * integrator.fsalfirst + tmp
        utilde = @.. integrator.fsalfirst + tmp
        if alg.smooth_est
            utilde = _reshape(LU1 \ _vec(utilde), axes(u))
            integrator.stats.nsolve += 1
        end
        atmp = calculate_residuals(utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))

        if !(OrdinaryDiffEqCore.get_EEst(integrator) < oneunit(OrdinaryDiffEqCore.get_EEst(integrator))) && integrator.iter == 1 ||
                integrator.derivative_discontinuity
            f0 = f(uprev .+ utilde, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            #utilde = @..  1 / γ * dt * f0 + tmp
            utilde = @.. f0 + tmp
            if alg.smooth_est
                utilde = _reshape(LU1 \ _vec(utilde), axes(u))
                integrator.stats.nsolve += 1
            end
            atmp = calculate_residuals(utilde, uprev, u, atol, rtol, internalnorm, t)
            OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
        end
    end

    # dense output, also of a rejected step; the next initial guess reads `cont`
    cmax = tabs[end].c
    for j in eachindex(cmax)
        weight = _stage_weight(c, 1, cmax[j])
        kj = @.. weight * z[1]
        for i in 2:num_stages
            weight = _stage_weight(c, i, cmax[j])
            kj = @.. kj + weight * z[i]
        end
        integrator.k[j + 2] = kj
    end
    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        for j in eachindex(cmax)
            cache.cont[j] = integrator.k[j + 2]
        end
    end

    integrator.fsallast = f(u, p, t + dt)
    integrator.stats.nf += 1
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.u = u
    return
end

@muladd function perform_step!(integrator, cache::AdaptiveRadauCache, repeat_step = false)
    (; t, dt, uprev, u, f, p, fsallast, fsalfirst, k) = integrator
    (; num_stages, tabs, index) = cache
    tab = tabs[index]
    (; T, TI, γ, α, β, c, e) = tab
    (; κ, derivatives, z, w, c_prime, αdt, βdt) = cache
    (; dw1, ubuff, dw2, cubuff, dw) = cache
    (; ks, fw, J, W1, W2) = cache
    (; tmp, atmp, jac_config, linsolve1, linsolve2) = cache
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)
    (; maxiters) = alg
    mass_matrix = integrator.f.mass_matrix

    # precalculations
    γdt = γ / dt
    for i in 1:((num_stages - 1) ÷ 2)
        αdt[i] = α[i] / dt
        βdt[i] = β[i] / dt
    end

    if integrator.opts.adaptive
        (; abstol, reltol) = integrator.opts
        if reltol isa Number
            cache.rtol = reltol^((num_stages + 1) / (2 * num_stages)) / 10
            cache.atol = cache.rtol * (abstol / reltol)
        else
            @.. cache.rtol = reltol^((num_stages + 1) / (2 * num_stages)) / 10
            @.. cache.atol = cache.rtol * (abstol / reltol)
        end
        if alg.κ === nothing
            cache.κ = newton_tolerance(cache.κ, cache.rtol, num_stages)
        end
        κ = cache.κ
    end
    (; rtol, atol) = cache

    new_jac = do_newJ(integrator, alg, cache, repeat_step)
    if new_jac
        firk_new_J!(J, W1, integrator, cache, W2)
        cache.jage = 0
    end
    lazy_W = is_lazy_W(W1)
    # Fixed-step stage preconditioners must follow shifts when a tstop changes dt.
    new_W = cache.W_index != index || (!adaptive && lazy_W && dt != cache.W_γdt) ||
        do_newW(integrator, alg, new_jac, cache.W_γdt)
    if new_W
        cache.W_γdt = dt
        cache.W_index = index
    end
    if lazy_W
        set_W_gamma!(W1, γdt)
        for i in 1:((num_stages - 1) ÷ 2)
            set_W_gamma!(W2[i], αdt[i] + βdt[i] * im)
        end
        integrator.stats.nw += 1
    elseif new_W
        firk_W!(W1, J, mass_matrix, -γdt)
        if !isthreaded(alg.threading)
            for i in 1:((num_stages - 1) ÷ 2)
                firk_W!(W2[i], J, mass_matrix, -(αdt[i] + βdt[i] * im))
            end
        else
            let W2 = W2, αdt = αdt, βdt = βdt, mass_matrix = mass_matrix, J = J

                @threaded alg.threading for i in 1:((num_stages - 1) ÷ 2)
                    firk_W!(W2[i], J, mass_matrix, -(αdt[i] + βdt[i] * im))
                end
            end
        end
        integrator.stats.nw += 1
    end

    # TODO better initial guess
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        for i in 1:num_stages
            @.. z[i] = map(zero, u)
            @.. w[i] = map(zero, u)
            integrator.k[i + 2] = map(zero, u)
            @.. cache.cont[i] = map(zero, u)
        end
    else
        cmax = tabs[end].c
        for i in 1:num_stages
            weight = _stage_weight(cmax, 1, c[i])
            @.. z[i] = weight * cache.cont[1]
            for j in 2:length(cmax)
                weight = _stage_weight(cmax, j, c[i])
                @.. z[i] += weight * cache.cont[j]
            end
        end
        @.. derivatives[1, 1] = z[1] / c[1]
        for j in 2:num_stages
            @.. derivatives[1, j] = (z[j - 1] - z[j]) / (c[j - 1] - c[j]) #first derivatives
        end
        for i in 2:num_stages
            @.. derivatives[i, i] = (
                derivatives[i - 1, i] -
                    derivatives[i - 1, i - 1]
            ) / c[i]
            for j in (i + 1):num_stages
                @.. derivatives[i, j] = (
                    derivatives[i - 1, j - 1] -
                        derivatives[i - 1, j]
                ) / (c[j - i] - c[j]) #all others
            end
        end
        c_prime[num_stages] = dt / cache.dtprev
        for i in 1:(num_stages - 1)
            c_prime[i] = c[i] * c_prime[num_stages]
        end
        for i in 1:num_stages # collocation polynomial
            @.. z[i] = derivatives[num_stages, num_stages]
            j = num_stages - 1
            while j > 0
                @.. z[i] = derivatives[j, num_stages] + z[i] * (c_prime[i] - c[num_stages - j] + 1)
                j = j - 1
            end
            @.. z[i] = z[i] * c_prime[i]
        end
        #mul!(w, TI, z)
        for i in 1:num_stages
            @.. w[i] = zero(u)
            for j in 1:num_stages
                @.. w[i] += TI[i, j] * z[j]
            end
        end
    end

    # Newton iteration
    # Initialize variables for JET
    ndw = one(eltype(u))
    η = firk_initial_η(cache, dt, κ, new_jac || new_W)
    must_measure = cache.nomeas >= FIRK_MEASURE_EVERY
    fail_convergence = true
    iter = 0
    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1

        # evaluate function
        ks[1] = fsallast
        for i in 1:num_stages
            @.. tmp = uprev + z[i]
            f(ks[i], tmp, p, t + c[i] * dt)
        end
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, num_stages)

        #mul!(fw, TI, ks)
        for i in 1:num_stages
            @.. fw[i] = zero(u)
            for j in 1:num_stages
                @.. fw[i] += TI[i, j] * ks[j]
            end
        end

        if mass_matrix === I
            Mw = w
        elseif mass_matrix isa UniformScaling
            for i in 1:num_stages
                mul!(z[i], mass_matrix.λ, w[i])
            end
            Mw = z
        else
            for i in 1:num_stages
                mul!(z[i], mass_matrix, w[i])
            end
            Mw = z
        end

        @.. ubuff = fw[1] - γdt * Mw[1]
        needfactor = iter == 1 && new_W

        if needfactor
            linres1 = dolinsolve(
                integrator, linsolve1; A = W1, b = _vec(ubuff), linu = _vec(dw1)
            )
        else
            linres1 = dolinsolve(
                integrator, linsolve1; A = nothing, b = _vec(ubuff), linu = _vec(dw1)
            )
        end
        linsolve_failed = _linsolve_failed(integrator, linres1)

        if !isthreaded(alg.threading)
            for i in 1:((num_stages - 1) ÷ 2)
                @.. cubuff[i] = complex(
                    fw[2 * i] - αdt[i] * Mw[2 * i] + βdt[i] * Mw[2 * i + 1],
                    fw[2 * i + 1] - βdt[i] * Mw[2 * i] - αdt[i] * Mw[2 * i + 1]
                )
                if needfactor
                    linres2 = dolinsolve(
                        integrator, linsolve2[i]; A = W2[i],
                        b = _vec(cubuff[i]), linu = _vec(dw2[i])
                    )
                else
                    linres2 = dolinsolve(
                        integrator, linsolve2[i]; A = nothing,
                        b = _vec(cubuff[i]), linu = _vec(dw2[i])
                    )
                end
                linsolve_failed |= _linsolve_failed(integrator, linres2)
            end
        else
            any_failed = Threads.Atomic{Bool}(false)
            any_singular = Threads.Atomic{Bool}(false)
            let integrator = integrator, linsolve2 = linsolve2, fw = fw, αdt = αdt,
                    βdt = βdt, Mw = Mw, W1 = W1, W2 = W2, cubuff = cubuff, dw2 = dw2,
                    needfactor = needfactor, any_failed = any_failed,
                    any_singular = any_singular

                @threaded alg.threading for i in 1:((num_stages - 1) ÷ 2)
                    @.. cubuff[i] = complex(
                        fw[2 * i] - αdt[i] * Mw[2 * i] + βdt[i] * Mw[2 * i + 1],
                        fw[2 * i + 1] - βdt[i] * Mw[2 * i] - αdt[i] * Mw[2 * i + 1]
                    )
                    if needfactor
                        linres2 = dolinsolve(
                            integrator, linsolve2[i]; A = W2[i],
                            b = _vec(cubuff[i]), linu = _vec(dw2[i])
                        )
                    else
                        linres2 = dolinsolve(
                            integrator, linsolve2[i]; A = nothing,
                            b = _vec(cubuff[i]), linu = _vec(dw2[i])
                        )
                    end
                    if _linsolve_failed(linres2)
                        any_failed[] = true
                        linres2.retcode === SciMLBase.ReturnCode.Singular &&
                            (any_singular[] = true)
                    end
                end
            end
            any_singular[] && OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
            linsolve_failed |= any_failed[]
        end

        for i in 1:((num_stages - 1) ÷ 2)
            drain_jvp_count!(integrator, alg, W2[i])
        end
        integrator.stats.nsolve += (num_stages + 1) / 2

        if linsolve_failed
            cache.status = Divergence
            break
        end

        for i in 1:((num_stages - 1) ÷ 2)
            @.. dw[2 * i - 1] = real(dw2[i])
            @.. dw[2 * i] = imag(dw2[i])
        end

        # compute norm of residuals
        ndwprev = ndw
        calculate_residuals!(atmp, dw1, uprev, u, atol, rtol, internalnorm, t)
        ndw = internalnorm(atmp, t)
        for i in 2:num_stages
            calculate_residuals!(atmp, dw[i - 1], uprev, u, atol, rtol, internalnorm, t)
            ndw += internalnorm(atmp, t)
        end

        # check divergence (not in initial step)

        if iter > 1
            θ = ndw / ndwprev
            (diverge = θ > 1) && (cache.status = Divergence)
            (veryslowconvergence = ndw * θ^(maxiters - iter) > κ * (1 - θ)) &&
                (cache.status = VerySlowConvergence)
            if diverge || veryslowconvergence
                break
            end
            η = iszero(ndw) ? η : θ / (1 - θ)
            cache.θ_meas = θ
            cache.dt_meas = dt
            cache.nomeas = 0
        end

        @.. w[1] = w[1] - dw1
        for i in 2:num_stages
            @.. w[i] = w[i] - dw[i - 1]
        end

        # transform `w` to `z`
        #mul!(z, T, w)
        for i in 1:(num_stages - 1)
            @.. z[i] = zero(u)
            for j in 1:num_stages
                @.. z[i] += T[i, j] * w[j]
            end
        end
        @.. z[num_stages] = T[num_stages, 1] * w[1]
        i = 2
        while i < num_stages
            @.. z[num_stages] += w[i]
            i += 2
        end

        # check stopping criterion
        if η * ndw < κ && (iter > 1 || iszero(ndw) || !must_measure)
            # Newton method converges
            cache.status = η < firk_reuse_cutoff(cache, alg, κ) ? FastConvergence :
                Convergence
            fail_convergence = false
            break
        end
    end
    if fail_convergence
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end

    cache.ηold = η
    cache.iter = iter
    cache.iter == 1 && (cache.nomeas += 1)
    cache.jage += 1

    @.. u = uprev + z[num_stages]


    if adaptive
        utilde = w[2]
        @.. tmp = 0
        for i in 1:num_stages
            @.. tmp += e[i] / dt * z[i]
        end
        !_is_identity_massmatrix(mass_matrix) && (mul!(w[1], mass_matrix, tmp); copyto!(tmp, w[1]))
        #@.. ubuff=1 / γ * dt * integrator.fsalfirst + tmp
        @.. ubuff = integrator.fsalfirst + tmp

        if alg.smooth_est
            dolinsolve(
                integrator, linsolve1; b = _vec(ubuff),
                linu = _vec(utilde)
            )
            integrator.stats.nsolve += 1
        end

        # RadauIIA5 needs a transformed rtol and atol see
        # https://github.com/luchr/ODEInterface.jl/blob/0bd134a5a358c4bc13e0fb6a90e27e4ee79e0115/src/radau5.f#L399-L421
        calculate_residuals!(atmp, utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))

        if !(OrdinaryDiffEqCore.get_EEst(integrator) < oneunit(OrdinaryDiffEqCore.get_EEst(integrator))) && integrator.iter == 1 ||
                integrator.derivative_discontinuity
            @.. utilde = uprev + utilde
            f(fsallast, utilde, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            #@..  ubuff = 1 / γ * dt * fsallast + tmp
            @.. ubuff = fsallast + tmp

            if alg.smooth_est
                dolinsolve(
                    integrator, linsolve1; b = _vec(ubuff),
                    linu = _vec(utilde)
                )
                integrator.stats.nsolve += 1
            end

            calculate_residuals!(atmp, utilde, uprev, u, atol, rtol, internalnorm, t)
            OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
        end
    end

    # dense output, also of a rejected step; the next initial guess reads `cont`
    cmax = tabs[end].c
    for j in eachindex(cmax)
        weight = _stage_weight(c, 1, cmax[j])
        @.. integrator.k[j + 2] = weight * z[1]
        for i in 2:num_stages
            weight = _stage_weight(c, i, cmax[j])
            @.. integrator.k[j + 2] += weight * z[i]
        end
    end
    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        for j in eachindex(cmax)
            @.. cache.cont[j] = integrator.k[j + 2]
        end
    end

    f(fsallast, u, p, t + dt)
    integrator.stats.nf += 1
    return
end


function initialize!(integrator, cache::GaussLegendreConstantCache)
    integrator.kshortsize = integrator.alg.num_stages + 2
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    for i in 3:(integrator.alg.num_stages + 2)
        integrator.k[i] = zero(integrator.fsalfirst)
    end

    # embeddedd error estimate requires num_stages >= 2
    if integrator.opts.adaptive && integrator.alg.num_stages < 2
        throw(
            ArgumentError(
                "GaussLegendre with num_stages = $(integrator.alg.num_stages) does not support adaptive stepping (embedded error estimate requires num_stages ≥ 2). Use num_stages ≥ 2 or pass adaptive = false."
            )
        )
    end
    return nothing
end

function initialize!(integrator, cache::GaussLegendreCache)
    integrator.kshortsize = integrator.alg.num_stages + 2
    resize!(integrator.k, integrator.kshortsize)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    for i in 3:(integrator.alg.num_stages + 2)
        integrator.k[i] = similar(integrator.fsallast)
    end
    integrator.f(integrator.fsalfirst, integrator.uprev, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    if integrator.opts.adaptive
        if cache.num_stages < 2
            throw(
                ArgumentError(
                    "GaussLegendre with num_stages = $(cache.num_stages) " *
                        "does not support adaptive stepping (embedded error estimate requires num_stages ≥ 2). Use num_stages ≥ 2 or pass adaptive = false."
                )
            )
        end
        (; abstol, reltol) = integrator.opts
        if reltol isa Number
            cache.rtol = reltol^((cache.num_stages + 1) / (2 * cache.num_stages)) / 10
            cache.atol = cache.rtol * (abstol / reltol)
        else
            @.. cache.rtol = reltol^((cache.num_stages + 1) / (2 * cache.num_stages)) / 10
            @.. cache.atol = cache.rtol * (abstol / reltol)
        end
    end
    return nothing
end

# Newton iteration for one GaussLegendre step

const GaussLegendreRoundoffFloat = Union{AbstractFloat, Complex{<:AbstractFloat}}

function _gausslegendre_roundoff_factor(::Type{T}, num_stages::Int) where {T}
    RT = real(T)
    u = (2 * num_stages + 2) * eps(RT)
    u < one(RT) / 2 || return zero(RT)
    return u / (one(RT) - u)
end

function _within_roundoff_bound(val, s1, s2, factor, input_bound = zero(factor))
    (isfinite(val) && isfinite(s1) && isfinite(s2)) || return false
    total = s1 + s2
    bound = isfinite(total) ? factor * total : factor * s1 + factor * s2
    bound += input_bound
    return isfinite(bound) && abs(val) <= bound
end

_stage_input_ulp(x::AbstractFloat) = eps(abs(x))
_stage_input_ulp(x::Complex) = max(eps(abs(real(x))), eps(abs(imag(x))))

function _gausslegendre_stage_input_bounds(uprev, z, J)
    ulps = [_stage_input_ulp.(uprev .+ _vec(zj)) for zj in z]
    all(v -> all(isfinite, v), ulps) || return nothing
    abs_J = abs.(J)
    bounds = [abs_J * v for v in ulps]
    return all(v -> all(isfinite, v), bounds) ? bounds : nothing
end

function _gausslegendre_residual_within_roundoff(
        r, zi, mag, dt_abs, factor, use_stage_input, uprev, z, J, A, stage, component,
        stage_input_bounds
    )
    z_abs = abs(zi)
    drift_abs = dt_abs * mag
    _within_roundoff_bound(r, z_abs, drift_abs, factor) && return (true, stage_input_bounds)

    # Cap the residual in state units even when the Jacobian overestimates sensitivity.
    use_stage_input && _within_roundoff_bound(r, abs(uprev[component]), z_abs, factor) ||
        return (false, stage_input_bounds)

    if stage_input_bounds === nothing
        stage_input_bounds = _gausslegendre_stage_input_bounds(uprev, z, J)
        stage_input_bounds === nothing && return (false, stage_input_bounds)
    end
    input_bound = zero(dt_abs)
    for j in eachindex(stage_input_bounds)
        input_bound += abs(A[stage, j]) * stage_input_bounds[j][component]
    end
    within_bound = _within_roundoff_bound(r, z_abs, drift_abs, factor, dt_abs * input_bound)
    return (within_bound, stage_input_bounds)
end

function _dw_within_roundoff(dw, uprev, z, factor)
    return all(
        t -> _within_roundoff_bound(t[1], abs(t[2]), abs(t[3]), factor),
        zip(dw, uprev, z)
    )
end

@muladd function _gausslegendre_substep_constant(
        integrator, cache::GaussLegendreConstantCache, alg,
        uprev_local, t_local, dt_local, J_local,
        atol, rtol, z
    )
    (; tab, κ, num_stages) = cache
    (; A, b, c) = tab
    (; internalnorm) = integrator.opts
    (; maxiters) = alg
    f, p = integrator.f, integrator.p

    n = length(uprev_local)
    roundoff_factor = _gausslegendre_roundoff_factor(typeof(κ), num_stages)
    check_roundoff = roundoff_factor > zero(roundoff_factor) &&
        dt_local isa GaussLegendreRoundoffFloat &&
        eltype(uprev_local) <: GaussLegendreRoundoffFloat
    check_stage_input = J_local isa GaussLegendreRoundoffFloat ||
        J_local isa AbstractMatrix{<:GaussLegendreRoundoffFloat}
    uprev_vec = _vec(uprev_local)
    dt_abs = check_roundoff ? abs(dt_local) : zero(roundoff_factor)
    W_full = kron(I(num_stages), I(n)) - dt_local * kron(A, J_local)
    LU_full = lu(W_full; check = false)
    integrator.stats.nw += 1
    if !issuccess_W(LU_full)
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        cache.status = Divergence
        return uprev_local, z, [map(zero, uprev_local) for _ in 1:num_stages], false
    end

    ndw = one(eltype(uprev_local))
    ηold = isfinite(cache.ηold) ? cache.ηold : one(cache.ηold)
    η = max(ηold, eps(eltype(integrator.opts.reltol)))^(0.8)
    success = false
    iter = 0
    ff = [map(zero, uprev_local) for _ in 1:num_stages]

    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1

        ff = [f(uprev_local + z[i], p, t_local + c[i] * dt_local) for i in 1:num_stages]
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, num_stages)

        r = zeros(eltype(uprev_local), num_stages * n)
        roundoff = check_roundoff && all(fi -> eltype(fi) <: GaussLegendreRoundoffFloat, ff)
        use_stage_input = check_stage_input && iter > 1 && isfinite(ndw)
        stage_input_bounds = nothing
        for i in 1:num_stages
            acc = @.. A[i, 1] * ff[1]
            mag = roundoff ? abs.(acc) : nothing
            for j in 2:num_stages
                term = @.. A[i, j] * ff[j]
                acc = @.. acc + term
                if roundoff
                    mag = @.. mag + abs(term)
                end
            end

            ri = ((i - 1) * n + 1):(i * n)
            resid = @.. z[i] - dt_local * acc
            @views r[ri] .= _vec(resid)
            if roundoff
                for (l, (rl, zl, ml)) in enumerate(zip(resid, z[i], mag))
                    roundoff, stage_input_bounds = _gausslegendre_residual_within_roundoff(
                        rl, zl, ml, dt_abs, roundoff_factor, use_stage_input,
                        uprev_vec, z, J_local, A, i, l, stage_input_bounds
                    )
                    roundoff || break
                end
            end
        end
        if !all(isfinite, r)
            cache.status = Divergence
            break
        end

        dw_flat = LU_full \ r
        integrator.stats.nsolve += 1
        if !all(isfinite, dw_flat)
            cache.status = Divergence
            break
        end

        dw = if n == 1
            [dw_flat[i] for i in 1:num_stages]
        else
            [dw_flat[((i - 1) * n + 1):(i * n)] for i in 1:num_stages]
        end

        ndwprev = ndw
        ndw = sum(
            internalnorm(
                calculate_residuals(dw[i], uprev_local, uprev_local, atol, rtol, internalnorm, t_local),
                t_local
            )
                for i in 1:num_stages
        )
        finite_norm = isfinite(ndw)
        # A finite first correction can overflow during tolerance scaling or norm evaluation.
        if !finite_norm && !(iter == 1 && isinf(ndw))
            cache.status = Divergence
            break
        end
        roundoff = roundoff && eltype(dw_flat) <: GaussLegendreRoundoffFloat
        if roundoff
            for i in 1:num_stages
                if !_dw_within_roundoff(dw[i], uprev_local, z[i], roundoff_factor)
                    roundoff = false
                    break
                end
            end
        end

        measured_contraction = iter > 1 && isfinite(ndwprev)
        if measured_contraction
            if roundoff
                if ndw < ndwprev
                    θ = ndw / ndwprev
                    if isfinite(θ) && θ < one(θ)
                        η = min(η, θ / (one(θ) - θ))
                    end
                end
            else
                θ = ndw / ndwprev
                (diverge = θ > 1) && (cache.status = Divergence)
                (veryslowconvergence = ndw * θ^(maxiters - iter) > κ * (1 - θ)) &&
                    (cache.status = VerySlowConvergence)
                if diverge || veryslowconvergence
                    break
                end
                η = θ / (1 - θ)
            end
        end

        for i in 1:num_stages
            z[i] = @.. z[i] - dw[i]
        end

        if finite_norm && (roundoff || (η * ndw < κ && (measured_contraction || iszero(ndw))))
            cache.status = η < alg.fast_convergence_cutoff ? FastConvergence : Convergence
            success = true
            break
        end
    end

    cache.ηold = η
    cache.iter = iter

    if !success
        return (uprev_local, z, ff, false)
    end

    ff_final = [f(uprev_local + z[i], p, t_local + c[i] * dt_local) for i in 1:num_stages]
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, num_stages)
    u_out = copy(uprev_local)
    for i in 1:num_stages
        u_out = @.. u_out + dt_local * b[i] * ff_final[i]
    end

    return (u_out, z, ff_final, true)
end

@muladd function perform_step!(
        integrator, cache::GaussLegendreConstantCache,
        repeat_step = false
    )
    (; t, dt, uprev, f, p) = integrator
    (; num_stages) = cache
    (; c, e) = cache.tab
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)

    rtol = @.. reltol^((num_stages + 1) / (num_stages * 2)) / 10
    atol = @.. rtol * (abstol / reltol)

    J = calc_J(integrator, cache)

    # TODO better initial guess
    z = Vector{typeof(uprev)}(undef, num_stages)
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        for i in 1:num_stages
            z[i] = @.. map(zero, uprev)
            integrator.k[i + 2] = map(zero, uprev)
        end
    else
        # Collocation polynomial through (0,0), (c_i, z_i)
        c_prime = Vector{typeof(dt)}(undef, num_stages)
        dt_ratio = dt / cache.dtprev
        derivatives = Matrix{typeof(uprev)}(undef, num_stages, num_stages)
        for i in 1:num_stages
            z[i] = @.. integrator.k[i + 2]
            c_prime[i] = c[i] * dt_ratio
        end
        derivatives[1, 1] = @.. z[1] / c[1]
        for j in 2:num_stages
            derivatives[1, j] = @.. (z[j - 1] - z[j]) / (c[j - 1] - c[j])
        end
        for i in 2:num_stages
            derivatives[i, i] = @.. (
                derivatives[i - 1, i] -
                    derivatives[i - 1, i - 1]
            ) / c[i]
            for j in (i + 1):num_stages
                derivatives[i, j] = @.. (
                    derivatives[i - 1, j - 1] -
                        derivatives[i - 1, j]
                ) / (c[j - i] - c[j])
            end
        end
        for i in 1:num_stages
            z[i] = @.. derivatives[num_stages, num_stages]
            j = num_stages - 1
            while j > 0
                z[i] = @.. derivatives[j, j] + z[i] * (c_prime[i] - c[j])
                j = j - 1
            end
            z[i] = @.. z[i] * c_prime[i]
        end
    end

    u, z, ff, ok = _gausslegendre_substep_constant(integrator, cache, alg, uprev, t, dt, J, atol, rtol, z)
    if !ok
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end

    # Embedded error of the s stage method coming from the s-1 quadrature and the error estimate
    if adaptive
        utilde = @.. dt * e[1] * ff[1]
        for i in 2:num_stages
            utilde = @.. utilde + dt * e[i] * ff[i]
        end
        atmp = calculate_residuals(utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
    end

    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        for i in 1:num_stages
            integrator.k[i + 2] = z[i]
        end
    end

    integrator.fsallast = f(u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    integrator.u = u
    return
end

@muladd function _gausslegendre_substep!(
        u_dest, uprev_local, t_local, dt_local, J_local, new_jac,
        cache::GaussLegendreCache, integrator, alg
    )
    (;
        tab, κ, z, dw, ks, W, ubuff, tmp, atmp, linsolve,
        rtol, atol, num_stages,
    ) = cache
    (; A, b, c) = tab
    (; internalnorm) = integrator.opts
    (; maxiters) = alg
    f, p = integrator.f, integrator.p
    n = length(uprev_local)
    roundoff_factor = _gausslegendre_roundoff_factor(typeof(κ), num_stages)
    check_roundoff = roundoff_factor > zero(roundoff_factor) &&
        dt_local isa GaussLegendreRoundoffFloat &&
        eltype(uprev_local) <: GaussLegendreRoundoffFloat &&
        eltype(ks[1]) <: GaussLegendreRoundoffFloat
    check_stage_input = check_roundoff && J_local isa AbstractMatrix{<:GaussLegendreRoundoffFloat} &&
        (new_jac || first(islinearfunction(integrator)))
    uprev_vec = _vec(uprev_local)
    dt_abs = check_roundoff ? abs(dt_local) : zero(roundoff_factor)

    W .= kron(I(num_stages), I(n)) .- dt_local .* kron(A, J_local)
    integrator.stats.nw += 1

    ndw = one(eltype(uprev_local))
    ηold = isfinite(cache.ηold) ? cache.ηold : one(cache.ηold)
    η = max(ηold, eps(eltype(integrator.opts.reltol)))^(0.8)
    success = false
    iter = 0

    while iter < maxiters
        iter += 1
        integrator.stats.nnonliniter += 1

        for i in 1:num_stages
            @.. tmp = uprev_local + z[i]
            f(ks[i], tmp, p, t_local + c[i] * dt_local)
        end
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, num_stages)

        roundoff = check_roundoff
        use_stage_input = check_stage_input && iter > 1 && isfinite(ndw)
        stage_input_bounds = nothing
        k1_vec = _vec(ks[1])
        for i in 1:num_stages
            z_vec = _vec(z[i])
            ri_offset = (i - 1) * n
            for l in 1:n
                term1 = A[i, 1] * k1_vec[l]
                acc_l = term1
                mag_l = roundoff ? abs(term1) : zero(dt_abs)
                for j in 2:num_stages
                    term = A[i, j] * _vec(ks[j])[l]
                    acc_l += term
                    if roundoff
                        mag_l += abs(term)
                    end
                end
                r_l = z_vec[l] - dt_local * acc_l
                ubuff[ri_offset + l] = r_l
                if roundoff
                    roundoff, stage_input_bounds = _gausslegendre_residual_within_roundoff(
                        r_l, z_vec[l], mag_l, dt_abs, roundoff_factor,
                        use_stage_input, uprev_vec, z, J_local, A, i, l, stage_input_bounds
                    )
                end
            end
        end
        if !all(isfinite, ubuff)
            cache.status = Divergence
            break
        end

        needfactor = iter == 1
        linsolve.b = ubuff
        linsolve.u = ubuff
        if needfactor
            LinearSolve.reinit!(linsolve; A = W)
        end
        set_linear_reltol!(linsolve, integrator.opts.reltol)
        linres = LinearSolve.solve!(linsolve)
        integrator.stats.nsolve += 1
        if _linsolve_failed(integrator, linres) || !all(isfinite, ubuff)
            cache.status = Divergence
            break
        end

        for i in 1:num_stages
            @views copyto!(_vec(dw[i]), ubuff[((i - 1) * n + 1):(i * n)])
        end

        ndwprev = ndw
        ndw = sum(
            begin
                calculate_residuals!(atmp, dw[i], uprev_local, uprev_local, atol, rtol, internalnorm, t_local)
                internalnorm(atmp, t_local)
            end for i in 1:num_stages
        )
        finite_norm = isfinite(ndw)
        if !finite_norm && !(iter == 1 && isinf(ndw))
            cache.status = Divergence
            break
        end
        if roundoff
            for i in 1:num_stages
                z_vec = _vec(z[i])
                dw_vec = _vec(dw[i])
                for l in 1:n
                    if !_within_roundoff_bound(
                            dw_vec[l], abs(uprev_vec[l]), abs(z_vec[l]),
                            roundoff_factor
                        )
                        roundoff = false
                        break
                    end
                end
                roundoff || break
            end
        end

        measured_contraction = iter > 1 && isfinite(ndwprev)
        if measured_contraction
            if roundoff
                if ndw < ndwprev
                    θ = ndw / ndwprev
                    if isfinite(θ) && θ < one(θ)
                        η = min(η, θ / (one(θ) - θ))
                    end
                end
            else
                θ = ndw / ndwprev
                (diverge = θ > 1) && (cache.status = Divergence)
                (veryslowconvergence = ndw * θ^(maxiters - iter) > κ * (1 - θ)) &&
                    (cache.status = VerySlowConvergence)
                if diverge || veryslowconvergence
                    break
                end
                η = θ / (1 - θ)
            end
        end

        for i in 1:num_stages
            @.. z[i] = z[i] - dw[i]
        end

        if finite_norm && (roundoff || (η * ndw < κ && (measured_contraction || iszero(ndw))))
            cache.status = η < alg.fast_convergence_cutoff ? FastConvergence : Convergence
            success = true
            break
        end
    end

    cache.ηold = η
    cache.iter = iter

    if !success
        return false
    end

    @.. u_dest = uprev_local
    for i in 1:num_stages
        @.. tmp = uprev_local + z[i]
        f(ks[i], tmp, p, t_local + c[i] * dt_local)
        @.. u_dest = u_dest + dt_local * b[i] * ks[i]
    end
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, num_stages)

    return true
end

@muladd function perform_step!(integrator, cache::GaussLegendreCache, repeat_step = false)
    (; t, dt, uprev, u, f, p, fsallast) = integrator
    (; atmp, J, z, w, c_prime, derivatives, utilde, ks, rtol, atol, num_stages) = cache
    (; c, e) = cache.tab
    (; internalnorm, adaptive) = integrator.opts
    alg = unwrap_alg(integrator, true)

    new_jac = do_newJ(integrator, alg, cache, repeat_step)
    new_jac && (calc_J!(J, integrator, cache); cache.W_γdt = dt)

    # TODO better initial guess
    if integrator.iter == 1 || integrator.derivative_discontinuity || alg.extrapolant == :constant
        cache.dtprev = one(cache.dtprev)
        for i in 1:num_stages
            @.. z[i] = map(zero, u)
            @.. w[i] = map(zero, u)
            integrator.k[i + 2] = map(zero, u)
        end
    else
        # Collocation polynomial through (0,0), (c_i, z_i)
        dt_ratio = dt / cache.dtprev
        for i in 1:num_stages
            @.. z[i] = integrator.k[i + 2]
            c_prime[i] = c[i] * dt_ratio
        end
        @.. derivatives[1, 1] = z[1] / c[1]
        for j in 2:num_stages
            @.. derivatives[1, j] = (z[j - 1] - z[j]) / (c[j - 1] - c[j])
        end
        for i in 2:num_stages
            @.. derivatives[i, i] = (
                derivatives[i - 1, i] -
                    derivatives[i - 1, i - 1]
            ) / c[i]
            for j in (i + 1):num_stages
                @.. derivatives[i, j] = (
                    derivatives[i - 1, j - 1] -
                        derivatives[i - 1, j]
                ) / (c[j - i] - c[j])
            end
        end
        for i in 1:num_stages
            @.. z[i] = derivatives[num_stages, num_stages]
            j = num_stages - 1
            while j > 0
                @.. z[i] = derivatives[j, j] + z[i] * (c_prime[i] - c[j])
                j = j - 1
            end
            @.. z[i] = z[i] * c_prime[i]
        end
    end

    ok = _gausslegendre_substep!(u, uprev, t, dt, J, new_jac, cache, integrator, alg)
    if !ok
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return
    end

    # Embedded error of the s stage method coming from the s-1 quadrature and the error estimate
    if adaptive
        @.. utilde = dt * e[1] * ks[1]
        for i in 2:num_stages
            @.. utilde = utilde + dt * e[i] * ks[i]
        end
        calculate_residuals!(atmp, utilde, uprev, u, atol, rtol, internalnorm, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, internalnorm(atmp, t))
    end

    if OrdinaryDiffEqCore.get_EEst(integrator) <= oneunit(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.dtprev = dt
        for i in 1:num_stages
            integrator.k[i + 2] .= z[i]
        end
    end

    f(fsallast, u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    return
end
