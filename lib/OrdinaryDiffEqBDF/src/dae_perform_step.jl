function initialize!(integrator, cache::DImplicitEulerConstantCache)
    integrator.kshortsize = 2
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.k[1] = integrator.du
    return
end

function initialize!(integrator, cache::DImplicitEulerCache)
    integrator.kshortsize = 2
    (; k₁, k₂) = cache
    resize!(integrator.k, integrator.kshortsize)
    integrator.k .= [k₁, k₂]
    integrator.k[1] .= integrator.du
    return nothing
end

@muladd function perform_step!(
        integrator, cache::DImplicitEulerConstantCache,
        repeat_step = false
    )
    (; t, dt, uprev, u, f, p) = integrator
    (; nlsolver) = cache

    nlsolver.z = zero(u)
    nlsolver.tmp = zero(u)
    nlsolver.γ = 1
    nlsolver.method = COEFFICIENT_MULTISTEP
    z = nlsolve!(nlsolver, integrator, cache, repeat_step)
    nlsolvefail(nlsolver) && return
    u = uprev + z

    if integrator.opts.adaptive && integrator.success_iter > 0
        # local truncation error (LTE) bound by dt^2/2*max|y''(t)|
        # use 2nd divided differences (DD) a la SPICE and Shampine

        # TODO: check numerical stability
        uprev2 = integrator.uprev2
        tprev = integrator.tprev

        dt1 = dt * (t + dt - tprev)
        dt2 = (t - tprev) * (t + dt - tprev)
        c = 7 / 12 # default correction factor in SPICE (LTE overestimated by DD)
        r = c * dt^2 # by mean value theorem 2nd DD equals y''(s)/2 for some s

        tmp = r *
            integrator.opts.internalnorm.((u - uprev) / dt1 - (uprev - uprev2) / dt2, t)
        atmp = calculate_residuals(
            tmp, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    else
        OrdinaryDiffEqCore.set_EEst!(integrator, 1)
    end

    integrator.u = u
    integrator.du = (u - uprev) / dt

    if integrator.opts.calck
        integrator.k[2] = integrator.k[1]
        integrator.k[1] = integrator.du
    end
end

@muladd function perform_step!(integrator, cache::DImplicitEulerCache, repeat_step = false)
    (; t, dt, uprev, du, u, f, p) = integrator
    (; atmp, nlsolver) = cache
    (; tmp) = nlsolver

    @. nlsolver.z = false
    @. nlsolver.tmp = false
    nlsolver.γ = 1
    nlsolver.method = COEFFICIENT_MULTISTEP
    z = nlsolve!(nlsolver, integrator, cache, repeat_step)
    nlsolvefail(nlsolver) && return
    @.. broadcast = false u = uprev + z
    @.. broadcast = false du = z * inv(dt)

    if integrator.opts.adaptive && integrator.success_iter > 0
        # local truncation error (LTE) bound by dt^2/2*max|y''(t)|
        # use 2nd divided differences (DD) a la SPICE and Shampine

        # TODO: check numerical stability
        uprev2 = integrator.uprev2
        tprev = integrator.tprev

        dt1 = dt * (t + dt - tprev)
        dt2 = (t - tprev) * (t + dt - tprev)
        c = 7 / 12 # default correction factor in SPICE (LTE overestimated by DD)
        r = c * dt^2 # by mean value theorem 2nd DD equals y''(s)/2 for some s

        @.. broadcast = false tmp = r * integrator.opts.internalnorm(
            (u - uprev) / dt1 -
                (uprev - uprev2) / dt2, t
        )
        calculate_residuals!(
            atmp, tmp, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    else
        OrdinaryDiffEqCore.set_EEst!(integrator, 1)
    end

    if integrator.opts.calck
        integrator.k[2] .= integrator.k[1]
        integrator.k[1] .= du
    end
end

function initialize!(integrator, cache::DABDF2ConstantCache)
    integrator.kshortsize = 2
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.k[1] = integrator.du
    return
end

@muladd function perform_step!(integrator, cache::DABDF2ConstantCache, repeat_step = false)
    (; t, f, p) = integrator
    (; dtₙ₋₁, nlsolver) = cache
    dtₙ, uₙ, uₙ₋₁, uₙ₋₂ = integrator.dt, integrator.u, integrator.uprev, integrator.uprev2

    if integrator.iter == 1 && !integrator.derivative_discontinuity
        cache.dtₙ₋₁ = dtₙ
        perform_step!(integrator, cache.eulercache, repeat_step)
        integrator.fsalfirst = @.. broadcast = false (integrator.u - integrator.uprev) / dtₙ
        # DImplicitEuler is not FSAL and leaves integrator.fsallast stale, but DABDF2 is
        # FSAL: the next step copies fsallast into fsalfirst. Seed fsallast with the
        # startup derivative so the first BDF2 error estimate sees a valid duₙ₋₁.
        integrator.fsallast = integrator.fsalfirst
        cache.fsalfirstprev = integrator.fsalfirst
        return
    end

    # precalculations
    ρ = dtₙ / dtₙ₋₁
    c1 = ρ^2 / (1 + 2ρ)

    nlsolver.γ = (1 + ρ) / (1 + 2ρ)
    nlsolver.α = Int64(1) // 1
    nlsolver.method = COEFFICIENT_MULTISTEP

    nlsolver.z = zero(uₙ)

    nlsolver.tmp = -c1 * uₙ₋₁ + c1 * uₙ₋₂
    z = nlsolve!(nlsolver, integrator, cache, repeat_step)
    nlsolvefail(nlsolver) && return

    uₙ = uₙ₋₁ + z
    integrator.du = du = (nlsolver.α * z + nlsolver.tmp) * inv(nlsolver.γ * dtₙ)
    # fsallast is the BDF2 derivative duₙ (matching fsalfirst = duₙ₋₁), not the chord
    # slope z/dtₙ; the latter makes the LTE second-difference estimate inconsistent.
    integrator.fsallast = du

    if integrator.opts.adaptive
        tmp = integrator.fsallast - (1 + dtₙ / dtₙ₋₁) * integrator.fsalfirst +
            (dtₙ / dtₙ₋₁) * cache.fsalfirstprev
        est = (dtₙ₋₁ + dtₙ) / 6 * tmp
        atmp = calculate_residuals(
            est, uₙ₋₁, uₙ, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    ################################### Finalize

    if OrdinaryDiffEqCore.get_EEst(integrator) < one(OrdinaryDiffEqCore.get_EEst(integrator))
        cache.fsalfirstprev = integrator.fsalfirst
        cache.dtₙ₋₁ = dtₙ
    end

    integrator.u = uₙ

    if integrator.opts.calck
        integrator.k[2] = integrator.k[1]
        integrator.k[1] = integrator.du
    end
    return
end

function initialize!(integrator, cache::DABDF2Cache)
    integrator.kshortsize = 2
    (; k₁, k₂) = cache.eulercache
    resize!(integrator.k, integrator.kshortsize)
    integrator.k .= [k₁, k₂]
    integrator.k[1] .= integrator.du
    return nothing
end

@muladd function perform_step!(integrator, cache::DABDF2Cache, repeat_step = false)
    (; t, dt, du, f, p) = integrator
    (; atmp, dtₙ₋₁, nlsolver) = cache
    (; z, tmp) = nlsolver
    uₙ, uₙ₋₁, uₙ₋₂, dtₙ = integrator.u, integrator.uprev, integrator.uprev2, integrator.dt

    if integrator.iter == 1 && !integrator.derivative_discontinuity
        cache.dtₙ₋₁ = dtₙ
        perform_step!(integrator, cache.eulercache, repeat_step)
        @.. broadcast = false integrator.fsalfirst = (uₙ - uₙ₋₁) / dt
        # DImplicitEuler is not FSAL and leaves integrator.fsallast stale, but DABDF2 is
        # FSAL: the next step copies fsallast into fsalfirst. Seed fsallast with the
        # startup derivative so the first BDF2 error estimate sees a valid duₙ₋₁.
        @.. broadcast = false integrator.fsallast = integrator.fsalfirst
        cache.fsalfirstprev .= integrator.fsalfirst
        return
    end

    # precalculations
    ρ = dtₙ / dtₙ₋₁
    c1 = ρ^2 / (1 + 2ρ)

    nlsolver.γ = (1 + ρ) / (1 + 2ρ)
    nlsolver.α = Int64(1) // 1
    nlsolver.method = COEFFICIENT_MULTISTEP
    @.. broadcast = false nlsolver.tmp = -c1 * uₙ₋₁ + c1 * uₙ₋₂
    nlsolver.z .= zero(eltype(z))
    z = nlsolve!(nlsolver, integrator, cache, repeat_step)
    nlsolvefail(nlsolver) && return

    @.. broadcast = false uₙ = uₙ₋₁ + z
    @.. broadcast = false du = (nlsolver.α * z + nlsolver.tmp) * inv(nlsolver.γ * dt)

    @.. broadcast = false integrator.fsallast = du
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    if integrator.opts.adaptive
        btilde0 = (dtₙ₋₁ + dtₙ) * Int64(1) // 6
        btilde1 = 1 + ρ
        btilde2 = ρ
        @.. broadcast = false tmp = btilde0 *
            (
            integrator.fsallast - btilde1 * integrator.fsalfirst +
                btilde2 * cache.fsalfirstprev
        )
        calculate_residuals!(
            atmp, tmp, uₙ₋₁, uₙ, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    ################################### Finalize

    if OrdinaryDiffEqCore.get_EEst(integrator) < one(OrdinaryDiffEqCore.get_EEst(integrator))
        @.. broadcast = false cache.fsalfirstprev = integrator.fsalfirst
        cache.dtₙ₋₁ = dtₙ
    end
    return
end

function _dfbdf_residual_within_abstol(integrator, resid, t)
    (; abstol, internalnorm) = integrator.opts
    if abstol isa Number
        return internalnorm(resid, t) <= abstol
    else
        return internalnorm(resid ./ abstol, t) <= 1
    end
end

_dfbdf_all_differential(vars) = vars !== nothing && all(vars)

function _dfbdf_check_callback_startup(integrator, cache, max_order)
    return cache.iters_from_event <= max_order && !isempty(integrator.opts.callback) &&
        isnewton(cache.nlsolver)
end

_dfbdf_residual(integrator, ::DFBDFConstantCache, du, u, t) =
    integrator.f(du, u, integrator.p, t)

function _dfbdf_residual(integrator, cache::DFBDFCache, du, u, t)
    integrator.f(cache.tmp, du, u, integrator.p, t)
    return cache.tmp
end

function _dfbdf_consistent(integrator, cache, du, u, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    return _dfbdf_residual_within_abstol(integrator, _dfbdf_residual(integrator, cache, du, u, t), t)
end

function _dfbdf_startup_residual(integrator, cache, du, u, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    return try
        _dfbdf_residual(integrator, cache, du, u, t)
    catch err
        err isa DomainError || rethrow()
        nothing
    end
end

function _dfbdf_startup_eligible(integrator, cache)
    integrator.opts.adaptive && cache.iters_from_event == 0 || return false
    (; duprev, uprev, t) = integrator
    resid = _dfbdf_startup_residual(integrator, cache, duprev, uprev, t)
    return resid !== nothing && _dfbdf_residual_within_abstol(integrator, resid, t)
end

function _dfbdf_valid_startup_seed(integrator, cache, u)
    (; uprev, dt, t) = integrator
    # Match the BDF1 derivative at the proposed seed with a zero Newton increment.
    du = @.. broadcast = false (u - uprev) * inv(cache.nlsolver.γ * dt)
    resid = _dfbdf_startup_residual(integrator, cache, du, u, t + dt)
    return resid !== nothing && all(isfinite, resid)
end

# A residual that one-ulp changes of the arguments already move past the threshold cannot
# be brought below it by further iterations or a smaller `dt`.
function _dfbdf_attainable(integrator, cache, du, u, t)
    ε = eps(float(one(constvalue(eltype(u)))))
    resid = copy(_dfbdf_residual(integrator, cache, du, u, t))
    shifted = _dfbdf_residual(integrator, cache, (1 + ε) * du, (1 - ε) * u, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 2)
    return _dfbdf_residual_within_abstol(integrator, shifted - resid, t)
end

# Bounded so that a residual noisier than `_dfbdf_attainable` detects cannot exhaust `dt`.
function _dfbdf_reject_inconsistent!(integrator, cache)
    integrator.opts.adaptive && cache.consfailcnt < 10 || return false
    integrator.force_stepfail = true
    integrator.stats.nnonlinconvfail += 1
    return true
end

function _dfbdf_refine_callback_candidate!(integrator, cache)
    (; nlsolver) = cache
    γW = nlsolver.γ * integrator.dt / nlsolver.α
    update_W!(nlsolver, integrator, cache, γW, false, (true, true))
    # The first Newton iteration passes the refreshed matrix to the linear solver.
    nlsolver.iter = 1
    ndz = compute_step!(nlsolver, integrator, γW)
    integrator.stats.nnonliniter += 1
    if !isfinite(ndz)
        integrator.force_stepfail = true
        integrator.stats.nnonlinconvfail += 1
        return false
    end
    OrdinaryDiffEqCore.apply_step!(nlsolver, integrator)
    return true
end


_dfbdf_nonzero_columns(J::Number, du) = !iszero(J)

function _dfbdf_nonzero_columns(J, du)
    # A matrix-vector product keeps sparse and banded Jacobians O(nnz).
    colsum = transpose(abs.(J)) * fill!(similar(vec(du), real(eltype(J))), true)
    return .!iszero.(colsum)
end

# `dt * duprev` for the states whose derivative enters `f`; the others keep their accepted
# value, which keeps the solve on the current algebraic branch. Overwrites `nlsolver.tmp`.
function _dfbdf_start_increment(integrator, cache)
    (; dt, duprev, uprev, differential_vars) = integrator
    increment = @.. broadcast = false dt * duprev
    if differential_vars !== nothing
        return @.. broadcast = false ifelse(differential_vars, increment, zero(increment))
    end
    (; nlsolver) = cache
    nlsolver.tmp = increment
    update_W!(nlsolver, integrator, cache, dt, false, (true, true))
    differential = _dfbdf_nonzero_columns(nlsolver.cache.dae_jacobians.J_du, duprev)
    uprev isa Number && return ifelse(differential, increment, zero(increment))
    return ArrayInterface.restructure(
        uprev, ifelse.(differential, vec(increment), zero(eltype(increment)))
    )
end

# With the BDF state as the base, z is the trapezoidal correction to that state.
function _dfbdf_trapezoid_correction!(integrator, cache::DFBDFConstantCache, u, z)
    (; nlsolver) = cache
    cache.u₀ = u
    nlsolver.tmp = @.. broadcast = false (nlsolver.tmp + z) - (integrator.dt / 2) * integrator.duprev
    nlsolver.z = zero(nlsolver.z)
    nlsolver.γ = 1 // 2
    markfirststage!(nlsolver)
    return nlsolve!(nlsolver, integrator, cache)
end

function _dfbdf_trapezoid_correction!(integrator, cache::DFBDFCache, u, z)
    (; nlsolver) = cache
    @.. broadcast = false cache.u₀ = u
    @.. broadcast = false nlsolver.tmp = (nlsolver.tmp + z) - (integrator.dt / 2) * integrator.duprev
    @.. broadcast = false nlsolver.z = zero(eltype(nlsolver.z))
    nlsolver.γ = 1 // 2
    markfirststage!(nlsolver)
    return nlsolve!(nlsolver, integrator, cache)
end

function initialize!(integrator, cache::DFBDFConstantCache{max_order}) where {max_order}
    integrator.kshortsize = max_order + 1
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.fsalfirst = integrator.f(
        integrator.du, integrator.uprev, integrator.p,
        integrator.t
    ) # Pre-start fsal
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    # k[1..max_order+1] = solution values at fixed Chebyshev reference nodes
    integrator.fsallast = zero(integrator.fsalfirst)
    for i in 1:(max_order + 1)
        integrator.k[i] = zero(integrator.fsalfirst)
    end

    derivative_discontinuity = integrator.derivative_discontinuity
    integrator.derivative_discontinuity = true
    reinitFBDF!(integrator, cache)
    integrator.derivative_discontinuity = derivative_discontinuity
    return
end

function perform_step!(
        integrator, cache::DFBDFConstantCache{max_order},
        repeat_step = false
    ) where {max_order}
    # History is stored at the committed times fl(t + dt): step by that increment.
    dt = integrator.dt
    integrator.dt = (integrator.t + dt) - integrator.t
    _dfbdf_perform_step!(integrator, cache, repeat_step)
    integrator.dt = dt
    return nothing
end

function _dfbdf_perform_step!(
        integrator, cache::DFBDFConstantCache{max_order},
        repeat_step
    ) where {max_order}
    reinitFBDF!(integrator, cache)
    (;
        ts, u_history, order, u_corrector, bdf_coeffs, r, nlsolver,
        ts_tmp, iters_from_event, nconsteps,
    ) = cache
    (; t, dt, u, uprev) = integrator

    k = order

    # Predictor: evaluate Lagrange interpolant through u_history at Θ=1
    # using actual (variable) theta nodes. No need to fill integrator.k.
    n_pred = k + 1
    pred_thetas = Vector{typeof(t)}(undef, n_pred)
    start_increment = zero(u)
    cold_start = _dfbdf_startup_eligible(integrator, cache)
    if iters_from_event >= 1
        for j in 1:n_pred
            pred_thetas[j] = (ts[j] - t) / dt
        end
        cache.u₀ = _eval_lagrange_oop(one(t), pred_thetas, u_history, n_pred)
    else
        cache.u₀ = uprev
    end
    markfirststage!(nlsolver)

    # Corrector: evaluate Lagrange interpolant at equidistant past points
    if u isa Number
        fill!(u_corrector, zero(eltype(u)))
    else
        for i in eachindex(u_corrector)
            u_corrector[i] = zero(u_corrector[i])
        end
    end
    if u isa Number
        if iters_from_event >= 1
            for i in 1:(k - 1)
                u_corrector[i] = _eval_lagrange_oop(
                    oftype(t, -i), pred_thetas, u_history, n_pred
                )
            end
        end
        tmp = uprev * bdf_coeffs[k, 2]
        for i in 1:(k - 1)
            tmp += u_corrector[i] * bdf_coeffs[k, i + 2]
        end
    else
        if iters_from_event >= 1
            for i in 1:(k - 1)
                u_corrector[i] = _eval_lagrange_oop(
                    oftype(t, -i), pred_thetas, u_history, n_pred
                )
            end
        end
        tmp = uprev * bdf_coeffs[k, 2]
        for i in 1:(k - 1)
            tmp = @.. broadcast = false tmp + u_corrector[i] * bdf_coeffs[k, i + 2]
        end
    end

    nlsolver.γ = bdf_coeffs[k, 1]
    nlsolver.α = Int64(1) // 1
    nlsolver.method = COEFFICIENT_MULTISTEP
    if cold_start && isnewton(nlsolver)
        increment = _dfbdf_start_increment(integrator, cache)
        seed = uprev + increment
        if _dfbdf_valid_startup_seed(integrator, cache, seed)
            cache.u₀ = seed
            start_increment = increment
        end
    end
    nlsolver.tmp = tmp + cache.u₀
    nlsolver.z = zero(nlsolver.z)
    z = nlsolve!(nlsolver, integrator, cache, repeat_step)
    nlsolvefail(nlsolver) && return
    u = z + cache.u₀
    du = (nlsolver.α * z + nlsolver.tmp) * inv(nlsolver.γ * dt)
    if _dfbdf_check_callback_startup(integrator, cache, max_order)
        tstep = t + dt
        refinements = 0
        while !_dfbdf_consistent(integrator, cache, du, u, tstep)
            refinements > 0 && !_dfbdf_attainable(integrator, cache, du, u, tstep) && break
            if refinements == nlsolver.maxiters
                _dfbdf_reject_inconsistent!(integrator, cache) && return
                break
            end
            _dfbdf_refine_callback_candidate!(integrator, cache) || return
            z = nlsolver.z
            u = z + cache.u₀
            du = (nlsolver.α * z + nlsolver.tmp) * inv(nlsolver.γ * dt)
            refinements += 1
        end
    end

    for j in 2:k
        r[j] = (1 - j)
        for i in 2:(k + 1)
            r[j] *= ((t + dt - j * dt) - ts[i]) / (i * dt)
        end
    end

    terkp1 = z
    if cold_start
        if _dfbdf_all_differential(integrator.differential_vars)
            terkp1 = @.. broadcast = false (z + start_increment) - dt * integrator.duprev
        else
            correction = _dfbdf_trapezoid_correction!(integrator, cache, u, z)
            nlsolvefail(nlsolver) && return
            terkp1 = -2 * correction
        end
    else
        for j in 1:(k + 1)
            terkp1 *= j * dt / (t + dt - ts[j])
        end
    end

    lte = -1 / (1 + k)
    for j in 2:k
        lte -= (bdf_coeffs[k, j] // bdf_coeffs[k, 1]) * r[j]
    end
    lte *= terkp1

    if integrator.opts.adaptive
        for i in 1:(k + 1)
            ts_tmp[i + 1] = ts[i]
        end
        ts_tmp[1] = t + dt
        atmp = calculate_residuals(
            lte, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))

        terk = estimate_terk(integrator, cache, k + 1, Val(max_order), u)
        atmp = calculate_residuals(
            terk, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        cache.terk = integrator.opts.internalnorm(atmp, t)

        if k > 1
            terkm1 = estimate_terk(integrator, cache, k, Val(max_order), u)
            atmp = calculate_residuals(
                terkm1, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            cache.terkm1 = integrator.opts.internalnorm(atmp, t)
        end
        if k > 2
            terkm2 = estimate_terk(integrator, cache, k - 1, Val(max_order), u)
            atmp = calculate_residuals(
                terkm2, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            cache.terkm2 = integrator.opts.internalnorm(atmp, t)
        end
        if cache.qwait == 0 && k < max_order
            atmp = calculate_residuals(
                terkp1, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            cache.terkp1 = integrator.opts.internalnorm(atmp, t)
        else
            cache.terkp1 = zero(cache.terk)
        end
    end
    integrator.u = u
    integrator.fsallast = integrator.du = du
    if integrator.opts.calck
        # Store dense output: resample Lagrange interpolant at Chebyshev nodes
        n = min(k + 1, max_order + 1)
        calck_thetas = Vector{typeof(t)}(undef, n)
        calck_thetas[1] = one(t)
        for j in 1:min(k, max_order)
            calck_thetas[1 + j] = (ts[j] - t) / dt
        end
        calck_values = Vector{typeof(u)}(undef, n)
        calck_values[1] = u isa Number ? u : copy(u)
        for j in 1:min(k, max_order)
            calck_values[1 + j] = u isa Number ? u_history[j] : copy(u_history[j])
        end
        _resample_at_chebyshev!(integrator.k, calck_values, calck_thetas, n)
        for j in (n + 1):(max_order + 1)
            integrator.k[j] = zero(u)
        end
    end
    return nothing
end

function initialize!(integrator, cache::DFBDFCache{max_order}) where {max_order}
    integrator.kshortsize = max_order + 1

    resize!(integrator.k, integrator.kshortsize)
    for i in 1:(max_order + 1)
        integrator.k[i] = cache.dense[i]
    end

    derivative_discontinuity = integrator.derivative_discontinuity
    integrator.derivative_discontinuity = true
    reinitFBDF!(integrator, cache)
    integrator.derivative_discontinuity = derivative_discontinuity
    return
end

function perform_step!(
        integrator, cache::DFBDFCache{max_order},
        repeat_step = false
    ) where {max_order}
    dt = integrator.dt
    integrator.dt = (integrator.t + dt) - integrator.t
    _dfbdf_perform_step!(integrator, cache, repeat_step)
    integrator.dt = dt
    return nothing
end

function _dfbdf_perform_step!(
        integrator, cache::DFBDFCache{max_order},
        repeat_step
    ) where {max_order}
    reinitFBDF!(integrator, cache)
    (;
        ts, u_history, order, u_corrector, bdf_coeffs, r, nlsolver,
        terk_tmp, terkp1_tmp, atmp, tmp, u₀, ts_tmp, equi_ts, dense,
    ) = cache
    (; t, dt, u, uprev) = integrator

    k = order

    # Predictor: evaluate Lagrange interpolant through u_history at Θ=1
    # using actual (variable) theta nodes. No need to fill integrator.k.
    n_pred = k + 1
    @.. broadcast = false terkp1_tmp = zero(eltype(u))
    cold_start = _dfbdf_startup_eligible(integrator, cache)
    if cache.iters_from_event >= 1
        for j in 1:n_pred
            equi_ts[j] = (ts[j] - t) / dt
        end
        _eval_lagrange_iip!(u₀, one(t), equi_ts, u_history, n_pred)
    else
        @.. broadcast = false u₀ = uprev
    end
    markfirststage!(nlsolver)

    # Corrector: evaluate Lagrange interpolant at equidistant past points
    for h in u_corrector
        fill!(h, zero(eltype(h)))
    end
    if cache.iters_from_event >= 1
        for i in 1:(k - 1)
            _eval_lagrange_iip!(u_corrector[i], oftype(t, -i), equi_ts, u_history, n_pred)
        end
    end

    nlsolver.γ = bdf_coeffs[k, 1]
    nlsolver.α = Int64(1) // 1
    nlsolver.method = COEFFICIENT_MULTISTEP
    if cold_start && isnewton(nlsolver)
        increment = _dfbdf_start_increment(integrator, cache)
        @.. broadcast = false terk_tmp = uprev + increment
        if _dfbdf_valid_startup_seed(integrator, cache, terk_tmp)
            copyto!(u₀, terk_tmp)
            copyto!(terkp1_tmp, increment)
        end
    end
    @.. broadcast = false tmp = uprev * bdf_coeffs[k, 2]
    for i in 1:(k - 1)
        @.. broadcast = false tmp += u_corrector[i] * bdf_coeffs[k, i + 2]
    end
    @.. broadcast = false nlsolver.tmp = tmp + u₀
    @.. broadcast = false nlsolver.z = zero(eltype(nlsolver.z))
    z = nlsolve!(nlsolver, integrator, cache, repeat_step)
    nlsolvefail(nlsolver) && return
    @.. broadcast = false u = z + u₀
    @.. broadcast = false integrator.fsallast = integrator.du = (
        nlsolver.α * z + nlsolver.tmp
    ) * inv(nlsolver.γ * dt)
    if _dfbdf_check_callback_startup(integrator, cache, max_order)
        tstep = t + dt
        refinements = 0
        while !_dfbdf_consistent(integrator, cache, integrator.du, u, tstep)
            refinements > 0 &&
                !_dfbdf_attainable(integrator, cache, integrator.du, u, tstep) && break
            if refinements == nlsolver.maxiters
                _dfbdf_reject_inconsistent!(integrator, cache) && return
                break
            end
            _dfbdf_refine_callback_candidate!(integrator, cache) || return
            @.. broadcast = false u = z + u₀
            @.. broadcast = false integrator.fsallast = integrator.du = (
                nlsolver.α * z + nlsolver.tmp
            ) * inv(nlsolver.γ * dt)
            refinements += 1
        end
    end

    for j in 2:k
        r[j] = (1 - j)
        for i in 2:(k + 1)
            r[j] *= ((t + dt - j * dt) - ts[i]) / (i * dt)
        end
    end

    @.. broadcast = false terkp1_tmp += z
    if cold_start
        if _dfbdf_all_differential(integrator.differential_vars)
            @.. broadcast = false terkp1_tmp -= dt * integrator.duprev
        else
            correction = _dfbdf_trapezoid_correction!(integrator, cache, u, z)
            @.. broadcast = false u = u₀
            nlsolvefail(nlsolver) && return
            @.. broadcast = false terkp1_tmp = -2 * correction
        end
    else
        for j in 1:(k + 1)
            @.. broadcast = false terkp1_tmp *= j * dt / (t + dt - ts[j])
        end
    end

    lte = -1 / (1 + k)
    for j in 2:k
        lte -= (bdf_coeffs[k, j] // bdf_coeffs[k, 1]) * r[j]
    end
    @.. broadcast = false terk_tmp = lte * terkp1_tmp
    if integrator.opts.adaptive
        (; abstol, reltol, internalnorm) = integrator.opts
        for i in 1:(k + 1)
            ts_tmp[i + 1] = ts[i]
        end
        ts_tmp[1] = t + dt
        calculate_residuals!(
            atmp, terk_tmp, uprev, u, abstol, reltol,
            internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
        estimate_terk!(integrator, cache, k + 1, Val(max_order))
        calculate_residuals!(
            atmp, terk_tmp, uprev, u, abstol, reltol,
            internalnorm, t
        )
        cache.terk = integrator.opts.internalnorm(atmp, t)

        if k > 1
            estimate_terk!(integrator, cache, k, Val(max_order))
            calculate_residuals!(
                atmp, terk_tmp, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            cache.terkm1 = integrator.opts.internalnorm(atmp, t)
        end
        if k > 2
            estimate_terk!(integrator, cache, k - 1, Val(max_order))
            calculate_residuals!(
                atmp, terk_tmp, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            cache.terkm2 = integrator.opts.internalnorm(atmp, t)
        end
        if cache.qwait == 0 && k < max_order
            calculate_residuals!(
                atmp, terkp1_tmp, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            cache.terkp1 = integrator.opts.internalnorm(atmp, t)
        else
            cache.terkp1 = zero(cache.terkp1)
        end
    end
    if integrator.opts.calck
        # Store dense output: resample Lagrange interpolant at Chebyshev nodes.
        # Use _resample_at_chebyshev_direct_iip! to read from u and u_history
        # directly, avoiding scratch buffer type mismatches during AD.
        n = min(k + 1, max_order + 1)
        equi_ts[1] = one(eltype(equi_ts))
        for j in 1:min(k, max_order)
            equi_ts[1 + j] = (ts[j] - t) / dt
        end
        _resample_at_chebyshev_direct_iip!(integrator.k, u, u_history, equi_ts, n)
        for j in (n + 1):(max_order + 1)
            fill!(integrator.k[j], zero(eltype(u)))
        end
    end
    return nothing
end

############################################ DNordsieckBDF
# ================================================================= DAE stepping
# The corrector solves  f((zn[1] + l1*acor)/dt, ypred + acor, p, t+dt) = 0.
# `_compute_rhs!` for a `DAEFunction` forms `du = (tmp + α*z)*invγdt` and
# `u = cache.u₀ + z`, so with α = 1, γ = 1/l1 (invγdt = l1/dt) it is enough to set
# `tmp = zn[1]/l1` and `u₀ = ypred`; then `cj = l1/dt`, exactly IDA's leading
# coefficient.
function initialize!(integrator, cache::DNordsieckBDFCache)
    reset_nordsieck_history!(cache)
    integrator.kshortsize = cache.max_order_int + 1
    resize!(integrator.k, integrator.kshortsize)
    @inbounds for i in 1:(integrator.kshortsize)
        integrator.k[i] = zero(integrator.u)
    end
    copyto!(integrator.fsalfirst, integrator.du)
    return nothing
end

function initialize!(integrator, cache::DNordsieckBDFConstantCache)
    reset_nordsieck_history!(cache)
    integrator.kshortsize = cache.max_order_int + 1
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    @inbounds for i in 1:(integrator.kshortsize)
        integrator.k[i] = zero(integrator.u)
    end
    integrator.fsalfirst = integrator.du
    return nothing
end

# For a DAE the derivative history comes from `integrator.du`, not from f.
function nordsieck_start_dae!(integrator, cache, iip::Val{true})
    (; uprev, dt) = integrator
    zn = cache.zn
    copyto!(zn[1], uprev)
    @.. broadcast = false zn[2] = dt * integrator.du
    @inbounds for j in 3:length(zn)
        fill!(zn[j], zero(eltype(uprev)))
    end
    return _nordsieck_start_common!(cache, dt)
end
function nordsieck_start_dae!(integrator, cache, iip::Val{false})
    (; uprev, dt) = integrator
    zn = cache.zn
    zn[1] = uprev
    zn[2] = dt * integrator.du
    @inbounds for j in 3:length(zn)
        zn[j] = zero(uprev)
    end
    return _nordsieck_start_common!(cache, dt)
end

function perform_step!(integrator, cache::DNordsieckBDFCache, repeat_step = false)
    (; t, dt, uprev, u, p) = integrator
    iip = Val(true)
    nlsolver = cache.nlsolver
    nordsieck_needs_start(integrator, cache) &&
        nordsieck_start_dae!(integrator, cache, iip)

    nordsieck_prepare!(integrator, cache, iip)
    nordsieck_predict!(cache, iip)
    nordsieck_set_coeffs!(cache, dt)

    zn = cache.zn
    copyto!(cache.ypred, zn[1])
    copyto!(cache.u₀, cache.ypred)
    l1 = cache.l[2]

    @.. broadcast = false nlsolver.tmp = zn[2] / l1
    markfirststage!(nlsolver)
    fill!(nlsolver.z, zero(eltype(nlsolver.z)))
    nlsolver.γ = inv(l1)
    nlsolver.α = one(l1)
    nlsolver.method = COEFFICIENT_MULTISTEP
    z = nlsolve!(nlsolver, integrator, cache, repeat_step)
    nlsolvefail(nlsolver) && return

    @.. broadcast = false cache.acor = z
    @.. broadcast = false u = cache.ypred + z
    if integrator.opts.adaptive
        OrdinaryDiffEqCore.set_EEst!(
            integrator,
            cache.tq[2] * _nord_wrms(integrator, cache, cache.acor, uprev, u)
        )
    end
    @.. broadcast = false integrator.fsallast = (zn[2] + l1 * cache.acor) / dt
    _nordsieck_finish_fixed!(integrator, cache, iip)
    return nothing
end

function perform_step!(integrator, cache::DNordsieckBDFConstantCache, repeat_step = false)
    (; t, dt, uprev, p) = integrator
    iip = Val(false)
    nlsolver = cache.nlsolver
    nordsieck_needs_start(integrator, cache) &&
        nordsieck_start_dae!(integrator, cache, iip)

    nordsieck_prepare!(integrator, cache, iip)
    nordsieck_predict!(cache, iip)
    nordsieck_set_coeffs!(cache, dt)

    zn = cache.zn
    cache.ypred = zn[1]
    cache.u₀ = cache.ypred
    l1 = cache.l[2]

    nlsolver.tmp = @.. zn[2] / l1
    markfirststage!(nlsolver)
    nlsolver.z = zero(cache.ypred)
    nlsolver.γ = inv(l1)
    nlsolver.α = one(l1)
    nlsolver.method = COEFFICIENT_MULTISTEP
    z = nlsolve!(nlsolver, integrator, cache, repeat_step)
    nlsolvefail(nlsolver) && return

    cache.acor = z
    u = @.. cache.ypred + z
    if integrator.opts.adaptive
        OrdinaryDiffEqCore.set_EEst!(
            integrator,
            cache.tq[2] * _nord_wrms(integrator, cache, cache.acor, uprev, u)
        )
    end
    integrator.fsallast = @.. (zn[2] + l1 * cache.acor) / dt
    integrator.u = u
    _nordsieck_finish_fixed!(integrator, cache, iip)
    return nothing
end
