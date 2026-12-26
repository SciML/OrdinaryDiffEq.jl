function _reject_failed_rosenbrock_step!(integrator, retcode)
    integrator.force_stepfail = true
    # A failed solve cannot be accepted or retried at the same forced minimum step.
    if integrator.opts.adaptive && integrator.opts.force_dtmin &&
            abs(integrator.dt) <= timedepentdtmin(integrator)
        SciMLBase.terminate!(integrator, retcode)
    end
    return nothing
end

# Core source trees before the rejection fix do not provide this hook.
@static if isdefined(OrdinaryDiffEqCore, :_singular_retry_overflows)
    function OrdinaryDiffEqCore._singular_retry_overflows(
            dt, cache::Union{Rosenbrock23Cache, Rosenbrock32Cache}
        )
        return OrdinaryDiffEqCore._step_reciprocal_overflows(dt * cache.tab.d)
    end

    function OrdinaryDiffEqCore._singular_retry_overflows(
            dt, cache::Union{Rosenbrock23ConstantCache, Rosenbrock32ConstantCache}
        )
        return OrdinaryDiffEqCore._step_reciprocal_overflows(dt * cache.d)
    end

    function OrdinaryDiffEqCore._singular_retry_overflows(
            dt, cache::Union{RosenbrockCache, RosenbrockCombinedConstantCache}
        )
        dt_val = constvalue(dt)
        invdt = inv(dt_val)
        if !isfinite(invdt) || OrdinaryDiffEqCore._step_reciprocal_overflows(dt_val * cache.tab.gamma)
            return true
        end
        if cache isa RosenbrockCache
            scale_type = typeof(constvalue(zero(eltype(cache.dtC))))
            return any(c -> !isfinite(convert(scale_type, constvalue(c) * invdt)), cache.tab.C)
        end
        return any(c -> !isfinite(constvalue(c) * invdt), cache.tab.C)
    end
end

@inline function _rosenbrock_linsolve_failed!(integrator, linres)
    integrator.stats.nsolve += 1
    if !SciMLBase.successful_retcode(linres.retcode) &&
            linres.retcode != SciMLBase.ReturnCode.Default
        linres.retcode === SciMLBase.ReturnCode.Singular &&
            OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        recursivecopy!(integrator.u, integrator.uprev)
        retcode = linres.retcode === SciMLBase.ReturnCode.Singular ?
            SciMLBase.ReturnCode.Singular : SciMLBase.ReturnCode.ConvergenceFailure
        _reject_failed_rosenbrock_step!(integrator, retcode)
        return true
    end
    return false
end

@inline function _publish_rosenbrock_interpolation!(integrator, cache)
    # Keep completed interpolation data until every stage solve has succeeded.
    cache.k₁, cache.dense₁ = cache.dense₁, cache.k₁
    cache.k₂, cache.dense₂ = cache.dense₂, cache.k₂
    integrator.k[1] = cache.dense₁
    integrator.k[2] = cache.dense₂
    return nothing
end

function initialize!(
        integrator, cache::Union{
            Rosenbrock23Cache,
            Rosenbrock32Cache,
        }
    )
    integrator.kshortsize = 2
    resize!(integrator.k, integrator.kshortsize)
    integrator.k[1] = cache.dense₁
    integrator.k[2] = cache.dense₂
    integrator.f(integrator.fsalfirst, integrator.uprev, integrator.p, integrator.t)
    return OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
end

function initialize!(
        integrator,
        cache::Union{
            Rosenbrock23ConstantCache,
            Rosenbrock32ConstantCache,
        }
    )
    integrator.kshortsize = 2
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    # Avoid undefined entries if k is an array of arrays
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = zero(integrator.fsalfirst)
    integrator.k[2] = zero(integrator.fsalfirst)
    return
end

@muladd function perform_step!(integrator, cache::Rosenbrock23Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p, opts) = integrator
    (; k₁, k₂, k₃, du1, du2, f₁, fsalfirst, fsallast, dT, J, W, tmp, uf, tf, linsolve_tmp, jac_config, atmp, weight) = cache
    stage_limiter! = integrator.opts.stage_limiter!
    (; c₃₂, d) = cache.tab

    # Assignments
    sizeu = size(u)
    mass_matrix = integrator.f.mass_matrix

    # Precalculations
    dtγ = dt * d
    neginvdtγ = -inv(dtγ)
    dto2 = dt / 2
    dto6 = dt / 6

    if repeat_step
        f(integrator.fsalfirst, uprev, p, t)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end

    new_W = calc_rosenbrock_differentiation!(integrator, cache, dtγ, dtγ, repeat_step)

    calculate_residuals!(
        weight, fill!(weight, one(eltype(u))), uprev, uprev,
        integrator.opts.abstol, integrator.opts.reltol,
        integrator.opts.internalnorm, t
    )

    if repeat_step || !new_W
        linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, b = _vec(linsolve_tmp))
    else
        linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, A = W, b = _vec(linsolve_tmp))
    end
    _rosenbrock_linsolve_failed!(integrator, linres) && return nothing

    vecu = _vec(linres.u)
    veck₁ = _vec(k₁)

    @.. veck₁ = vecu * neginvdtγ
    @.. u = uprev + dto2 * k₁
    stage_limiter!(u, integrator, p, t + dto2)
    f(f₁, u, p, t + dto2)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    if mass_matrix === I
        copyto!(tmp, k₁)
    else
        mul!(_vec(tmp), mass_matrix, _vec(k₁))
    end

    @.. linsolve_tmp = f₁ - tmp

    linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, b = _vec(linsolve_tmp))
    _rosenbrock_linsolve_failed!(integrator, linres) && return nothing
    vecu = _vec(linres.u)
    veck₂ = _vec(k₂)

    @.. veck₂ = vecu * neginvdtγ + veck₁
    @.. u = uprev + dt * k₂
    stage_limiter!(u, integrator, p, t + dt)

    if integrator.opts.adaptive
        f(k₃, u, p, t + dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

        if mass_matrix === I
            @.. broadcast = false linsolve_tmp = k₃ - c₃₂ * (k₂ - f₁) -
                2(k₁ - fsalfirst) + dtγ * dT
        else
            @.. broadcast = false du2 = c₃₂ * k₂ + 2k₁
            mul!(_vec(du1), mass_matrix, _vec(du2))
            @.. broadcast = false linsolve_tmp = k₃ - du1 + c₃₂ * f₁ + 2fsalfirst +
                dtγ * dT
        end

        linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, b = _vec(linsolve_tmp))
        _rosenbrock_linsolve_failed!(integrator, linres) && return nothing
        recursivecopy!(fsallast, k₃)
        vecu = _vec(linres.u)
        veck3 = _vec(k₃)
        @.. veck3 = vecu * neginvdtγ

        has_algebraic_vars = cache.algebraic_vars !== nothing && any(cache.algebraic_vars)
        if !has_algebraic_vars
            # Avoid the mask path when every component is differential.
            @.. broadcast = false tmp = dto6 * (k₁ - 2 * k₂ + k₃)
        else
            veck₁ = _vec(k₁)
            veck₂ = _vec(k₂)
            veck₃ = _vec(k₃)
            vectmp = _vec(tmp)
            @.. broadcast = false vectmp = ifelse(
                cache.algebraic_vars,
                false, dto6 * (veck₁ - 2 * veck₂ + veck₃)
            )
        end
        calculate_residuals!(
            atmp, tmp, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))

        # Only add the algebraic residual when at least one component is algebraic.
        if has_algebraic_vars
            algvar = reshape(cache.algebraic_vars, size(u))
            # Divide in-place so vector abstol does not allocate a temporary reciprocal.
            @.. atmp = ifelse(algvar, fsallast, false) / integrator.opts.abstol
            OrdinaryDiffEqCore.set_EEst!(integrator, OrdinaryDiffEqCore.get_EEst(integrator) + (integrator.opts.internalnorm(atmp, t)))
        end
    end
    return _publish_rosenbrock_interpolation!(integrator, cache)
end

@muladd function perform_step!(integrator, cache::Rosenbrock32Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p, opts) = integrator
    (; k₁, k₂, k₃, du1, du2, f₁, fsalfirst, fsallast, dT, J, W, tmp, uf, tf, linsolve_tmp, jac_config, atmp, weight) = cache
    stage_limiter! = integrator.opts.stage_limiter!
    (; c₃₂, d) = cache.tab

    # Assignments
    sizeu = size(u)
    mass_matrix = integrator.f.mass_matrix

    # Precalculations
    dtγ = dt * d
    neginvdtγ = -inv(dtγ)
    dto2 = dt / 2
    dto6 = dt / 6

    if repeat_step
        f(integrator.fsalfirst, uprev, p, t)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end

    new_W = calc_rosenbrock_differentiation!(integrator, cache, dtγ, dtγ, repeat_step)

    calculate_residuals!(
        weight, fill!(weight, one(eltype(u))), uprev, uprev,
        integrator.opts.abstol, integrator.opts.reltol,
        integrator.opts.internalnorm, t
    )

    if repeat_step || !new_W
        linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, b = _vec(linsolve_tmp))
    else
        linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, A = W, b = _vec(linsolve_tmp))
    end
    _rosenbrock_linsolve_failed!(integrator, linres) && return nothing

    vecu = _vec(linres.u)
    veck₁ = _vec(k₁)

    @.. veck₁ = vecu * neginvdtγ
    @.. broadcast = false u = uprev + dto2 * k₁
    stage_limiter!(u, integrator, p, t + dto2)
    f(f₁, u, p, t + dto2)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    if mass_matrix === I
        tmp .= k₁
    else
        mul!(_vec(tmp), mass_matrix, _vec(k₁))
    end

    @.. broadcast = false linsolve_tmp = f₁ - tmp

    linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, b = _vec(linsolve_tmp))
    _rosenbrock_linsolve_failed!(integrator, linres) && return nothing
    vecu = _vec(linres.u)
    veck₂ = _vec(k₂)

    @.. veck₂ = vecu * neginvdtγ + veck₁
    @.. tmp = uprev + dt * k₂
    stage_limiter!(u, integrator, p, t + dt)
    f(k₃, tmp, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    if mass_matrix === I
        @.. broadcast = false linsolve_tmp = k₃ - c₃₂ * (k₂ - f₁) - 2(k₁ - fsalfirst) +
            dtγ * dT
    else
        @.. broadcast = false du2 = c₃₂ * k₂ + 2k₁
        mul!(_vec(du1), mass_matrix, _vec(du2))
        @.. broadcast = false linsolve_tmp = k₃ - du1 + c₃₂ * f₁ + 2fsalfirst + dtγ * dT
    end

    linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, b = _vec(linsolve_tmp))
    _rosenbrock_linsolve_failed!(integrator, linres) && return nothing
    recursivecopy!(fsallast, k₃)
    vecu = _vec(linres.u)
    veck3 = _vec(k₃)

    @.. veck3 = vecu * neginvdtγ
    @.. broadcast = false u = uprev + dto6 * (k₁ + 4k₂ + k₃)


    if integrator.opts.adaptive
        @.. broadcast = false tmp = dto6 * (k₁ - 2 * k₂ + k₃)
        calculate_residuals!(
            atmp, tmp, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))

        if cache.algebraic_vars !== nothing
            # Divide in-place so vector abstol does not allocate a temporary reciprocal.
            @.. atmp = ifelse(cache.algebraic_vars, fsallast, false) / integrator.opts.abstol
            OrdinaryDiffEqCore.set_EEst!(integrator, OrdinaryDiffEqCore.get_EEst(integrator) + (integrator.opts.internalnorm(atmp, t)))
        end
    end
    return _publish_rosenbrock_interpolation!(integrator, cache)
end

@muladd function perform_step!(
        integrator, cache::Rosenbrock23ConstantCache,
        repeat_step = false
    )
    (; t, dt, uprev, u, f, p) = integrator
    (; c₃₂, d, tf, uf) = cache

    # Precalculations
    dtγ = dt * d
    neginvdtγ = -inv(dtγ)
    dto2 = dt / 2
    dto6 = dt / 6

    if repeat_step
        integrator.fsalfirst = f(uprev, p, t)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end

    mass_matrix = integrator.f.mass_matrix
    zero_uniform_scaling = mass_matrix isa UniformScaling && iszero(mass_matrix.λ)

    # Time derivative and W matrix (with Jacobian reuse for W-methods)
    dT, W = calc_rosenbrock_differentiation(integrator, cache, dtγ, repeat_step)
    if !issuccess_W(W)
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        integrator.u = uprev
        _reject_failed_rosenbrock_step!(integrator, SciMLBase.ReturnCode.Singular)
        return nothing
    end

    k₁ = _restructure_state(uprev, W \ _vec((integrator.fsalfirst + dtγ * dT))) * neginvdtγ
    integrator.stats.nsolve += 1
    tmp = @.. uprev + dto2 * k₁
    f₁ = f(tmp, p, t + dto2)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    if mass_matrix === I
        k₂ = _restructure_state(uprev, W \ _vec(f₁ - k₁))
    else
        k₂ = _restructure_state(uprev, W \ _vec(f₁ - mass_matrix * k₁))
    end
    k₂ = @.. k₂ * neginvdtγ + k₁
    integrator.stats.nsolve += 1
    u = uprev + dt * k₂

    if integrator.opts.adaptive
        integrator.fsallast = f(u, p, t + dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

        if mass_matrix === I
            linsolve_tmp = @.. (
                integrator.fsallast - c₃₂ * (k₂ - f₁) -
                    2 * (k₁ - integrator.fsalfirst) + dtγ * dT
            )
        else
            linsolve_tmp = mass_matrix * (@.. c₃₂ * k₂ + 2 * k₁)
            linsolve_tmp = @.. (
                integrator.fsallast - linsolve_tmp +
                    c₃₂ * f₁ + 2 * integrator.fsalfirst + dtγ * dT
            )
        end
        k₃ = _restructure_state(uprev, W \ _vec(linsolve_tmp)) * neginvdtγ
        integrator.stats.nsolve += 1

        if u isa Number
            utilde = dto6 * f.mass_matrix[1, 1] * (k₁ - 2 * k₂ + k₃)
        elseif zero_uniform_scaling
            # A zero UniformScaling has no differential variables, even though
            # Core represents UniformScaling mass matrices without a mask.
            utilde = zero.(u)
        elseif integrator.differential_vars === nothing
            # Nonzero UniformScaling and identity-mass ODEs have no algebraic mask.
            utilde = @.. dto6 * (k₁ - 2 * k₂ + k₃)
        else
            # Match the in-place cache: the error estimate is a state-space
            # defect, not a mass-matrix-scaled residual. Exclude algebraic
            # components before applying the state tolerances.
            zero_state = zero(eltype(u))
            utilde = @.. ifelse(
                integrator.differential_vars, dto6 * (k₁ - 2 * k₂ + k₃), zero_state
            )
        end
        atmp = calculate_residuals(
            utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))

        if mass_matrix !== I
            if integrator.differential_vars !== nothing
                zero_du = zero(eltype(integrator.fsallast))
                atmp = @. ifelse(integrator.differential_vars, zero_du, integrator.fsallast) /
                    integrator.opts.abstol
                OrdinaryDiffEqCore.set_EEst!(integrator, OrdinaryDiffEqCore.get_EEst(integrator) + (integrator.opts.internalnorm(atmp, t)))
            elseif zero_uniform_scaling
                # With a zero UniformScaling every equation is algebraic.
                atmp = @. integrator.fsallast / integrator.opts.abstol
                OrdinaryDiffEqCore.set_EEst!(integrator, OrdinaryDiffEqCore.get_EEst(integrator) + (integrator.opts.internalnorm(atmp, t)))
            end
        end
    end
    integrator.k[1] = k₁
    integrator.k[2] = k₂
    integrator.u = u
    return nothing
end

@muladd function perform_step!(
        integrator, cache::Rosenbrock32ConstantCache,
        repeat_step = false
    )
    (; t, dt, uprev, u, f, p) = integrator
    (; c₃₂, d, tf, uf) = cache

    # Precalculations
    dtγ = dt * d
    neginvdtγ = -inv(dtγ)
    dto2 = dt / 2
    dto6 = dt / 6

    mass_matrix = integrator.f.mass_matrix

    if repeat_step
        integrator.fsalfirst = f(uprev, p, t)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end

    # Time derivative and W matrix (with Jacobian reuse for W-methods)
    dT, W = calc_rosenbrock_differentiation(integrator, cache, dtγ, repeat_step)
    if !issuccess_W(W)
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        integrator.u = uprev
        _reject_failed_rosenbrock_step!(integrator, SciMLBase.ReturnCode.Singular)
        return nothing
    end

    k₁ = _restructure_state(uprev, W \ -_vec((integrator.fsalfirst + dtγ * dT))) / dtγ
    integrator.stats.nsolve += 1
    tmp = @.. uprev + dto2 * k₁
    f₁ = f(tmp, p, t + dto2)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    if mass_matrix === I
        k₂ = _restructure_state(uprev, W \ _vec(f₁ - k₁))
    else
        linsolve_tmp = f₁ - mass_matrix * k₁
        k₂ = _restructure_state(uprev, W \ _vec(linsolve_tmp))
    end
    k₂ = @.. k₂ * neginvdtγ + k₁

    integrator.stats.nsolve += 1
    tmp = @.. uprev + dt * k₂
    integrator.fsallast = f(tmp, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    if mass_matrix === I
        linsolve_tmp = @.. (
            integrator.fsallast - c₃₂ * (k₂ - f₁) -
                2(k₁ - integrator.fsalfirst) + dtγ * dT
        )
    else
        linsolve_tmp = mass_matrix * (@.. c₃₂ * k₂ + 2 * k₁)
        linsolve_tmp = @.. (
            integrator.fsallast - linsolve_tmp +
                c₃₂ * f₁ + 2 * integrator.fsalfirst + dtγ * dT
        )
    end
    k₃ = _restructure_state(uprev, W \ _vec(linsolve_tmp)) * neginvdtγ
    integrator.stats.nsolve += 1
    u = @.. uprev + dto6 * (k₁ + 4k₂ + k₃)

    if integrator.opts.adaptive
        utilde = @.. dto6 * (k₁ - 2k₂ + k₃)
        atmp = calculate_residuals(
            utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))

        if mass_matrix !== I
            # Also broadcasts ifelse over differential_vars (master used unbroadcasted
            # ifelse(::BitVector, ...), which MethodErrors for any mass-matrix DAE).
            atmp = @. ifelse(integrator.differential_vars, false, integrator.fsallast) /
                integrator.opts.abstol
            OrdinaryDiffEqCore.set_EEst!(integrator, OrdinaryDiffEqCore.get_EEst(integrator) + (integrator.opts.internalnorm(atmp, t)))
        end
    end

    integrator.k[1] = k₁
    integrator.k[2] = k₂
    integrator.u = u
    return nothing
end

#### Rodas4 type method — unified perform_step for all Rosenbrock/Rodas methods

function initialize!(integrator, cache::RosenbrockCombinedConstantCache)
    H_rows = size(cache.tab.H, 1)
    integrator.kshortsize = H_rows > 0 ? H_rows : 2
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    # Avoid undefined entries if k is an array of arrays
    for i in 1:(integrator.kshortsize)
        integrator.k[i] = zero(integrator.u)
    end
    return
end

@muladd function perform_step!(
        integrator, cache::RosenbrockCombinedConstantCache, repeat_step = false
    )
    (; t, dt, uprev, u, f, p) = integrator
    (; tf, uf) = cache
    (; A, C, gamma, c, d, H) = cache.tab

    invdt = inv(dt)
    dtgamma = dt * gamma

    mass_matrix = integrator.f.mass_matrix

    # Time derivative and W matrix (with Jacobian reuse for W-methods)
    dT, W = calc_rosenbrock_differentiation(integrator, cache, dtgamma, repeat_step)
    if !issuccess_W(W)
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        integrator.u = uprev
        _reject_failed_rosenbrock_step!(integrator, SciMLBase.ReturnCode.Singular)
        return nothing
    end

    # Initialize ks
    num_stages = size(A, 1)
    du = f(uprev, p, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    fsalfirst_cache = du  # save for interpolation (du gets overwritten in stage loop)
    linsolve_tmp = @.. du + (dt * d[1]) * dT
    k1 = _restructure_state(uprev, W \ -_vec(linsolve_tmp))
    integrator.stats.nsolve += 1
    # constant number for type stability make sure this is greater than num_stages
    ks = ntuple(Returns(k1), Val(20))

    # Loop for stages
    for stage in 2:num_stages
        u = uprev
        for i in 1:(stage - 1)
            u = @.. u + A[stage, i] * ks[i]
        end

        # Skip redundant f evaluation when a[stage,:]=a[stage-1,:] and c[stage]=c[stage-1]
        # (Rosenbrock4 methods: stage 4 reuses du from stage 3)
        if stage > 2 && c[stage] == c[stage - 1] &&
                all(j -> A[stage, j] == A[stage - 1, j], 1:(stage - 1))
            # du is already correct from previous stage
        else
            du = f(u, p, t + c[stage] * dt)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        end

        # Compute linsolve_tmp for current stage
        linsolve_tmp = zero(du)
        if mass_matrix === I
            for i in 1:(stage - 1)
                linsolve_tmp = @.. linsolve_tmp + (C[stage, i] * invdt) * ks[i]
            end
        else
            for i in 1:(stage - 1)
                linsolve_tmp = @.. linsolve_tmp + (C[stage, i] * invdt) * ks[i]
            end
            linsolve_tmp = mass_matrix * linsolve_tmp
        end
        linsolve_tmp = @.. du + (dt * d[stage]) * dT + linsolve_tmp

        ks = Base.setindex(ks, _restructure_state(uprev, W \ -_vec(linsolve_tmp)), stage)
        integrator.stats.nsolve += 1
    end
    # Solution update using explicit b weights
    tab = cache.tab
    u = copy(uprev)
    for i in 1:num_stages
        if !iszero(tab.b[i])
            u = @.. u + tab.b[i] * ks[i]
        end
    end

    if integrator.opts.adaptive && tab.btilde !== nothing
        # Error estimate using explicit btilde weights
        du = zero(uprev)
        for i in 1:num_stages
            if !iszero(tab.btilde[i])
                du = @.. du + tab.btilde[i] * ks[i]
            end
        end
        atmp = calculate_residuals(
            du, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    if integrator.opts.calck
        if size(H, 1) > 0
            for j in eachindex(integrator.k)
                integrator.k[j] = zero(integrator.k[1])
            end
            for i in 1:num_stages
                for j in eachindex(integrator.k)
                    integrator.k[j] = @.. integrator.k[j] + H[j, i] * ks[i]
                end
            end
            if (integrator.alg isa Rodas5Pr) && integrator.opts.adaptive &&
                    (OrdinaryDiffEqCore.get_EEst(integrator) < 1.0)
                k2 = 0.5 * (
                    uprev + u +
                        0.5 *
                        (integrator.k[1] + 0.5 * (integrator.k[2] + 0.5 * integrator.k[3]))
                )
                du1 = (0.25 * (integrator.k[2] + integrator.k[3]) - uprev + u) / dt
                du = f(k2, p, t + dt / 2)
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                if mass_matrix === I
                    du2 = du1 - du
                else
                    du2 = mass_matrix * du1 - du
                end
                EEst = norm(du2) /
                    norm(integrator.opts.abstol .+ integrator.opts.reltol .* k2)
                OrdinaryDiffEqCore.set_EEst!(integrator, max(EEst, OrdinaryDiffEqCore.get_EEst(integrator)))
            end
        else
            # No H matrix: set k[1]=f(uprev), k[2]=f(u_new) for Hermite interpolation
            integrator.k[1] = fsalfirst_cache
            integrator.k[2] = f(u, p, t + dt)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        end
    end

    integrator.u = u
    return nothing
end

function initialize!(integrator, cache::RosenbrockCache)
    integrator.kshortsize = length(cache.dense)
    resize!(integrator.k, integrator.kshortsize)
    for i in 1:(integrator.kshortsize)
        integrator.k[i] = cache.dense[i]
    end
    if integrator.t isa BatchTime
        integrator.f(cache.du, integrator.uprev, integrator.p, integrator.t)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end
    return
end

# Fused single-sweep accumulation kernels for the stage loops below. Each
# replaces a sequence of per-coefficient broadcasts — one full memory sweep per
# tableau entry — with a single sweep, which is where the pre-consolidation
# hand-unrolled kernels got their speed. The tableau coefficients are hoisted
# into an NTuple through a bounded `@nif` ladder (single function, not
# per-`Val{num_stages}` specializations, so no compile-time blowup) and the
# inner term expansion unrolls statically so the sweep SIMD-vectorizes.
# `Array` states take these; anything without fast scalar indexing (GPU etc.)
# keeps the per-coefficient broadcast fallback. Beyond 8 fused terms (only
# Rodas6P's late stages) the fallback path is used as well.

@inline function _madd_terms(acc, idx, cs::Tuple, karrs::Tuple)
    c = first(cs)
    # Exact-zero coefficients (e.g. Rodas5P's btilde = [0,0,0,0,0,0,0,1]) must
    # skip their term rather than multiply through: 0 * NaN/Inf is NaN, so a
    # transient non-finite value in an unrelated, zero-weighted stage (from an
    # ill-conditioned early-stage solve, e.g. right after a callback-driven
    # parameter jump) would otherwise silently poison the whole accumulation
    # even though the mathematically correct result never depends on that term.
    newacc = iszero(c) ? acc : muladd(c, (@inbounds first(karrs)[idx]), acc)
    return _madd_terms(newacc, idx, Base.tail(cs), Base.tail(karrs))
end
@inline _madd_terms(acc, idx, ::Tuple{}, ::Tuple{}) = acc

@inline function _fused_lincomb!(
        out::Array, base::Array, cs::NTuple{N, Any}, karrs::NTuple{N, Any}
    ) where {N}
    @inbounds @simd ivdep for idx in eachindex(out)
        out[idx] = _madd_terms(base[idx], idx, cs, karrs)
    end
    return nothing
end

@inline function _fused_lincomb!(
        out::Array, ::Nothing, cs::NTuple{N, Any}, karrs::NTuple{N, Any}
    ) where {N}
    z = zero(eltype(out))
    @inbounds @simd ivdep for idx in eachindex(out)
        out[idx] = _madd_terms(z, idx, cs, karrs)
    end
    return nothing
end

# out .= base .+ sum(A[stage, i] .* ks[i] for i in 1:(stage-1))
@inline function _stage_accum!(
        out::Array, base::Array, A::AbstractMatrix, ks::Vector{<:Array}, stage::Int
    )
    nks = stage - 1
    if nks <= 8
        Base.Cartesian.@nif 8 n -> (nks == n) n -> begin
            cs = Base.Cartesian.@ntuple n i -> A[stage, i]
            ka = Base.Cartesian.@ntuple n i -> ks[i]
            _fused_lincomb!(out, base, cs, ka)
        end
    else
        _stage_accum_fallback!(out, base, A, ks, stage)
    end
    return nothing
end

_stage_accum!(out, base, A, ks, stage::Int) =
    _stage_accum_fallback!(out, base, A, ks, stage)

@inline function _stage_accum_fallback!(out, base, A, ks, stage::Int)
    out === base || copyto!(out, base)
    @inbounds for i in 1:(stage - 1)
        @.. out += A[stage, i] * ks[i]
    end
    return nothing
end

# linsolve_tmp .= du .+ dtd_s .* dT .+ sum(dtC[stage, i] .* ks[i] for i in 1:(stage-1))
@inline function _stage_rhs!(
        linsolve_tmp::Array, du::Array, dtd_s, dT::Array, dtC::AbstractMatrix,
        ks::Vector{<:Array}, stage::Int
    )
    nks = stage - 1
    if nks <= 8
        Base.Cartesian.@nif 8 n -> (nks == n) n -> begin
            cs = Base.Cartesian.@ntuple n i -> dtC[stage, i]
            ka = Base.Cartesian.@ntuple n i -> ks[i]
            @inbounds @simd ivdep for idx in eachindex(linsolve_tmp)
                linsolve_tmp[idx] = _madd_terms(
                    muladd(dtd_s, dT[idx], du[idx]), idx, cs, ka
                )
            end
        end
    else
        _stage_rhs_fallback!(linsolve_tmp, du, dtd_s, dT, dtC, ks, stage)
    end
    return nothing
end

_stage_rhs!(linsolve_tmp, du, dtd_s, dT, dtC, ks, stage::Int) =
    _stage_rhs_fallback!(linsolve_tmp, du, dtd_s, dT, dtC, ks, stage)

@inline function _stage_rhs_fallback!(linsolve_tmp, du, dtd_s, dT, dtC, ks, stage::Int)
    @.. linsolve_tmp = du + dtd_s * dT
    @inbounds for i in 1:(stage - 1)
        @.. linsolve_tmp += dtC[stage, i] * ks[i]
    end
    return nothing
end

# out .= (base or zero) .+ sum(w[i] .* ks[i]); zero weights are multiplied
# through on the fused path (exact zeros, ks are always finite solver output)
# and skipped on the fallback path.
@inline function _weighted_sum!(
        out::Array, base::Union{Array, Nothing}, w::AbstractVector, ks::Vector{<:Array}
    )
    nks = length(ks)
    if nks <= 8
        Base.Cartesian.@nif 8 n -> (nks == n) n -> begin
            cs = Base.Cartesian.@ntuple n i -> w[i]
            ka = Base.Cartesian.@ntuple n i -> ks[i]
            _fused_lincomb!(out, base, cs, ka)
        end
    else
        _weighted_sum_fallback!(out, base, w, ks)
    end
    return nothing
end

_weighted_sum!(out, base, w, ks) = _weighted_sum_fallback!(out, base, w, ks)

@inline function _weighted_sum_fallback!(out, base, w, ks)
    if base === nothing
        fill!(out, zero(eltype(out)))
    else
        out === base || copyto!(out, base)
    end
    @inbounds for i in eachindex(ks)
        if !iszero(w[i])
            @.. out += w[i] * ks[i]
        end
    end
    return nothing
end

# kj .= sum(H[j, i] .* ks[i] for i in eachindex(ks))
@inline function _dense_row!(kj::Array, H::AbstractMatrix, j::Int, ks::Vector{<:Array})
    nks = length(ks)
    if nks <= 8
        Base.Cartesian.@nif 8 n -> (nks == n) n -> begin
            cs = Base.Cartesian.@ntuple n i -> H[j, i]
            ka = Base.Cartesian.@ntuple n i -> ks[i]
            _fused_lincomb!(kj, nothing, cs, ka)
        end
    else
        _dense_row_fallback!(kj, H, j, ks)
    end
    return nothing
end

_dense_row!(kj, H, j::Int, ks) = _dense_row_fallback!(kj, H, j, ks)

@inline function _dense_row_fallback!(kj, H, j::Int, ks)
    fill!(kj, zero(eltype(kj)))
    @inbounds for i in eachindex(ks)
        @.. kj += H[j, i] * ks[i]
    end
    return nothing
end

@muladd function _rosenbrock_prepare_trial!(integrator, cache, dt, repeat_step)
    (; t, uprev, u, f, p) = integrator
    (; dtC, dtd, W, ks, linsolve_tmp, weight) = cache
    (; C, gamma, d) = cache.tab
    # Precalculations
    @. dtC = C * inv(dt)
    @. dtd = dt * d
    dtgamma = dt * gamma

    if !repeat_step
        # On a repeated step uprev and t are unchanged, so fsalfirst is still valid.
        f(cache.fsalfirst, uprev, p, t)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end

    new_W = calc_rosenbrock_differentiation!(integrator, cache, dtd[1], dtgamma, repeat_step)

    calculate_residuals!(
        weight, fill!(weight, one(eltype(u))), uprev, uprev,
        integrator.opts.abstol, integrator.opts.reltol,
        integrator.opts.internalnorm, t
    )

    if repeat_step || !new_W
        linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, b = _vec(linsolve_tmp))
    else
        linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, A = W, b = _vec(linsolve_tmp))
    end
    _rosenbrock_linsolve_failed!(integrator, linres) && return true

    @.. $(_vec(ks[1])) = -linres.u
    return false
end

function _rosenbrock_prepare_trial!(integrator, cache, dt::BatchTime, repeat_step)
    (; t, uprev, f, p) = integrator
    (; tab, du, dT, W, linsolve, jac_config, grad_config) = cache
    (; solver, workspace, diagonal, inv_dt) = linsolve
    (; active, failed) = integrator.controller_cache.lanes
    gamma = tab.gamma

    dt_row = Base.broadcastable(dt)
    active_row = transpose(active)
    @. inv_dt = inv(ifelse(active_row, dt_row, one(gamma)))
    ad = alg_autodiff(cache.alg)
    column_jacobian!(W, integrator, du, ad, jac_config)
    @. diagonal -= inv_dt / gamma
    solver(Val(:factor), workspace, W, active, failed)
    integrator.stats.nw += 1

    f(du, uprev, p, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    column_tgradient!(dT, integrator, du, ad, grad_config)
    _rosenbrock_stage_rhs!(cache, dt, I, 1)
    _rosenbrock_solve_stage!(integrator, cache, dt, 1)
    return false
end

@inline _rosenbrock_stage_time!(integrator, cache, t, dt, c) = muladd(c, dt, t)

@inline function _rosenbrock_stage_time!(integrator, cache, t::BatchTime, dt, c)
    stage_time = cache.linsolve.stage_time
    values = stage_time.values
    (; active, failed, next_t) = integrator.controller_cache.lanes
    @. values = ifelse(
        active & !failed, ifelse(isone(c), next_t.values, muladd(c, dt.values, t.values)), t.values
    )
    return stage_time
end

@inline @muladd function _rosenbrock_stage_rhs!(cache, dt, mass_matrix, stage)
    (; du, du1, du2, dT, dtC, dtd, ks, linsolve_tmp) = cache
    if mass_matrix === I
        _stage_rhs!(linsolve_tmp, du, dtd[stage], dT, dtC, ks, stage)
    else
        fill!(du1, zero(eltype(du1)))
        _stage_accum!(du1, du1, dtC, ks, stage)
        mul!(_vec(du2), mass_matrix, _vec(du1))
        @.. linsolve_tmp = du + dtd[stage] * dT + du2
    end
    return nothing
end

@inline function _rosenbrock_stage_rhs!(cache, dt::BatchTime, mass_matrix, stage)
    (; linsolve_tmp, du, dT, ks) = cache
    (; C, d) = cache.tab
    inv_dt = cache.linsolve.inv_dt
    d_stage = d[stage]
    dt_row = Base.broadcastable(dt)
    @. linsolve_tmp = -muladd(dt_row * d_stage, dT, du)
    @inbounds for j in 1:(stage - 1)
        coefficient = -C[stage, j]
        iszero(coefficient) && continue
        k = ks[j]
        @. linsolve_tmp = muladd(coefficient * inv_dt, k, linsolve_tmp)
    end
    return nothing
end

@inline function _rosenbrock_solve_stage!(integrator, cache, dt, stage)
    (; ks, linsolve_tmp) = cache
    linres = dolinsolve(integrator, cache.linsolve; alg = cache.alg, b = _vec(linsolve_tmp))
    _rosenbrock_linsolve_failed!(integrator, linres) && return true
    @.. $(_vec(ks[stage])) = -linres.u
    return false
end

@inline function _rosenbrock_solve_stage!(integrator, cache, dt::BatchTime, stage)
    (; linsolve, ks, W, linsolve_tmp) = cache
    (; solver, workspace) = linsolve
    (; active, failed) = integrator.controller_cache.lanes
    solver(Val(:solve), workspace, ks[stage], W, linsolve_tmp, active, failed)
    integrator.stats.nsolve += 1
    return false
end

@inline function _rosenbrock_residuals!(cache, integrator, t)
    (; uprev, u, opts) = integrator
    return calculate_residuals!(
        cache.atmp, cache.du, uprev, u, opts.abstol, opts.reltol, opts.internalnorm, t
    )
end

@inline function _rosenbrock_residuals!(cache, integrator, t::BatchTime)
    (; uprev, u, opts) = integrator
    return broadcast!(
        calculate_residuals, cache.atmp, cache.du, uprev, u, opts.abstol, opts.reltol,
        Ref(opts.internalnorm), t
    )
end

@muladd function perform_step!(integrator, cache::RosenbrockCache, repeat_step = false)
    (; t, dt, uprev, u, f, p, opts) = integrator
    (; du, du1, du2, ks, atmp, tab) = cache
    (; A, c, H) = tab
    mass_matrix = f.mass_matrix

    _rosenbrock_prepare_trial!(integrator, cache, dt, repeat_step) && return nothing

    for stage in 2:length(ks)
        _stage_accum!(u, uprev, A, ks, stage)

        stage_time = _rosenbrock_stage_time!(integrator, cache, t, dt, c[stage])
        opts.stage_limiter!(u, integrator, p, stage_time)
        # Skip redundant f evaluation when a[stage,:]=a[stage-1,:] and c[stage]=c[stage-1]
        # (Rosenbrock4 methods: stage 4 reuses du from stage 3)
        if stage > 2 && c[stage] == c[stage - 1] &&
                all(j -> A[stage, j] == A[stage - 1, j], 1:(stage - 1))
            # du is already correct from previous stage
        else
            f(du, u, p, stage_time)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        end

        _rosenbrock_stage_rhs!(cache, dt, mass_matrix, stage)
        _rosenbrock_solve_stage!(integrator, cache, dt, stage) && return nothing
    end

    # Solution update using explicit b weights
    _weighted_sum!(u, uprev, tab.b, ks)

    if opts.adaptive && tab.btilde !== nothing
        # Error estimate using explicit btilde weights
        _weighted_sum!(du, nothing, tab.btilde, ks)
        _rosenbrock_residuals!(cache, integrator, t)
        OrdinaryDiffEqCore.set_EEst!(integrator, opts.internalnorm(atmp, t))
    end

    if integrator.opts.calck
        if size(H, 1) > 0
            for j in eachindex(integrator.k)
                _dense_row!(integrator.k[j], H, j, ks)
            end
            if (integrator.alg isa Rodas5Pr) && integrator.opts.adaptive &&
                    (OrdinaryDiffEqCore.get_EEst(integrator) < 1.0)
                ks[2] = 0.5 * (
                    uprev + u +
                        0.5 *
                        (
                        integrator.k[1] +
                            0.5 * (integrator.k[2] + 0.5 * integrator.k[3])
                    )
                )
                du1 = (0.25 * (integrator.k[2] + integrator.k[3]) - uprev + u) / dt
                f(du, ks[2], p, t + dt / 2)
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                if mass_matrix === I
                    @.. du2 = du1 - du
                else
                    mul!(_vec(du2), mass_matrix, _vec(du1))
                    @.. du2 -= du
                end
                EEst = norm(du2) /
                    norm(integrator.opts.abstol .+ integrator.opts.reltol .* ks[2])
                OrdinaryDiffEqCore.set_EEst!(integrator, max(EEst, OrdinaryDiffEqCore.get_EEst(integrator)))
            end
        else
            # No H matrix: set k[1]=fsalfirst, k[2]=f(u_new) for interpolation
            integrator.k[1] .= cache.fsalfirst
            f(du, u, p, t + dt)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            integrator.k[2] .= du
        end
    end
end


################################################################################
# Tsit5DA - hybrid explicit/linear-implicit method for DAEs
################################################################################

function initialize!(integrator, cache::HybridExplicitImplicitConstantCache)
    integrator.kshortsize = size(cache.tab.H, 1)
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    for i in 1:(integrator.kshortsize)
        integrator.k[i] = zero(integrator.u)
    end
    return
end

@muladd function perform_step!(
        integrator, cache::HybridExplicitImplicitConstantCache, repeat_step = false
    )
    (; t, dt, uprev, u, f, p) = integrator
    (; tf, uf, tab) = cache
    (; A, C, gamma, b, bhat, c, d, H) = tab

    mass_matrix = integrator.f.mass_matrix
    num_stages = size(A, 1)

    # Detect algebraic variables
    if mass_matrix === I
        has_alg = false
        alg_vars = Int[]
        diff_vars = Int[]
    else
        n = length(uprev)
        diff_vars, alg_vars = _diff_alg_vars(mass_matrix, n)
        has_alg = !isempty(alg_vars)
    end

    # Compute Jacobian and time derivative for DAE case
    g_z = g_y = W_z_factored = dT = nothing
    if has_alg
        tf.u = uprev
        dT = calc_tderivative(integrator, cache)

        uf.t = t
        autodiff_alg = cache.autodiff
        if autodiff_alg isa AutoFiniteDiff
            autodiff_alg = SciMLBase.@set autodiff_alg.dir = sign(dt)
        end
        J = DI.jacobian(uf, autodiff_alg, uprev)

        n_g = length(alg_vars)
        n_f = length(diff_vars)
        g_z = J[alg_vars, alg_vars]
        g_y = J[alg_vars, diff_vars]
        W_z_factored = lu(-gamma * g_z; check = false)
        if !issuccess_W(W_z_factored)
            OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
            integrator.force_stepfail = true
            return nothing
        end
    end

    # Stage loop
    du = f(uprev, p, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    ks1 = zero(uprev)
    if mass_matrix === I
        ks1 = dt .* du
    else
        for iv in diff_vars
            ks1[iv] = dt * du[iv]
        end
        if has_alg
            # rhs = g(U_1) + g_y * γ * l_1 + h * d_1 * g_t
            rhs_z = du[alg_vars] .+
                g_y * (C[1, 1] .* ks1[diff_vars]) .+
                dt * d[1] .* dT[alg_vars]
            ks1_alg = W_z_factored \ rhs_z
            for (idx, iv) in enumerate(alg_vars)
                ks1[iv] = ks1_alg[idx]
            end
        end
    end
    ks = ntuple(Returns(ks1), Val(12))

    for stage in 2:num_stages
        # Assemble stage value
        u_stage = copy(uprev)
        for j in 1:(stage - 1)
            u_stage = @.. u_stage + A[stage, j] * ks[j]
        end

        du = f(u_stage, p, t + c[stage] * dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

        ks_new = zero(uprev)
        if mass_matrix === I
            ks_new = dt .* du
        else
            for iv in diff_vars
                ks_new[iv] = dt * du[iv]
            end
            if has_alg
                # Build coupling: g_y * (sum_{j<i} C[i,j]*ks[j][diff] + C[i,i]*ks_new[diff])
                gy_coupling = C[stage, stage] .* ks_new[diff_vars]
                for j in 1:(stage - 1)
                    gy_coupling = @.. gy_coupling + C[stage, j] * ks[j][diff_vars]
                end
                gy_term = g_y * gy_coupling

                # Build coupling: g_z * sum_{j<i} C[i,j]*ks[j][alg]
                gz_coupling = zeros(eltype(uprev), length(alg_vars))
                for j in 1:(stage - 1)
                    gz_coupling = @.. gz_coupling + C[stage, j] * ks[j][alg_vars]
                end
                gz_term = g_z * gz_coupling

                rhs_z = du[alg_vars] .+ gy_term .+ gz_term .+ dt * d[stage] .* dT[alg_vars]
                ks_alg = W_z_factored \ rhs_z
                for (idx, iv) in enumerate(alg_vars)
                    ks_new[iv] = ks_alg[idx]
                end
            end
        end
        ks = Base.setindex(ks, ks_new, stage)
    end

    # Solution update
    u = copy(uprev)
    for i in 1:num_stages
        u = @.. u + b[i] * ks[i]
    end

    # Error estimation
    if integrator.opts.adaptive
        err_vec = zero(uprev)
        for i in 1:num_stages
            err_vec = @.. err_vec + (b[i] - bhat[i]) * ks[i]
        end
        atmp = calculate_residuals(
            err_vec, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    # Dense output
    if integrator.opts.calck
        for j in eachindex(integrator.k)
            integrator.k[j] = zero(integrator.k[1])
        end
        for i in 1:num_stages
            for j in eachindex(integrator.k)
                integrator.k[j] = @.. integrator.k[j] + H[j, i] * ks[i]
            end
        end
    end

    integrator.u = u
    return nothing
end

function initialize!(integrator, cache::HybridExplicitImplicitCache)
    integrator.kshortsize = size(cache.tab.H, 1)
    resize!(integrator.k, integrator.kshortsize)
    for i in 1:(integrator.kshortsize)
        integrator.k[i] = cache.dense[i]
    end
    return
end

@muladd function perform_step!(integrator, cache::HybridExplicitImplicitCache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; du, du1, du2, dT, J, W, uf, tf, ks, linsolve_tmp, jac_config, atmp, weight, diff_vars, alg_vars, g_z, g_y, linsolve_tmp_z) = cache
    stage_limiter! = integrator.opts.stage_limiter!
    W_z = cache.W_z
    (; A, C, gamma, b, bhat, c, d, H) = cache.tab

    mass_matrix = integrator.f.mass_matrix
    num_stages = size(A, 1)
    has_alg = !isempty(alg_vars)
    n_g = length(alg_vars)
    n_f = length(diff_vars)

    # Compute Jacobian for DAE case
    if has_alg && !repeat_step
        # Use existing Rosenbrock differentiation infrastructure
        dtgamma = dt * gamma
        _ = calc_rosenbrock_differentiation!(integrator, cache, dt * d[1], dtgamma, repeat_step)

        # Extract algebraic Jacobian blocks from full J
        for (gi, ai) in enumerate(alg_vars)
            for (gj, aj) in enumerate(alg_vars)
                g_z[gi, gj] = J[ai, aj]
            end
            for (fj, dj) in enumerate(diff_vars)
                g_y[gi, fj] = J[ai, dj]
            end
        end

        # Form W_z = -gamma * g_z
        for gi in 1:n_g
            for gj in 1:n_g
                W_z[gi, gj] = -gamma * g_z[gi, gj]
            end
        end
    end

    # Evaluate f at initial point
    f(cache.fsalfirst, uprev, p, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    # Stage 1
    for iv in eachindex(ks[1])
        ks[1][iv] = zero(eltype(u))
    end
    if mass_matrix === I
        @.. ks[1] = dt * cache.fsalfirst
    else
        for iv in diff_vars
            ks[1][iv] = dt * cache.fsalfirst[iv]
        end
        if has_alg
            # rhs = g(U_1) + g_y * γ * l_1 + h * d_1 * g_t
            for gi in 1:n_g
                val = cache.fsalfirst[alg_vars[gi]] + dt * d[1] * dT[alg_vars[gi]]
                for fj in 1:n_f
                    val += g_y[gi, fj] * C[1, 1] * ks[1][diff_vars[fj]]
                end
                linsolve_tmp_z[gi] = val
            end
            # Solve W_z * k_alg = rhs  (W_z = -γ*g_z)
            sol_z = W_z \ linsolve_tmp_z
            for (gi, ai) in enumerate(alg_vars)
                ks[1][ai] = sol_z[gi]
            end
        end
    end

    # Stages 2 through num_stages
    for stage in 2:num_stages
        # Assemble u_stage
        u .= uprev
        for j in 1:(stage - 1)
            @.. u += A[stage, j] * ks[j]
        end

        stage_limiter!(u, integrator, p, t + c[stage] * dt)
        f(du, u, p, t + c[stage] * dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

        # Set ks[stage] differential part
        for iv in eachindex(ks[stage])
            ks[stage][iv] = zero(eltype(u))
        end
        if mass_matrix === I
            @.. ks[stage] = dt * du
        else
            for iv in diff_vars
                ks[stage][iv] = dt * du[iv]
            end
            if has_alg
                # rhs = g(U_i) + g_z*Σ_{j<i} γ_{ij}*k_j + g_y*Σ_{j≤i} γ_{ij}*l_j + h*d_i*g_t
                for gi in 1:n_g
                    val = du[alg_vars[gi]] + dt * d[stage] * dT[alg_vars[gi]]

                    # g_y * Σ_{j≤i} γ_{ij} * l_j
                    for fj in 1:n_f
                        gy_coupling_fj = C[stage, stage] * ks[stage][diff_vars[fj]]
                        for j in 1:(stage - 1)
                            gy_coupling_fj += C[stage, j] * ks[j][diff_vars[fj]]
                        end
                        val += g_y[gi, fj] * gy_coupling_fj
                    end

                    # g_z * Σ_{j<i} γ_{ij} * k_j
                    for gj in 1:n_g
                        gz_coupling_gj = zero(eltype(u))
                        for j in 1:(stage - 1)
                            gz_coupling_gj += C[stage, j] * ks[j][alg_vars[gj]]
                        end
                        val += g_z[gi, gj] * gz_coupling_gj
                    end

                    linsolve_tmp_z[gi] = val
                end

                # Solve W_z * k_alg = rhs  (W_z = -γ*g_z)
                sol_z = W_z \ linsolve_tmp_z
                for (gi, ai) in enumerate(alg_vars)
                    ks[stage][ai] = sol_z[gi]
                end
            end
        end
    end

    # Solution update: u = uprev + sum_i b[i] * ks[i]
    u .= uprev
    for i in 1:num_stages
        @.. u += b[i] * ks[i]
    end


    # Error estimation
    if integrator.opts.adaptive
        du .= 0
        for i in 1:num_stages
            @.. du += (b[i] - bhat[i]) * ks[i]
        end
        calculate_residuals!(
            atmp, du, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    # Dense output
    if integrator.opts.calck
        for j in eachindex(integrator.k)
            integrator.k[j] .= 0
        end
        for i in eachindex(ks)
            for j in eachindex(integrator.k)
                @.. integrator.k[j] += H[j, i] * ks[i]
            end
        end
    end
    return nothing
end
