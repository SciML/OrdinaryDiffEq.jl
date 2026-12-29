using SciMLOperators: StaticWOperator, WOperator, mark_jacobian_updated!

"""
    get_jac_reuse(cache)

Duck-typed accessor for the `jac_reuse` field. Returns `nothing` if the cache
does not have a `jac_reuse` field.
"""
@inline function get_jac_reuse(cache)
    # hasfield on typeof(cache) is compile-time constant-foldable, unlike
    # hasproperty which walks propertynames at runtime. This makes the
    # non-reuse fast path free on caches without the field.
    if hasfield(typeof(cache), :jac_reuse)
        return cache.jac_reuse
    else
        return nothing
    end
end

"""
    _rosenbrock_jac_reuse_decision(integrator, cache, dtgamma) -> NTuple{2, Bool}

Decide whether to recompute the Jacobian and/or W matrix for Rosenbrock methods.
All Rosenbrock/W-method J/W logic lives here — no delegation to `do_newJW`.

For W-methods on adaptive, non-DAE, non-composite, non-linear ODE problems,
implements CVODE-inspired Jacobian reuse:
- Always recompute on first iteration
- Recompute after step rejection (EEst > 1), callback, resize, algorithm switch
- Recompute when gamma ratio changes too much:
  `|dtgamma/last_dtgamma - 1| > alg.jac_reuse_gamma_tol` (default 0.03)
- Recompute every `alg.max_jac_age` accepted steps (default 20)
- Otherwise reuse J but rebuild W from the cached J and current dtgamma.
  The Jacobian evaluation (finite-diff / AD) is the expensive part; W
  construction and LU factorization are comparatively cheap.

Both thresholds are tunable via Rosenbrock algorithm constructor kwargs
`max_jac_age` and `jac_reuse_gamma_tol`, e.g.
`Rosenbrock23(max_jac_age = 50, jac_reuse_gamma_tol = 0.1)`.
Set `max_jac_age = 1` to effectively disable reuse (recompute every step).

Returns `(true, true)` (fresh J and W) for all non-reusable cases:
strict Rosenbrock methods, linear problems, mass-matrix (DAE) problems,
CompositeAlgorithm, non-adaptive solves, and first iteration.
"""
function _rosenbrock_jac_reuse_decision(integrator, cache, dtgamma)
    return _rosenbrock_jac_reuse_decision_alg(
        _current_alg(cache, integrator), integrator, cache, dtgamma
    )::NTuple{2, Bool}
end

function _rosenbrock_jac_reuse_decision_alg(alg, integrator, cache, dtgamma)

    # Non-W-methods always recompute
    if !isWmethod(alg)
        return (true, true)
    end

    jac_reuse = get_jac_reuse(cache)
    # No reuse state available — always recompute
    if jac_reuse === nothing
        return (true, true)
    end

    # First iteration: always compute J and W.
    if integrator.iter <= 1
        return (true, true)
    end

    # Linear problems: J is the constant linear operator and W wrapping it
    # doesn't need rebuilding after the first step — SciMLOperators update
    # W's internal gamma in place. This must come before the non-adaptive,
    # WOperator, mass-matrix, and composite checks so linear operator ODEs
    # (e.g. ODEFunction(::MatrixOperator), including with a mass matrix) get
    # the fast path — matches the pre-reuse `do_newJW` behavior.
    islin, _ = islinearfunction(integrator)
    if islin
        return (false, false)
    end

    # Non-adaptive solves always recompute.
    # J reuse provides negligible benefit with prescribed timesteps and causes
    # IIP/OOP inconsistency (adaptive solves have step rejections that reset
    # reuse state, while non-adaptive solves following the same timesteps don't).
    if !integrator.opts.adaptive
        return (true, true)
    end

    # Operator-based W (WOperator for Krylov solvers, AbstractSciMLOperator):
    # always recompute. Krylov convergence depends on W quality, and stale J
    # in the operator causes convergence degradation.
    if cache.W isa WOperator || cache.W isa AbstractSciMLOperator
        return (true, true)
    end

    # Mass matrix (DAE) problems always recompute.
    # Stale Jacobians cause order reduction for DAEs because the algebraic
    # constraint derivatives must remain accurate. See Steinebach (2024).
    naccept = integrator.stats.naccept
    if integrator.f.mass_matrix !== I
        if naccept > jac_reuse.last_naccept
            jac_reuse.last_naccept = naccept
            return (true, true)
        else
            return (false, true)
        end
    end

    # CompositeAlgorithm always recomputes.
    # Rapid stiff↔nonstiff transitions make reuse counterproductive.
    if integrator.alg isa CompositeAlgorithm
        return (true, true)
    end

    # Commit pending_dtgamma from previous step if it was accepted.
    # This ensures rejected steps don't pollute last_dtgamma.
    if naccept > jac_reuse.last_naccept
        jac_reuse.last_dtgamma = jac_reuse.pending_dtgamma
    end

    # Fresh cache (e.g., algorithm switch where iter > 1 but the Rosenbrock
    # cache is freshly created with cached_J = nothing).
    if iszero(jac_reuse.last_dtgamma)
        return (true, true)
    end

    # Detect algorithm switch in CompositeAlgorithm: if integrator.iter jumped
    # by more than 1 since our last Rosenbrock step, another algorithm ran in
    # between and the cached Jacobian is evaluated at a stale u.
    if jac_reuse.last_step_iter != 0 && integrator.iter > jac_reuse.last_step_iter + 1
        return (true, true)
    end

    # Callback modification: recompute
    if integrator.derivative_discontinuity
        return (true, true)
    end

    # Resize detection: if u changed length since last J computation,
    # the cached LU factorization has wrong dimensions.
    # (a resize need not flag derivative_discontinuity, so that check above can be
    #  false here; we need this explicit length check to catch a pure resize.)
    if length(integrator.u) != jac_reuse.last_u_length && jac_reuse.last_u_length != 0
        return (true, true)
    end

    # Previous step was rejected (EEst > 1): the old W wasn't good enough.
    # Recompute everything since we're retrying with a different dt anyway.
    if OrdinaryDiffEqCore.get_EEst(integrator) > 1
        return (true, true)
    end

    # Gamma ratio check (uses only accepted-step dtgamma).
    # Tunable via `alg.jac_reuse_gamma_tol` (default 0.03).
    last_dtg = jac_reuse.last_dtgamma
    gamma_tol = if hasfield(typeof(alg), :jac_reuse_gamma_tol)
        alg.jac_reuse_gamma_tol
    else
        0.03
    end
    if !iszero(last_dtg) && abs(dtgamma / last_dtg - 1) > gamma_tol
        return (true, true)
    end

    # Age check: recompute J after max_jac_age accepted steps.
    if (naccept - jac_reuse.last_naccept) >= jac_reuse.max_jac_age
        jac_reuse.last_naccept = naccept
        return (true, true)
    end

    # Reuse J but rebuild W with the current dtgamma. Following CVODE's
    # approach: the Jacobian evaluation (finite-diff / AD) is expensive,
    # while reconstructing W = J − M/(dt·γ) and its LU is comparatively
    # cheap and keeps the step controller accurate.
    return (false, true)
end

"""
    calc_tderivative!(integrator, cache, dtd1, repeat_step)

Compute the time derivative `dT = ∂f/∂t` in place (using the analytic `tgrad` when
available, else autodiff/finite differences) and store the Rosenbrock right-hand
side `linsolve_tmp = fsalfirst + dtd1·dT` on the cache. Skipped when `repeat_step`
is `true`.
"""
function calc_tderivative!(integrator, cache, dtd1, repeat_step)
    return _calc_tderivative!(_current_alg(cache, integrator), integrator, cache, dtd1, repeat_step)
end

function _calc_tderivative!(alg, integrator, cache, dtd1, repeat_step)
    return @inbounds begin
        (; t, dt, uprev, u, f, p) = integrator
        (; du2, fsalfirst, dT, tf, linsolve_tmp) = cache

        # Time derivative
        if !repeat_step # skip calculation if step is repeated
            if SciMLBase.has_tgrad(f)
                f.tgrad(dT, uprev, p, t)
            else
                tf.uprev = uprev
                tf.p = p
                autodiff_alg = gpu_safe_autodiff(ADTypes.dense_ad(alg_autodiff(alg)), u)

                # Convert t to eltype(dT) if using ForwardDiff, to make FunctionWrappers work
                t = autodiff_alg isa AutoForwardDiff ? convert(eltype(dT), t) : t

                grad_config_tup = cache.grad_config

                if autodiff_alg isa AutoFiniteDiff
                    grad_config = diffdir(integrator) > 0 ? grad_config_tup[1] :
                        grad_config_tup[2]
                else
                    grad_config = grad_config_tup[1]
                end

                if integrator.iter == 1
                    try
                        DI.derivative!(
                            tf, linsolve_tmp, dT, grad_config, autodiff_alg, t
                        )
                    catch e
                        throw(FirstAutodiffTgradError(e))
                    end
                else
                    DI.derivative!(tf, linsolve_tmp, dT, grad_config, autodiff_alg, t)
                end

                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            end
        end

        @.. broadcast = false linsolve_tmp = fsalfirst + dtd1 * dT
    end
end

"""
    calc_tderivative(integrator, cache) -> dT

Out-of-place counterpart of [`calc_tderivative!`](@ref): compute and return the
time derivative `∂f/∂t` at the current step.
"""
function calc_tderivative(integrator, cache)
    (; t, dt, uprev, u, f, p) = integrator
    alg = unwrap_alg(integrator, true)

    # Time derivative
    if SciMLBase.has_tgrad(f)
        dT = f.tgrad(uprev, p, t)
    else
        tf = cache.tf
        tf.u = uprev
        tf.p = p

        autodiff_alg = gpu_safe_autodiff(ADTypes.dense_ad(alg_autodiff(alg)), u)

        if autodiff_alg isa AutoFiniteDiff
            autodiff_alg = SciMLBase.@set autodiff_alg.dir = diffdir(integrator)
        end

        if integrator.iter == 1
            try
                dT = DI.derivative(tf, autodiff_alg, t)
            catch e
                throw(FirstAutodiffTgradError(e))
            end
        else
            dT = DI.derivative(tf, autodiff_alg, t)
        end

        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end
    return dT
end

"""
    prepare_sparse_jac!(J, jac_prototype; nzval = false)

Give `J` the sparsity structure of `jac_prototype` and fill its stored entries with
`nzval`. By default, the entries are zeroed for a user-supplied `f.jac` to write into.

`f.jac` only assigns into already-stored entries, so `J`'s structure is invariant
across the solve and the (O(nnz), allocating) structural rebuild is only needed when
`J` does not already match the prototype — in practice just the first call. Skipping it
otherwise saves a sparse broadcast on *every* Jacobian evaluation, which matters most for
strict Rosenbrock methods (e.g. `Rodas5P`) that re-evaluate `J` every step.

See https://github.com/SciML/OrdinaryDiffEq.jl/issues/2653 for why the structure must
track `jac_prototype` rather than whatever `f.jac` happens to fill in.
"""
function prepare_sparse_jac!(J, jac_prototype; nzval = false)
    if ArrayInterface.same_sparsity_structure(J, jac_prototype)
        set_all_nzval!(J, nzval)
    else
        # `jac_prototype`'s stored values must be made nonzero first: the broadcast
        # below prunes numerical zeros, which would drop those entries from `J`.
        set_all_nzval!(jac_prototype, true)
        J .= true .* jac_prototype
        set_all_nzval!(J, nzval)
    end
    return J
end

@inline function _jac_eval_point(integrator, next_step::Bool, t = nothing)
    next_step || return integrator.t, integrator.uprev
    return (t !== nothing ? t : integrator.t + integrator.dt), integrator.u
end

"""
    calc_J(integrator, cache, next_step::Bool = false, autodiff = nothing)

Return a new Jacobian object.

If `integrator.f` has a custom Jacobian update function, then it will be called. Otherwise,
either automatic or finite differencing will be used depending on the `uf` object of the
cache. If `next_step`, then it will evaluate the Jacobian at the next step. `autodiff` is the
backend to use in place of the one of the integrator's algorithm.
"""
function calc_J(
        integrator, cache, next_step::Bool = false, autodiff = nothing; t = nothing
    )
    (; f, p, alg) = integrator
    t, uprev = _jac_eval_point(integrator, next_step, t)

    method = if SciMLBase.has_jac(f)
        "user-provided"
    else
        if hasproperty(cache, :jac_config) && cache.jac_config !== nothing
            "autodiff"
        else
            "finite-diff"
        end
    end

    @SciMLMessage(
        lazy"Computing Jacobian at t = $(t) using $(method)",
        integrator.opts.verbose, :jacobian_update
    )

    if alg isa DAEAlgorithm
        if SciMLBase.has_jac(f)
            duprev = integrator.duprev
            uf = cache.uf
            J = f.jac(duprev, uprev, p, uf.α * uf.invγdt, t)
        else
            (; uf) = cache
            x = zero(uprev)
            J = jacobian(uf, x, integrator, autodiff)
        end
    else
        if SciMLBase.has_jac(f)
            J = f.jac(uprev, p, t)
        else
            (; uf) = cache

            uf.f = nlsolve_f(f, unwrap_alg(integrator, true))
            uf.p = p
            uf.t = t
            J = jacobian(uf, uprev, integrator, autodiff)
        end

        if alg isa CompositeAlgorithm
            integrator.eigen_est = constvalue(opnorm(J, Inf))
        end
    end

    integrator.stats.njacs += 1
    return J
end

function get_fresh_jacobian(integrator, cache::OrdinaryDiffEqCache)
    (; stats) = integrator
    njacs, nf = stats.njacs, stats.nf
    J = if SciMLBase.isinplace(integrator.sol.prob) && cache.J isa AbstractMatrix
        Jfresh = if is_sparse(cache.J)
            prepare_sparse_jac!(
                similar(cache.J), cache.J; nzval = one(eltype(cache.J))
            )
        else
            zero(cache.J)
        end
        pending_resize = sparse_jacobian_resize_pending(cache)
        try
            calc_J!(Jfresh, integrator, cache)
        finally
            # Preparing the diagnostic copy leaves the solver's Jacobian pending.
            pending_resize && (cache.jac_config[1].resize_pending = true)
        end
        Jfresh
    elseif SciMLBase.isinplace(integrator.sol.prob)
        nothing
    else
        calc_J(integrator, cache)
    end
    stats.njacs, stats.nf = njacs, nf #fix stats after call
    return J
end

"""
    calc_J!(J, integrator, cache, next_step::Bool = false) -> J

Update the Jacobian object `J`.

If `integrator.f` has a custom Jacobian update function, then it will be called. Otherwise,
either automatic or finite differencing will be used depending on the `cache`.
If `next_step`, then it will evaluate the Jacobian at the next step.
"""
function calc_J!(J, integrator, cache, next_step::Bool = false)
    return _calc_J!(_current_alg(cache, integrator), integrator, J, cache, next_step)::Nothing
end

function _calc_J!(alg_member, integrator, J, cache, next_step; t = nothing)
    (; f, p, alg) = integrator
    t, uprev = _jac_eval_point(integrator, next_step, t)

    if alg isa DAEAlgorithm
        if SciMLBase.has_jac(f)
            duprev = integrator.duprev
            uf = cache.uf
            # J's structure must track jac_prototype's, not whatever f.jac fills in
            # https://github.com/SciML/OrdinaryDiffEq.jl/issues/2653
            if !isnothing(integrator.f.jac_prototype) &&
                    is_sparse_csc(integrator.f.jac_prototype)
                prepare_sparse_jac!(J, integrator.f.jac_prototype)
            end
            f.jac(J, duprev, uprev, p, uf.α * uf.invγdt, t)
        else
            (; du1, uf, jac_config) = cache
            # using `dz` as temporary array
            x = cache.dz
            uf.t = t
            fill!(x, zero(eltype(x)))
            _jacobian!(alg_member, integrator, J, uf, x, du1, jac_config)
        end
    else
        if SciMLBase.has_jac(f)
            # J's structure must track jac_prototype's, not whatever f.jac fills in
            # https://github.com/SciML/OrdinaryDiffEq.jl/issues/2653
            if !isnothing(integrator.f.jac_prototype) &&
                    is_sparse_csc(integrator.f.jac_prototype)
                prepare_sparse_jac!(J, integrator.f.jac_prototype)
            end
            f.jac(J, uprev, p, t)
        else
            (; du1, uf, jac_config) = cache
            uf.f = nlsolve_f(f, alg_member)
            uf.t = t
            if !(p isa SciMLBase.NullParameters)
                uf.p = p
            end
            _jacobian!(alg_member, integrator, J, uf, uprev, du1, jac_config)
        end
    end

    if alg isa CompositeAlgorithm
        integrator.eigen_est = constvalue(opnorm(J, Inf))
    end

    integrator.stats.njacs += 1
    return nothing
end

"""
    calc_J_dae!(J_u, J_du, integrator, cache)

Compute separated DAE Jacobians: J_u = dF/du and J_du = dF/d(du).
For user-provided Jacobians, extracts via f.jac(cj=0) and f.jac(cj=1).
For AD/FD, uses separate wrapper functions.
"""
function calc_J_dae!(J_u, J_du, integrator, cache)
    _calc_J_dae!(_current_alg(cache, integrator), integrator, J_u, J_du, cache)
    return nothing
end

@inline dae_jac_du_eval(nlsolver, integrator, next_step::Bool) = integrator.duprev
@inline dae_jac_at_z(nlsolver, next_step::Bool) = next_step
@inline function _dae_u_base(integrator, uprev)
    return isdefined(integrator.cache, :u₀) ? integrator.cache.u₀ : uprev
end

function _calc_J_dae!(
        alg_member, integrator, J_u, J_du, cache,
        t = integrator.t, uprev = integrator.uprev, duprev = integrator.duprev,
        cj = one(inv(oneunit(integrator.t))),
        z_eval = zero(uprev), du_num = duprev
    )
    (; f, p) = integrator
    cj_eval = iszero(cj) ? one(cj) : cj

    J_cj = zero(cj_eval)
    if SciMLBase.has_jac_u(f) && SciMLBase.has_jac_du(f)
        # User provides separated Jacobians directly
        f.jac_u(J_u, duprev, uprev, p, t)
        f.jac_du(J_du, duprev, uprev, p, t)
    elseif SciMLBase.has_jac(f)
        # Keep the combined Jacobian at cj_eval in J_u so W = J_u + (cj - J_cj) * J_du
        # preserves accuracy when cj matches cj_eval even under cancellation.
        cj_jac = _cj_for_state(cj_eval, uprev)
        cj_zero = zero(cj_jac)

        if !isnothing(integrator.f.jac_prototype) &&
                is_sparse_csc(integrator.f.jac_prototype)
            prepare_sparse_jac!(J_u, integrator.f.jac_prototype)
            f.jac(J_u, duprev, uprev, p, cj_jac, t)

            prepare_sparse_jac!(J_du, integrator.f.jac_prototype)
            f.jac(J_du, duprev, uprev, p, cj_zero, t)
        else
            f.jac(J_u, duprev, uprev, p, cj_jac, t)
            f.jac(J_du, duprev, uprev, p, cj_zero, t)
        end
        LinearAlgebra.rmul!(J_du, -one(eltype(J_du)))
        dae_jacobian2W!(J_du, J_du, J_u, one(eltype(J_u)))
        isone(cj_jac) || LinearAlgebra.rmul!(J_du, inv(cj_jac))
        J_cj = oftype(cj_eval, cj_jac)
    else
        dae_jac = cache.dae_jacobians
        (; uf_u, uf_du, jac_config_u, jac_config_du) = dae_jac
        hasproperty(dae_jac, :jac_alg) && (alg_member = dae_jac.jac_alg)
        du1 = cache.du1

        # The colorings are fixed to `J`'s stored pattern, so an automatically detected
        # pattern that grew since `J` was built would be decompressed into the wrong
        # entries. Fail instead of returning a wrong Jacobian. A partial the check had to
        # compute uncompressed is already filled and is not differentiated again.
        # Mirrors `build_J_W`: storage comes from the user's `jac_prototype` or `sparsity`.
        explicit = integrator.f.jac_prototype !== nothing || integrator.f.sparsity !== nothing

        has_combined = hasproperty(uf_u, :invγdt) && !iszero(cj)
        if has_combined
            # Differentiate the combined residual F(z) = f((α*z+tmp)*invγdt, z+uprev) directly
            # so cancellation between dF/du and cj*dF/d(du) cannot drop the stage derivative.
            check_pattern_stored(alg_member, uf_u, du1, z_eval, J_u, explicit) ||
                _jacobian!(alg_member, integrator, J_u, uf_u, z_eval, du1, jac_config_u)
            J_cj = cj_eval
            du_pt = du_num
        else
            check_pattern_stored(alg_member, uf_u, du1, uprev, J_u, explicit) ||
                _jacobian!(alg_member, integrator, J_u, uf_u, uprev, du1, jac_config_u)
            du_pt = uf_u.du_fixed
        end

        # Compute J_du = dF/d(du) with cj-scaled input so FD perturbations match the stage scale
        cj_du_raw = hasproperty(uf_du, :cj) && !iszero(uf_du.cj) ? uf_du.cj : one(cj_eval)
        cj_du = _cj_for_state(cj_du_raw, du_pt)
        w_du = isone(cj_du) ? du_pt : du_pt .* inv(cj_du)
        check_pattern_stored(alg_member, uf_du, du1, w_du, J_du, explicit) ||
            _jacobian!(alg_member, integrator, J_du, uf_du, w_du, du1, jac_config_du)
        isone(cj_du) || LinearAlgebra.rmul!(J_du, inv(cj_du))
    end

    integrator.stats.njacs += 1
    return J_cj
end

@inline function _cj_for_state(cj, x)
    cj isa AbstractFloat || return cj
    T = typeof(real(constvalue(one(eltype(x)))))
    return T <: AbstractFloat ? oftype(one(T), cj) : cj
end

"""
    calc_J_dae(integrator, cache) -> (J_u, J_du)

OOP variant: compute and return separated DAE Jacobians.
"""
function calc_J_dae(
        integrator, cache, autodiff = nothing,
        t = integrator.t, uprev = integrator.uprev, duprev = integrator.duprev,
        cj = one(inv(oneunit(integrator.t))),
        z_eval = zero(uprev), du_num = duprev
    )
    (; f, p) = integrator
    cj_eval = iszero(cj) ? one(cj) : cj

    J_cj = zero(cj_eval)
    if SciMLBase.has_jac_u(f) && SciMLBase.has_jac_du(f)
        # User provides separated Jacobians directly
        J_u = f.jac_u(duprev, uprev, p, t)
        J_du = f.jac_du(duprev, uprev, p, t)
    elseif SciMLBase.has_jac(f)
        # Keep J_combined at cj_eval so W = J_u + (cj - J_cj) * J_du stays exact at cj = cj_eval.
        cj_jac = _cj_for_state(cj_eval, uprev)
        cj_zero = zero(cj_jac)
        J_zero = f.jac(duprev, uprev, p, cj_zero, t)
        J_u = f.jac(duprev, uprev, p, cj_jac, t)
        J_du = isone(cj_jac) ? (J_u - J_zero) : (J_u - J_zero) / cj_jac
        J_cj = oftype(cj_eval, cj_jac)
    else
        dae_jac = cache.dae_jacobians
        uf_u = dae_jac.uf_u
        uf_du = dae_jac.uf_du
        has_combined = hasproperty(uf_u, :invγdt) && !iszero(cj)
        if has_combined
            J_u = jacobian(uf_u, z_eval, integrator, autodiff)
            J_cj = cj_eval
            du_pt = du_num
        else
            J_u = jacobian(uf_u, uprev, integrator, autodiff)
            du_pt = uf_u.du_fixed
        end
        cj_du_raw = hasproperty(uf_du, :cj) && !iszero(uf_du.cj) ? uf_du.cj : one(cj_eval)
        cj_du = _cj_for_state(cj_du_raw, du_pt)
        w_du = isone(cj_du) ? du_pt : du_pt .* inv(cj_du)
        J_du = jacobian(uf_du, w_du, integrator, autodiff)
        isone(cj_du) || (J_du = J_du / cj_du)
    end

    integrator.stats.njacs += 1
    return J_u, J_du, J_cj
end

"""
    islinearfunction(integrator) -> Tuple{Bool, Bool}

return the tuple `(is_linear_wrt_odealg, islinearodefunction)`.
"""
islinearfunction(integrator) = islinearfunction(integrator.f, integrator.alg)

"""
    islinearfunction(f, alg) -> Tuple{Bool, Bool}

return the tuple `(is_linear_wrt_odealg, islinearodefunction)`.
"""
function islinearfunction(f::F, alg)::Tuple{Bool, Bool} where {F}
    isode = f isa ODEFunction && islinear(f.f)
    islin = isode || (issplit(alg) && f isa SplitFunction && islinear(f.f1.f))
    return islin, isode
end

@inline function _stage_iγdt(nlsolver, dt)
    iγdt = inv(nlsolver.γ * dt)
    if hasfield(typeof(nlsolver), :method) &&
            nlsolver.method === OrdinaryDiffEqCore.COEFFICIENT_MULTISTEP
        return nlsolver.α * iγdt
    end
    return iγdt
end

@inline function _linear_solver_needs_refresh(nlsolver)
    return isfirstcall(nlsolver) || (
        hasfield(typeof(nlsolver), :status) &&
            (nlsolver.status === Divergence || nlsolver.status === TryAgain)
    )
end

@inline function _linear_solver_switched(integrator, nlsolver)
    return integrator.alg isa CompositeAlgorithm &&
        hasfield(typeof(nlsolver.cache), :tstep) &&
        integrator.tdir * (nlsolver.cache.tstep - integrator.tprev) <= zero(integrator.t)
end

function do_newJW(integrator, alg, nlsolver, repeat_step)::NTuple{2, Bool}
    integrator.iter <= 1 && return true, true # at least one JW eval at the start
    repeat_step && return false, false
    islin, isode = islinearfunction(integrator)
    if islin
        # J changes only with `t` for a linear function, so W = J - M/(γdt) has to track γdt and
        # the rebuild is cheap: LHL, which `defaultalg` picks for this split W, absorbs a
        # new γdt by re-shifting the Hessenberg form in O(n²) and leaves the reduction
        # alone. Nothing is left for `new_W_dt_cutoff` to amortize (a pinned factorization
        # pays its O(n³) instead).
        isnewton(nlsolver) || return false, true
        _linear_solver_needs_refresh(nlsolver) && return true, true
        W_iγdt = inv(nlsolver.cache.W_γdt)
        iγdt = _stage_iγdt(nlsolver, integrator.dt)
        # A `J` that moves with `t` refreshes at every stage; a constant one only when a
        # callback flagged it or another `CompositeAlgorithm` member ran since this sub-cache
        # last stepped and cleared `derivative_discontinuity`.
        J = isode ? integrator.f.f : integrator.f.f1.f
        switched = _linear_solver_switched(integrator, nlsolver)
        new_jac = !isconstant(J) ||
            (isfirststage(nlsolver) && (integrator.derivative_discontinuity || switched))
        return new_jac, iγdt != W_iγdt || new_jac || !isconstant(integrator.f.mass_matrix)
    end
    !integrator.opts.adaptive && return true, true # Not adaptive will always refactorize
    errorfail = OrdinaryDiffEqCore.get_EEst(integrator) > one(OrdinaryDiffEqCore.get_EEst(integrator))
    # TODO: add `isJcurrent` support for Rosenbrock solvers
    if !isnewton(nlsolver)
        isfreshJ = !(integrator.alg isa CompositeAlgorithm) &&
            (integrator.iter > 1 && errorfail && !integrator.derivative_discontinuity)
        return !isfreshJ, true
    end
    isfirstcall(nlsolver) && return true, true
    isfs = isfirststage(nlsolver)
    isfreshJ = isJcurrent(nlsolver, integrator) && !integrator.derivative_discontinuity
    iszero(nlsolver.fast_convergence_cutoff) && return isfs && !isfreshJ, isfs
    isdae = alg isa DAEAlgorithm
    is_varying_mm = !isdae && !isconstant(integrator.f.mass_matrix)
    if isfreshJ
        jbad = false
        smallstepchange = true
    else
        if isdae
            # IDA-style cj ratio test for DAE solvers.
            # For DAE, W_γdt stores α / (γ * dt) from the last Jacobian eval.
            # Compare current cj = α / (γ * dt) with stored value.
            current_cj = nlsolver.α * inv(nlsolver.γ * integrator.dt)
            old_cj = nlsolver.cache.W_γdt
            smallstepchange = abs(current_cj / old_cj - 1) <=
                get_new_W_γdt_cutoff(nlsolver)
        else
            W_iγdt = inv(nlsolver.cache.W_γdt)
            iγdt = _stage_iγdt(nlsolver, integrator.dt)
            smallstepchange = abs(iγdt / W_iγdt - 1) <=
                get_new_W_γdt_cutoff(nlsolver)
        end
        jbad = hasfield(typeof(nlsolver), :status) && nlsolver.status === TryAgain && smallstepchange
    end
    wbad = (!smallstepchange) || (isfs && errorfail) || (
        hasfield(typeof(nlsolver), :status) && nlsolver.status === Divergence
    )
    if isdae
        # With separated dF/du and dF/d(du), W = J_u + cj * J_du can be
        # reconstructed cheaply when cj changes (new_W without new_jac).
        return jbad, (jbad || wbad)
    else
        return jbad, (is_varying_mm || jbad || wbad)
    end
end

do_newJW(integrator, alg, nlsolver, repeat_step, ::Nothing) =
    do_newJW(integrator, alg, nlsolver, repeat_step)

function do_newJW(integrator, alg, nlsolver, repeat_step, ::Val{:refactorize_W})
    new_jac, _ = do_newJW(integrator, alg, nlsolver, repeat_step)
    return new_jac, true
end

do_newJW(integrator, alg, nlsolver, repeat_step, ::Val{:stage}) = (true, true)

do_newJW(integrator, alg, nlsolver, repeat_step, newJW) = newJW

# `ScalarOperator` (λ·I) reports `axes(mm) == ()` like `UniformScaling`, but unlike
# `UniformScaling` it isn't matched by `isa UniformScaling` -- treat both as the same
# scalar-times-identity case rather than requiring `axes(mm) == axes(W)`.
_is_scalar_massmatrix(mm) = false
_is_scalar_massmatrix(::UniformScaling) = true
_is_scalar_massmatrix(::ScalarOperator) = true
_scalar_massmatrix_λ(mm::UniformScaling) = mm.λ
_scalar_massmatrix_λ(mm::ScalarOperator) = convert(Number, mm)

@noinline _throwWJerror(W, J) = throw(DimensionMismatch("W: $(axes(W)), J: $(axes(J))"))
@noinline function _throwWMerror(W, mass_matrix)
    throw(DimensionMismatch("W: $(axes(W)), mass matrix: $(axes(mass_matrix))"))
end
@noinline function _throwJMerror(J, mass_matrix)
    throw(DimensionMismatch("J: $(axes(J)), mass matrix: $(axes(mass_matrix))"))
end


# Sparse GPU arrays (e.g. CuSparseMatrixCSC/CSR) don't support broadcasting into
# W, so they need the allocating build path. All cuSPARSE matrix types subtype
# AbstractSparseMatrix (is_sparse true); their `nonzeros` storage is a GPU array,
# which is not fast_scalar_indexing, whereas CPU sparse storage is.
@inline _use_allocating_sparse_W_path(W) =
    is_sparse(W) && !ArrayInterface.fast_scalar_indexing(nonzeros(W))

_update_sparse_diagonal!(W, λ, invdtgamma, J) = false


"""
    jacobian2W!(W, mass_matrix, dtgamma, J) -> nothing

Form the linear-system matrix `W = J - M/dtgamma` in place from the Jacobian `J`
and mass matrix `M`. When `W` and `J` are CPU `SparseMatrixCSC` matrices and
`M` is `Diagonal` or `SparseMatrixCSC`, assembly retains the stored positions
of all CSC matrices, including explicit zeros. A `Diagonal` mass matrix adds
only its nonzero positions. Use independent CSC index and value buffers for
`W` when the inputs must remain usable after assembly.
"""
function jacobian2W!(
        W::AbstractMatrix, mass_matrix, dtgamma::Number, J::AbstractMatrix
    )::Nothing
    # Broadcasting needs the array a `MatrixOperator` holds, not the operator.
    mass_matrix isa MatrixOperator &&
        return jacobian2W!(W, mass_matrix.A, dtgamma, J)
    # check size and dimension
    iijj = axes(W)
    @boundscheck (iijj == axes(J) && length(iijj) == 2) || _throwWJerror(W, J)
    _is_scalar_massmatrix(mass_matrix) ||
        @boundscheck axes(mass_matrix) == axes(W) || _throwWMerror(W, mass_matrix)
    @inbounds begin
        invdtgamma = inv(dtgamma)
        if _is_scalar_massmatrix(mass_matrix) && _use_allocating_sparse_W_path(W)
            # A sparse GPU `W` can be neither scalar-indexed nor broadcast into on its
            # diagonal, so build the shifted matrix and copy it in. Without this the
            # branch below reaches `@view(W[idxs])`, which falls back to
            # `getindex(W, i, j)` and scalar-indexes the device storage.
            # `dae_jacobian2W!` already guards its sparse-GPU case the same way.
            λ = -_scalar_massmatrix_λ(mass_matrix)
            copyto!(W, J + (λ * invdtgamma) * I)
        elseif _is_scalar_massmatrix(mass_matrix)
            copyto!(W, J)
            idxs = diagind(W)
            λ = -_scalar_massmatrix_λ(mass_matrix)
            if is_sparse_csc(W) && _update_sparse_diagonal!(W, λ, invdtgamma, J)
                nothing
            elseif ArrayInterface.fast_scalar_indexing(J) &&
                    ArrayInterface.fast_scalar_indexing(W)
                @inbounds for i in 1:size(J, 1)
                    W[i, i] = muladd(λ, invdtgamma, J[i, i])
                end
            else
                @.. broadcast = false @view(W[idxs]) = muladd(λ, invdtgamma, @view(J[idxs]))
            end
        elseif _use_allocating_sparse_W_path(W)
            # Sparse GPU arrays (e.g. CuSparseMatrixCSC/CSR) don't support broadcasting
            # into W, so fall back to allocating matrix arithmetic.
            copyto!(W, J - invdtgamma * mass_matrix)
        else
            @.. broadcast = false W = muladd(-mass_matrix, invdtgamma, J)
        end
    end
    return nothing
end

function jacobian2W!(W::Matrix, mass_matrix, dtgamma::Number, J::Matrix)::Nothing
    # check size and dimension
    iijj = axes(W)
    @boundscheck (iijj == axes(J) && length(iijj) == 2) || _throwWJerror(W, J)
    _is_scalar_massmatrix(mass_matrix) ||
        @boundscheck axes(mass_matrix) == axes(W) || _throwWMerror(W, mass_matrix)
    @inbounds begin
        invdtgamma = inv(dtgamma)
        if _is_scalar_massmatrix(mass_matrix)
            copyto!(W, J)
            idxs = diagind(W)
            λ = -_scalar_massmatrix_λ(mass_matrix)
            @inbounds for i in 1:size(J, 1)
                W[i, i] = muladd(λ, invdtgamma, J[i, i])
            end
        else
            @inbounds @simd ivdep for i in eachindex(W)
                W[i] = muladd(-mass_matrix[i], invdtgamma, J[i])
            end
        end
    end
    return nothing
end

"""
    _uses_split_W(alg, f) -> Bool

Whether `alg`'s linear solver wants `W` left split as `J` and `gamma` (a `WOperator`)
instead of assembled. For DAEs the Newton matrix is `J_u + cj * J_du`. The two
partials become available at the first Jacobian evaluation, so the scalar-shift
test is deferred until then.
"""
function _uses_split_W(alg, f)
    hasproperty(alg, :linsolve) || return false
    alg.linsolve isa LinearSolve.LHLFactorization || return false
    if alg isa DAEAlgorithm
        SciMLBase.has_Wfact_t(f) && return false
        return f.jac_prototype isa Matrix || is_sparse_csc(f.jac_prototype) ||
            (isnothing(f.jac_prototype) && !(alg_autodiff(alg) isa AutoSparse))
    end
    if !_is_scalar_massmatrix(f.mass_matrix) &&
            !(f.mass_matrix isa Diagonal && _lhl_diagonal_mass())
        throw(
            ArgumentError(
                lazy"LHLFactorization requires a scalar mass matrix or a Diagonal supported by LinearSolve. Got $(typeof(f.mass_matrix))."
            )
        )
    end
    if !(
            f.jac_prototype === nothing || f.jac_prototype isa Matrix ||
                is_sparse_csc(f.jac_prototype)
        )
        throw(
            ArgumentError(
                "LHLFactorization needs a dense or `SparseMatrixCSC` Jacobian; got a jac_prototype of type $(typeof(f.jac_prototype))."
            )
        )
    end
    return true
end

# A split `W` needs no assembly: `update_coefficients!` writing `gamma` is the whole
# update, and `J` is aliased so `calc_J!` has already refreshed it.
function jacobian2W!(
        W::WOperator, mass_matrix, dtgamma::Number, J::AbstractMatrix
    )::Nothing
    update_coefficients!(W; gamma = dtgamma)
    return nothing
end

function jacobian2W(mass_matrix, dtgamma::Number, J::AbstractMatrix)
    # check size and dimension
    _is_scalar_massmatrix(mass_matrix) ||
        @boundscheck axes(mass_matrix) == axes(J) || _throwJMerror(J, mass_matrix)
    @inbounds begin
        invdtgamma = inv(dtgamma)
        if _is_scalar_massmatrix(mass_matrix)
            λ = -_scalar_massmatrix_λ(mass_matrix)
            W = J + (λ * invdtgamma) * I
        else
            W = muladd(-mass_matrix, invdtgamma, J)
        end
    end
    return W
end

# DAE residual uses du = (tmp + α z)/(γ dt). cj = ∂du/∂z = α/(γ dt).
# Do not use α/dtgamma: COEFFICIENT_MULTISTEP already puts /α in dtgamma.
@inline dae_invγdt(nlsolver, integrator) = inv(nlsolver.γ * integrator.dt)
@inline dae_cj(nlsolver, integrator) = nlsolver.α * dae_invγdt(nlsolver, integrator)

# Older compatible LinearSolve releases accept only scalar shifts.
_lhl_diagonal_mass() = isdefined(LinearSolve, :supports_diagonal_mass_matrix) &&
    LinearSolve.supports_diagonal_mass_matrix(LinearSolve.LHLFactorization())

function _dae_lhl_operator(J, u)
    # WOperator and sparse LHL read the prototype before the first Jacobian.
    if is_sparse_csc(J)
        set_all_nzval!(J, zero(eltype(J)))
    else
        fill_stored!(J, zero(eltype(J)))
    end
    M = _lhl_diagonal_mass() ? Diagonal(zeros(eltype(J), size(J, 1))) : zero(eltype(J)) * I
    return WOperator{true}(M, one(eltype(J)), J, _vec(u))
end

# LHL analyzes the stored CSC positions once. Keep a compact user partial
# inside the declared union and reject new positions before reusing that plan.
function _restore_lhl_pattern!(J, prototype)
    if is_sparse_csc(J) && !ArrayInterface.same_sparsity_structure(J, prototype)
        partial = copy(J)
        copyto!(J, prototype)
        set_all_nzval!(J, zero(eltype(J)))
        dae_jacobian2W!(J, J, partial, one(eltype(J)))
        ArrayInterface.same_sparsity_structure(J, prototype) ||
            throw(DimensionMismatch("The DAE Jacobian exceeds the LHL jac_prototype pattern"))
    end
    return nothing
end

# Sparse index-1 LHL elimination currently densifies coupled algebraic blocks.
_has_coupled_algebraic_block(J_u, J_du) = false

# Recheck the derivative partial only on a Jacobian refresh. A general
# pencil needs separate assembly storage so a new cj can still read J_u.
function _update_dae_lhl!(W, J_u, J_du, cj, new_jac, prototype)
    λ = isempty(J_du) ? zero(eltype(J_du)) : J_du[1, 1]
    if new_jac
        _restore_lhl_pattern!(J_u, prototype)
        is_scalar = all(i -> J_du[i, i] == λ, axes(J_du, 2))
        if LinearAlgebra.isdiag(J_du) &&
                (is_scalar || (W.mass_matrix isa Diagonal && !_has_coupled_algebraic_block(J_u, J_du)))
            if W.mass_matrix isa Diagonal
                for i in eachindex(W.mass_matrix.diag)
                    W.mass_matrix.diag[i] = -J_du[i, i]
                end
            end
            W.J = J_u
            mark_jacobian_updated!(W)
        elseif W.J === J_u
            W.J = similar(J_u)
        end
    end
    if W.J === J_u
        # Encode the shift directly with gamma = 1. This keeps cj exact
        # even when inv(inv(cj)) would round to a different value.
        if W.mass_matrix isa Diagonal
            m = W.mass_matrix.diag
            if isempty(m) || all(==(first(m)), m)
                fill!(m, -(λ * cj))
                W.gamma = one(W.gamma)
            else
                W.gamma = inv(cj)
            end
        else
            W.mass_matrix = -(λ * cj) * I
        end
    else
        if W.mass_matrix isa Diagonal
            fill!(W.mass_matrix.diag, zero(eltype(J_u)))
            W.gamma = one(W.gamma)
        else
            W.mass_matrix = zero(eltype(J_u)) * I
        end
        dae_jacobian2W!(W.J, J_u, J_du, cj)
        _restore_lhl_pattern!(W.J, prototype)
        mark_jacobian_updated!(W)
    end
    return nothing
end

"""
    dae_jacobian2W!(W, J_u, J_du, cj)

Reconstruct the DAE iteration matrix W = J_u + cj * J_du from stored
partial Jacobians. O(N^2) matrix arithmetic, no f-evaluations needed.
"""
function dae_jacobian2W!(
        W::AbstractMatrix, J_u::AbstractMatrix,
        J_du::AbstractMatrix, cj::Number
    )::Nothing
    @boundscheck axes(W) == axes(J_u) == axes(J_du) ||
        throw(DimensionMismatch("W, J_u, J_du must have matching axes"))
    if iszero(cj)
        copyto!(W, J_u)
    elseif _use_allocating_sparse_W_path(W)
        # Sparse GPU arrays (e.g. CuSparseMatrixCSC/CSR) don't support
        # broadcasting into W. Same path as jacobian2W!: allocate then copyto!.
        copyto!(W, J_u + convert(eltype(W), cj) * J_du)
    else
        @.. broadcast = false W = muladd(cj, J_du, J_u)
    end
    return nothing
end

function dae_jacobian2W!(
        W::Matrix, J_u::Matrix, J_du::Matrix, cj::Number
    )::Nothing
    @boundscheck axes(W) == axes(J_u) == axes(J_du) ||
        throw(DimensionMismatch("W, J_u, J_du must have matching axes"))
    if iszero(cj)
        copyto!(W, J_u)
    else
        @inbounds @simd ivdep for i in eachindex(W)
            W[i] = muladd(cj, J_du[i], J_u[i])
        end
    end
    return nothing
end

function dae_jacobian2W(
        J_u::AbstractMatrix, J_du::AbstractMatrix, cj::Number
    )
    iszero(cj) && return J_u
    if _use_allocating_sparse_W_path(J_u)
        return J_u + convert(eltype(J_u), cj) * J_du
    end
    return @. muladd(cj, J_du, J_u)
end

# Scalar variant for OOP scalar DAE problems
function dae_jacobian2W(J_u::Number, J_du::Number, cj::Number)
    return iszero(cj) ? J_u : muladd(cj, J_du, J_u)
end

"""
    is_always_new(alg) -> Bool

Return whether `alg` (or its nonlinear-solver algorithm) requests a fresh `W`
computed on every solve, i.e. its `always_new` field is `true` (`false` when the
field is absent).
"""
is_always_new(alg) = isdefined(alg, :always_new) ? alg.always_new : false

function calc_W!(
        W, integrator, nlsolver::Union{Nothing, AbstractNLSolver}, cache, dtgamma,
        repeat_step, newJW = nothing
    )
    return _calc_W!(
        _current_alg(cache, integrator), integrator, W, nlsolver, cache, dtgamma,
        repeat_step, newJW
    )::NTuple{2, Bool}
end

_uses_stage_jac_time(::Any) = false
_uses_dae_stage_jac_time(::Any) = false
function _stage_jac_time(integrator, cache, next_step)
    next_step && _uses_stage_jac_time(cache) || return nothing
    return cache.tstep
end

_call_calc_J(integrator, cache, next_step, ::Nothing) = calc_J(integrator, cache, next_step)
_call_calc_J(integrator, cache, next_step, t_stage) = calc_J(integrator, cache, next_step; t = t_stage)

function _calc_W!(alg, integrator, W, nlsolver, cache, dtgamma, repeat_step, newJW)
    (; t, dt, uprev, u, f, p) = integrator
    # A factorization of a stale-size operator solves only part of the system without erroring.
    # Matrix states are exempt: a batched operator is smaller than `length(u)`.
    if W isa WOperator && u isa AbstractVector && mismatched_jac_operator(W.J, length(u))
        throw(
            DimensionMismatch(
                "the jac_prototype operator has size $(size(W.J, 1)) but the state has length $(length(u))"
            )
        )
    end
    lcache = nlsolver === nothing ? cache : nlsolver.cache
    isdae = integrator.alg isa DAEAlgorithm
    next_step = is_always_new(nlsolver) || newJW === Val(:stage)
    t_stage = _stage_jac_time(integrator, lcache, next_step)
    t_jac_t, uprev = _jac_eval_point(integrator, next_step, t_stage)
    t = isdae && !next_step && _uses_dae_stage_jac_time(lcache) ?
        integrator.t + nlsolver.c * integrator.dt : t_jac_t

    (; J) = lcache
    mass_matrix = nothing
    if !isdae
        mass_matrix = integrator.f.mass_matrix
    end
    is_compos = integrator.alg isa CompositeAlgorithm

    # handle Wfact
    if SciMLBase.has_Wfact_t(f)
        f.Wfact_t(W, u, p, dtgamma, t)
        if isnewton(nlsolver)
            set_W_γdt!(nlsolver, dtgamma)
            # The solver has to take the matrix that `Wfact_t` has just written.
            set_new_W!(nlsolver, true)
        end
        is_compos && (
            integrator.eigen_est = constvalue(opnorm(LowerTriangular(W), Inf)) +
                inv(dtgamma)
        ) # TODO: better estimate
        # The user's function did the work that `new_W` would add to the statistics.
        return (true, false)
    end

    # check if we need to update J or W
    new_jac, new_W = sparse_jacobian_resize_pending(lcache) ?
        (true, true) : do_newJW(integrator, alg, nlsolver, repeat_step, newJW)

    du_eval_dae = nothing
    du_num_dae = nothing
    z_eval_dae = nothing
    cj_eval_dae = one(inv(oneunit(integrator.t)))
    if isdae && isnewton(lcache)
        cj_dae = dae_cj(nlsolver, integrator)
        cj_eval_dae = iszero(cj_dae) ? one(cj_dae) : cj_dae
        du_eval_dae = new_jac ? dae_jac_du_eval(nlsolver, integrator, next_step) : integrator.duprev
    elseif isdae
        du_eval_dae = integrator.duprev
    end
    if new_jac && isnewton(lcache)
        lcache.J_t = t_jac_t
        if isdae
            invγdt = _cj_for_state(dae_invγdt(nlsolver, integrator), nlsolver.tmp)
            use_z = dae_jac_at_z(nlsolver, next_step)
            u_base = _dae_u_base(integrator, integrator.uprev)
            du_num_dae = use_z ?
                @.((nlsolver.tmp + nlsolver.α * nlsolver.z) * invγdt) :
                @.(nlsolver.tmp * invγdt)
            z_eval_dae = use_z ? nlsolver.z : zero(integrator.uprev)
            # The combined wrapper only serves `resize!`, which colors a sparse `J` with it.
            if lcache.uf !== nothing
                lcache.uf.α = nlsolver.α
                lcache.uf.invγdt = invγdt
                lcache.uf.tmp = nlsolver.tmp
            end
            # Update separated DAE Jacobian wrappers
            dae_jac = lcache.dae_jacobians
            if dae_jac !== nothing
                if dae_jac.uf_u !== nothing
                    if hasproperty(dae_jac.uf_u, :invγdt)
                        dae_jac.uf_u.α = nlsolver.α
                        dae_jac.uf_u.invγdt = invγdt
                        dae_jac.uf_u.tmp .= nlsolver.tmp
                        dae_jac.uf_u.uprev .= u_base
                    else
                        dae_jac.uf_u.du_fixed .= du_num_dae
                    end
                    dae_jac.uf_u.p = p
                    dae_jac.uf_u.t = t
                end
                if dae_jac.uf_du !== nothing
                    if dae_jac.uf_u !== nothing && hasproperty(dae_jac.uf_u, :invγdt)
                        if use_z
                            @.. broadcast = false dae_jac.uf_du.u_fixed = u_base + z_eval_dae
                        else
                            dae_jac.uf_du.u_fixed .= u_base
                        end
                    else
                        dae_jac.uf_du.u_fixed .= uprev
                    end
                    dae_jac.uf_du.p = p
                    dae_jac.uf_du.t = t
                    hasproperty(dae_jac.uf_du, :cj) && (dae_jac.uf_du.cj = cj_eval_dae)
                end
            end
        end
    end

    # calculate W
    if isdae && W isa WOperator && _uses_split_W(alg, f)
        dae_jac = lcache.dae_jacobians
        J_du = dae_jac.J_du
        if new_jac
            J_cj = _calc_J_dae!(alg, integrator, J, J_du, lcache, t, uprev, du_eval_dae, cj_eval_dae, z_eval_dae, du_num_dae)
            lcache.dae_jacobians = dae_jac = SciMLBase.@set dae_jac.J_cj = J_cj
        end
        new_W && _update_dae_lhl!(W, J, J_du, dae_cj(nlsolver, integrator) - dae_jac.J_cj, new_jac, f.jac_prototype)
    elseif W isa WOperator
        if isnewton(nlsolver)
            # we will call `update_coefficients!` for u/p/t in NLNewton;
            # keep `W.gamma` synchronized with `W_γdt` when `W` is reused.
            new_W && update_coefficients!(W; gamma = dtgamma)
        else
            update_coefficients!(W, uprev, p, t; gamma = dtgamma)
        end
        if W.J isa AbstractSciMLOperator
            # `update_coefficients!` moves `J` in place, so a solver that caches its factorization
            # cannot see the change. A constant `J` can only be changed by a callback.
            (
                !isnewton(nlsolver) || new_jac || !isconstant(W.J) ||
                    integrator.derivative_discontinuity
            ) && mark_jacobian_updated!(W)
        elseif W.J !== nothing
            islin, isode = islinearfunction(integrator)
            islin ? (J = isode ? f.f : f.f1.f) :
                (new_jac && (_calc_J!(alg, integrator, W.J, lcache, next_step; t = t_stage)))
            # A linear solver caching a factorization of J across steps needs to know when
            # J moved; `gamma` it can see for itself.
            new_jac && mark_jacobian_updated!(W)
            # Assembling `_concrete_form` is the O(n²) the split form exists to avoid, and
            # a solver consuming the split never reads it.
            new_W && !isdae && !_uses_split_W(alg, f) &&
                jacobian2W!(W._concrete_form, mass_matrix, dtgamma, J)
        end
    elseif W isa AbstractSciMLOperator && !(W isa StaticWOperator)
        update_coefficients!(W, uprev, p, t; gamma = dtgamma)
    else # concrete W using jacobian from `calc_J!`
        if isdae
            dae_jac = isnewton(lcache) ? lcache.dae_jacobians : nothing
            if dae_jac !== nothing
                if new_jac
                    J_cj = _calc_J_dae!(alg, integrator, J, dae_jac.J_du, lcache, t, uprev, du_eval_dae, cj_eval_dae, z_eval_dae, du_num_dae)
                    lcache.dae_jacobians = dae_jac = SciMLBase.@set dae_jac.J_cj = J_cj
                end
                if new_W
                    cj = dae_cj(nlsolver, integrator)
                    dae_jacobian2W!(W, J, dae_jac.J_du, cj - dae_jac.J_cj)
                end
            else
                # Fallback: no separated Jacobians available
                islin, isode = islinearfunction(integrator)
                islin ? (J = isode ? f.f : f.f1.f) :
                    (new_jac && (_calc_J!(alg, integrator, J, lcache, next_step; t = t_stage)))
                new_W && copyto!(W, J)
            end
        else
            islin, isode = islinearfunction(integrator)
            if islin
                J = isode ? f.f : f.f1.f
                new_jac && !isconstant(J) && update_coefficients!(
                    J, uprev, p, isnewton(nlsolver) ? t + nlsolver.c * integrator.dt : t
                )
            else
                new_jac && (_calc_J!(alg, integrator, J, lcache, next_step; t = t_stage))
            end
            if new_W
                # The `Matrix` method of `jacobian2W!` reads the mass operator as is. Any
                # other W takes the array it holds, so refresh that first if it is mutable.
                if mass_matrix isa MatrixOperator && !(W isa Matrix && J isa Matrix) &&
                        ArrayInterface.ismutable(mass_matrix.A)
                    update_coefficients!(mass_matrix, uprev, p, t)
                end
                jacobian2W!(W, mass_matrix, dtgamma, J)
            end
        end
    end
    if isnewton(nlsolver)
        set_new_W!(nlsolver, new_W)
        if isdae && new_W
            # For DAE, W_γdt stores cj = α/(γ*dt). Update whenever W is
            # reconstructed since it now has the exact current cj.
            set_W_γdt!(nlsolver, dae_cj(nlsolver, integrator))
        elseif !isdae && new_W
            set_W_γdt!(nlsolver, dtgamma)
        end
    end

    new_W && (integrator.stats.nw += 1)
    return new_jac, new_W
end

@noinline function calc_W(integrator, nlsolver, dtgamma, repeat_step)
    (; t, uprev, p, f) = integrator

    # Handle Rosenbrock has no nlsolver so passes cache directly
    cache = nlsolver isa OrdinaryDiffEqCache ? nlsolver : nlsolver.cache
    next_step = is_always_new(nlsolver)
    t_stage = _stage_jac_time(integrator, cache, next_step)
    t, uprev = _jac_eval_point(integrator, next_step, t_stage)

    isdae = integrator.alg isa DAEAlgorithm
    mass_matrix = nothing
    if !isdae
        mass_matrix = integrator.f.mass_matrix
    end
    isarray = uprev isa AbstractArray
    # calculate W
    is_compos = integrator.alg isa CompositeAlgorithm
    islin, isode = islinearfunction(integrator)
    !isdae && update_coefficients!(mass_matrix, uprev, p, t)

    J = nothing
    if cache.W isa StaticWOperator
        integrator.stats.nw += 1
        J = _call_calc_J(integrator, cache, next_step, t_stage)
        W = StaticWOperator(J - mass_matrix * inv(dtgamma))
    elseif cache.W isa WOperator
        integrator.stats.nw += 1
        J = if islin
            isode ? f.f : f.f1.f
        else
            _call_calc_J(integrator, cache, next_step, t_stage)
        end
        W = WOperator{false}(mass_matrix, dtgamma, J, uprev, cache.W.jacvec)
    elseif cache.W isa AbstractSciMLOperator
        W = update_coefficients(cache.W, uprev, p, t; gamma = dtgamma)
    else
        integrator.stats.nw += 1
        if isdae && cache.dae_jacobians !== nothing
            update_dae_jacobians!(nlsolver, integrator, nothing, next_step)
            dae_jac = cache.dae_jacobians
            cj = dae_cj(nlsolver, integrator)
            W = dae_jacobian2W(cache.J, dae_jac.J_du, cj - dae_jac.J_cj)
            J = cache.J
        elseif isdae
            J = islin ? isode ? f.f : f.f1.f : _call_calc_J(integrator, cache, next_step, t_stage)
            W = J
        else
            J = islin ? isode ? f.f : f.f1.f : _call_calc_J(integrator, cache, next_step, t_stage)
            W = J - mass_matrix * inv(dtgamma)

            if !isa(W, Number)
                W = DiffEqBase.default_factorize(W)
            end
        end
    end
    is_compos && (
        integrator.eigen_est = isarray ? constvalue(opnorm(J, Inf)) :
            integrator.opts.internalnorm(J, t)
    )
    return W
end

"""
    calc_rosenbrock_differentiation!(integrator, cache, dtd1, dtgamma, repeat_step) -> new_W

Compute (in place) the Jacobian, the factorized `W = M/(dtgamma) - J`, and the
time derivative needed by a Rosenbrock step, honoring Jacobian reuse for W-methods.
Returns whether a fresh `W` was formed. Skips the work on a repeated step.
"""
function calc_rosenbrock_differentiation!(integrator, cache, dtd1, dtgamma, repeat_step)
    return _calc_rosenbrock_differentiation!(
        _current_alg(cache, integrator), integrator, cache, dtd1, dtgamma, repeat_step
    )::Bool
end

function _calc_rosenbrock_differentiation!(alg, integrator, cache, dtd1, dtgamma, repeat_step)
    nlsolver = nothing
    # we need to skip calculating `J` and `W` when a step is repeated
    new_jac = new_W = false
    if !repeat_step || sparse_jacobian_resize_pending(cache)
        jac_reuse = get_jac_reuse(cache)
        if isWmethod(alg) && jac_reuse !== nothing
            # W-methods with reuse enabled: use CVODE-inspired reuse logic
            newJW = _rosenbrock_jac_reuse_decision_alg(alg, integrator, cache, dtgamma)
            new_jac, new_W = _calc_W!(
                alg, integrator, cache.W, nlsolver, cache, dtgamma, repeat_step, newJW
            )
            jac_reuse.last_step_iter = integrator.iter
            if new_jac
                jac_reuse.pending_dtgamma = dtgamma
                jac_reuse.last_u_length = length(integrator.u)
            end
        else
            # Strict Rosenbrock, or W-method with reuse disabled (jac_reuse ===
            # nothing). Defer to do_newJW inside calc_W! so that the errorfail
            # branch reuses J across step rejections (matches master).
            new_jac, new_W = _calc_W!(
                alg, integrator, cache.W, nlsolver, cache, dtgamma, repeat_step,
                nothing
            )
        end
    end
    # If the Jacobian is not updated, we won't have to update ∂/∂t either.
    _calc_tderivative!(alg, integrator, cache, dtd1, !new_jac)
    return new_W
end

"""
    calc_rosenbrock_differentiation(integrator, cache, dtgamma, repeat_step)

Non-mutating (OOP) version of `calc_rosenbrock_differentiation!`.
Returns `(dT, W)` where `dT` is the time derivative and `W` is the factorized
system matrix. Supports Jacobian reuse for W-methods via `jac_reuse` in the cache.
"""
function calc_rosenbrock_differentiation(integrator, cache, dtgamma, repeat_step)
    jac_reuse = get_jac_reuse(cache)

    # If no reuse support or repeat step, use standard path
    if repeat_step || jac_reuse === nothing
        dT = calc_tderivative(integrator, cache)
        W = calc_W(integrator, cache, dtgamma, repeat_step)
        return dT, W
    end

    new_jac, new_W = _rosenbrock_jac_reuse_decision(integrator, cache, dtgamma)

    # Track iteration for algorithm-switch detection in CompositeAlgorithm
    jac_reuse.last_step_iter = integrator.iter

    if new_jac
        # Fresh Jacobian needed — use standard calc_tderivative + calc_W
        # for numerical consistency with the IIP path (calc_W handles
        # StaticWOperator, WOperator, AbstractSciMLOperator, etc.).
        dT = calc_tderivative(integrator, cache)
        W = calc_W(integrator, cache, dtgamma, repeat_step)

        # Cache J for future reuse (calc_W computes J internally but
        # doesn't expose it, so we recompute — cheap relative to W).
        jac_reuse.cached_J = calc_J(integrator, cache)
        jac_reuse.cached_dT = dT
        jac_reuse.cached_W = W
        jac_reuse.pending_dtgamma = dtgamma
        jac_reuse.last_u_length = length(integrator.u)

        return dT, W
    end

    # Reusing cached J — build W from it directly. The "first use" case is
    # already handled upstream by `_rosenbrock_jac_reuse_decision`'s
    # `iszero(last_dtgamma)` and CompositeAlgorithm guards (both return
    # `(true, true)` so we go through the fresh-Jacobian branch above and
    # never reach this point with un-seeded cache slots).
    J = jac_reuse.cached_J
    dT = jac_reuse.cached_dT

    mass_matrix = integrator.f.mass_matrix
    update_coefficients!(mass_matrix, integrator.uprev, integrator.p, integrator.t)

    # Rebuild W from cached J and current dtgamma, mirroring calc_W's branches
    # so W (and hence the cached_W slot) keeps the same concrete type.
    # The Jacobian evaluation is the expensive part; W = J − M/(dt·γ) and
    # its factorization are comparatively cheap and keep step control accurate.
    if cache.W isa StaticWOperator
        W = StaticWOperator(J - mass_matrix * inv(dtgamma))
    else
        W = J - mass_matrix * inv(dtgamma)
        if !isa(W, Number)
            W = DiffEqBase.default_factorize(W)
        end
    end
    integrator.stats.nw += 1
    jac_reuse.cached_W = W

    return dT, W
end

# Take fresh out-of-place `J_u` and `J_du` at the start of the step.
function update_dae_jacobians!(
        nlsolver, integrator, autodiff = nothing, stage_eval = is_always_new(nlsolver)
    )
    lcache = nlsolver.cache
    lcache.dae_jacobians === nothing && return nothing
    t_stage = _stage_jac_time(integrator, lcache, stage_eval)
    t_jac_t, u_eval = _jac_eval_point(integrator, stage_eval, t_stage)
    t_eval = !stage_eval && _uses_dae_stage_jac_time(lcache) ?
        integrator.t + nlsolver.c * integrator.dt : t_jac_t
    invγdt = dae_invγdt(nlsolver, integrator)
    cj = dae_cj(nlsolver, integrator)
    cj_eval = iszero(cj) ? one(cj) : cj
    use_z = dae_jac_at_z(nlsolver, stage_eval)
    u_base = _dae_u_base(integrator, integrator.uprev)
    du_eval = dae_jac_du_eval(nlsolver, integrator, stage_eval)
    du_num = use_z ? @.((nlsolver.tmp + nlsolver.α * nlsolver.z) * invγdt) :
        @.(nlsolver.tmp * invγdt)
    z_eval = use_z ? nlsolver.z : zero(integrator.uprev)
    (; uf_u, uf_du) = lcache.dae_jacobians
    if uf_u !== nothing
        if hasproperty(uf_u, :invγdt)
            uf_u.α = nlsolver.α
            uf_u.invγdt = invγdt
            uf_u.tmp = nlsolver.tmp
            uf_u.uprev = u_base
            uf_du.u_fixed = use_z ? @.(u_base + z_eval) : @.(u_base)
        else
            uf_u.du_fixed = du_num
            uf_du.u_fixed = @. u_eval
        end
        uf_u.p = integrator.p
        uf_u.t = t_eval
        uf_du.p = integrator.p
        uf_du.t = t_eval
        hasproperty(uf_du, :cj) && (uf_du.cj = cj_eval)
    end
    lcache.J, J_du, J_cj = calc_J_dae(
        integrator, lcache, autodiff, t_eval, u_eval, du_eval, cj_eval, z_eval, du_num
    )
    lcache.dae_jacobians = typeof(lcache.dae_jacobians)(J_du, uf_u, uf_du, J_cj)
    return nothing
end

# update W matrix (only used in Newton method)
"""
    update_W!(integrator, cache, dtgamma, repeat_step, newJW = nothing)
    update_W!(nlsolver, integrator, cache, dtgamma, repeat_step, newJW = nothing)

Recompute/refactorize the nonlinear solver's `W = M/dtgamma - J` when needed for a
Newton solve, deciding whether the Jacobian and/or the factorization must be
refreshed. Pass `newJW` as a pair of Booleans to supply both decisions, or as
`Val(:refactorize_W)` to refresh `W` using the usual Jacobian decision.
No-op for non-Newton solvers.
"""
function update_W!(integrator, cache, dtgamma, repeat_step, newJW = nothing)
    return update_W!(cache.nlsolver, integrator, cache, dtgamma, repeat_step, newJW)
end

function update_W!(
        nlsolver::AbstractNLSolver,
        integrator::SciMLBase.DEIntegrator{<:Any, true}, cache, dtgamma,
        repeat_step::Bool, newJW = nothing
    )
    if isnewton(nlsolver)
        new_jac, new_W = calc_W!(
            get_W(nlsolver), integrator, nlsolver, cache, dtgamma, repeat_step,
            newJW
        )
        if new_W
            @SciMLMessage(
                lazy"W matrix factorized: dtgamma = $(dtgamma), new_jac = $(new_jac)",
                integrator.opts.verbose, :w_factorization
            )
        end
    end
    return nothing
end

function update_W!(
        nlsolver::AbstractNLSolver,
        integrator::SciMLBase.DEIntegrator{<:Any, false}, cache, dtgamma,
        repeat_step::Bool, newJW = nothing
    )
    if isnewton(nlsolver)
        isdae = integrator.alg isa DAEAlgorithm
        new_jac, new_W = do_newJW(integrator, integrator.alg, nlsolver, repeat_step, newJW)
        lcache = nlsolver.cache
        if isdae
            new_jac && update_dae_jacobians!(nlsolver, integrator)
            if new_W
                dae_jac = lcache.dae_jacobians
                if dae_jac !== nothing
                    cj = dae_cj(nlsolver, integrator)
                    Δcj = cj - dae_jac.J_cj
                    if lcache.W isa StaticWOperator
                        W = StaticWOperator(
                            dae_jacobian2W(lcache.J, dae_jac.J_du, Δcj)
                        )
                    else
                        W = dae_jacobian2W(lcache.J, dae_jac.J_du, Δcj)
                        if !isa(W, Number)
                            W = DiffEqBase.default_factorize(W)
                        end
                    end
                    lcache.W = W
                    integrator.stats.nw += 1
                else
                    lcache.W = calc_W(integrator, nlsolver, dtgamma, repeat_step)
                end
            end
        else
            if new_W
                lcache.W = calc_W(integrator, nlsolver, dtgamma, repeat_step)
            end
        end
        if isdae
            new_jac && (lcache.J_t = integrator.t)
        else
            # OOP calc_W always recomputes J via calc_J (no mutable J to reuse),
            # so J_t should be updated whenever calc_W is called (i.e., new_W).
            (new_jac || new_W) && (lcache.J_t = integrator.t)
        end
        set_new_W!(nlsolver, new_W)
        if isdae && new_W
            set_W_γdt!(nlsolver, dae_cj(nlsolver, integrator))
        elseif !isdae && new_W
            set_W_γdt!(nlsolver, dtgamma)
        end
        if new_W
            @SciMLMessage(
                lazy"W matrix factorized: dtgamma = $(dtgamma), new_jac = $(new_jac)",
                integrator.opts.verbose, :w_factorization
            )
        end
    end
    return nothing
end

"""
    _dtgamma_prototype(t, dt, uEltypeNoUnits)

A value carrying the type `dtgamma = dt * γ` has at solve time: `dt`'s full
(possibly Dual) time type promoted with the tableau eltype
(`constvalue(uEltypeNoUnits)`, which `constvalue` strips of Duals the same way
tableau constructors do). Non-`Number` eltypes (e.g. array-of-array states)
have no tableau-eltype contribution to promote with, so `dt`'s type is used
as-is.
"""
@inline function _dtgamma_prototype(t, dt, ::Type{T}) where {T <: Number}
    return promote(t, dt)[2] * one(constvalue(T))
end
@inline _dtgamma_prototype(t, dt, ::Type{T}) where {T} = promote(t, dt)[2]

# The stored values of a freshly allocated sparse W are undefined. LinearSolve
# inspects them at init to decide whether to drop stored zeros, so leaving them
# uninitialized makes results depend on previous memory contents. Fill with zeros
# (not ones) so LinearSolve defers that decision until it sees the computed matrix
# and can still drop stored zeros of an overestimated sparsity pattern.
function _similar_W(J)
    W = similar(J)
    is_sparse(W) && set_all_nzval!(W, zero(eltype(W)))
    return W
end

"""
    build_J_W(alg, u, uprev, p, t, dt, f, jac_config, ::Type{uEltypeNoUnits}, ::Val{iip}) -> (J, W)

Allocate and return the Jacobian `J` and the linear-system matrix
`W = M/(γΔt) - J` (or their operator/factorization prototypes) for algorithm
`alg`. Handles user-provided `jac_prototype` / `W_prototype` `SciMLOperator`s, the
mass matrix `M`, and the linear vs nonlinear function case; the resulting `W`
carries the eltype that `calc_W`/`calc_W!` will later produce. `Val{iip}` selects
the in-place branch.
"""
function build_J_W(
        alg, u, uprev, p, t, dt, f::F, jac_config, ::Type{uEltypeNoUnits},
        ::Val{IIP}
    ) where {IIP, uEltypeNoUnits, F}
    # TODO - make J, W AbstractSciMLOperators (lazily defined with scimlops functionality)
    # TODO - if jvp given, make it SciMLOperators.FunctionOperator
    # TODO - make mass matrix a SciMLOperator so it can be updated with time. Default to IdentityOperator
    #
    # W must already carry the type `calc_W` produces at solve time: there
    # W = J - mass_matrix * inv(dtgamma) promotes the eltype past the state
    # eltype (e.g. a Float32 state over a Float64 tspan gives a Float64 W),
    # and WOperator's gamma slot holds dtgamma itself. OOP caches store W
    # concretely (e.g. JacReuseState.cached_W, Newton caches), so a
    # state-eltype W here would reject calc_W's result on the first
    # assignment.
    dtgamma_prototype = _dtgamma_prototype(t, dt, uEltypeNoUnits)
    invdtgamma_prototype = inv(oneunit(dtgamma_prototype))
    islin, isode = islinearfunction(f, alg)
    if isdefined(f, :W_prototype) && (f.W_prototype isa AbstractSciMLOperator)
        # We use W_prototype when it is provided as a SciMLOperator, and in this case we require jac_prototype to be a SciMLOperator too.
        if !(f.jac_prototype isa AbstractSciMLOperator)
            error("SciMLOperator for W_prototype only supported when jac_prototype is a SciMLOperator, but got $(typeof(f.jac_prototype))")
        end
        W = f.W_prototype
        J = f.jac_prototype
    elseif f.jac_prototype isa AbstractSciMLOperator
        J = deepcopy(f.jac_prototype)
        if J isa AbstractMatrix
            @assert SciMLBase.has_jac(f) "f needs to have an associated jacobian"
            J = MatrixOperator(J; update_func! = f.jac)
        end
        W = WOperator{IIP}(f.mass_matrix, dtgamma_prototype, J, _vec(u))
    elseif islin
        J = isode ? f.f : f.f1.f # unwrap the Jacobian accordingly
        W = WOperator{IIP}(f.mass_matrix, dtgamma_prototype, J, _vec(u))
    elseif IIP && _uses_split_W(alg, f)
        # `LHLFactorization` reduces J once and absorbs each new dtgamma in O(n²), so W is
        # kept split as the `J - M/dtgamma` a `WOperator` already represents.
        J = f.jac_prototype === nothing ? ArrayInterface.zeromatrix(u) :
            deepcopy(f.jac_prototype)
        W = if alg isa DAEAlgorithm
            if isnothing(f.jac_prototype) && is_sparse_csc(J)
                _similar_W(J)
            else
                _dae_lhl_operator(J, u)
            end
        else
            WOperator{IIP}(f.mass_matrix, dtgamma_prototype, J, _vec(u))
        end
    elseif IIP && f.jac_prototype !== nothing && concrete_jac(alg) === nothing &&
            (alg.linsolve === nothing || LinearSolve.needs_concrete_A(alg.linsolve))

        # If factorization, then just use the jac_prototype
        J = similar(f.jac_prototype)
        W = similar(J)
        if is_sparse(J)
            set_all_nzval!(J, one(eltype(J)))
            set_all_nzval!(W, zero(eltype(W)))
        else
            fill_stored!(J, one(eltype(J)))
            fill_stored!(W, one(eltype(W)))
        end
    elseif (
            IIP && (concrete_jac(alg) === nothing || !concrete_jac(alg)) &&
                alg.linsolve !== nothing &&
                !LinearSolve.needs_concrete_A(alg.linsolve)
        )
        # If the user has chosen GMRES but no sparse Jacobian, assume that the dense
        # Jacobian is a bad idea and create a fully matrix-free solver. This can
        # be overridden with concrete_jac.
        jacvec = JVPCache(f, copy(u), u, p, t, autodiff = alg_autodiff(alg))

        J = jacvec
        W = WOperator{IIP}(f.mass_matrix, dtgamma_prototype, J, _vec(u), jacvec)
    elseif alg.linsolve !== nothing && !LinearSolve.needs_concrete_A(alg.linsolve) ||
            concrete_jac(alg) !== nothing && concrete_jac(alg)
        # The linear solver does not need a concrete Jacobian, but the user has
        # asked for one. This will happen when the Jacobian is used in the preconditioner
        # Thus setup JacVec and a concrete J, using sparsity when possible
        _f = islin ? (isode ? f.f : f.f1.f) : f
        J = if f.jac_prototype === nothing
            if alg_autodiff(alg) isa AutoSparse
                if isnothing(f.sparsity)
                    !isnothing(jac_config) ?
                        jac_from_pattern(eltype(u), sparsity_pattern(jac_config[1])) :
                        spzeros(eltype(u), length(u), length(u))
                elseif eltype(f.sparsity) == Bool
                    jac_from_pattern(eltype(u), f.sparsity)
                else
                    f.sparsity
                end
            else
                ArrayInterface.zeromatrix(u)
            end
        else
            deepcopy(f.jac_prototype)
        end
        W = if J isa StaticMatrix
            # callinv = false skips inverting the seed-valued matrix while
            # producing the same concrete type as calc_W's
            # `StaticWOperator(J - mass_matrix * inv(dtgamma))`.
            StaticWOperator(J - f.mass_matrix * invdtgamma_prototype, false)
        else
            jacvec = JVPCache(f, copy(u), u, p, t, autodiff = alg_autodiff(alg))

            WOperator{IIP}(f.mass_matrix, dtgamma_prototype, J, _vec(u), jacvec)
        end
    else
        J = if !IIP && SciMLBase.has_jac(f)
            if f isa DAEFunction
                f.jac(uprev, uprev, p, one(t), t)
            else
                f.jac(uprev, p, t)
            end
        elseif f.jac_prototype === nothing
            if alg_autodiff(alg) isa AutoSparse
                if isnothing(f.sparsity)
                    !isnothing(jac_config) ? jac_from_pattern(eltype(u), sparsity_pattern(jac_config[1])) :
                        spzeros(eltype(u), length(u), length(u))
                elseif eltype(f.sparsity) == Bool
                    jac_from_pattern(eltype(u), f.sparsity)
                else
                    f.sparsity
                end
            else
                ArrayInterface.zeromatrix(u)
            end
        else
            deepcopy(f.jac_prototype)
        end
        W = if alg isa DAEAlgorithm
            # DAE W is not built from J - M/(dt·γ) (calc_W returns J or a
            # cj-scaled combination), so no dtgamma promotion applies.
            if IIP
                _similar_W(J)
            elseif J isa StaticMatrix
                StaticWOperator(J, false)
            else
                ArrayInterface.lu_instance(J)
            end
        elseif IIP
            _similar_W(J)
        elseif J isa StaticMatrix
            StaticWOperator(J - f.mass_matrix * invdtgamma_prototype, false)
        elseif f.mass_matrix isa MatrixOperator
            WOperator{IIP}(f.mass_matrix, dtgamma_prototype, J, _vec(u))
        else
            ArrayInterface.lu_instance(J - f.mass_matrix * invdtgamma_prototype)
        end
    end
    return J, W
end

"""
    build_uf(alg, nf, t, p, ::Val{iip})

Return the wrapper object used to differentiate the RHS `nf` with respect to the
state: a `UJacobianWrapper` for the in-place case (`Val{true}`) or a
`UDerivativeWrapper` for the out-of-place case (`Val{false}`). Carries the current
`t` and `p`, which are updated before each Jacobian evaluation.
"""
build_uf(alg, nf, t, p, ::Val{true}) = UJacobianWrapper(nf, t, p)
build_uf(alg, nf, t, p, ::Val{false}) = UDerivativeWrapper(nf, t, p)

function LinearSolve.init_cacheval(
        alg::LinearSolve.DefaultLinearSolver, A::WOperator, b, u,
        Pl, Pr,
        maxiters::Int, abstol, reltol, verbose::LinearVerbosity,
        assumptions::OperatorAssumptions
    )
    return LinearSolve.init_cacheval(
        alg, A.J, b, u, Pl, Pr,
        maxiters::Int, abstol, reltol, verbose::LinearVerbosity,
        assumptions::OperatorAssumptions
    )
end

for alg in [
        LinearSolve.AppleAccelerateLUFactorization,
        LinearSolve.BunchKaufmanFactorization,
        LinearSolve.CHOLMODFactorization,
        LinearSolve.CholeskyFactorization,
        LinearSolve.CudaOffloadFactorization,
        LinearSolve.DiagonalFactorization,
        LinearSolve.FastLUFactorization,
        LinearSolve.FastQRFactorization,
        LinearSolve.GenericFactorization,
        LinearSolve.GenericLUFactorization,
        LinearSolve.KLUFactorization,
        LinearSolve.LDLtFactorization,
        LinearSolve.LUFactorization,
        LinearSolve.MKLLUFactorization,
        LinearSolve.MetalLUFactorization,
        LinearSolve.NormalBunchKaufmanFactorization,
        LinearSolve.NormalCholeskyFactorization,
        LinearSolve.QRFactorization,
        LinearSolve.RFLUFactorization,
        LinearSolve.SVDFactorization,
        LinearSolve.SimpleLUFactorization,
        LinearSolve.SparspakFactorization,
        LinearSolve.UMFPACKFactorization,
    ]
    @eval function LinearSolve.init_cacheval(
            alg::$alg, A::WOperator, b, u, Pl, Pr,
            maxiters::Int, abstol, reltol, verbose::LinearVerbosity,
            assumptions::OperatorAssumptions
        )
        return LinearSolve.init_cacheval(
            alg, A.J, b, u, Pl, Pr,
            maxiters::Int, abstol, reltol, verbose::LinearVerbosity,
            assumptions::OperatorAssumptions
        )
    end
end

function mismatched_jac_operator(J, n)
    return J isa AbstractSciMLOperator &&
        !(J isa Union{JVPCache, SciMLOperators.AbstractSciMLScalarOperator}) &&
        size(J, 1) != n
end

# `AbstractSciMLOperator` has a `resize!` fallback that only throws.
function has_resize_method(op)
    return which(resize!, Tuple{typeof(op), Int}) !==
        which(resize!, Tuple{AbstractSciMLOperator, Int})
end

function resize_J_W!(cache, integrator, i, alg = cache_algorithm(integrator, cache))
    (isdefined(cache, :J) && isdefined(cache, :W)) || return

    (; f) = integrator

    if cache.W isa WOperator
        nf = nlsolve_f(f, alg)
        islin = f isa Union{ODEFunction, SplitFunction} && islinear(nf.f)
        if !islin
            if cache.J isa JVPCache
                resize_JVPCache!(
                    cache.J, f, cache.du1, integrator.u, alg_autodiff(alg)
                )
            elseif mismatched_jac_operator(cache.J, i)
                if has_resize_method(cache.J)
                    resize!(cache.J, i)
                elseif integrator.cache isa Union{OrdinaryDiffEqCore.CompositeCache, OrdinaryDiffEqCore.DefaultCache}
                    # Another member may be the only one to run at this length.
                    return nothing
                else
                    throw(
                        ArgumentError(
                            "cannot resize a user-supplied $(nameof(typeof(cache.J))) jac_prototype from size $(size(cache.J, 1)) to $i"
                        )
                    )
                end
            elseif cache.J isa AbstractMatrix && size(cache.J) != (i, i)
                # `WOperator` reads `J` before the first Jacobian evaluation fills it.
                cache.J = fill!(similar(cache.J, i, i), false)
            end
            if cache.W.jacvec isa AbstractSciMLOperator
                resize_JVPCache!(
                    cache.W.jacvec, f, cache.du1, integrator.u,
                    alg_autodiff(alg)
                )
            end
            cache.W = if alg isa DAEAlgorithm && _uses_split_W(alg, f)
                _dae_lhl_operator(cache.J, integrator.u)
            else
                WOperator{SciMLBase.isinplace(integrator.sol.prob)}(
                    f.mass_matrix, integrator.dt, cache.J, integrator.u, cache.W.jacvec
                )
            end
            cache.J = cache.W.J
        end
    else
        if cache.J !== nothing
            cache.J = if is_sparse(cache.J) && isdefined(cache, :jac_config) &&
                    cache.jac_config !== nothing && alg_autodiff(alg) isa AutoSparse &&
                    cache.jac_config[1] !== nothing &&
                    !sparse_jacobian_resize_pending(cache) &&
                    size(sparsity_pattern(cache.jac_config[1])) == (i, i)
                convert.(eltype(cache.J), sparsity_pattern(cache.jac_config[1]))
            else
                similar(cache.J, i, i)
            end
        end
        cache.W = similar(cache.W, i, i)
    end

    # Resize separated DAE Jacobian storage
    if isdefined(cache, :dae_jacobians) && cache.dae_jacobians !== nothing
        dae_jac = cache.dae_jacobians
        if dae_jac.J_du !== nothing
            J_du_new = if is_sparse(cache.J)
                J_tmp = similar(cache.J)
                fill!(nonzeros(J_tmp), false)
                J_tmp
            else
                similar(dae_jac.J_du, i, i)
            end
            cache.dae_jacobians = SciMLBase.@set dae_jac.J_du = J_du_new
        end
    end

    return nothing
end

getsize(::Val{N}) where {N} = N
getsize(N::Integer) = N
