# Core source trees before the rejection fix do not provide this hook.
@static if isdefined(OrdinaryDiffEqCore, :_singular_retry_overflows)
    function OrdinaryDiffEqCore._singular_retry_overflows(
            dt, nlsolver::NLSolver{<:Union{NLNewton, NonlinearSolveAlg}}
        )
        γ = SciMLBase.value(nlsolver.γ)
        iszero(γ) && return false
        dtgamma = γ * dt
        return OrdinaryDiffEqCore._step_reciprocal_overflows(dtgamma) ||
            (
            nlsolver.method !== DIRK &&
                OrdinaryDiffEqCore._step_reciprocal_overflows(dtgamma / SciMLBase.value(nlsolver.α))
        )
    end
end

## initialize!

@muladd function initialize!(
        nlsolver::NLSolver{<:NLNewton, false},
        integrator::SciMLBase.DEIntegrator
    )
    (; dt) = integrator
    (; cache) = nlsolver

    cache.invγdt = inv(dt * nlsolver.γ)
    cache.tstep = integrator.t + nlsolver.c * dt

    nothing
end

@muladd function initialize!(
        nlsolver::NLSolver{<:NLNewton, true},
        integrator::SciMLBase.DEIntegrator
    )
    (; u, uprev, t, dt, opts) = integrator
    (; cache) = nlsolver
    (; weight) = cache

    cache.invγdt = inv(dt * nlsolver.γ)
    cache.tstep = integrator.t + nlsolver.c * dt
    calculate_residuals!(
        weight, fill!(weight, one(eltype(u))), uprev, u,
        opts.abstol, opts.reltol, opts.internalnorm, t
    )

    nothing
end

function initialize!(
        nlsolver::NLSolver{<:NonlinearSolveAlg, false},
        integrator::SciMLBase.DEIntegrator
    )
    (; uprev, t, p, dt, opts, f) = integrator
    (; z, tmp, ztmp, γ, α, iter, cache, method, alg) = nlsolver
    cache.invγdt = inv(dt * nlsolver.γ)
    cache.tstep = integrator.t + nlsolver.c * dt

    (; ustep, tstep, k, invγdt) = cache
    # A no-init cache has no `stats` (SimpleNonlinearSolve builds every solution with
    # `stats === nothing`), and its `reinit!` only remakes the problem without evaluating
    # the residual, so neither the copies below nor the `+1` apply: nothing is counted and
    if SciMLBase.has_stats(integrator) && !(cache.cache isa NonlinearSolveNoInitCache)
        # The `reinit!` below evaluates the residual at the new `z` and *then* zeroes the
        # inner cache's counters, so that evaluation is never visible in
        # `cache.cache.stats.nf`. Left uncounted it loses one `f` call per stage.
        integrator.stats.nf += cache.cache.stats.nf + 1
        if cache.W === nothing
            integrator.stats.njacs += cache.cache.stats.njacs
        end
        integrator.stats.nsolve += cache.cache.stats.nsolve
    end

    if cache.W !== nothing
        dtgamma = method === DIRK ? γ * dt : γ * dt / α
        W_γdt = cache.W_γdt
        first_call = iszero(W_γdt)
        # Same `do_newJW` split as the in-place `initialize!` below: a fresh `J` only on
        # first use, failure, retry, or non-adaptive integration; a `γΔt` drift or an
        # error-test rejection only reassembles `W` from the stored `J`.
        new_jac = first_call || alg.always_new || nlsolver.status === Divergence ||
            nlsolver.status === TryAgain || !integrator.opts.adaptive
        new_w = new_jac || nlsolver.refactorize_W ||
            abs(inv(dtgamma) / inv(W_γdt) - 1) > oftype(dtgamma, alg.new_W_dt_cutoff) ||
            (errorfail(integrator) && !(W_γdt ≈ dtgamma))
        if new_w
            _update_nlsolvealg_W_oop!(cache, integrator, dtgamma, new_jac)
            cache.new_W = true
        else
            cache.new_W = false
        end
    end

    if cache.cache isa NonlinearSolveNoInitCache
        return nothing
    end

    if f isa DAEFunction
        nlp_params = (tmp, α, tstep, invγdt, p, get_dae_uprev(integrator, uprev), f)
    else
        nlp_params = (tmp, γ, α, tstep, invγdt, method, p, dt, f)
    end

    refresh_stage_conditioners!(cache, tmp, γ, method, p)
    z = apply_stage_predictor!!(nlsolver)
    SciMLBase.reinit!(cache.cache, z, p = nlp_params)
    return nothing
end

function initialize!(
        nlsolver::NLSolver{<:NonlinearSolveAlg, true},
        integrator::SciMLBase.DEIntegrator
    )
    (; u, uprev, t, p, dt, opts, f) = integrator
    (; z, tmp, ztmp, γ, α, iter, cache, method, alg) = nlsolver

    cache.invγdt = inv(dt * nlsolver.γ)
    cache.tstep = integrator.t + nlsolver.c * dt

    if cache.weight !== nothing
        weight = cache.weight
        calculate_residuals!(
            weight, fill!(weight, one(eltype(u))), uprev, u,
            opts.abstol, opts.reltol, opts.internalnorm, t
        )
    end

    (; ustep, atmp, tstep, k, invγdt) = cache

    # A no-init cache has no `stats` (SimpleNonlinearSolve builds every solution with
    # `stats === nothing`), and its `reinit!` only remakes the problem without evaluating
    # the residual, so neither the copies below nor the `+1` apply: nothing is counted and
    # nothing is invented. `njacs`/`nw` for the reused `W` are still recorded by
    # `_update_nlsolvealg_W!` — that assembly is the integrator's own work.
    if SciMLBase.has_stats(integrator) && !(cache.cache isa NonlinearSolveNoInitCache)
        # The `reinit!` below evaluates the residual at the new `z` and *then* zeroes the
        # inner cache's counters, so that evaluation is never visible in
        # `cache.cache.stats.nf`. Left uncounted it loses one `f` call per stage.
        integrator.stats.nf += cache.cache.stats.nf + 1
        # Under `W` reuse the inner solver's "Jacobian" is `WReuseJac`, which copies the
        # `W` assembled here rather than evaluating anything, so its `njacs` counts copies
        # (it tracks `nw`, not Jacobian evaluations). `_update_nlsolvealg_W!` counts the
        # real ones. Without reuse the inner solver owns the Jacobian and its count stands.
        if cache.W === nothing
            integrator.stats.njacs += cache.cache.stats.njacs
        end
        integrator.stats.nsolve += cache.cache.stats.nsolve
    end

    nlstep_data = get_nlstep_data(f)
    if nlstep_data !== nothing
        atmp .= 0
        if f isa DAEFunction
            # Fully implicit: `_compute_rhs!` states the stage residual as `F(du, u, p, t)`
            # at `du = (tmp + α z) * invγdt` and `u = get_dae_uprev(integrator, uprev) + z`,
            # so the coefficient lands on the derivative argument and the state argument
            # carries the predictor base -- `cache.u₀` for a multistep method, not `uprev`.
            # There is no `M z` term, so `γ₃` stays 1.
            @.. broadcast = false ustep = tmp * invγdt
            nlstep_data.set_γ_c(nlstep_data.nlprob, (α * invγdt, one(t), one(t), tstep))
            nlstep_data.set_inner_tmp(nlstep_data.nlprob, get_dae_uprev(integrator, uprev))
            nlstep_data.set_outer_tmp(nlstep_data.nlprob, ustep)
        elseif method === COEFFICIENT_MULTISTEP
            # Adaptive rejection needs a solution-scaled residual; fixed-step convergence
            # retains the raw scaling so nonlinear accuracy tightens with `dt`.
            if opts.adaptive
                s = inv(α * invγdt)
                @.. broadcast = false ustep = tmp * s
                nlstep_data.set_γ_c(nlstep_data.nlprob, (s, one(t), one(t), tstep))
            else
                @.. broadcast = false ustep = tmp
                nlstep_data.set_γ_c(
                    nlstep_data.nlprob, (one(t), one(t), α * invγdt, tstep)
                )
            end
            nlstep_data.set_inner_tmp(nlstep_data.nlprob, atmp)
            nlstep_data.set_outer_tmp(nlstep_data.nlprob, ustep)
        else
            nlstep_data.set_γ_c(nlstep_data.nlprob, (dt, γ, one(t), tstep))
            nlstep_data.set_inner_tmp(nlstep_data.nlprob, tmp)
            nlstep_data.set_outer_tmp(nlstep_data.nlprob, atmp)
        end
        nlstep_data.nlprob.u0 .= @view z[nlstep_data.u0perm]
        nlprob_p = if SciMLBase.specialization(nlstep_data.nlprob.f) ===
                SciMLBase.AutoDespecialize
            SciMLBase.DespecializedParameters(nlstep_data.nlprob.p)
        else
            nlstep_data.nlprob.p
        end
        SciMLBase.reinit!(cache.cache, nlstep_data.nlprob.u0, p = nlprob_p)
    else
        if cache.W !== nothing
            dtgamma = method === DIRK ? γ * dt : γ * dt / α
            W_γdt = cache.W_γdt
            first_call = iszero(W_γdt)
            # Mirror the legacy do_newJW split: a fresh Jacobian is only needed when the
            # iteration failed or on first use, while a dt/gamma change merely requires
            # reassembling W = J - M/γdt from the stored J (jacobian2W! is O(nnz), a
            # Jacobian evaluation is not). Without adaptivity there is no error test to
            # catch the step a stale Jacobian degrades and no way to pull it back, so
            # `do_newJW` refuses to freeze `J` there and this must too. `TryAgain` is
            # `nlsolve!` re-entering to retry a stale-Jacobian divergence, which must get a
            # fresh `J` — and hence a fresh `J_t` — or it would loop.
            new_jac = first_call || alg.always_new || nlsolver.status === Divergence ||
                nlsolver.status === TryAgain ||
                !integrator.opts.adaptive
            # `oftype`: `new_W_dt_cutoff` defaults to a `Rational`, and comparing a `Float64`
            # against one goes through the slow mixed-type path on every stage. A split `W`
            # takes every `γΔt` change, as in `do_newJW`: the update is a scalar write plus
            # an O(n²) re-shift, so there is nothing to save by tolerating a stale one.
            #
            # `errorfail` is `do_newJW`'s: the `dt` cut after a rejected step usually moves
            # `γΔt` too little to trip the cutoff but far enough to cost the chord iteration
            # its convergence rate. The `γΔt` inequality stands in for `isfirststage` — later
            # stages run at the `γΔt` `W` was just assembled at.
            cutoff = is_split_W(cache.W) ? zero(dtgamma) :
                oftype(dtgamma, alg.new_W_dt_cutoff)
            new_w = new_jac || nlsolver.refactorize_W ||
                abs(inv(dtgamma) / inv(W_γdt) - 1) > cutoff ||
                (errorfail(integrator) && !(W_γdt ≈ dtgamma))
            if new_w
                _update_nlsolvealg_W!(cache, integrator, dtgamma, tstep, new_jac)
                cache.new_W = true
            else
                cache.new_W = false
            end
        end
        if f isa DAEFunction
            nlp_params = (
                tmp, ustep, α, tstep, k, invγdt, p,
                get_dae_uprev(integrator, uprev), f,
            )
        else
            nlp_params = (tmp, ustep, γ, α, tstep, k, invγdt, method, p, dt, f)
        end
        refresh_stage_conditioners!(cache, tmp, γ, method, p)
        z = apply_stage_predictor!!(nlsolver)
        if cache.needs_rebuild || length(get_u(cache.cache)) != length(z)
            new_prob = if cache.W !== nothing
                # W-reuse: re-point the inner jacobian at the resized W via the same mapping
                # used at build time. Only array sizes change, so the jac's concrete type —
                # and hence `cache.prob`'s concrete type — is preserved and `init` stays
                # type-stable.
                f_z = cache.prob.f
                new_f = SciMLBase.remake(
                    f_z; reuse_jac_kwargs(cache.W, f_z.jac isa WReuseJac)...
                )
                SciMLBase.remake(cache.prob; f = new_f, u0 = copy(z), p = nlp_params)
            else
                SciMLBase.remake(cache.prob; u0 = copy(z), p = nlp_params)
            end
            cache.prob = new_prob
            if cache.cache isa NonlinearSolveNoInitCache
                # A no-init cache is `solve!`-driven, so it must keep terminating on its own
                # (nonzero, default) tolerances here exactly as on the build path: rebuilding
                # it with the zeroed tolerances below would leave every complete inner solve
                # returning `MaxIters`.
                cache.cache = init(
                    new_prob, cache.cache.alg;
                    verbose = integrator.opts.verbose.nonlinear_verbosity,
                    conditioning_kwargs(cache)...
                )
            else
                # Same tolerances and termination mode as `build_nlsolver`: the integrator owns
                # convergence, so the inner criterion must stay inert here too (otherwise a resized
                # cache could terminate on its own again), and the mode is part of the cache's type,
                # so rebuilding with a different one would not even be assignable.
                uT = real(eltype(z))
                cache.cache = init(
                    new_prob, cache.cache.alg;
                    verbose = integrator.opts.verbose.nonlinear_verbosity,
                    abstol = zero(uT), reltol = zero(uT),
                    termination_condition = _inner_termination(),
                    linsolve_kwargs = (; reltol = _inner_lintol(uT)),
                    conditioning_kwargs(cache)...
                )
            end
            # re-point the estimator linsolve alias at the rebuilt inner cache
            cache.linsolve = cache.W !== nothing ? get_linear_cache(cache.cache) : nothing
            cache.needs_rebuild = false
        else
            # A no-init cache's `reinit!` is `remake(prob; u0, p)`: it stores the array it is
            # handed and `get_u` reads it straight back. Handing it `z` itself would alias
            # them, so after `resize!` grows `z` in place the length-mismatch rebuild above
            # could never fire and the inner problem would keep a stale `WReuseJac` over the
            # old, smaller `W` — a `SingularException` here, a silently wrong Jacobian at
            # other sizes. A no-init cache gets a copy of its own.
            znew = cache.cache isa NonlinearSolveNoInitCache ? copy(z) : z
            SciMLBase.reinit!(cache.cache, znew, p = nlp_params)
        end
    end
    return nothing
end

function _update_nlsolvealg_W!(nlcache, integrator, dtgamma, tstep, new_jac = true)
    (; J, W, uf, jac_config, du1) = nlcache
    (; f, p, uprev, alg) = integrator
    mass_matrix = f.mass_matrix
    if W isa AbstractSciMLOperator && !is_split_W(W)
        # Matrix-free reused W: refresh its state and gamma in place; its own `mul!`
        # supplies the Jacobian action to the inner (Krylov) solve, so there is no
        # concrete J to reassemble.
        update_coefficients!(W, uprev, p, tstep; gamma = dtgamma)
        isconstant(W.J) || mark_jacobian_updated!(W)
    else
        # A split `W` reaches here too: `J` is its own `W.J`, and `jacobian2W!` on a
        # `WOperator` only writes `gamma`.
        if new_jac
            if SciMLBase.has_jac(f)
                f.jac(J, uprev, p, tstep)
            elseif uf !== nothing
                uf.f = nlsolve_f(f, alg)
                uf.t = tstep
                if !(p isa SciMLBase.NullParameters)
                    uf.p = p
                end
                jacobian!(J, uf, uprev, du1, integrator, jac_config)
            end
            # `calc_J!` is bypassed here, so this is the only place the reused-`W`
            # path can record a Jacobian evaluation.
            integrator.stats.njacs += 1
            # A solver caching a reduction of `J` cannot see an in-place write.
            mark_jacobian_updated!(W)
        end
        jacobian2W!(W, mass_matrix, dtgamma, J)
    end
    # No estimator refresh needed: the smoothed estimate reuses the inner solver's own W
    # factorization, which the inner Newton re-factorizes itself when it refreshes W.
    nlcache.W_γdt = dtgamma
    new_jac && (nlcache.J_t = integrator.t)
    integrator.stats.nw += 1
    return nothing
end

"""
    rescale_stale_W_rhs!(nlcache, nlsolver, integrator, nlstep_data)

Apply the stale-`W` correction of `compute_step!(::NLSolver{<:NLNewton, true}, ...)` to a
`NonlinearSolveAlg` step: when the reused `W` was assembled at a different `γΔt` than the
current step needs, the Newton direction it produces is off by that ratio.

`NLNewton` scales the increment it just computed. `NonlinearSolveAlg` cannot: the inner
solver computes *and* applies the increment inside `step!`. Scaling the right-hand side
beforehand is equivalent for the Newton descent `δu = -W \\ fu`, and unlike rewriting
`nlcache.u` afterwards it leaves the inner cache's `u`/`fu` pair mutually consistent.

The scaled residual belongs to the iterate the step starts from, so it must not outlive that
step. Every reader calls `sync_inner_residual!` first, which re-evaluates at the current
iterate whenever the step deferred its own evaluation, and the next `initialize!`
reinitializes the cache in any case.
"""
function rescale_stale_W_rhs!(nlcache, nlsolver, integrator, nlstep_data)
    cache = nlsolver.cache
    # `W` is only reused on the plain path; otherwise the inner solver refreshes its own
    # Jacobian at every stage and there is nothing stale to correct.
    (cache.W === nothing || nlstep_data !== nothing) && return nothing
    W_γdt = cache.W_γdt
    iszero(W_γdt) && return nothing
    isdae = nlsolve_f(integrator) isa DAEFunction
    γdt = isdae ? nlsolver.α * cache.invγdt : nlsolver.γ * integrator.dt
    W_γdt ≈ γdt && return nothing
    rmul!(get_fu(nlcache), stale_W_scale(nlsolver.method, isdae, γdt, W_γdt))
    return nothing
end

"""
    stale_W_scale(method, isdae, γdt, W_γdt)

Factor applied to a Newton increment computed with a `W` assembled at `W_γdt` when the
stage needs `γdt` (Kennedy & Carpenter, "Diagonally Implicit Runge-Kutta Methods for
Ordinary Differential Equations. A Review", 2016, eq. 90).

For a DIRK stage of an ODE, `W = J - I/W_γdt` while the residual is scaled by the
*current* `1/γdt`, so on an eigenmode `λ` the stale iteration matrix `W(W_γdt)⁻¹ W(γdt)` is
`(λ - 1/γdt)/(λ - 1/W_γdt)`, running from `1` (stiff) to `1/r` (nonstiff) with
`r = γdt/W_γdt`. The factor `2/(1 + W_γdt/γdt) = 2r/(1 + r)` balances the two ends: for an
unchanged `J`, `r > 0` and real `λ ≤ 0`, a linear stage contracts by at most
`|r - 1|/(r + 1)`.

The DAE (`W_γdt` stores `cj = α/(γdt)`) and coefficient-multistep (effective step
`γdt/α`) conventions differ and keep `2/(1 + γdt/W_γdt)`.
"""
function stale_W_scale(method, isdae, γdt, W_γdt)
    return if isdae || method === COEFFICIENT_MULTISTEP
        2 / (1 + γdt / W_γdt)
    else
        2 / (1 + W_γdt / γdt)
    end
end

"""
    defers_residual(nlcache) -> Bool

Whether the inner cache can end a `step!` without evaluating the residual at the iterate that
step landed on.

A stage that converges in `m` Newton iterations needs the residual at the `m` points its steps
are taken *from*. `step!` evaluates it at the point each step lands *on*, so the last of the
`m` evaluations has no reader: nothing in this file looks at it, and the next stage's `reinit!`
overwrites it. Skipping it costs the stage one `f` call less than driving the solver naively.
"""
function defers_residual end

"""
    sync_inner_residual!(nlcache)

Bring the inner cache's residual forward to its current iterate when a `step!` left it behind.
A no-op unless an evaluation is actually outstanding, so it is cheap to call ahead of any read
of `get_fu`.
"""
function sync_inner_residual! end

# Shims: the `NonlinearSolveBase` API these forward to postdates this package's compat floor,
# and without it the inner solver evaluates on every step as it always has.
if isdefined(NonlinearSolveBase, :supports_deferred_residual)
    defers_residual(nlcache) = NonlinearSolveBase.supports_deferred_residual(nlcache)
    sync_inner_residual!(nlcache) = NonlinearSolveBase.refresh_residual!(nlcache)
else
    defers_residual(nlcache) = false
    sync_inner_residual!(nlcache) = nothing
end

"""
    step_inner!(nlcache, recompute_jacobian, defer_residual)

Advance the inner cache by one Newton iteration, asking it to skip the residual evaluation
that ends the step when `defer_residual` says [`sync_inner_residual!`](@ref) will supply it.

The keyword only goes where it is understood: an older `NonlinearSolveBase` has no such
keyword and would reject the call.
"""
function step_inner!(nlcache, recompute_jacobian, defer_residual)
    if defer_residual
        step!(nlcache; recompute_jacobian, evaluate_residual = false)
    else
        step!(nlcache; recompute_jacobian)
    end
    return nothing
end

"""
    inner_solve_failed(nlcache) -> Bool

Whether the inner `NonlinearSolve` cache has stopped for a reason other than reaching its
root. Stopping *successfully* is the normal path — the inner solve converged before the
integrator's own weighted test was satisfied — while every other terminal state (a collapsed
line search, an exhausted trust region, a stalled iteration) is a failure that must reach the
step controller the way `NLNewton` reports a failed linear solve. A stopped cache also makes
`step!` a no-op, so left unreported it would leave `ndz == 0` for the outer test to read as a
perfect solve.
"""
function inner_solve_failed(nlcache)
    return !NonlinearSolveBase.not_terminated(nlcache) &&
        !SciMLBase.successful_retcode(nlcache.retcode)
end

# Return a retry `reltol` when an iterative linear solve exited on happy breakdown
# (`Hbis <= btol = eps(T)^(3//4)`) with a usable residual reduction, or `zero(T)` for
# inconsistent systems, iteration/time limits, or stalled residuals.
function _krylov_workspace(lincache)
    hasproperty(lincache, :cacheval) || return nothing
    alg = lincache.alg
    cv = lincache.cacheval
    if alg isa LinearSolve.KrylovJL && nameof(alg.KrylovAlg) === :gmres!
        return cv
    elseif alg isa LinearSolve.DefaultLinearSolver &&
            alg.alg === LinearSolve.DefaultAlgorithmChoice.KrylovJL_GMRES &&
            hasproperty(cv, :KrylovJL_GMRES)
        return cv.KrylovJL_GMRES
    end
    return nothing
end

function _inner_nsolve(nlcache)
    return hasproperty(nlcache, :stats) && hasproperty(nlcache.stats, :nsolve) ?
        nlcache.stats.nsolve : -1
end

function _krylov_inconsistent(nlcache, nsolve_before::Int)::Bool
    nsolve_before >= 0 && _inner_nsolve(nlcache) <= nsolve_before && return false
    lincache = get_linear_cache(nlcache)
    lincache === nothing && return false
    cv = _krylov_workspace(lincache)
    cv === nothing && return false
    hasproperty(cv, :stats) || return false
    st = cv.stats
    return hasproperty(st, :inconsistent) && st.inconsistent
end

function _krylov_breakdown_tol(lincache, ::Type{T}) where {T}
    max_tol = _inner_lintol(T)
    floor_tol = min(16 * eps(T), max_tol)
    hasproperty(lincache, :cacheval) || return floor_tol
    cv = something(_krylov_workspace(lincache), lincache.cacheval)
    hasproperty(cv, :stats) || return floor_tol
    st = cv.stats
    hasproperty(st, :inconsistent) && st.inconsistent && return zero(T)
    hasproperty(st, :status) && (
        st.status == "maximum number of iterations exceeded" ||
            st.status == "time limit exceeded" ||
            st.status == "user-requested exit"
    ) && return zero(T)
    hasproperty(st, :residuals) || return floor_tol
    rs = st.residuals
    if length(rs) >= 2 && isfinite(rs[1]) && isfinite(rs[end]) && rs[1] > 0
        rel = rs[end] / rs[1]
        if rel < max_tol
            return max(floor_tol, min(2 * oftype(floor_tol, rel), max_tol))
        elseif rs[end] <= max_tol && rel <= 2 * eps(T)^(3 // 4)
            return max(floor_tol, 2 * oftype(floor_tol, rel))
        end
        return zero(T)
    end
    return floor_tol
end

function _retry_krylov_breakdown!(nlcache, defer_residual::Bool = defers_residual(nlcache))
    nlcache.retcode === ReturnCode.InternalLinearSolveFailed || return false
    lincache = get_linear_cache(nlcache)
    lincache === nothing && return false
    NonlinearSolveBase.needs_concrete_A(lincache.alg) && return false
    T = typeof(real(one(eltype(get_u(nlcache)))))
    retry_tol = _krylov_breakdown_tol(lincache, T)
    lincache.reltol < retry_tol || return false
    set_linear_reltol!(lincache, retry_tol)
    hasproperty(nlcache, :force_stop) && (nlcache.force_stop = false)
    hasproperty(nlcache, :retcode) && (nlcache.retcode = ReturnCode.Default)
    step_inner!(nlcache, false, defer_residual)
    return true
end

function _drain_nlsolve_jvp!(integrator, W)
    if SciMLBase.has_jvp(integrator.f) || SciMLBase.has_jvp(nlsolve_f(integrator))
        J = jvp_counter(W)
        if J !== nothing
            J.njvps = 0
            J.nbase_evals = 0
        end
    else
        drain_jvp_count!(integrator, unwrap_alg(integrator, true), W)
    end
    return nothing
end

struct _ScaledLinOp{T, S, A} <: AbstractSciMLOperator{T}
    s::S
    A::A
end
function _ScaledLinOp(s, A)
    return _ScaledLinOp{promote_type(typeof(s), eltype(A)), typeof(s), typeof(A)}(s, A)
end
Base.size(L::_ScaledLinOp) = size(L.A)
Base.size(L::_ScaledLinOp, d::Integer) = size(L.A, d)
Base.:*(L::_ScaledLinOp, x::AbstractVecOrMat) = L.s * (L.A * x)
function LinearAlgebra.mul!(y::AbstractArray, L::_ScaledLinOp, x::AbstractArray)
    mul!(y, L.A, x)
    lmul!(L.s, y)
    return y
end
function LinearAlgebra.mul!(
        y::AbstractArray, L::_ScaledLinOp, x::AbstractArray, α::Number, β::Number
    )
    if iszero(β)
        mul!(y, L.A, x)
        lmul!(α * L.s, y)
        return y
    end
    return mul!(y, L.A, x, α * L.s, β)
end
islinear(::_ScaledLinOp) = true
isconstant(::_ScaledLinOp) = true
isconvertible(::_ScaledLinOp) = false

function _nlstep_subtol_check(v, nlsolver, integrator, ustep, nlstep_data)::Bool
    perm = nlstep_data.u0perm
    uprev_sub = @view(integrator.uprev[perm])
    ustep_sub = @view(ustep[perm])
    abstol_sub = integrator.opts.abstol isa AbstractArray ?
        @view(integrator.opts.abstol[perm]) : integrator.opts.abstol
    reltol_sub = integrator.opts.reltol isa AbstractArray ?
        @view(integrator.opts.reltol[perm]) : integrator.opts.reltol
    internalnorm = Ref(integrator.opts.internalnorm)
    return all(
        @. isfinite(v) & (
            abs(
                calculate_residuals(
                    v, uprev_sub, ustep_sub, abstol_sub, reltol_sub,
                    internalnorm, integrator.t
                )
            ) <= nlsolver.κ
        )
    )
end

function _krylov_recovery_info(lincache)
    cv = _krylov_workspace(lincache)
    cv === nothing && return nothing
    alg = lincache.alg
    if alg isa LinearSolve.KrylovJL
        return (
            remake(alg; warm_start = LinearSolve.WarmStart.None, precs = nothing),
            cv, lincache.Pl, lincache.Pr,
        )
    end
    return (
        LinearSolve.KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None),
        cv, lincache.Pl, lincache.Pr,
    )
end

# `Krylov.gmres!` compares `|R[i,i]|` and `Hbis` against an unscaled `btol = eps(T)^(3//4)`,
# so a tiny `W` (large `γΔt` or cancellation) can trigger a spurious `inconsistent` exit
# before Krylov sees the rest of the spectrum. Verify the unchanged iterate by solving the
# pivot-scaled system `(inv(|R[1,1]|) * W) Δu = inv(|R[1,1]|) * b` and accepting only when
# that solve succeeds cleanly (non-inconsistent) with a componentwise negligible step.
function _krylov_step_within_tol(v, nlsolver, integrator, ustep, nlstep_data)::Bool
    all(isfinite, v) || return false
    if nlstep_data === nothing
        v_shaped = v isa Number || axes(v) == axes(ustep) ? v : _reshape(v, size(ustep))
        return all(residual_tolerance_mask(nlsolver, integrator, ustep, v_shaped, true))
    end
    return _nlstep_subtol_check(v, nlsolver, integrator, ustep, nlstep_data)
end

function _krylov_tiny_w_roundoff(
        nlsolver, integrator, ustep, γΔt, nlstep_data = nothing;
        allow_success::Bool = false
    )::Bool
    nlcache = nlsolver.cache.cache
    (allow_success || nlcache.retcode === ReturnCode.InternalLinearSolveFailed) ||
        return false
    lincache = get_linear_cache(nlcache)
    lincache === nothing && return false
    info = _krylov_recovery_info(lincache)
    info === nothing && return false
    alg, cv, Pl, Pr = info
    hasproperty(cv, :stats) && hasproperty(cv, :R) || return false
    st = cv.stats
    hasproperty(st, :inconsistent) && st.inconsistent || return false
    isempty(cv.R) && return false
    b = lincache.b
    b isa AbstractArray || return false
    Tb = typeof(real(one(eltype(b))))
    rmin = Tb(Inf)
    k = max(1, min(hasproperty(st, :niter) ? st.niter : 1, length(b)))
    for i in 1:k
        idx = (i * (i + 1)) ÷ 2
        idx <= length(cv.R) || break
        ri = Tb(abs(cv.R[idx]))
        if isfinite(ri) && ri > zero(Tb) && ri < rmin
            rmin = ri
        end
    end
    (isfinite(rmin) && rmin > zero(Tb)) || return false
    s = inv(rmin)
    (isfinite(s) && s > zero(Tb)) || return false
    fu = get_fu(nlcache)
    if nlstep_data === nothing
        all(residual_tolerance_mask(nlsolver, integrator, ustep, fu, γΔt)) || return false
    else
        _nlstep_subtol_check(fu, nlsolver, integrator, ustep, nlstep_data) || return false
    end
    b_scaled = s .* b
    all(isfinite, b_scaled) || return false
    lp = LinearProblem(_ScaledLinOp(s, lincache.A), b_scaled)
    rtol = lincache.reltol === nothing ? 16 * eps(Tb) : max(Tb(lincache.reltol), 16 * eps(Tb))
    linres = solve(
        lp, alg;
        Pl, Pr,
        reltol = rtol, abstol = zero(Tb),
        verbose = integrator.opts.verbose.linear_verbosity
    )
    _drain_nlsolve_jvp!(integrator, nlsolver.cache.W)
    SciMLBase.has_stats(integrator) && (integrator.stats.nsolve += 1)
    hasproperty(linres, :stats) && hasproperty(linres.stats, :inconsistent) &&
        linres.stats.inconsistent && return false
    if !SciMLBase.successful_retcode(linres)
        linres.retcode === ReturnCode.MaxIters || return false
        hasproperty(linres, :stats) && hasproperty(linres.stats, :niter) &&
            linres.stats.niter >= length(b) || return false
        (Pl === I || Pl isa IdentityOperator) &&
            (Pr === I || Pr isa IdentityOperator) || return false
        all(isfinite, linres.u) || return false
        r = if b isa StaticArray
            b - lincache.A * linres.u
        else
            r_buf = similar(b)
            mul!(r_buf, lincache.A, linres.u)
            r_buf .= b .- r_buf
        end
        _drain_nlsolve_jvp!(integrator, nlsolver.cache.W)
        all(isfinite, r) || return false
        rnorm = norm(r)
        bnorm = norm(b)
        (isfinite(rnorm) && isfinite(bnorm) && rnorm < bnorm) || return false
        err_bound = Tb(rnorm) / rmin
        isfinite(err_bound) || return false
        _krylov_step_within_tol(err_bound, nlsolver, integrator, ustep, nlstep_data) ||
            return false
    end
    _krylov_step_within_tol(linres.u, nlsolver, integrator, ustep, nlstep_data) ||
        return false
    return !allow_success ||
        _krylov_step_within_tol(lincache.u, nlsolver, integrator, ustep, nlstep_data)
end

"""
    stage_unsolved(nlcache, γΔt) -> Bool

Whether the residual still says the stage equation is unsolved. `γΔt · fu` carries the units
of the iterate `u` it corrects, so `‖γΔt·fu‖ / max(‖u‖, ‖u + γΔt·fu‖)` is the relative residual
of the stage equation — invariant to the problem's units, and independent of the inner solver's
own tolerances, which `build_nlsolver` deliberately zeroes. At the cancellation floor of that
subtraction there is nothing left to solve. A nonfinite residual is unsolved.
"""
function stage_unsolved(nlcache, γΔt)
    fu = get_fu(nlcache)
    u = get_u(nlcache)
    resid = abs(γΔt) * maxabs(fu)
    scale = max(maxabs_axpy(γΔt, u, fu), maxabs(u))
    return !(isfinite(resid) && resid <= roundoff_level(typeof(resid)) * scale)
end

# A step that moves the iterate by no more than a handful of ulps, and a residual that small
# relative to the terms it is the difference of, are both indistinguishable from zero in the
# arithmetic that produced them.
@inline roundoff_level(::Type{T}) where {T} = 8 * eps(real(one(T)))

maxabs(x::Number) = abs(x)
maxabs(x) = maximum(abs, x)

function maxabs_axpy(a, x, y)
    # `mapreduce` over two arrays allocates on the host, so it only serves GPU arrays
    ArrayInterface.fast_scalar_indexing(x) ||
        return mapreduce((xi, yi) -> abs(xi + a * yi), max, x, y)
    m = abs(a * zero(eltype(y)) + zero(eltype(x)))
    for (xi, yi) in zip(x, y)
        m = max(m, abs(xi + a * yi))
    end
    return m
end
maxabs_axpy(a, x::Number, y::Number) = abs(x + a * y)

@inline function component_at_roundoff(fu, γΔt, radius)
    resid = γΔt * fu
    return isfinite(resid) && abs(resid) <= radius
end

function residual_tolerance_mask(nlsolver, integrator, ustep, fu, γΔt)
    (; uprev, t, opts) = integrator
    internalnorm = Ref(opts.internalnorm)
    return @. abs(
        calculate_residuals(
            γΔt * fu, uprev, ustep, opts.abstol, opts.reltol, internalnorm, t
        )
    ) <= nlsolver.κ
end

"""
    residual_at_roundoff(nlsolver, integrator, ustep, γΔt) -> Bool

Whether each component of the stage residual, scaled as `γΔt · fu`, is finite and at the
roundoff level of the corresponding iterate component. A single norm would let a large
component hide an unsolved small one.
"""
function residual_at_roundoff(nlsolver, integrator, ustep, γΔt)
    nlcache = nlsolver.cache.cache
    z = get_u(nlcache)
    fu = get_fu(nlcache)
    ϵ = roundoff_level(eltype(z))
    all(@. component_at_roundoff(fu, γΔt, ϵ * abs(z))) || return false
    return all(residual_tolerance_mask(nlsolver, integrator, ustep, fu, γΔt))
end

# A DIRK increment may be small relative to the stage state used in the RHS. When the
# residual exceeds the stage's own roundoff scale, check whether it crosses zero within
# that scale along the direction of the Newton step already taken.
function stage_solved_at_roundoff(
        nlsolver::NLSolver{<:NonlinearSolveAlg, IIP}, integrator, ustep, γΔt
    ) where {IIP}
    (; cache, tmp, γ, α, method) = nlsolver
    (; f, p, dt) = integrator
    get_nlstep_data(f) === nothing || return false
    nlcache = cache.cache
    z = get_u(nlcache)
    fu = get_fu(nlcache)
    ϵ = roundoff_level(eltype(z))
    scale = method === DIRK ? inv(abs(γ)) : one(γ)
    radius = @. ϵ * max(abs(z), scale * abs(ustep))
    if method === DIRK &&
            all(@. isfinite(radius) & component_at_roundoff(fu, γΔt, radius)) &&
            all(residual_tolerance_mask(nlsolver, integrator, ustep, fu, γΔt))
        return true
    end
    eltype(z) <: AbstractFloat && eltype(fu) <: AbstractFloat || return false
    applicable(SciMLBase.get_du, nlcache) || return false
    δ = SciMLBase.get_du(nlcache)
    (δ === nothing || iszero(δ)) && return false
    all(@. isfinite(radius) & isfinite(δ) & (abs(δ) <= radius)) || return false
    all(isfinite, fu) || return false
    within_tol = residual_tolerance_mask(nlsolver, integrator, ustep, fu, γΔt)
    bracketed = @. component_at_roundoff(fu, γΔt, radius) & within_tol
    all(bracketed) && return true
    coupled_model = if length(z) > 1
        # Individual row sign crossings do not certify a common root of a coupled system;
        # require the actual residual change to match the current Jacobian model.
        hasfield(typeof(nlcache), :jac_cache) || return false
        applicable(NonlinearSolveBase.reused_jacobian, nlcache.jac_cache, z) || return false
        if cache.W !== nothing
            γdt_cur = method === DIRK ? γ * dt : γ * dt / α
            cache.W_γdt ≈ γdt_cur || return false
        end
        J = NonlinearSolveBase.reused_jacobian(nlcache.jac_cache, z)
        supported_lu = J isa Union{
            Matrix, StaticArray, LinearAlgebra.Diagonal,
            LinearAlgebra.Tridiagonal, LinearAlgebra.SymTridiagonal,
        } || J isa SparseMatrixCSC{<:Union{Float64, ComplexF64}, <:Union{Int32, Int64}}
        (supported_lu && ArrayInterface.fast_scalar_indexing(J)) || return false
        is_diag = J isa LinearAlgebra.Diagonal
        finite_J = if J isa AbstractSparseMatrix
            all(isfinite, nonzeros(J))
        elseif is_diag
            all(x -> isfinite(x) && !iszero(x), J.diag)
        elseif J isa LinearAlgebra.Tridiagonal
            all(isfinite, J.dl) && all(isfinite, J.d) && all(isfinite, J.du)
        elseif J isa LinearAlgebra.SymTridiagonal
            all(isfinite, J.dv) && all(isfinite, J.ev)
        else
            all(isfinite, J)
        end
        finite_J || return false
        F = is_diag ? J : LinearAlgebra.lu(J; check = false)
        (is_diag || LinearAlgebra.issuccess(F)) || return false
        (J, F, vec(radius))
    else
        nothing
    end
    (; tstep, invγdt) = cache
    function eval_probe(pt)
        fpt = try
            if IIP
                out = similar(fu)
                _compute_rhs!(
                    tmp, out, similar(cache.ustep), γ, α, tstep, similar(cache.k),
                    invγdt, method, p, dt, f, pt
                )
                out
            else
                first(_compute_rhs(tmp, γ, α, tstep, invγdt, method, p, dt, f, pt))
            end
        catch e
            e isa InterruptException && rethrow()
            return nothing
        end
        SciMLBase.has_stats(integrator) && (integrator.stats.nf += 1)
        return fpt
    end
    function linear_model_ok(model, pt, fpt, z0, f0)
        J, F, rv = model
        sv = vec(pt .- z0)
        df = vec(fpt .- f0)
        err_s = F \ (df .- J * sv)
        return all(
            @. isfinite(err_s) & (abs(err_s) <= 0.1 * ifelse(iszero(sv), rv, abs(sv)))
        )
    end
    z_cur = z
    fu_cur = fu
    δ_cur = δ
    if coupled_model !== nothing
        _, F, _ = coupled_model
        δ_newton = z isa AbstractVector ? (F \ vec(fu)) : reshape(F \ vec(fu), size(z))
        (all(isfinite, δ_newton) && all(@. abs(δ_newton) <= radius)) || return false
        z_step = @. oftype(z, z - δ_newton)
        if any(z_step .!= z)
            all(isfinite, z_step) || return false
            f_step = eval_probe(z_step)
            (f_step !== nothing && all(isfinite, f_step)) || return false
            linear_model_ok(coupled_model, z_step, f_step, z, fu) || return false
            δ_rem = z isa AbstractVector ? (F \ vec(f_step)) :
                reshape(F \ vec(f_step), size(z))
            all(isfinite, δ_rem) || return false
            bracketed = @. bracketed | iszero(f_step) | (signbit(fu) != signbit(f_step))
            z_cur = z_step
            fu_cur = f_step
            δ_cur = δ_rem
        else
            δ_cur = δ_newton
        end
    end
    moved = @. iszero(δ_cur)
    probe_sign = coupled_model !== nothing ? -one(eltype(radius)) : one(eltype(radius))
    for _ in 1:4
        all(moved) && break
        ratio = maximum(
            broadcast(
                (m, d, r) -> (m || iszero(d)) ? zero(r) : abs(d) / r, moved, δ_cur, radius
            )
        )
        isfinite(ratio) || return false
        ratio > zero(ratio) || break
        α_probe = max(oftype(ratio, 2), inv(ratio))
        isfinite(α_probe) || return all(bracketed)
        trial = @. ifelse(moved, z_cur, oftype(z_cur, z_cur + probe_sign * α_probe * δ_cur))
        all(isfinite, trial) || return false
        s = trial .- z_cur
        any(!iszero, s) || return false
        ftrial = eval_probe(trial)
        (ftrial !== nothing && all(isfinite, ftrial)) || return false
        if coupled_model !== nothing
            linear_model_ok(coupled_model, trial, ftrial, z_cur, fu_cur) || return false
        end
        bracketed = @. bracketed | iszero(ftrial) | (signbit(fu_cur) != signbit(ftrial))
        moved = @. moved | !iszero(s)
    end
    (all(bracketed) && all(moved)) || return false
    if coupled_model !== nothing
        idx = LinearIndices(z_cur)
        trial_orth = @. oftype(
            z_cur,
            z_cur + ifelse(isodd(idx), copysign(radius, δ), -copysign(radius, δ)),
        )
        all(isfinite, trial_orth) || return false
        f_orth = eval_probe(trial_orth)
        (f_orth !== nothing && all(isfinite, f_orth)) || return false
        linear_model_ok(coupled_model, trial_orth, f_orth, z_cur, fu_cur) || return false
    end
    return true
end

"""
    unmoved_iterate_unsolved(nlsolver, integrator, ustep, γΔt) -> Bool

Whether an iterate that the last `step!` did not move at all still has to be solved for. The
residual decides after an unclipped full Newton step (`NewtonDescent`, no `postcondition`, and
`defers_residual`) if it has the units of the state, and otherwise once the inner solver has
terminated. One that is still running has
decided nothing yet: its trial may have been rejected, and no residual bound can rule that out.

An applied Newton step alone is not enough. Its `W` may come from a point where `f` is so much
steeper that the increment is lost to rounding.
"""
function unmoved_iterate_unsolved(nlsolver, integrator, ustep, γΔt)
    cache = nlsolver.cache
    nlcache = cache.cache
    # A deferred residual also holds back the termination check.
    sync_inner_residual!(nlcache)
    # A mass matrix, a `precondition` or the residual form of a DAE scales each equation as the
    # user likes, and then a small residual does not mean that its component is solved.
    f = integrator.f
    state_units = cache.precondition === nothing && !(f isa DAEFunction) && f.mass_matrix === I
    full_newton = cache.postcondition === nothing && defers_residual(nlcache) &&
        hasproperty(nlcache.alg, :descent) &&
        nlcache.alg.descent isa NonlinearSolveBase.NewtonDescent
    if !(state_units && full_newton) && NonlinearSolveBase.not_terminated(nlcache)
        return true
    end
    state_units || return stage_unsolved(nlcache, γΔt)
    return !(
        residual_at_roundoff(nlsolver, integrator, ustep, γΔt) ||
            (full_newton && stage_solved_at_roundoff(nlsolver, integrator, ustep, γΔt))
    )
end

"""
    stalled_inner_step(nlsolver, integrator, ustep, ndisp, nz, fnorm_prev, γΔt) -> Bool

Whether the `step!` just taken produced no usable iterate: it moved the iterate by less than
floating-point roundoff *and* failed to reduce the residual, while the residual itself says the
stage equation is not yet solved.

An exactly unmoved iterate is left to [`unmoved_iterate_unsolved`](@ref).

The outer convergence test reads a small displacement as proximity to the root. That inference
is only sound for a step that solves the Newton system, where the displacement is `W⁻¹F` and so
vanishes only with the residual. A globalized inner solver whose line search collapses instead
returns a displacement orders of magnitude below roundoff with the residual bit-for-bit
unchanged: `ndz` is then tiny for a reason that has nothing to do with the distance to the root.

The residual has the last word. `γΔt · fu` carries the units of the iterate `u` it corrects, so
`‖γΔt·fu‖ / max(‖u‖, ‖u + γΔt·fu‖)` is the relative residual of the stage equation — invariant
to the problem's units, and independent of the inner solver's own tolerances, which
`build_nlsolver` deliberately zeroes. Only when it sits at the cancellation floor of that
subtraction is a motionless iterate genuine convergence rather than a stalled step.

`ndisp` and `nz` are `‖u - u_before‖_∞` and `‖u_before‖_∞`, and `fnorm_prev` is `‖fu‖_∞` as it
stood before the step.
"""
function stalled_inner_step(nlsolver, integrator, ustep, ndisp, nz, fnorm_prev, γΔt)
    ndisp > roundoff_level(typeof(ndisp)) * nz && return false
    iszero(ndisp) && return unmoved_iterate_unsolved(nlsolver, integrator, ustep, γΔt)
    nlcache = nlsolver.cache.cache
    return !residual_dropped(nlcache, fnorm_prev) && stage_unsolved(nlcache, γΔt)
end

function residual_dropped(nlcache, fnorm_prev)
    sync_inner_residual!(nlcache)
    return maxabs(get_fu(nlcache)) < fnorm_prev
end

# Scale that carries the inner residual into the units of `z`: the stage equation is
# `F(z) = 0` with `∂F/∂z = -W`, and `W` is assembled at this `γΔt` (see `initialize!`).
function residual_to_z_scale(nlsolver, isdae)
    (; α, cache, method) = nlsolver
    return (isdae || method === COEFFICIENT_MULTISTEP) ? inv(α * cache.invγdt) :
        inv(cache.invγdt)
end

function _update_nlsolvealg_W_oop!(nlcache, integrator, dtgamma, new_jac = true)
    if new_jac
        nlcache.J = calc_J(integrator, nlcache)
        nlcache.J_t = integrator.t
    end
    nlcache.W[] = nlcache.J - integrator.f.mass_matrix * inv(dtgamma)
    nlcache.W_γdt = dtgamma
    integrator.stats.nw += 1
    return nothing
end

## compute_step!

@muladd function compute_step!(nlsolver::NLSolver{<:NonlinearSolveAlg, false}, integrator)
    (; uprev, t, p, dt, opts) = integrator
    (; z, tmp, ztmp, γ, α, cache, method) = nlsolver
    (; tstep, invγdt) = cache

    ustep = if nlsolve_f(integrator) isa DAEFunction
        get_dae_uprev(integrator, uprev) .+ z
    else
        compute_ustep(tmp, γ, z, method)
    end

    nlcache = nlsolver.cache.cache
    if nlcache isa NonlinearSolveNoInitCache
        # A no-init cache can only run a complete inner solve.
        if integrator.f isa DAEFunction
            nlp_params = (
                tmp, α, tstep, invγdt, p, get_dae_uprev(integrator, uprev), integrator.f,
            )
        else
            nlp_params = (tmp, γ, α, tstep, invγdt, method, p, dt, integrator.f)
        end
        innersol = solve(
            NonlinearProblem(nlcache.prob.f, z, nlp_params), nlcache.alg;
            conditioning_kwargs(cache)...
        )
        if !SciMLBase.successful_retcode(innersol.retcode)
            innersol.retcode === ReturnCode.Singular &&
                OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
            return convert(eltype(z), Inf)
        end
        active_u = innersol.u
        cache.stalled = false
    else
        recompute_jacobian = nlsolver.iter == 1 && (cache.W === nothing || cache.new_W)
        if inner_solve_failed(nlcache)
            nlcache.retcode === ReturnCode.Singular &&
                OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
            return convert(eltype(z), Inf)
        end
        sync_inner_residual!(nlcache)
        cache.fnorm_prev = maxabs(get_fu(nlcache))
        γΔt = residual_to_z_scale(nlsolver, nlsolve_f(integrator) isa DAEFunction)
        nsolve_before = _inner_nsolve(nlcache)
        set_inner_linear_reltol!(nlcache, integrator, γΔt)
        step_inner!(nlcache, recompute_jacobian, defers_residual(nlcache))
        # `step!` can *land* in a terminal state as well as start in one. Checking only on
        # entry defers a failed step to the next call, which never comes: the iterate it
        # leaves behind is unmoved, so the outer displacement test accepts the stage first.
        # An inner solver can also give up *because* there is nothing left to correct — a
        # line search collapses on a stage that is already solved — so the residual, not the
        # retcode alone, has the say.
        failed = inner_solve_failed(nlcache)
        if failed && _retry_krylov_breakdown!(nlcache)
            failed = inner_solve_failed(nlcache)
        end
        if !failed && _krylov_inconsistent(nlcache, nsolve_before) &&
                !_krylov_tiny_w_roundoff(
                nlsolver, integrator, ustep, γΔt; allow_success = true
            )
            return convert(eltype(z), Inf)
        end
        if failed
            sync_inner_residual!(nlcache)
            if stage_unsolved(nlcache, γΔt) &&
                    !_krylov_tiny_w_roundoff(nlsolver, integrator, ustep, γΔt)
                nlcache.retcode === ReturnCode.Singular &&
                    OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
                return convert(eltype(z), Inf)
            end
        end
        active_u = get_u(nlcache)
        cache.stalled = stalled_inner_step(
            nlsolver, integrator, ustep, maxabs(z .- active_u), maxabs(z), cache.fnorm_prev, γΔt
        )
    end
    # `active_u` is the inner cache's own iterate and `step!` updates it in place, so storing
    # it here would leave `apply_step!` aliasing `nlsolver.z` to that buffer: from the next
    # iteration on, `z .- active_u` below is identically zero however far the inner solver
    # moved, and `_uninformative_step` reads that as "made no progress" until the stage runs
    # out of iterations.
    nlsolver.ztmp = copy(active_u)

    atmp = calculate_residuals(
        z .- active_u, uprev, ustep, opts.abstol, opts.reltol,
        opts.internalnorm, t
    )
    ndz = opts.internalnorm(atmp, t)
    # NDF and BDF are special because the truncation error is directly
    # proportional to the total displacement.
    if has_special_newton_error(integrator.alg)
        ndz *= error_constant(integrator, alg_order(integrator.alg))
    end
    return ndz
end

@muladd function compute_step!(nlsolver::NLSolver{<:NonlinearSolveAlg, true}, integrator)
    (; uprev, t, p, dt, opts) = integrator
    (; z, tmp, ztmp, γ, α, cache, method) = nlsolver
    (; tstep, invγdt, atmp, ustep) = cache

    nlstep_data = get_nlstep_data(integrator.f)
    nlcache = nlsolver.cache.cache
    innersol = nothing
    γΔt = nothing
    if nlcache isa NonlinearSolveNoInitCache
        # A no-init cache holds no iteration state, so it cannot be driven one `step!` at a
        # time: `solve!` runs the complete inner solve and its returned solution is the only
        # trustworthy record of it (`get_u` on the cache still reads the *initial* iterate,
        # and `.stats`/`get_fu` do not exist). Each outer iteration therefore costs one full
        # inner solve; an unsuccessful one is a genuine failure and reaches the step
        # controller the way `NLNewton` reports a failed linear solve. No stale-`W` rescale
        # either: the reused `W` only serves as the inner Newton's Jacobian (`WReuseJac`),
        # where staleness costs convergence rate, not the root the full solve lands on. A
        # complete solve leaves no half-taken step behind, so nothing for the residual to veto.
        innersol = solve!(nlcache)
        if !SciMLBase.successful_retcode(innersol.retcode)
            innersol.retcode === ReturnCode.Singular &&
                OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
            return convert(eltype(atmp), Inf)
        end
        cache.stalled = false
    else
        recompute_jacobian = nlsolver.iter == 1 && (cache.W === nothing || cache.new_W)
        if inner_solve_failed(nlcache)
            nlcache.retcode === ReturnCode.Singular &&
                OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
            return convert(eltype(atmp), Inf)
        end
        # Both must precede `rescale_stale_W_rhs!`, which rewrites `fu` in place: a deferred
        # evaluation settled after it would overwrite the rescaled residual, and the unscaled
        # residual is the one `step!` will produce again, so it is the like-for-like read.
        sync_inner_residual!(nlcache)
        cache.fnorm_prev = maxabs(get_fu(nlcache))
        γΔt = residual_to_z_scale(nlsolver, nlsolve_f(integrator) isa DAEFunction)
        rescale_stale_W_rhs!(nlcache, nlsolver, integrator, nlstep_data)
        nsolve_before = _inner_nsolve(nlcache)
        set_inner_linear_reltol!(nlcache, integrator, γΔt)
        # The `nlstep_data` branch below reads the residual on every iteration, so deferring
        # there would only move the same evaluation a few lines later.
        step_inner!(
            nlcache, recompute_jacobian, nlstep_data === nothing && defers_residual(nlcache)
        )
        # `step!` can *land* in a terminal state as well as start in one. Checking only on
        # entry defers a failed step to the next call, which never comes: the iterate it
        # leaves behind is unmoved, so the outer displacement test accepts the stage first.
        # An inner solver can also give up *because* there is nothing left to correct — a
        # line search collapses on a stage that is already solved — so the residual, not the
        # retcode alone, has the say.
        failed = inner_solve_failed(nlcache)
        if failed && _retry_krylov_breakdown!(
                nlcache, nlstep_data === nothing && defers_residual(nlcache)
            )
            failed = inner_solve_failed(nlcache)
        end
        _drain_nlsolve_jvp!(integrator, cache.W)
        if !failed && _krylov_inconsistent(nlcache, nsolve_before)
            ustep = if nlsolve_f(integrator) isa DAEFunction
                _uprev = get_dae_uprev(integrator, uprev)
                @.. broadcast = false ustep = _uprev + z
            else
                compute_ustep!(ustep, tmp, γ, z, method)
            end
            if !_krylov_tiny_w_roundoff(
                    nlsolver, integrator, ustep, γΔt, nlstep_data; allow_success = true
                )
                return convert(eltype(atmp), Inf)
            end
        end
        if failed
            sync_inner_residual!(nlcache)
            if stage_unsolved(nlcache, γΔt)
                ustep = if nlsolve_f(integrator) isa DAEFunction
                    _uprev = get_dae_uprev(integrator, uprev)
                    @.. broadcast = false ustep = _uprev + z
                else
                    compute_ustep!(ustep, tmp, γ, z, method)
                end
                if !_krylov_tiny_w_roundoff(nlsolver, integrator, ustep, γΔt, nlstep_data)
                    nlcache.retcode === ReturnCode.Singular &&
                        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
                    return convert(eltype(atmp), Inf)
                end
            end
        end
    end

    if nlstep_data !== nothing
        if nlcache isa NonlinearSolveNoInitCache
            # `f.nlstep_data !== nothing` selects `f.nlstep_data.nlprob`, which is `init`ed
            # with whatever inner algorithm was given, so a SimpleNonlinearSolve one lands
            # in a no-init cache here too. The solution `solve!` already returned is used
            # as-is instead of rebuilding one from `nlcache.retcode`/`nlcache.stats`/
            # `get_fu`, none of which exist on this cache.
            inner_solution = something(innersol)
            active_fu = inner_solution.resid
            nlstepsol = inner_solution
        else
            active_fu = get_fu(nlcache)
            # No `trace` is attached: this solution only feeds `nlprobmap` right below, and
            # polyalgorithm caches keep the trace on the active branch with no accessor for it.
            nlstepsol = SciMLBase.build_solution(
                nlcache.prob, nlcache.alg, get_u(nlcache), active_fu;
                nlcache.retcode, nlcache.stats
            )
        end
        nlstep_data.nlprobmap(ztmp, nlstepsol)
        ustep = compute_ustep!(ustep, tmp, γ, z, method)
        atmp_sub = @view(atmp[nlstep_data.u0perm])
        calculate_residuals!(
            atmp_sub, active_fu,
            @view(uprev[nlstep_data.u0perm]),
            @view(ustep[nlstep_data.u0perm]), opts.abstol,
            opts.reltol, opts.internalnorm, t
        )
        # Norm must be computed over the nlstep subset only.
        # The full-length `atmp` has zeros in non-`u0perm` slots (set in
        # `initialize!`), which would otherwise dilute the scalar norm
        # (e.g. `ODE_DEFAULT_NORM` divides by `length`), causing the Newton
        # convergence check to declare success ~sqrt(n_full/n_sub) early.
        ndz = opts.internalnorm(atmp_sub, t)
        # This branch already measures the residual rather than a displacement, so there is
        # no displacement to be misled by.
        cache.stalled = false
    else
        active_u = if nlcache isa NonlinearSolveNoInitCache
            something(innersol).u
        else
            get_u(nlcache)
        end
        @.. broadcast = false ztmp = active_u
        ustep = if nlsolve_f(integrator) isa DAEFunction
            _uprev = get_dae_uprev(integrator, uprev)
            @.. broadcast = false ustep = _uprev + z
        else
            compute_ustep!(ustep, tmp, γ, z, method)
        end
        @.. broadcast = false atmp = z - ztmp
        if !(nlcache isa NonlinearSolveNoInitCache)
            cache.stalled = stalled_inner_step(
                nlsolver, integrator, ustep, maxabs(atmp), maxabs(z),
                cache.fnorm_prev, something(γΔt)
            )
        end
        calculate_residuals!(
            atmp, atmp, uprev, ustep, opts.abstol, opts.reltol,
            opts.internalnorm, t
        )
        ndz = opts.internalnorm(atmp, t)
    end

    if has_special_newton_error(integrator.alg)
        ndz *= error_constant(integrator, alg_order(integrator.alg))
    end
    ndz
end

"""
    compute_step!(nlsolver::NLSolver{<:NLNewton}, integrator)

Compute next iterate of numerically stable modified Newton iteration
that is specialized for implicit methods.

Please check
https://github.com/SciML/DiffEqDevMaterials/blob/master/newton/output/main.pdf
for more details.

# References

M.E.Hoseaa and L.F.Shampine, "Analysis and implementation of TR-BDF2",
Applied Numerical Mathematics, Volume 20, Issues 1–2, February 1996, Pages
21-37.
[doi:10.1016/0168-9274(95)00115-8](https://doi.org/10.1016/0168-9274(95)00115-8).

Ernst Hairer and Gerhard Wanner, "Solving Ordinary Differential
Equations II, Springer Series in Computational Mathematics. ISBN
978-3-642-05221-7. Section IV.8.
[doi:10.1007/978-3-642-05221-7](https://doi.org/10.1007/978-3-642-05221-7).
"""
@muladd function compute_step!(nlsolver::NLSolver{<:NLNewton, false}, integrator, γW)
    (; uprev, t, p, dt, opts) = integrator
    (; z, tmp, ztmp, γ, α, cache, method) = nlsolver
    (; tstep, W, invγdt) = cache

    f = nlsolve_f(integrator)

    if f isa DAEFunction
        _uprev = get_dae_uprev(integrator, uprev)
        ztmp, ustep = _compute_rhs(tmp, α, tstep, invγdt, p, _uprev, f, z)
    else
        ztmp, ustep = _compute_rhs(tmp, γ, α, tstep, invγdt, method, p, dt, f, z)
    end

    if SciMLBase.has_stats(integrator)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end

    # update W
    if W isa Union{WOperator, StaticWOperator}
        update_coefficients!(W, ustep, p, tstep)
    elseif W isa AbstractSciMLOperator
        error(
            "Out-of-place NLNewton does not support non-concrete W of type $(typeof(W)). " *
                "Use the in-place form (define f!(du, u, p, t)) or supply a concrete jac_prototype."
        )
    end
    if !OrdinaryDiffEqDifferentiation.issuccess_W(W)
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        return convert(real(eltype(ztmp)), Inf)
    end
    dz = _restructure_state(ztmp, W \ _vec(ztmp))
    dz = relax(dz, nlsolver, integrator, f)
    if SciMLBase.has_stats(integrator)
        integrator.stats.nsolve += 1
    end

    atmp = calculate_residuals(
        dz, uprev, ustep, opts.abstol, opts.reltol,
        opts.internalnorm, t
    )
    ndz = opts.internalnorm(atmp, t)
    # NDF and BDF are special because the truncation error is directly
    # proportional to the total displacement.
    if has_special_newton_error(integrator.alg)
        ndz *= error_constant(integrator, alg_order(integrator.alg))
    end

    # compute next iterate
    nlsolver.ztmp = z .- dz

    ndz
end

@muladd function compute_step!(nlsolver::NLSolver{<:NLNewton, true}, integrator, γW)
    (; uprev, t, p, dt, opts) = integrator
    (; z, tmp, ztmp, γ, α, iter, cache, method) = nlsolver
    (; W_γdt, ustep, tstep, k, atmp, dz, W, new_W, invγdt, linsolve, weight) = cache

    f = nlsolve_f(integrator)
    isdae = f isa DAEFunction

    if SciMLBase.has_stats(integrator)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end

    if isdae
        _uprev = get_dae_uprev(integrator, uprev)
        b, ustep = _compute_rhs!(tmp, ztmp, ustep, α, tstep, k, invγdt, p, _uprev, f, z)
    else
        b, ustep = _compute_rhs!(
            tmp, ztmp, ustep, γ, α, tstep, k, invγdt, method, p, dt, f, z
        )
    end

    # update W
    if W isa Union{WOperator, StaticWOperator}
        update_coefficients!(W, ustep, p, tstep)
    elseif W isa AbstractSciMLOperator
        # logic for generic AbstractSciMLOperator does not yet support partial state updates, so provide full state
        update_coefficients!(W, ustep, p, tstep; gamma = γW, transform = true)
    end

    if integrator.opts.adaptive
        reltol = integrator.opts.reltol
    else
        reltol = eps(real(one(eltype(dz))))
    end

    if is_always_new(nlsolver) || (iter == 1 && new_W)
        linres = dolinsolve(
            integrator, linsolve; A = W, b = _vec(b), linu = _vec(dz),
            reltol
        )
    else
        linres = dolinsolve(
            integrator, linsolve; A = nothing, b = _vec(b), linu = _vec(dz),
            reltol
        )
    end

    if !SciMLBase.successful_retcode(linres.retcode) &&
            linres.retcode != SciMLBase.ReturnCode.Default
        linres.retcode === SciMLBase.ReturnCode.Singular &&
            OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        return convert(eltype(atmp), Inf)
    end

    if SciMLBase.has_stats(integrator)
        integrator.stats.nsolve += 1
    end

    # relaxed Newton
    # Diagonally Implicit Runge-Kutta Methods for Ordinary Differential
    # Equations. A Review, by Christopher A. Kennedy and Mark H. Carpenter
    # page 54.
    γdt = isdae ? α * invγdt : γ * dt

    !(W_γdt ≈ γdt) && (rmul!(dz, stale_W_scale(method, isdae, γdt, W_γdt)))
    relax!(dz, nlsolver, integrator, f)

    calculate_residuals!(
        atmp, dz, uprev, ustep, opts.abstol, opts.reltol,
        opts.internalnorm, t
    )
    ndz = opts.internalnorm(atmp, t)

    # NDF and BDF are special because the truncation error is directly
    # proportional to the total displacement.
    if has_special_newton_error(integrator.alg)
        ndz *= error_constant(integrator, alg_order(integrator.alg))
    end

    # compute next iterate
    @.. broadcast = false ztmp = z - dz

    ndz
end

function get_dae_uprev(integrator, uprev)
    # not all predictors are uprev, for other forms of predictors, defined in u₀
    return if isdefined(integrator.cache, :u₀)
        integrator.cache.u₀
    else
        uprev
    end
end

function _compute_rhs(tmp, α, tstep, invγdt, p, uprev, f::TF, z) where {TF <: DAEFunction}
    ustep = @.. uprev + z
    dustep = @. (tmp + α * z) * invγdt
    ztmp = f(dustep, ustep, p, tstep)
    return ztmp, ustep
end

function compute_ustep(tmp, γ, z, method)
    return if method === COEFFICIENT_MULTISTEP
        z
    else
        @. tmp + γ * z
    end
end

function compute_ustep!(ustep, tmp, γ, z, method)
    if method === COEFFICIENT_MULTISTEP
        ustep = z
    else
        @.. ustep = tmp + γ * z
    end
    return ustep
end

function _compute_rhs(tmp, γ, α, tstep, invγdt, method::MethodType, p, dt, f::F, z) where {F}
    mass_matrix = f.mass_matrix
    ustep = compute_ustep(tmp, γ, z, method)
    if method === COEFFICIENT_MULTISTEP
        # tmp = outertmp ./ hγ
        if mass_matrix === I
            ztmp = tmp .+ f(z, p, tstep) .- (α * invγdt) .* z
        else
            update_coefficients!(mass_matrix, z, p, tstep)
            ztmp = tmp .+ f(z, p, tstep) .- (mass_matrix * z) .* (α * invγdt)
        end
    else
        if mass_matrix === I
            ztmp = (dt * f(ustep, p, tstep) - z) * invγdt
        else
            update_coefficients!(mass_matrix, ustep, p, tstep)
            ztmp = (dt * f(ustep, p, tstep) - mass_matrix * z) * invγdt
        end
    end
    return ztmp, ustep
end

function _compute_rhs!(
        tmp, ztmp, ustep, α, tstep, k,
        invγdt, p, uprev, f::TF, z
    ) where {TF <: DAEFunction}
    @.. broadcast = false ztmp = (tmp + α * z) * invγdt
    @.. ustep = uprev + z
    f(k, ztmp, ustep, p, tstep)
    return _vec(k), ustep
end

function _compute_rhs!(
        tmp, ztmp, ustep, γ, α, tstep, k,
        invγdt, method::MethodType, p, dt, f, z
    )
    mass_matrix = f.mass_matrix
    ustep = compute_ustep!(ustep, tmp, γ, z, method)
    if method === COEFFICIENT_MULTISTEP
        f(k, z, p, tstep)
        if mass_matrix === I
            @.. broadcast = false ztmp = tmp + k - (α * invγdt) * z
        else
            update_coefficients!(mass_matrix, ustep, p, tstep)
            mul!(_vec(ztmp), mass_matrix, _vec(z))
            @.. broadcast = false ztmp = tmp + k - (α * invγdt) * ztmp
        end
    else
        f(k, ustep, p, tstep)
        if mass_matrix === I
            @.. ztmp = (dt * k - z) * invγdt
        else
            update_coefficients!(mass_matrix, ustep, p, tstep)
            mul!(_vec(ztmp), mass_matrix, _vec(z))
            @.. ztmp = (dt * k - ztmp) * invγdt
        end
    end
    return _vec(ztmp), ustep
end

function _compute_rhs!(
        tmp::Array, ztmp::Array, ustep::Array, α, tstep, k,
        invγdt, p, uprev, f::TF, z
    ) where {TF <: DAEFunction}
    @simd ivdep for i in eachindex(z)
        ztmp[i] = (tmp[i] + α * z[i]) * invγdt
    end
    @simd ivdep for i in eachindex(z)
        ustep[i] = uprev[i] + z[i]
    end
    f(k, ztmp, ustep, p, tstep)

    return _vec(k), ustep
end

function _compute_rhs!(
        tmp::Array, ztmp::Array, ustep::Array, γ, α, tstep, k,
        invγdt, method::MethodType, p, dt, f, z
    )
    mass_matrix = f.mass_matrix
    ustep = compute_ustep!(ustep, tmp, γ, z, method)
    if method === COEFFICIENT_MULTISTEP
        f(k, z, p, tstep)
        if mass_matrix === I
            @simd ivdep for i in eachindex(z)
                ztmp[i] = tmp[i] + k[i] - (α * invγdt) * z[i]
            end
        else
            update_coefficients!(mass_matrix, ustep, p, tstep)
            mul!(_vec(ztmp), mass_matrix, _vec(z))

            @simd ivdep for i in eachindex(z)
                ztmp[i] = tmp[i] + k[i] - (α * invγdt) * ztmp[i]
            end
        end
    else
        f(k, ustep, p, tstep)
        if mass_matrix === I
            @simd ivdep for i in eachindex(z)
                ztmp[i] = (dt * k[i] - z[i]) * invγdt
            end
        else
            update_coefficients!(mass_matrix, ustep, p, tstep)
            mul!(_vec(ztmp), mass_matrix, _vec(z))
            @simd ivdep for i in eachindex(z)
                ztmp[i] = (dt * k[i] - ztmp[i]) * invγdt
            end
        end
    end

    return _vec(ztmp), ustep
end

## relax!
function relax!(dz, nlsolver::AbstractNLSolver, integrator::DEIntegrator, f::TF) where {TF}
    return relax!(dz, nlsolver, integrator, f, relax(nlsolver))
end
function relax(dz, nlsolver::AbstractNLSolver, integrator::DEIntegrator, f::TF) where {TF}
    return relax(dz, nlsolver, integrator, f, relax(nlsolver))
end
function relax!(
        dz, nlsolver::AbstractNLSolver, integrator::DEIntegrator, f::TF,
        r::Nothing
    ) where {TF}
    return dz
end
function relax!(
        dz, nlsolver::AbstractNLSolver, integrator::DEIntegrator, f::TF,
        r::Number
    ) where {TF}
    if !iszero(r)
        rmul!(dz, 1 - r)
    end
    return dz
end

function relax!(
        dz, nlsolver::AbstractNLSolver, integrator::DEIntegrator, f::TF,
        linesearch
    ) where {TF}
    let dz = dz,
            integrator = integrator,
            nlsolver = nlsolver,
            f = f,
            linesearch = linesearch

        (; uprev, t, p, dt, opts, isdae) = integrator
        (; z, tmp, ztmp, γ, iter, α, cache, method) = nlsolver
        (; ustep, atmp, tstep, k, invγdt) = cache
        function resid(z)
            # recompute residual (rhs)
            if isdae
                _uprev = get_dae_uprev(integrator, uprev)
                b, ustep2 = _compute_rhs!(
                    tmp, ztmp, ustep, α, tstep, k, invγdt, p, _uprev, f::TF, z
                )
            else
                b, ustep2 = _compute_rhs!(
                    tmp, ztmp, ustep, γ, α, tstep, k, invγdt, method, p, dt, f, z
                )
            end
            calculate_residuals!(
                atmp, b, uprev, ustep2, opts.abstol, opts.reltol,
                opts.internalnorm, t
            )
            ndz = opts.internalnorm(atmp, t)
            return ndz
        end
        function ϕ(α)
            local z = @.. atmp = nlsolver.z - dz * α
            res = resid(z)
            return res
        end
        function dϕ(α)
            ϵ = sqrt(eps())
            return (ϕ(α + ϵ) - ϕ(α)) / ϵ
        end
        function ϕdϕ(α)
            ϵ = sqrt(eps())
            ϕ_1 = ϕ(α)
            ϕ_2 = ϕ(α + ϵ)
            ∂ϕ∂α = (ϕ_2 - ϕ_1) / ϵ
            return ϕ_1, ∂ϕ∂α
        end
        # A step within the relative precision of `z` leaves nothing to search.
        mapreduce(
            (dz, z) -> abs(dz) <= eps(one(abs(z))) * abs(z), &, dz, nlsolver.z; init = true
        ) && return dz
        α0 = one(eltype(ustep))
        ϕ0 = ϕ(zero(α0))
        # `W * dz` is the stage residual, so moving along the Newton step shrinks the residual
        # in proportion and the slope of its norm is `-ϕ0`. A finite difference cannot measure
        # it near the root, where the probe moves `z` by less than its rounding error.
        α, ϕα = linesearch(ϕ, dϕ, ϕdϕ, α0, ϕ0, -ϕ0)
        # Without a resolvable decrease, take the full step: a vanishing one would look converged.
        if ϕα < (1 - sqrt(eps(one(ϕ0)))) * ϕ0
            @.. dz = dz * α
        end
        return dz
    end
end

function relax(
        dz, nlsolver::AbstractNLSolver, integrator::DEIntegrator, f::TF,
        r::Number
    ) where {TF}
    if !iszero(r)
        dz = (1 - r) * dz
    end
    return dz
end

function relax(
        dz, nlsolver::AbstractNLSolver, integrator::DEIntegrator, f::TF,
        r::Nothing
    ) where {TF}
    return dz
end

function relax(
        dz, nlsolver::AbstractNLSolver, integrator::DEIntegrator, f::TF,
        linesearch
    ) where {TF}
    let dz = dz,
            integrator = integrator,
            nlsolver = nlsolver,
            f = f,
            linesearch = linesearch

        (; uprev, t, p, dt, opts) = integrator
        (; z, tmp, ztmp, γ, iter, cache, method) = nlsolver
        (; ustep, atmp, tstep, k, invγdt) = cache
        function resid(z)
            # recompute residual (rhs)
            if f isa DAEFunction
                _uprev = get_dae_uprev(integrator, uprev)
                ztmp, ustep2 = _compute_rhs(tmp, α, tstep, invγdt, p, dt, _uprev, f, z)
            else
                ztmp, ustep2 = _compute_rhs(tmp, γ, α, tstep, invγdt, method, p, f, z)
            end
            atmp = calculate_residuals(
                b, uprev, ustep2, opts.abstol, opts.reltol,
                opts.internalnorm, t
            )
            ndz = opts.internalnorm(atmp, t)
            return ndz
        end
        function ϕ(α)
            local z = @.. nlsolver.z - dz * α
            return resid(z)
        end
        function dϕ(α)
            ϵ = sqrt(eps())
            return (ϕ(α + ϵ) - ϕ(α)) / ϵ
        end
        function ϕdϕ(α)
            ϵ = sqrt(eps())
            ϕ_1 = ϕ(α)
            ϕ_2 = ϕ(α + ϵ)
            ∂ϕ∂α = (ϕ_2 - ϕ_1) / ϵ
            return ϕ_1, ∂ϕ∂α
        end
        α0 = one(eltype(dz))
        ϕ0, dϕ0 = ϕdϕ(zero(α0))
        α, _ = linesearch(ϕ, dϕ, ϕdϕ, α0, ϕ0, dϕ0)
        dz = dz * α
        return dz
    end
end

## resize!

function Base.resize!(nlcache::NLNewtonCache, ::AbstractNLSolver, integrator, i::Int)
    resize!(nlcache.ustep, i)
    resize!(nlcache.k, i)
    resize!(nlcache.atmp, i)
    resize!(nlcache.dz, i)
    resize!(nlcache.du1, i)

    resize_jac_config!(nlcache, integrator)
    resize!(nlcache.weight, i)

    # resize J and W (or rather create new ones of appropriate size and type)
    resize_J_W!(nlcache, integrator, i)

    return nothing
end

function Base.resize!(nlcache::NonlinearSolveCache, ::AbstractNLSolver, integrator, i::Int)
    nlcache.ustep === nothing || resize!(nlcache.ustep, i)
    nlcache.k === nothing || resize!(nlcache.k, i)
    nlcache.atmp === nothing || resize!(nlcache.atmp, i)
    nlcache.du1 === nothing || resize!(nlcache.du1, i)
    nlcache.weight === nothing || resize!(nlcache.weight, i)
    nlcache.dz === nothing || resize!(nlcache.dz, i)
    nlcache.jac_config === nothing || resize_jac_config!(nlcache, integrator)
    nlcache.W === nothing || nlcache.W isa Ref || resize_J_W!(nlcache, integrator, i)
    resize_conditioner!(nlcache.precondition, i)
    resize_conditioner!(nlcache.postcondition, i)
    # `initialize!` rebuilds the inner cache and estimator linear solver before use.
    nlcache.W_γdt = zero(nlcache.W_γdt)
    nlcache.new_W = true
    nlcache.J_t = zero(nlcache.J_t)
    nlcache.needs_rebuild = true
    return nothing
end
