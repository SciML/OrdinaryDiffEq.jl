mutable struct BatchNLNewtonCache{
        uType, tType, rateType, uNoUnitsType, JType, WType, UF, JC, LS, VT, BV,
    } <: AbstractNLSolverCache
    ustep::uType
    tstep::tType
    k::rateType
    atmp::uNoUnitsType
    dz::uType
    J::JType
    W::WType
    new_W::Bool
    firststage::Bool
    firstcall::Bool
    W_γdt::tType
    du1::rateType
    uf::UF
    jac_config::JC
    linsolve::LS
    weight::uType
    invγdt::tType
    J_t::tType
    nl_active::BV
    nl_converged::BV
    nl_diverged::BV
    start_active::BV
    saved_failed::BV
    apply_step::BV
    ndz::VT
    ndzprev::VT
    θ::VT
    η::VT
    ηold::VT
    any_survived::Bool
end

mutable struct BatchNLSolver{algType, uType, γType, cType, αType, CType, κType} <:
    AbstractNLSolver{algType, true}
    z::uType
    tmp::uType
    ztmp::uType
    γ::γType
    c::cType
    α::αType
    alg::algType
    κ::κType
    method::MethodType
    iter::Int
    maxiters::Int
    cache::CType
end

isnewton(::BatchNLNewtonCache) = true
isnewton(nlsolver::BatchNLSolver) = isnewton(nlsolver.cache)
can_smooth_est(cache::BatchNLNewtonCache) = true
can_smooth_est(nlsolver::BatchNLSolver) = true
get_W(cache::BatchNLNewtonCache) = cache.W
get_W(nlsolver::BatchNLSolver) = nlsolver.cache.W
set_new_W!(cache::BatchNLNewtonCache, val::Bool)::Bool = (cache.new_W = val)
set_new_W!(nlsolver::BatchNLSolver, val::Bool)::Bool = set_new_W!(nlsolver.cache, val)
get_new_W!(cache::BatchNLNewtonCache)::Bool = cache.new_W
get_new_W!(nlsolver::BatchNLSolver)::Bool = get_new_W!(nlsolver.cache)
set_W_γdt!(cache::BatchNLNewtonCache, W_γdt) = (cache.W_γdt = W_γdt)
set_W_γdt!(nlsolver::BatchNLSolver, W_γdt) = set_W_γdt!(nlsolver.cache, W_γdt)
isfirststage(nlsolver::BatchNLSolver) = nlsolver.cache.firststage
isfirstcall(nlsolver::BatchNLSolver) = nlsolver.cache.firstcall
isJcurrent(nlsolver::BatchNLSolver, integrator) = integrator.t == nlsolver.cache.J_t
function markfirststage!(nlsolver::BatchNLSolver)
    nlsolver.cache.firststage = true
    return nothing
end
du_cache(cache::BatchNLNewtonCache) = (cache.k,)
du_cache(nlsolver::BatchNLSolver) = du_cache(nlsolver.cache)
nlsolvefail(nlsolver::BatchNLSolver) = !nlsolver.cache.any_survived

function build_nlsolver(
        alg, nlalg::NLNewton,
        u::BatchState, uprev::BatchState, p,
        t::BatchTime, dt::BatchTime,
        f::F, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits},
        γ, c, α,
        ::Val{true}, verbose
    ) where {F, uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    z = zero(u)
    tmp = zero(u)
    ztmp = zero(u)
    ustep = zero(u)
    dz = zero(u)
    k = zero(rate_prototype)
    atmp = similar(u, uEltypeNoUnits)
    fill!(atmp, false)
    weight = zero(u)

    nf = nlsolve_f(f, alg)
    if islinear(f) || SciMLBase.has_jac(f)
        du1 = rate_prototype
        uf = nothing
        jac_config = nothing
    else
        du1 = zero(rate_prototype)
        uf = build_uf(alg, nf, t, p, Val(true))
        jac_config = build_jac_config(alg, nf, uf, du1, uprev, u, ztmp, dz)
    end
    J, W = build_J_W(alg, u, uprev, p, t, dt, f, jac_config, uEltypeNoUnits, Val(true))

    linprob = LinearProblem(W, _vec(k), (nothing, u, p, t); u0 = _vec(dz))
    linsolver = default_krylov_warm_start(alg.linsolve)
    linsolve = init(
        linprob, wrapprecs(linsolver, W, weight);
        alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        assumptions = LinearSolve.OperatorAssumptions(true),
        verbose = verbose.linear_verbosity
    )

    T_err = real(promote_type(uEltypeNoUnits, eltype(t)))
    nl_active = fill!(similar(t.values, Bool), false)
    nl_converged = fill!(similar(t.values, Bool), false)
    nl_diverged = fill!(similar(t.values, Bool), false)
    start_active = fill!(similar(t.values, Bool), false)
    saved_failed = fill!(similar(t.values, Bool), false)
    apply_step = fill!(similar(t.values, Bool), false)
    ndz = fill!(similar(t.values, T_err), zero(T_err))
    ndzprev = fill!(similar(t.values, T_err), one(T_err))
    θ = fill!(similar(t.values, T_err), one(T_err))
    η = fill!(similar(t.values, T_err), one(T_err))
    ηold = fill!(similar(t.values, T_err), one(T_err))

    tstep = zero(t)
    invγdt = inv(t)
    W_γdt = zero(dt)
    J_t = zero(t)

    nlcache = BatchNLNewtonCache(
        ustep, tstep, k, atmp, dz, J, W, true, true, true, W_γdt,
        du1, uf, jac_config, linsolve, weight, invγdt, J_t,
        nl_active, nl_converged, nl_diverged, start_active, saved_failed, apply_step,
        ndz, ndzprev, θ, η, ηold, true
    )

    return BatchNLSolver(
        z, tmp, ztmp, tTypeNoUnits(γ), c, α, nlalg, nlalg.κ,
        DIRK, 0, nlalg.max_iter, nlcache
    )
end

function nlsolve!(
        nlsolver::BatchNLSolver, integrator::VectorTimeIntegrator, cache = nothing,
        repeat_step = false
    )
    (; uprev, u, t, p, dt, opts) = integrator
    (; z, tmp, ztmp, γ, α, method, maxiters, κ) = nlsolver
    nlcache = nlsolver.cache
    (;
        ustep, k, atmp, dz, W, linsolve, weight,
        nl_active, nl_converged, nl_diverged, start_active, saved_failed, apply_step,
        ndz, ndzprev, θ, η, ηold,
    ) = nlcache

    lanes = integrator.controller_cache.lanes
    active = lanes.active
    failed = lanes.failed

    nlcache.invγdt = inv(dt * γ)
    nlcache.tstep = t + nlsolver.c * dt
    tstep = nlcache.tstep
    invγdt = nlcache.invγdt

    calculate_residuals!(
        weight, fill!(weight, one(eltype(u))), uprev, u,
        opts.abstol, opts.reltol, opts.internalnorm, t
    )

    γW = method === DIRK ? γ * dt : γ * dt / α
    need_W = nlcache.firststage || nlcache.new_W || is_always_new(nlsolver)
    if need_W
        calc_W!(W, integrator, nlsolver, cache, γW, repeat_step, (true, true))
        nlcache.new_W = true
        nlcache.W_γdt = γW
        nlcache.J_t = t
    end
    new_W = nlcache.new_W

    @. start_active = active & !failed
    copyto!(nl_active, start_active)
    fill!(nl_converged, false)
    fill!(nl_diverged, false)
    if !any(nl_active)
        nlcache.any_survived = false
        nlcache.firststage = false
        nlcache.firstcall = false
        nlcache.new_W = false
        return nlsolver.z
    end

    T_err = eltype(ndz)
    eps_reltol = eps(real(eltype(opts.reltol)))
    e_one = eps_around_one(one(T_err))
    κ_err = T_err(κ)
    pow_exp = T_err(0.8)
    tol_first = T_err(1.0e-5)
    if new_W
        @. η = max(ηold, eps_reltol)^pow_exp
    else
        copyto!(η, ηold)
    end
    fill!(ndzprev, one(T_err))
    fill!(θ, one(T_err))

    f = nlsolve_f(integrator)
    check_div′ = check_div(nlsolver)
    Z_raw = parent(z)
    DZ_raw = parent(dz)

    for iter in 1:maxiters
        nlsolver.iter = iter
        if iter > 1 && is_always_new(nlsolver)
            @.. u = uprev + γ * z
            calc_W!(W, integrator, nlsolver, cache, γW, repeat_step, (true, true))
        end

        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        b_vec, ustep_cur = _compute_rhs!(
            tmp, ztmp, ustep, γ, α, tstep, k, invγdt, method, p, dt, f, z
        )

        # Temporarily mask converged/diverged lanes out of `failed` while solving
        # so BatchedLinearCache only touches active Newton lanes, then restore.
        copyto!(saved_failed, failed)
        @. failed = saved_failed | !nl_active

        A_arg = (is_always_new(nlsolver) || (iter == 1 && new_W)) ? W : nothing
        dolinsolve(integrator, linsolve; A = A_arg, b = b_vec, linu = _vec(dz))
        integrator.stats.nsolve += 1

        # Record any linear-solve failures on active Newton lanes, restore saved_failed
        @. nl_diverged = nl_diverged | (nl_active & failed)
        @. saved_failed = saved_failed | (nl_active & failed)
        @. nl_active = nl_active & !failed
        copyto!(failed, saved_failed)

        calculate_residuals!(
            atmp, dz, uprev, ustep_cur, opts.abstol, opts.reltol, opts.internalnorm, t
        )
        ndz_cur = opts.internalnorm(atmp, t)
        copyto!(ndz, parent(ndz_cur))

        @. nl_diverged = nl_diverged | (nl_active & !isfinite(ndz))
        @. nl_active = nl_active & isfinite(ndz)
        if iter > 1
            @. θ = ifelse(nl_active, ndz / ndzprev, θ)
            @. apply_step = nl_active & (abs(θ - one(T_err)) <= e_one) & (ndz <= one(T_err))
            @. nl_converged = nl_converged | apply_step
            @. nl_active = nl_active & !apply_step
            if check_div′
                @. apply_step = nl_active & ((abs(θ - one(T_err)) <= e_one) | (θ > 2))
                @. nl_diverged = nl_diverged | apply_step
                @. nl_active = nl_active & !apply_step
            end
        end

        copyto!(apply_step, nl_active)
        apply_mask = reshape(apply_step, 1, length(apply_step))
        @. Z_raw = ifelse(apply_mask, Z_raw - DZ_raw, Z_raw)
        if iter > 1
            @. η = ifelse(apply_step, θ / (one(T_err) - θ), η)
        end

        if iter == 1
            @. nl_converged = nl_converged | (
                apply_step & ((ndz < tol_first) | (!new_W & (η >= zero(T_err)) & (η * ndz < κ_err)))
            )
        else
            @. nl_converged = nl_converged | (apply_step & (η >= zero(T_err)) & (η * ndz < κ_err))
        end
        @. nl_active = nl_active & !nl_converged
        @. ndzprev = ifelse(apply_step, ndz, ndzprev)
        @. ηold = ifelse(apply_step, η, ηold)

        integrator.stats.nnonliniter += 1
        any(nl_active) || break
    end

    @. failed = failed | (start_active & !nl_converged)
    @. nl_diverged = start_active & nl_converged
    any_survived = any(nl_diverged)
    integrator.stats.nnonlinconvfail += count(start_active) - count(nl_diverged)

    nlcache.any_survived = any_survived
    nlcache.firststage = false
    nlcache.firstcall = false
    nlcache.new_W = false
    integrator.force_stepfail = !any_survived
    return nlsolver.z
end
