import OrdinaryDiffEqCore: BatchTime, batched_cache

"""
    batched_cache(alg::Rodas5P, state, linsolve)

Construct a batched Rodas5P cache for identity mass matrices. Each block
`W[:, :, i]` is `Jᵢ - I / (γ * dtᵢ)`.
The linear solver provides these calls.

  - `linsolve(Val(:init), W)` returns its workspace.
  - `linsolve(Val(:factor), workspace, W, active, failed)` factors active blocks.
  - `linsolve(Val(:solve), workspace, dest, W, rhs, active, failed)` applies the
    factors and writes zero to inactive or failed columns.

The factor and solve calls flag any unsuccessful active block in `failed`.
Factors are shared by all stages of a trial.
"""
function batched_cache(alg::Rodas5P, state, linsolve)
    (; u, t, f, p) = state
    f isa ODEFunction{true} && eltype(u) <: AbstractFloat ||
        throw(ArgumentError("Batched Rodas5P requires an in-place ODEFunction and floating-point states."))
    f.mass_matrix === I || throw(ArgumentError("Batched Rodas5P requires an identity mass matrix."))
    f.jac_prototype === nothing && f.sparsity === nothing &&
        (!hasproperty(f, :W_prototype) || f.W_prototype === nothing) ||
        throw(ArgumentError("Batched Rodas5P uses dense Jacobian blocks with its own buffers."))
    f.Wfact === nothing && f.Wfact_t === nothing ||
        throw(ArgumentError("Batched Rodas5P uses its batched linear solver to factor each block."))
    _get_stage_limiter(alg) === trivial_limiter! && _get_step_limiter(alg) === trivial_limiter! ||
        throw(ArgumentError("Batched Rodas5P requires the default stage and step limiters."))
    linsolve === nothing && throw(ArgumentError("Batched Rodas5P requires a batched linear solver."))
    alg.linsolve === nothing ||
        throw(ArgumentError("Set the batched linear solver on the batched integrator for Rodas5P."))
    alg.concrete_jac !== false ||
        throw(ArgumentError("Batched Rodas5P requires concrete Jacobian blocks."))

    time_type = eltype(t.values)
    tab = tabtype(alg)(eltype(u), time_type)
    n, cols = size(u)
    W = similar(u, promote_type(eltype(u), time_type), n, n, cols)
    diagonal = view(reshape(W, n * n, cols), 1:(n + 1):(n * n), :)
    du = similar(u)
    derivatives = prepare_column_derivatives(alg, f, p, u, t, du)
    return RosenbrockColumnCache(
        tab, [similar(u) for _ in axes(tab.A, 1)],
        du, similar(u), similar(u), similar(u), BatchTime(similar(t.values)),
        reshape(similar(t.values), 1, cols), W, diagonal, linsolve, linsolve(Val(:init), W),
        derivatives
    )
end

@inline function _rosenbrock_stage_time!(cache::RosenbrockColumnCache, integrator, t, dt, c)
    values = cache.stage_time.values
    (; active, failed, next_t) = integrator.controller_cache.lanes
    @. values = ifelse(
        active & !failed, ifelse(isone(c), next_t.values, muladd(c, dt.values, t.values)), t.values
    )
    return cache.stage_time
end

@inline function _rosenbrock_stage_rhs!(cache::RosenbrockColumnCache, dt, mass_matrix, stage)
    (; rhs, du, dT, inv_dt, ks) = cache
    (; C, d) = cache.tab
    d_stage = d[stage]
    dt_row = Base.broadcastable(dt)
    @. rhs = -muladd(dt_row * d_stage, dT, du)
    @inbounds for j in 1:(stage - 1)
        coefficient = -C[stage, j]
        iszero(coefficient) && continue
        k = ks[j]
        @. rhs = muladd(coefficient * inv_dt, k, rhs)
    end
    return nothing
end

@inline function _rosenbrock_solve_stage!(integrator, cache::RosenbrockColumnCache, stage)
    (; linsolve, lincache, ks, W, rhs) = cache
    (; active, failed) = integrator.controller_cache.lanes
    k = ks[stage]
    linsolve(Val(:solve), lincache, k, W, rhs, active, failed)
    integrator.stats.nsolve += 1
    return nothing
end

function _rosenbrock_prepare_trial!(integrator, cache::RosenbrockColumnCache, repeat_step)
    (; t, dt, uprev, f, p) = integrator
    (; active, failed) = integrator.controller_cache.lanes
    (; tab, du, dT, inv_dt, W, diagonal, linsolve, lincache, derivatives) = cache
    (; gamma) = tab

    dt_row = Base.broadcastable(dt)
    active_row = transpose(active)
    @. inv_dt = inv(ifelse(active_row, dt_row, one(gamma)))
    column_jacobian!(W, integrator, du, derivatives)
    @. diagonal -= inv_dt / gamma
    linsolve(Val(:factor), lincache, W, active, failed)
    integrator.stats.nw += 1

    f(du, uprev, p, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    column_tgradient!(dT, integrator, du, derivatives)
    _rosenbrock_stage_rhs!(cache, dt, I, 1)
    _rosenbrock_solve_stage!(integrator, cache, 1)
    return nothing
end

function _rosenbrock_residuals!(cache::RosenbrockColumnCache, integrator)
    (; uprev, u, opts, t) = integrator
    return broadcast!(
        calculate_residuals, cache.atmp, cache.du, uprev, u, opts.abstol, opts.reltol,
        Ref(opts.internalnorm), t
    )
end
