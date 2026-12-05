import OrdinaryDiffEqCore: BatchTime, batched_cache

struct BatchedRodasCache{Tab, State, Time, Row, Blocks, Diagonal, Solver, SolverCache}
    tab::Tab
    ks::Vector{State}
    du::State
    dT::State
    rhs::State
    atmp::State
    stage_time::Time
    inv_dt::Row
    W::Blocks
    diagonal::Diagonal
    linsolve::Solver
    lincache::SolverCache
end

"""
    batched_cache(alg::Rodas5P, state, linsolve)

Construct a batched Rodas5P cache for identity mass matrices with analytic
Jacobians and time gradients. Each block `W[:, :, i]` is `Jᵢ - I / (γ * dtᵢ)`.
The linear solver provides these calls.

  - `linsolve(Val(:init), W)` returns its workspace.
  - `linsolve(Val(:factor), workspace, W, active, failed)` factors active blocks.
  - `linsolve(Val(:solve), workspace, dest, W, rhs, active, failed)` applies the
    factors and writes zero to inactive or failed columns.

The factor and solve calls flag any unsuccessful active block in `failed`.
Factors are shared by all stages of a trial.
"""
function batched_cache(alg::Rodas5P, state, linsolve)
    (; u, t, f) = state
    f isa ODEFunction{true} && eltype(u) <: AbstractFloat ||
        throw(ArgumentError("Batched Rodas5P requires an in-place ODEFunction and floating-point states."))
    f.mass_matrix === I || throw(ArgumentError("Batched Rodas5P requires an identity mass matrix."))
    SciMLBase.has_jac(f) && SciMLBase.has_tgrad(f) ||
        throw(ArgumentError("Batched Rodas5P requires analytic jac and tgrad callbacks."))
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
    return BatchedRodasCache(
        tab, [similar(u) for _ in axes(tab.A, 1)],
        similar(u), similar(u), similar(u), similar(u), BatchTime(similar(t.values)),
        reshape(similar(t.values), 1, cols), W, diagonal, linsolve, linsolve(Val(:init), W)
    )
end

@inline function _rosenbrock_stage_time!(cache::BatchedRodasCache, integrator, t, dt, c)
    values = cache.stage_time.values
    (; active, failed, next_t) = integrator.controller_cache.lanes
    @. values = ifelse(
        active & !failed, ifelse(isone(c), next_t.values, muladd(c, dt.values, t.values)), t.values
    )
    return cache.stage_time
end

@inline function _rosenbrock_stage_rhs!(cache::BatchedRodasCache, dt, mass_matrix, stage)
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

@inline function _rosenbrock_solve_stage!(integrator, cache::BatchedRodasCache, stage)
    (; linsolve, lincache, ks, W, rhs) = cache
    (; active, failed) = integrator.controller_cache.lanes
    k = ks[stage]
    linsolve(Val(:solve), lincache, k, W, rhs, active, failed)
    integrator.stats.nsolve += 1
    return nothing
end

function perform_step!(integrator::ODEIntegrator, cache::BatchedRodasCache)
    (; t, dt, uprev, u, f, p, opts) = integrator
    (; active, failed) = integrator.controller_cache.lanes
    (; tab, du, dT, inv_dt, ks, W, diagonal, linsolve, lincache) = cache
    (; gamma, btilde) = tab

    dt_row = Base.broadcastable(dt)
    active_row = transpose(active)
    @. inv_dt = inv(ifelse(active_row, dt_row, one(gamma)))
    fill!(W, zero(eltype(W)))
    f.jac(W, uprev, p, t)
    @. diagonal -= inv_dt / gamma
    integrator.stats.njacs += 1
    linsolve(Val(:factor), lincache, W, active, failed)
    integrator.stats.nw += 1

    f(du, uprev, p, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    fill!(dT, zero(eltype(dT)))
    f.tgrad(dT, uprev, p, t)
    _rosenbrock_stage_rhs!(cache, dt, I, 1)
    _rosenbrock_solve_stage!(integrator, cache, 1)
    _rosenbrock_stages!(integrator, cache, t, dt, I, opts.stage_limiter!)

    if opts.adaptive
        _weighted_sum!(du, nothing, btilde, ks)
        broadcast!(
            calculate_residuals, cache.atmp, du, uprev, u, opts.abstol, opts.reltol,
            Ref(opts.internalnorm), t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, opts.internalnorm(cache.atmp, t))
    end
    return nothing
end
