"""
    BatchedBlockMatrix{T, A <: AbstractArray{T, 3}} <: AbstractMatrix{T}

Block-diagonal matrix wrapping `(n, n, B)` dense Jacobian/W blocks for `B`
independent trajectories of state dimension `n`.
"""
struct BatchedBlockMatrix{T, A <: AbstractArray{T, 3}} <: AbstractMatrix{T}
    blocks::A
end

Base.parent(W::BatchedBlockMatrix) = W.blocks
function Base.size(W::BatchedBlockMatrix)
    n, m, B = size(W.blocks)
    return (n * B, m * B)
end
Base.similar(W::BatchedBlockMatrix) = BatchedBlockMatrix(similar(W.blocks))
Base.similar(W::BatchedBlockMatrix, ::Type{S}) where {S} = BatchedBlockMatrix(similar(W.blocks, S))
Base.copy(W::BatchedBlockMatrix) = BatchedBlockMatrix(copy(W.blocks))
Base.copyto!(dst::BatchedBlockMatrix, src::BatchedBlockMatrix) = (copyto!(dst.blocks, src.blocks); dst)
Base.fill!(W::BatchedBlockMatrix, v) = (fill!(W.blocks, v); W)

@inline function Base.getindex(W::BatchedBlockMatrix{T}, i::Int, j::Int) where {T}
    n = size(W.blocks, 1)
    bi, ri = fldmod1(i, n)
    bj, rj = fldmod1(j, n)
    return bi == bj ? W.blocks[ri, rj, bi] : zero(T)
end

@inline function Base.setindex!(W::BatchedBlockMatrix, v, i::Int, j::Int)
    n = size(W.blocks, 1)
    bi, ri = fldmod1(i, n)
    bj, rj = fldmod1(j, n)
    bi == bj && (W.blocks[ri, rj, bi] = v)
    return W
end

"""
    BatchedLUFactorization()

LinearSolve algorithm for `BatchedBlockMatrix` that runs per-column partial-pivoting
LU factorization and triangular solves, marking singular or nonfinite lanes in
the vector-time `failed` mask.
"""
struct BatchedLUFactorization <: SciMLBase.AbstractLinearAlgorithm end

LinearSolve.needs_concrete_A(::BatchedLUFactorization) = true

"""
    BatchedCustomLinearSolve(backend_linsolve)

LinearSolve wrapper for backend-provided vector-time factorization/solve callables
supporting `alg(Val(:init), W)`, `alg(Val(:factor), pivots, W, active, failed)`,
and `alg(Val(:solve), pivots, dest, W, rhs, active, failed)`.
"""
struct BatchedCustomLinearSolve{F} <: SciMLBase.AbstractLinearAlgorithm
    backend_linsolve::F
end

LinearSolve.needs_concrete_A(::BatchedCustomLinearSolve) = true

wrapprecs(::Nothing, ::BatchedBlockMatrix, weight) = BatchedLUFactorization()
wrapprecs(::BatchedLUFactorization, ::BatchedBlockMatrix, weight) = BatchedLUFactorization()
function wrapprecs(alg, W::BatchedBlockMatrix, weight)
    if !(alg isa SciMLBase.AbstractLinearAlgorithm) && applicable(alg, Val(:init), W.blocks)
        return BatchedCustomLinearSolve(alg)
    end
    return BatchedLUFactorization()
end

mutable struct BatchedLinearCache{AT, BT, UT, PT, FT, PVT, BKT}
    A::AT
    b::BT
    u::UT
    p::PT
    factors::FT
    pivots::PVT
    isfresh::Bool
    active::Union{Nothing, AbstractVector{Bool}}
    failed::Union{Nothing, AbstractVector{Bool}}
    backend::BKT
end

function SciMLBase.init(
        prob::SciMLBase.LinearProblem{<:Any, <:Any, <:BatchedBlockMatrix},
        alg::BatchedLUFactorization;
        kwargs...
    )
    W = prob.A
    n, _, B = size(W.blocks)
    factors = similar(W.blocks)
    pivots = similar(W.blocks, Int, n, B)
    u = prob.u0 === nothing ? similar(prob.b) : prob.u0
    return BatchedLinearCache(W, prob.b, u, prob.p, factors, pivots, true, nothing, nothing, nothing)
end

function SciMLBase.init(
        prob::SciMLBase.LinearProblem{<:Any, <:Any, <:BatchedBlockMatrix},
        alg::BatchedCustomLinearSolve;
        kwargs...
    )
    W = prob.A
    factors = similar(W.blocks)
    pivots = alg.backend_linsolve(Val(:init), W.blocks)
    u = prob.u0 === nothing ? similar(prob.b) : prob.u0
    return BatchedLinearCache(W, prob.b, u, prob.p, factors, pivots, true, nothing, nothing, alg.backend_linsolve)
end

function LinearSolve.reinit!(
        cache::BatchedLinearCache;
        A = cache.A, b = cache.b, u = cache.u, kwargs...
    )
    if A !== nothing && A !== cache.A
        cache.A = A
    end
    if A !== nothing
        cache.isfresh = true
    end
    b !== cache.b && (cache.b = b)
    u !== cache.u && (cache.u = u)
    return cache
end

set_linear_reltol!(linsolve::BatchedLinearCache, reltol; default_algorithm = false) = linsolve

function dolinsolve(
        integrator::VectorTimeIntegrator, linsolve::BatchedLinearCache;
        alg = unwrap_alg(integrator, true),
        A = nothing, linu = nothing, b = nothing,
        reltol = integrator.opts.reltol
    )
    (; active, failed) = integrator.controller_cache.lanes
    linsolve.active = active
    linsolve.failed = failed
    b !== nothing && (linsolve.b = b)
    linu !== nothing && (linsolve.u = linu)
    if !isnothing(A)
        (; u, p, t) = integrator
        du = hasproperty(integrator, :du) ? integrator.du : nothing
        linsolve.p = (du, u, p, t)
        LinearSolve.reinit!(linsolve; A)
    end
    return solve!(linsolve)
end

@inline function _batch_lu!(A, pivots)
    n = size(A, 1)
    @inbounds for k in 1:n
        pivot = k
        largest = abs(A[k, k])
        isfinite(largest) || return false
        for i in (k + 1):n
            magnitude = abs(A[i, k])
            isfinite(magnitude) || return false
            if magnitude > largest
                largest = magnitude
                pivot = i
            end
        end
        iszero(largest) && return false
        pivots[k] = pivot
        if pivot != k
            for j in 1:n
                A[k, j], A[pivot, j] = A[pivot, j], A[k, j]
            end
        end
        d = A[k, k]
        for i in (k + 1):n
            A[i, k] /= d
        end
        for j in (k + 1):n
            u = A[k, j]
            for i in (k + 1):n
                A[i, j] -= A[i, k] * u
            end
        end
    end
    @inbounds for j in 1:n, i in 1:j
        isfinite(A[i, j]) || return false
    end
    return true
end

@inline function _batch_ldiv!(x, factors, pivots, b)
    n = length(x)
    @inbounds begin
        for i in 1:n
            x[i] = b[i]
        end
        for k in 1:n
            pivot = pivots[k]
            x[k], x[pivot] = x[pivot], x[k]
        end
        for k in 1:n
            for i in (k + 1):n
                x[i] -= factors[i, k] * x[k]
            end
        end
        for k in n:-1:1
            x[k] /= factors[k, k]
            isfinite(x[k]) || return false
            for i in 1:(k - 1)
                x[i] -= factors[i, k] * x[k]
            end
        end
    end
    return true
end

_raw_batch_matrix(x::BatchVec, n, B) = parent(x)
_raw_batch_matrix(x::BatchState, n, B) = parent(x)
_raw_batch_matrix(x::AbstractMatrix, n, B) = x
_raw_batch_matrix(x::AbstractVector, n, B) = reshape(x, n, B)

function SciMLBase.solve!(cache::BatchedLinearCache; kwargs...)
    n, _, B = size(cache.A.blocks)
    active = cache.active
    failed = cache.failed
    U = _raw_batch_matrix(cache.u, n, B)
    Bmat = _raw_batch_matrix(cache.b, n, B)
    if cache.backend !== nothing
        act = active === nothing ? fill!(similar(cache.factors, Bool, B), true) : active
        fld = failed === nothing ? fill!(similar(cache.factors, Bool, B), false) : failed
        if cache.isfresh
            copyto!(cache.factors, cache.A.blocks)
            cache.backend(Val(:factor), cache.pivots, cache.factors, act, fld)
            cache.isfresh = false
        end
        cache.backend(Val(:solve), cache.pivots, U, cache.factors, Bmat, act, fld)
        return SciMLBase.build_linear_solution(
            BatchedCustomLinearSolve(cache.backend), cache.u, nothing, cache; retcode = SciMLBase.ReturnCode.Success
        )
    end
    if !(cache.factors isa Array)
        factors_h = Array(cache.factors)
        pivots_h = Array(cache.pivots)
        act_h = active === nothing ? nothing : Array(active)
        fld_h = failed === nothing ? nothing : Array(failed)
        if cache.isfresh
            copyto!(factors_h, Array(cache.A.blocks))
            @inbounds for col in 1:B
                if act_h === nothing || (act_h[col] && (fld_h === nothing || !fld_h[col]))
                    ok = _batch_lu!(view(factors_h, :, :, col), view(pivots_h, :, col))
                    if !ok && fld_h !== nothing
                        fld_h[col] = true
                    end
                end
            end
            copyto!(cache.factors, factors_h)
            copyto!(cache.pivots, pivots_h)
            cache.isfresh = false
        end
        U_h = Array(U)
        B_h = Array(Bmat)
        @inbounds for col in 1:B
            ucol = view(U_h, :, col)
            is_ok = act_h === nothing || (act_h[col] && (fld_h === nothing || !fld_h[col]))
            if is_ok
                ok = _batch_ldiv!(ucol, view(factors_h, :, :, col), view(pivots_h, :, col), view(B_h, :, col))
                if !ok
                    fld_h !== nothing && (fld_h[col] = true)
                    fill!(ucol, zero(eltype(ucol)))
                end
            else
                fill!(ucol, zero(eltype(ucol)))
            end
        end
        copyto!(U, U_h)
        fld_h !== nothing && copyto!(failed, fld_h)
        return SciMLBase.build_linear_solution(
            BatchedLUFactorization(), cache.u, nothing, cache; retcode = SciMLBase.ReturnCode.Success
        )
    end
    if cache.isfresh
        copyto!(cache.factors, cache.A.blocks)
        @inbounds for col in 1:B
            if active === nothing || (active[col] && (failed === nothing || !failed[col]))
                ok = _batch_lu!(view(cache.factors, :, :, col), view(cache.pivots, :, col))
                if !ok && failed !== nothing
                    failed[col] = true
                end
            end
        end
        cache.isfresh = false
    end
    @inbounds for col in 1:B
        ucol = view(U, :, col)
        is_ok = active === nothing || (active[col] && (failed === nothing || !failed[col]))
        if is_ok
            ok = _batch_ldiv!(ucol, view(cache.factors, :, :, col), view(cache.pivots, :, col), view(Bmat, :, col))
            if !ok
                failed !== nothing && (failed[col] = true)
                fill!(ucol, zero(eltype(ucol)))
            end
        else
            fill!(ucol, zero(eltype(ucol)))
        end
    end
    return SciMLBase.build_linear_solution(
        BatchedLUFactorization(), cache.u, nothing, cache; retcode = SciMLBase.ReturnCode.Success
    )
end

struct _DualSeedCtor{Tag, T, K, P}
    partials::P
end
@inline (c::_DualSeedCtor{Tag, T, K})(x) where {Tag, T, K} = Dual{Tag, T, K}(T(x), c.partials)

struct _Dual1Ctor{Tag, T}
    partial::T
end
@inline (c::_Dual1Ctor{Tag, T})(x) where {Tag, T} = Dual{Tag}(T(x), c.partial)

@inline _partial_at(d, k::Int) = @inbounds d.partials[k]

struct BatchForwardDiffJacConfigTyped{Tag, K, T, UD, DUD, S, ZP}
    u_dual::UD
    du_dual::DUD
    seeds::S
    zero_partials::ZP
end

struct BatchFiniteDiffJacConfig{M, V, S}
    u_pert::M
    du_base::M
    du_pert::M
    h_vec::V
    eps_type::S
end

function _batch_chunksize(ad, n::Int)
    if ad isa AutoForwardDiff
        C = typeof(ad).parameters[1]
        if C isa Integer && C > 0
            return min(n, Int(C))
        end
    end
    return min(n, 8)
end

function build_jac_config(
        alg, f::F1, uf::F2, du1::BatchState, uprev::BatchState,
        u::BatchState, tmp, du2
    ) where {F1, F2}
    haslinsolve = hasfield(typeof(alg), :linsolve)
    needs_jac = !SciMLBase.has_jac(f) && !SciMLBase.has_Wfact_t(f) && (
        (
            concrete_jac(alg) === nothing && (
                !haslinsolve || (
                    alg.linsolve === nothing ||
                        !(alg.linsolve isa SciMLBase.AbstractLinearAlgorithm) ||
                        LinearSolve.needs_concrete_A(alg.linsolve)
                )
            )
        ) || (concrete_jac(alg) !== nothing && concrete_jac(alg))
    )
    needs_jac || return (nothing, nothing)

    ad = ADTypes.dense_ad(alg_autodiff(alg))
    n, _ = size(u)
    T = promote_type(eltype(u), eltype(uf.t))
    if ad isa AutoFiniteDiff
        cfg = BatchFiniteDiffJacConfig(similar(u, T), similar(du1, T), similar(du1, T), similar(parent(u), T, size(u, 2)), T)
        return (cfg, cfg)
    end
    K = max(1, _batch_chunksize(ad, n))
    tag = typeof(ForwardDiff.Tag(OrdinaryDiffEqTag(), T))
    D = Dual{tag, T, K}
    u_dual = BatchState(similar(parent(u), D))
    du_dual = BatchState(similar(parent(du1), D))
    seeds = ntuple(K) do k
        Dual{tag}(zero(T), ntuple(j -> j == k ? one(T) : zero(T), Val(K))...).partials
    end
    zp = Dual{tag}(zero(T), ntuple(_ -> zero(T), Val(K))...).partials
    cfg = BatchForwardDiffJacConfigTyped{tag, K, T, typeof(u_dual), typeof(du_dual), typeof(seeds), typeof(zp)}(
        u_dual, du_dual, seeds, zp
    )
    return (cfg, cfg)
end

struct BatchForwardDiffGradConfig{Tag, T, TV, UD, DUD}
    t_dual_vec::TV
    u_dual::UD
    du_dual::DUD
end

struct BatchFiniteDiffGradConfig{TV, M}
    t_pert_vec::TV
    du_base::M
    du_pert::M
end

function build_grad_config(
        alg, f::F1, tf::F2, du1::BatchState, t::BatchTime
    ) where {F1, F2}
    SciMLBase.has_tgrad(f) && return (nothing, nothing)
    ad = ADTypes.dense_ad(alg_autodiff(alg))
    T = promote_type(eltype(du1), eltype(t))
    if ad isa AutoFiniteDiff
        cfg = BatchFiniteDiffGradConfig(similar(t.values, T), similar(du1, T), similar(du1, T))
        return (cfg, cfg)
    end
    tag = typeof(ForwardDiff.Tag(OrdinaryDiffEqTag(), T))
    D = Dual{tag, T, 1}
    t_dual_vec = similar(t.values, D)
    u_dual = BatchState(similar(parent(du1), D))
    du_dual = BatchState(similar(parent(du1), D))
    cfg = BatchForwardDiffGradConfig{tag, T, typeof(t_dual_vec), typeof(u_dual), typeof(du_dual)}(
        t_dual_vec, u_dual, du_dual
    )
    return (cfg, cfg)
end

function build_J_W(
        alg, u::BatchState, uprev::BatchState, p, t::BatchTime, dt::BatchTime,
        f::F, jac_config, ::Type{uEltypeNoUnits}, ::Val{true}
    ) where {uEltypeNoUnits, F}
    n, B = size(u)
    T = promote_type(uEltypeNoUnits, eltype(t))
    J = BatchedBlockMatrix(similar(parent(u), T, n, n, B))
    W = BatchedBlockMatrix(similar(parent(u), T, n, n, B))
    return J, W
end

_calc_J!(alg_member, integrator::VectorTimeIntegrator, J::BatchedBlockMatrix, cache, next_step) =
    calc_J!(J, integrator, cache, next_step)

function calc_J!(
        J::BatchedBlockMatrix, integrator::VectorTimeIntegrator, cache, next_step::Bool = false
    )
    (; dt, t, uprev, f, p, alg) = integrator
    if next_step
        t = t + dt
        uprev = integrator.u
    end
    if SciMLBase.has_jac(f)
        f.jac(J.blocks, parent(uprev), p, t)
    else
        (; uf, jac_config) = cache
        uf.f = nlsolve_f(f, alg)
        uf.t = t
        if !(p isa SciMLBase.NullParameters)
            uf.p = p
        end
        _batch_jacobian!(J.blocks, integrator, uf, uprev, jac_config[1])
    end
    integrator.stats.njacs += 1
    return nothing
end

function _batch_jacobian!(
        Jblocks, integrator::VectorTimeIntegrator, uf, uprev::BatchState,
        cfg::BatchForwardDiffJacConfigTyped{Tag, K, T}
    ) where {Tag, K, T}
    (; u_dual, du_dual, seeds, zero_partials) = cfg
    n, _ = size(uprev)
    U = parent(uprev)
    UD = parent(u_dual)
    DUD = parent(du_dual)
    offset = 0
    zero_ctor = _DualSeedCtor{Tag, T, K, typeof(zero_partials)}(zero_partials)
    while offset < n
        klen = min(K, n - offset)
        UD .= zero_ctor.(U)
        @views for k in 1:klen
            row = offset + k
            seed_ctor = _DualSeedCtor{Tag, T, K, typeof(seeds[k])}(seeds[k])
            UD[row, :] .= seed_ctor.(U[row, :])
        end
        uf(du_dual, u_dual)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        @views for k in 1:klen
            Jblocks[:, offset + k, :] .= _partial_at.(DUD, k)
        end
        offset += klen
    end
    return nothing
end

function _batch_jacobian!(
        Jblocks, integrator::VectorTimeIntegrator, uf, uprev::BatchState,
        cfg::BatchFiniteDiffJacConfig
    )
    (; u_pert, du_base, du_pert, h_vec) = cfg
    n, _ = size(uprev)
    U = parent(uprev)
    UP = parent(u_pert)
    DB = parent(du_base)
    DP = parent(du_pert)
    T = eltype(DB)
    sqrteps = sqrt(eps(real(one(T))))
    copyto!(UP, U)
    uf(du_base, u_pert)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    @views for j in 1:n
        @. h_vec = sqrteps * max(abs(U[j, :]), one(T))
        @. UP[j, :] = U[j, :] + h_vec
        uf(du_pert, u_pert)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        @. h_vec = UP[j, :] - U[j, :]
        @. h_vec = ifelse(iszero(h_vec), zero(T), inv(h_vec))
        h_row = reshape(h_vec, 1, length(h_vec))
        @. Jblocks[:, j, :] = (DP - DB) * h_row
        copyto!(UP[j, :], U[j, :])
    end
    return nothing
end

_calc_tderivative!(alg, integrator::VectorTimeIntegrator, cache, dtd1::BatchTime, repeat_step) =
    calc_tderivative!(integrator, cache, dtd1, repeat_step)

function calc_tderivative!(
        integrator::VectorTimeIntegrator, cache, dtd1::BatchTime, repeat_step
    )
    (; t, uprev, f, p) = integrator
    (; fsalfirst, dT, linsolve_tmp) = cache
    if !repeat_step
        if SciMLBase.has_tgrad(f)
            f.tgrad(dT, uprev, p, t)
        else
            _batch_tgrad!(dT, integrator, cache, cache.grad_config[1])
        end
    end
    @.. broadcast = false linsolve_tmp = fsalfirst + dtd1 * dT
    return nothing
end

function _batch_tgrad!(
        dT::BatchState, integrator::VectorTimeIntegrator, cache,
        cfg::BatchForwardDiffGradConfig{Tag, T}
    ) where {Tag, T}
    (; t, uprev, f, p) = integrator
    (; t_dual_vec, u_dual, du_dual) = cfg
    U = parent(uprev)
    UD = parent(u_dual)
    DUD = parent(du_dual)
    DT = parent(dT)
    t_dual_vec .= _Dual1Ctor{Tag, T}(one(T)).(t.values)
    UD .= _Dual1Ctor{Tag, T}(zero(T)).(U)
    f(du_dual, u_dual, p, BatchTime(t_dual_vec))
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    DT .= _partial_at.(DUD, 1)
    return nothing
end

function _batch_tgrad!(
        dT::BatchState, integrator::VectorTimeIntegrator, cache,
        cfg::BatchFiniteDiffGradConfig
    )
    (; t, uprev, f, p) = integrator
    (; t_pert_vec, du_base, du_pert) = cfg
    T = eltype(du_base)
    sqrteps = sqrt(eps(real(one(T))))
    DB = parent(du_base)
    DP = parent(du_pert)
    DT = parent(dT)
    f(du_base, uprev, p, t)
    @. t_pert_vec = t.values + sqrteps * max(abs(t.values), one(T))
    f(du_pert, uprev, p, BatchTime(t_pert_vec))
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 2)
    @. t_pert_vec = t_pert_vec - t.values
    @. t_pert_vec = ifelse(iszero(t_pert_vec), zero(T), inv(t_pert_vec))
    t_row = reshape(t_pert_vec, 1, length(t_pert_vec))
    @. DT = (DP - DB) * t_row
    return nothing
end

function jacobian2W!(
        W::BatchedBlockMatrix, mass_matrix, dtgamma::BatchTime, J::BatchedBlockMatrix
    )::Nothing
    mass_matrix isa UniformScaling ||
        throw(ArgumentError("Batched vector-time jacobian2W! requires UniformScaling mass_matrix."))
    copyto!(W.blocks, J.blocks)
    inv_dtgamma = inv(dtgamma).values
    n = size(W.blocks, 1)
    λ = -mass_matrix.λ
    @views for i in 1:n
        W.blocks[i, i, :] .+= λ .* inv_dtgamma
    end
    return nothing
end

_rosenbrock_jac_reuse_decision(integrator, cache, dtgamma::BatchTime) = (true, true)
_rosenbrock_jac_reuse_decision_alg(alg, integrator::VectorTimeIntegrator, cache, dtgamma::BatchTime) = (true, true)

_calc_W!(alg, integrator::VectorTimeIntegrator, W::BatchedBlockMatrix, nlsolver, cache, dtgamma::BatchTime, repeat_step, newJW) =
    calc_W!(W, integrator, nlsolver, cache, dtgamma, repeat_step, newJW)

function calc_W!(
        W::BatchedBlockMatrix, integrator::VectorTimeIntegrator,
        nlsolver::Union{Nothing, AbstractNLSolver}, cache,
        dtgamma::BatchTime, repeat_step, newJW = nothing
    )
    lcache = nlsolver === nothing ? cache : nlsolver.cache
    islin, isode = islinearfunction(integrator)
    J = lcache.J
    if islin
        J = isode ? integrator.f.f : integrator.f.f1.f
    else
        next_step = nlsolver !== nothing && is_always_new(nlsolver)
        calc_J!(J, integrator, lcache, next_step)
    end
    jacobian2W!(W, integrator.f.mass_matrix, dtgamma, J)
    if nlsolver !== nothing && isnewton(nlsolver)
        set_new_W!(nlsolver, true)
        set_W_γdt!(nlsolver, dtgamma)
    end
    integrator.stats.nw += 1
    return (true, true)
end
