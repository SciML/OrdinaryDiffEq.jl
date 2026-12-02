"""
    JVPCache{T} <: AbstractSciMLOperator{T}

JVPCache provides a JVP operator wrapper for performing the DifferentiationInterface pushforward operation.

### Constructor

```julia
JVPCache(f::SciMLBase.AbstractDiffEqFunction, du, u, p, t; autodiff)
```

JVPCache construction builds a DifferentiationInterface "prep" object using `prepare_pushforward`. The "prep" object is used
when applying the operator.

### Computing the JVP

Computing the JVP is done with the DifferentiationInterface function `pushforward!`, which takes advantage of the preparation done upon construction.

The linearization point only moves on `update_coefficients!`, so the prep is additionally
specialized to it via `prepare_pushforward_same_point` (see `sync_jvp_point!`). A
finite-difference backend then evaluates `f` at the point once and reuses it across every
product taken there, instead of re-evaluating it per product.

### Counting

`njvps` tallies the pushforwards applied and `nbase_evals` the RHS evaluations spent fixing
the linearization point, both since the count was last drained by `drain_jvp_count!`, which
turns them into the `stats.nf` they cost. The tally lives here, on the operator that
performs the products, because that is the only place that sees all of them: a Krylov solve
applies the operator more times than its reported iteration count (a warm start and the
initial residual each cost one), and one operator can be shared by several `W`s.
"""
@concrete mutable struct JVPCache{T} <: SciMLOperators.AbstractSciMLOperator{T}
    jvp_op
    f
    du
    u
    p
    t
    njvps::Int
    nbase_evals::Int
    stale_point::Bool
end

SciMLBase.isinplace(::JVPCache) = true
ArrayInterface.can_setindex(::JVPCache) = false
# A JVPCache is genuinely matrix-free: it only implements `mul!` (the DI pushforward), with
# no `convert(AbstractMatrix, ·)`. Report that honestly so a `WOperator` wrapping one is
# itself matrix-free and consumers (e.g. NonlinearSolve) route it to a matrix-free linear
# solver instead of trying to factorize it.
SciMLOperators.isconvertible(::JVPCache) = false
function ArrayInterface.restructure(y::JVPCache, x::JVPCache)
    @assert size(y) == size(x) "cannot restructure operators. ensure their sizes match."
    return x
end

function ConstructionBase.constructorof(::Type{<:JVPCache{T}}) where {T}
    return JVPCache{T}
end

Base.size(J::JVPCache) = (length(J.u), length(J.u))

function JVPCache(f::SciMLBase.AbstractDiffEqFunction, du, u, p, t; autodiff)
    jvp_op = prepare_jvp(f, du, u, p, t, autodiff)
    return JVPCache{eltype(du)}(jvp_op, f, du, u, p, t, 0, 0, true)
end

function (op::JVPCache)(Jv, v, u, p, t)
    update_coefficients!(op, u, p, t)
    return LinearAlgebra.mul!(Jv, op, v)
end

function LinearAlgebra.mul!(
        Jv::AbstractArray, J::JVPCache, v::AbstractArray
    )
    sync_jvp_point!(J)
    J.jvp_op(Jv, v, J.u, J.p, J.t)
    J.njvps += pushforwards_per_product(J.jvp_op)
    return Jv
end

"""
    sync_jvp_point!(J::JVPCache) -> nothing

Fix the operator's linearization point at `J.u`, `J.p`, `J.t`, so that a backend able to
reuse the base evaluation `f(u)` across products spends it once per point rather than once
per product.

Deferred to the first product after `update_coefficients!` rather than done there, so that a
point which is set but never applied costs nothing, and so that the two
`update_coefficients!` calls a `WOperator` makes when its `J` and its `jacvec` are the same
operator still fix the point once.
"""
function sync_jvp_point!(J::JVPCache)
    J.stale_point || return nothing
    J.jvp_op, n = set_jvp_point!(J.jvp_op, J.u, J.p, J.t)
    J.stale_point = false
    J.nbase_evals += n
    return nothing
end

"""
    rhs_evals_per_jvp(ad) -> Int

Right-hand-side evaluations one matrix-free Jacobian-vector product costs under autodiff
backend `ad`.

`stats.nf` counts calls to `f`, not cost-equivalent work. A dual-number JVP calls `f` once,
on a dual input that costs more per call but is still one call. A finite-difference JVP
evaluates only the perturbed point, its base evaluation having been paid once for the whole
linearization point and counted by `base_evals_per_jvp_point`. A centered `AutoFiniteDiff`
JVP does not use the base evaluation and evaluates both perturbed points, and
`AutoFiniteDifferences` is the one backend `DifferentiationInterface` gives no such reuse,
so both cost two evaluations.
"""
function rhs_evals_per_jvp(ad)
    ad = ad isa AutoSparse ? ADTypes.dense_ad(ad) : ad
    return ad isa ADTypes.AutoFiniteDifferences || is_central_finite_diff(ad) ? 2 : 1
end

"""
    base_evals_per_jvp_point(ad) -> Int

RHS evaluations `set_jvp_point!` costs under autodiff backend `ad`, paid once per
linearization point and amortized over every product taken at it.

`AutoFiniteDiff` is the only backend whose
`DifferentiationInterface.prepare_pushforward_same_point` evaluates `f`; for the rest it is
a no-op.
"""
function base_evals_per_jvp_point(ad)
    ad = ad isa AutoSparse ? ADTypes.dense_ad(ad) : ad
    return ad isa AutoFiniteDiff ? 1 : 0
end

"""
    drain_jvp_count!(integrator, alg, W) -> nothing

Add the Jacobian-vector products accumulated in `W`'s JVP operator to `integrator.stats.nf`
and reset the tally, so each product is counted once no matter how many `W`s share the
operator.

Nothing is counted when no `JVPCache` is involved: a `W` whose Jacobian is a concrete
matrix or a user-supplied `MatrixOperator` applies a stored matrix and evaluates `f` zero
times.
"""
function drain_jvp_count!(integrator, alg, W)
    J = jvp_counter(W)
    (J === nothing || !(integrator isa SciMLBase.DEIntegrator)) && return nothing
    n, nbase = J.njvps, J.nbase_evals
    J.njvps, J.nbase_evals = 0, 0
    (n == 0 && nbase == 0) && return nothing
    # A user-supplied `jvp` is applied directly, so no stencil multiplies its calls.
    per_product = J.jvp_op isa Union{DIPushforward, DAEPushforward, DAESplitPushforward} ?
        rhs_evals_per_jvp(alg_autodiff(alg)) : 1
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, per_product * n + nbase)
    return nothing
end

"""
    jvp_counter(W) -> JVPCache or nothing

The `JVPCache` whose products `W` applies, or `nothing` when `W` costs no RHS evaluations
per product. A `WOperator` uses its `jacvec` when it has one and its `J` otherwise, which
is what `LinearAlgebra.mul!` does with it.
"""
jvp_counter(J::JVPCache) = J
jvp_counter(W::WOperator) = jvp_counter(W.jacvec === nothing ? W.J : W.jacvec)
jvp_counter(::Any) = nothing

# helper functions

"""
    DIPushforward(f, du, backend, prep)

Callable `(Jv, v, u, p, t)` applying `DifferentiationInterface.pushforward!` with a prep
object, which `set_jvp_point!` respecializes to each linearization point. Held immutably
because a backend may answer `prepare_pushforward_same_point` with a prep of a different
type than the one it was handed.
"""
struct DIPushforward{F, DU, B, P}
    f::F
    du::DU
    backend::B
    prep::P
end

function (op::DIPushforward)(Jv, v, u, p, t)
    # `reshape` on an `Array` allocates a new array header, so it is only worth paying
    # when the solver hands us a different shape than the linearization point's.
    _Jv = size(Jv) == size(op.du) ? Jv : reshape(Jv, size(op.du))
    _v = size(v) == size(u) ? v : reshape(v, size(u))
    DI.pushforward!(
        op.f, op.du, (_Jv,), op.prep, op.backend, u,
        (_v,), DI.ConstantOrCache(p), DI.Constant(t)
    )
    return Jv
end

"""
    set_jvp_point!(jvp_op, u, p, t) -> (jvp_op, nf)

Fix `jvp_op`'s linearization point at `(u, p, t)`, returning the operator to apply from now
on and the RHS evaluations doing so cost.

A user-supplied `f.jvp` takes its point per product and has nothing to fix.
"""
set_jvp_point!(jvp_op, u, p, t) = (jvp_op, 0)

function set_jvp_point!(op::DIPushforward, u, p, t)
    prep = DI.prepare_pushforward_same_point(
        op.f, op.du, op.prep, op.backend, u, (u,),
        DI.ConstantOrCache(p), DI.Constant(t)
    )
    # `AutoFiniteDiff` reuses the prep it was handed, so the common path stays allocation-free.
    new_op = prep === op.prep ? op : DIPushforward(op.f, op.du, op.backend, prep)
    return new_op, base_evals_per_jvp_point(op.backend)
end

"""
    DAENewtonResidual(f)

`F(du + cj * (x - u0), x)` for a `DAEFunction` `F`, with `du_buf` the storage for the
shifted `du`. Its Jacobian in `x` at `x = u0` is the DAE Newton matrix
`∂F/∂u + cj * ∂F/∂(du)`, because the BDF stage sets `du` affinely in `u` with slope `cj`.
"""
struct DAENewtonResidual{F}
    f::F
end

function (r::DAENewtonResidual)(res, x, du_buf, du, u0, cj, p, t)
    @. du_buf = du + cj * (x - u0)
    r.f(res, du_buf, x, p, t)
    return nothing
end

"""
    DAEPushforward(residual, res, du, u0, cj, scale, du_buf, v_buf, backend, prep)

Callable `(Jv, v, u, p, t)` applying `scale` times the DAE Newton matrix
`∂F/∂u + cj * ∂F/∂(du)` to `v` as one pushforward of a `DAENewtonResidual`. The
linearization point `(du, u0)`, `cj` and `scale` are held in place and set by
`update_coefficients!(J, u, p, t; du)`, `set_dae_jvp_cj!` and `set_dae_jvp_scale!`; `u0` is a
copy of the point so that a backend perturbing `u` in place cannot move it. A `v` of
another array type than `u` is copied into `v_buf` first, as the prep is specific to `u`'s.
"""
struct DAEPushforward{F, R, U, C, B, P}
    residual::F
    res::R
    du::U
    u0::U
    cj::C
    scale::C
    du_buf::U
    v_buf::U
    backend::B
    prep::P
end

function dae_contexts(op::DAEPushforward, p, t)
    return (
        DI.Cache(op.du_buf), DI.Constant(op.du), DI.Constant(op.u0),
        DI.Constant(op.cj[]), DI.ConstantOrCache(p), DI.Constant(t),
    )
end

function dae_tangent(v_buf, v, u)
    _v = size(v) == size(u) ? v : reshape(v, size(u))
    return _v isa typeof(u) ? _v : copyto!(v_buf, v)
end

function (op::DAEPushforward)(Jv, v, u, p, t)
    _Jv = size(Jv) == size(op.res) ? Jv : reshape(Jv, size(op.res))
    _v = dae_tangent(op.v_buf, v, u)
    DI.pushforward!(
        op.residual, op.res, (_Jv,), op.prep, op.backend, u, (_v,),
        dae_contexts(op, p, t)...
    )
    isone(op.scale[]) || LinearAlgebra.rmul!(_Jv, op.scale[])
    return Jv
end

function set_jvp_point!(op::DAEPushforward, u, p, t)
    prep = DI.prepare_pushforward_same_point(
        op.residual, op.res, op.prep, op.backend, u, (u,), dae_contexts(op, p, t)...
    )
    new_op = prep === op.prep ? op :
        DAEPushforward(
            op.residual, op.res, op.du, op.u0, op.cj, op.scale, op.du_buf, op.v_buf,
            op.backend, prep
        )
    return new_op, base_evals_per_jvp_point(op.backend)
end

"""
    DAEResidualInU(f)
    DAEResidualInDu(f)

A `DAEFunction` `F(du, u)` as a function of `u` with `du` held fixed, and as a function of
`du` with `u` held fixed.
"""
struct DAEResidualInU{F}
    f::F
end

function (r::DAEResidualInU)(res, x, du, p, t)
    r.f(res, du, x, p, t)
    return nothing
end

struct DAEResidualInDu{F}
    f::F
end

function (r::DAEResidualInDu)(res, y, u, p, t)
    r.f(res, y, u, p, t)
    return nothing
end

"""
    DAESplitPushforward(
        residual_u, residual_du, res, du, u0, cj, scale, Jduv, v_buf, backend, prep_u, prep_du
    )

Finite-difference counterpart of `DAEPushforward`, applying
`scale * (∂F/∂u * v + cj * (∂F/∂(du) * v))` as two pushforwards, each of which steps only
its own argument. One difference of a `DAENewtonResidual` steps `du` by `cj` times a step
sized for `u`, so at a large `cj` it leaves the region where `F` is linear in `du` and the
product is wrong by orders of magnitude. Differencing in `du` separately sizes that step for
`du`.
"""
struct DAESplitPushforward{FU, FD, R, U, C, B, PU, PD}
    residual_u::FU
    residual_du::FD
    res::R
    du::U
    u0::U
    cj::C
    scale::C
    Jduv::U
    v_buf::U
    backend::B
    prep_u::PU
    prep_du::PD
end

dae_u_contexts(op::DAESplitPushforward, p, t) =
    (DI.Constant(op.du), DI.ConstantOrCache(p), DI.Constant(t))
dae_du_contexts(op::DAESplitPushforward, p, t) =
    (DI.Constant(op.u0), DI.ConstantOrCache(p), DI.Constant(t))

function (op::DAESplitPushforward)(Jv, v, u, p, t)
    _Jv = size(Jv) == size(op.res) ? Jv : reshape(Jv, size(op.res))
    _v = dae_tangent(op.v_buf, v, u)
    DI.pushforward!(
        op.residual_u, op.res, (_Jv,), op.prep_u, op.backend, u, (_v,),
        dae_u_contexts(op, p, t)...
    )
    DI.pushforward!(
        op.residual_du, op.res, (op.Jduv,), op.prep_du, op.backend, op.du, (_v,),
        dae_du_contexts(op, p, t)...
    )
    @. _Jv = op.scale[] * (_Jv + op.cj[] * op.Jduv)
    return Jv
end

function set_jvp_point!(op::DAESplitPushforward, u, p, t)
    prep_u = DI.prepare_pushforward_same_point(
        op.residual_u, op.res, op.prep_u, op.backend, u, (u,), dae_u_contexts(op, p, t)...
    )
    prep_du = DI.prepare_pushforward_same_point(
        op.residual_du, op.res, op.prep_du, op.backend, op.du, (u,),
        dae_du_contexts(op, p, t)...
    )
    new_op = prep_u === op.prep_u && prep_du === op.prep_du ? op :
        DAESplitPushforward(
            op.residual_u, op.residual_du, op.res, op.du, op.u0, op.cj, op.scale, op.Jduv,
            op.v_buf, op.backend, prep_u, prep_du
        )
    return new_op, 2 * base_evals_per_jvp_point(op.backend)
end

"""
    pushforwards_per_product(jvp_op) -> Int

Pushforwards `jvp_op` takes per Jacobian-vector product: two for a `DAESplitPushforward`,
one otherwise.
"""
pushforwards_per_product(::Any) = 1
pushforwards_per_product(::DAESplitPushforward) = 2

# Forward finite differences destabilize stiff DAEs such as Robertson's, so the finite-difference
# backend of a matrix-free DAE Newton matrix is restricted to the centered stencil.
is_central_finite_diff(ad) = ad isa AutoFiniteDiff && ad.fdtype isa Val{:central}

"""
    dae_jvp_cache(f::DAEFunction, u, p, t; autodiff) -> JVPCache

Matrix-free DAE Newton matrix `∂F/∂u + cj * ∂F/∂(du)`. A `DAEFunction` has no mass
matrix, so the ODE form `WOperator(mass_matrix, γ, J)` does not apply; this operator is
the whole `W`. An AD backend applies it as one pushforward of a `DAENewtonResidual`, which
is exact for any `cj`; a finite-difference backend, which must be centered
(`AutoFiniteDiff(fdtype = Val(:central))`), uses a `DAESplitPushforward`. Other
finite-difference backends throw an `ArgumentError`.
"""
function dae_jvp_cache(f::DAEFunction, u, p, t; autodiff)
    autodiff = autodiff isa AutoSparse ? ADTypes.dense_ad(autodiff) : autodiff
    @assert DI.check_inplace(autodiff) "AD backend $(autodiff) doesn't support in-place problems."
    is_central_finite_diff(autodiff) || !(autodiff isa Union{AutoFiniteDiff, ADTypes.AutoFiniteDifferences}) ||
        throw(
        ArgumentError(
            "A matrix-free Newton matrix for a DAE supports finite differences only with " *
                "`AutoFiniteDiff(fdtype = Val(:central))`; forward differences destabilize " *
                "stiff DAEs such as Robertson's. Use `AutoForwardDiff()` or a concrete " *
                "`linsolve`, or pass `autodiff = $(autodiff)` with a centered stencil."
        )
    )
    res = similar(u)
    cj = Ref(one(eltype(u)))
    scale = Ref(one(eltype(u)))
    op = if autodiff isa Union{AutoFiniteDiff, ADTypes.AutoFiniteDifferences}
        op = DAESplitPushforward(
            DAEResidualInU(f), DAEResidualInDu(f), res, zero(u), copy(u), cj, scale, similar(u),
            similar(u), autodiff, nothing, nothing
        )
        prep_u = DI.prepare_pushforward(
            op.residual_u, res, autodiff, u, (u,), dae_u_contexts(op, p, t)...
        )
        prep_du = DI.prepare_pushforward(
            op.residual_du, res, autodiff, op.du, (u,), dae_du_contexts(op, p, t)...
        )
        DAESplitPushforward(
            op.residual_u, op.residual_du, res, op.du, op.u0, cj, scale, op.Jduv, op.v_buf,
            autodiff, prep_u, prep_du
        )
    else
        residual = DAENewtonResidual(f)
        op = DAEPushforward(
            residual, res, zero(u), copy(u), cj, scale, similar(u), similar(u), autodiff, nothing
        )
        prep = DI.prepare_pushforward(
            residual, res, autodiff, u, (u,), dae_contexts(op, p, t)...
        )
        DAEPushforward(
            residual, res, op.du, op.u0, cj, scale, op.du_buf, op.v_buf, autodiff, prep
        )
    end
    return JVPCache{eltype(u)}(op, f, res, u, p, t, 0, 0, true)
end

function set_dae_point!(op::Union{DAEPushforward, DAESplitPushforward}, du, u)
    copyto!(op.du, du)
    copyto!(op.u0, u)
    return nothing
end

"""
    set_dae_jvp_cj!(J::JVPCache, cj)

Set the `du` coefficient `cj` of the DAE Newton matrix of `dae_jvp_cache`.
"""
function set_dae_jvp_cj!(J::JVPCache, cj)
    J.jvp_op.cj[] = cj
    J.stale_point = true
    return nothing
end

"""
    set_dae_jvp_scale!(J::JVPCache, scale)

Multiply every product of the DAE Newton matrix of `dae_jvp_cache` by `scale` until it is
set again. The linearization point is unchanged.
"""
function set_dae_jvp_scale!(J::JVPCache, scale)
    J.jvp_op.scale[] = scale
    return nothing
end

const DAEJVPCache = JVPCache{<:Any, <:Union{DAEPushforward, DAESplitPushforward}}

# `precs` is otherwise called lazily inside `solve!`, the way LinearSolve's Krylov backends do.
function refresh_precs!(linsolve)
    alg = linsolve.alg
    if linsolve.precsisfresh && hasproperty(alg, :precs) && !isnothing(alg.precs)
        linsolve.Pl, linsolve.Pr = alg.precs(linsolve.A, linsolve.p)
        linsolve.precsisfresh = false
    end
    return linsolve
end

function left_preconditioned_norm(alg, Pl, b, buf)
    isnothing(Pl) && return LinearAlgebra.norm(b)
    if alg isa LinearSolve.IterativeSolversJL
        LinearAlgebra.ldiv!(Pl, copyto!(buf, b))
    else
        LinearAlgebra.ldiv!(buf, Pl, b)
    end
    return LinearAlgebra.norm(buf)
end

function solve_linear_system!(linsolve, W::DAEJVPCache)
    refresh_precs!(linsolve)
    b = linsolve.b
    nb = left_preconditioned_norm(linsolve.alg, linsolve.Pl, b, _vec(W.jvp_op.v_buf))
    (iszero(nb) || !isfinite(nb)) && return solve!(linsolve)
    LinearAlgebra.rmul!(b, inv(nb))
    set_dae_jvp_scale!(W, inv(nb))
    try
        return solve!(linsolve)
    finally
        set_dae_jvp_scale!(W, one(nb))
        LinearAlgebra.rmul!(b, nb)
    end
end

function prepare_jvp(f::SciMLBase.AbstractDiffEqFunction, du, u, p, t, autodiff)
    SciMLBase.has_jvp(f) && return f.jvp
    autodiff = autodiff isa AutoSparse ? ADTypes.dense_ad(autodiff) : autodiff
    @assert DI.check_inplace(autodiff) "AD backend $(autodiff) doesn't support in-place problems."
    di_prep = DI.prepare_pushforward(
        f, du, autodiff, u, (u,), DI.ConstantOrCache(p), DI.Constant(t)
    )
    return DIPushforward(f, du, autodiff, di_prep)
end

"""
    update_coefficients!(J::JVPCache, u, p, t; du = nothing)

Move the linearization point to `u`. For a `dae_jvp_cache` operator, `du` is the `du` paired
with `u`, and the DAE Newton matrix is linearized at `(du, u)`.
"""
function SciMLOperators.update_coefficients!(J::JVPCache, u, p, t; du = nothing)
    du === nothing || set_dae_point!(J.jvp_op, du, u)
    J.u = u
    J.p = p
    J.t = t
    J.stale_point = true
    return J.t
end

function resize_JVPCache!(J::JVPCache, f, du, u, p, t, autodiff)
    J.jvp_op = prepare_jvp(f, du, u, p, t, autodiff)
    J.du = du
    return update_coefficients!(J, u, p, t)
end

function resize_JVPCache!(J::JVPCache, f, du, u, autodiff)
    J.jvp_op = prepare_jvp(f, du, u, J.p, J.t, autodiff)
    J.du = du
    return update_coefficients!(J, u, J.p, J.t)
end
