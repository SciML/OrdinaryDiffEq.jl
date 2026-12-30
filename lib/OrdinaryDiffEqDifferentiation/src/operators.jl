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

`njvps` tallies the products applied and `nbase_evals` the RHS evaluations spent fixing the
linearization point, both since the count was last drained by `drain_jvp_count!`, which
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
    J.njvps += 1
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
    per_product = J.jvp_op isa Union{DIPushforward, DAEPushforward} ?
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
    DAEPushforward(residual, res, du, u0, cj, du_buf, v_buf, backend, prep)

Callable `(Jv, v, u, p, t)` applying the DAE Newton matrix `∂F/∂u + cj * ∂F/∂(du)` to `v`
as one pushforward of a `DAENewtonResidual`. The linearization point `(du, u0)` and `cj` are
held in place and set by `update_coefficients!(J, u, p, t; du)` and `set_dae_jvp_cj!`; `u0` is a
copy of the point so that a backend perturbing `u` in place cannot move it. A `v` of
another array type than `u` is copied into `v_buf` first, as the prep is specific to `u`'s.
"""
struct DAEPushforward{F, R, U, C, B, P}
    residual::F
    res::R
    du::U
    u0::U
    cj::C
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
    return Jv
end

function set_jvp_point!(op::DAEPushforward, u, p, t)
    prep = DI.prepare_pushforward_same_point(
        op.residual, op.res, op.prep, op.backend, u, (u,), dae_contexts(op, p, t)...
    )
    new_op = prep === op.prep ? op :
        DAEPushforward(
            op.residual, op.res, op.du, op.u0, op.cj, op.du_buf, op.v_buf, op.backend, prep
        )
    return new_op, base_evals_per_jvp_point(op.backend)
end

is_central_finite_diff(ad) = ad isa AutoFiniteDiff && ad.fdtype isa Val{:central}

"""
    dae_jvp_cache(f::DAEFunction, u, p, t; autodiff) -> JVPCache

Matrix-free DAE Newton matrix `∂F/∂u + cj * ∂F/∂(du)`. A `DAEFunction` has no mass
matrix, so the ODE form `WOperator(mass_matrix, γ, J)` does not apply; this operator is
the whole `W`, applied by an AD backend as one pushforward of a `DAENewtonResidual`, which
is exact for any `cj`. Finite-difference backends throw an `ArgumentError`: they step the
whole of `u` by one length set by its norm, so a large component makes the product wrong
and a wrong solution can be accepted. `cj` is zero until `set_dae_jvp_cj!` sets it.
"""
function dae_jvp_cache(f::DAEFunction, u, p, t; autodiff)
    autodiff = autodiff isa AutoSparse ? ADTypes.dense_ad(autodiff) : autodiff
    @assert DI.check_inplace(autodiff) "AD backend $(autodiff) doesn't support in-place problems."
    autodiff isa Union{AutoFiniteDiff, ADTypes.AutoFiniteDifferences} && throw(
        ArgumentError(
            "A matrix-free Newton matrix for a DAE does not support finite differences, " *
                "which can accept a wrong solution. Use `AutoForwardDiff()` with the " *
                "Krylov `linsolve`, or assemble the Jacobian with centered differences: " *
                "the default `linsolve` with " *
                "`autodiff = AutoFiniteDiff(fdtype = Val(:central))` (required for " *
                "complex states)."
        )
    )
    res = similar(u)
    cj = Ref(zero(eltype(u)))
    residual = DAENewtonResidual(f)
    op = DAEPushforward(
        residual, res, zero(u), copy(u), cj, similar(u), similar(u), autodiff, nothing
    )
    prep = DI.prepare_pushforward(
        residual, res, autodiff, u, (u,), dae_contexts(op, p, t)...
    )
    op = DAEPushforward(
        residual, res, op.du, op.u0, cj, op.du_buf, op.v_buf, autodiff, prep
    )
    return JVPCache{eltype(u)}(op, f, res, u, p, t, 0, 0, true)
end

function set_dae_point!(op::DAEPushforward, du, u)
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

const DAEJVPCache = JVPCache{<:Any, <:DAEPushforward}

# `_calc_W!` sets the coefficient `cj = α/(γ h)`, never zero, before the first linear solve.
has_dae_stage(W::DAEJVPCache) = !iszero(W.jvp_op.cj[])

# The matrix-free DAE `W` has no adjoint product, and a solver that LinearSolve hands no left
# preconditioner loses the row scaling and can report success with rows left unsolved.
function check_dae_linsolve(linsolve)
    supported = if linsolve isa LinearSolve.KrylovJL
        nameof(linsolve.KrylovAlg) in (:gmres!, :fgmres!, :bicgstab!, :cg!, :minres!)
    elseif linsolve isa LinearSolve.IterativeSolversJL
        # Its default `precs` is the identity, which leaves the rows unscaled. IDRS is not
        # listed, as it needs `W * x`.
        nameof(linsolve.generate_iterator) in
            (:gmres_iterable!, :bicgstabl_iterator!, :cg_iterator!) &&
            linsolve.precs !== LinearSolve.IterativeSolversJL().precs
    elseif linsolve isa LinearSolve.ConjugateGradientsJL
        # It refuses a right preconditioner, which the default `precs` returns.
        linsolve.precs !== nothing
    else
        !(linsolve isa Union{LinearSolve.SimpleGMRES, LinearSolve.KrylovKitJL})
    end
    supported && return nothing
    name = linsolve isa LinearSolve.KrylovJL ? "KrylovJL with $(linsolve.KrylovAlg)" :
        string(nameof(typeof(linsolve)))
    throw(
        ArgumentError(
            "$name is not supported for a matrix-free DAE Newton solve, which has no " *
                "adjoint products and relies on a row-scaling preconditioner. Use " *
                "`KrylovJL_GMRES()`, `KrylovJL_FGMRES()` or `KrylovJL_BICGSTAB()`, or a " *
                "factorization `linsolve` such as the default. An IterativeSolvers.jl " *
                "GMRES, BiCGSTAB(l) or CG also works with a `precs` that scales the rows of `F`."
        )
    )
end

"""
    DAERowPrecs(weight; ldiv = true)

The default `precs` of a matrix-free DAE Newton solve: `Pr` scales the columns by the error
weights, as on the ODE path, and `Pl` scales each row of the result to order one. A residual
norm sees the rows of `F` only at the scale of the largest, so without `Pl` a small row is
left unsolved while the solve reports convergence. The size of row `i` is estimated as the
larger `|(W (ξ ./ weight))ᵢ|` of two fixed `ξ` with `1 ≤ |ξⱼ| ≤ 2`, since a row can cancel
against one of them. The weights are divided by the smallest one, which keeps the products
clear of underflow. With `ldiv = false`, where Krylov.jl multiplies by the preconditioners,
they are the reciprocals.
"""
struct DAERowPrecs{V, W}
    weight::W
    colscale::V
    rowscale::V
    probes::NTuple{2, V}
    tangent::V
    product::V
    ldiv::Bool
end

function DAERowPrecs(weight; ldiv = true)
    # Irregular in `j`: a constant or linear probe is annihilated by difference stencils.
    probes = map((j -> cos(float(j)^2), j -> sin(float(j)^3))) do f
        ξ = map(j -> (c = f(j); c + copysign(one(c), c)), 1:length(weight))
        copyto!(similar(weight), ξ)
    end
    return DAERowPrecs(
        weight, similar(weight), similar(weight), probes, similar(weight), similar(weight), ldiv
    )
end

function (P::DAERowPrecs)(W, p)
    (; weight, colscale, rowscale, probes, tangent, product) = P
    T = real(eltype(rowscale))
    if has_dae_stage(W)
        colscale .= weight ./ minimum(real, weight)
        fill!(rowscale, zero(T))
        for probe in probes
            tangent .= probe ./ colscale
            LinearAlgebra.mul!(product, W, tangent)
            @. rowscale = max(abs(rowscale), abs(product))
        end
        # Both probes cancelled, or the row is zero: `floatmin` would drown the other rows.
        @. rowscale = ifelse(iszero(rowscale), one(T), rowscale)
        # An overflowed row must fail the solve: dividing by `Inf` would hide it.
        @. rowscale = ifelse(isfinite(rowscale), max(abs(rowscale), floatmin(T)), T(NaN))
        if !P.ldiv
            rowscale .= inv.(rowscale)
            colscale .= inv.(colscale)
        end
    else
        fill!(colscale, one(T))
        fill!(rowscale, one(T))
    end
    return Diagonal(rowscale), Diagonal(colscale)
end

"""
    DeferredPrecs(precs)

User `precs` of a matrix-free DAE Newton solve, not called until the operator is that of a
stage. LinearSolve calls `precs` when the cache is built, where an adaptive solve has no step
size yet and the matrix may be singular; that call gets identities. The preconditioners are
wrapped in `DeferredPreconditioner`, as the cache fixes their types when it is built.
"""
struct DeferredPrecs{P}
    precs::P
end

# `P` is untyped because its type is known only after the cache that stores this is built.
struct DeferredPreconditioner
    P::Any
end

function (D::DeferredPrecs)(W, p)
    Pl, Pr = has_dae_stage(W) ? D.precs(W, p) : (I, I)
    return DeferredPreconditioner(Pl), DeferredPreconditioner(Pr)
end

LinearAlgebra.ldiv!(D::DeferredPreconditioner, x) = LinearAlgebra.ldiv!(D.P, x)
LinearAlgebra.ldiv!(y, D::DeferredPreconditioner, x) = LinearAlgebra.ldiv!(y, D.P, x)
LinearAlgebra.mul!(y, D::DeferredPreconditioner, x) = LinearAlgebra.mul!(y, D.P, x)
LinearSolve._isidentity_struct(D::DeferredPreconditioner) = LinearSolve._isidentity_struct(D.P)

function wrapprecs(linsolver, W::DAEJVPCache, weight)
    hasproperty(linsolver, :precs) || return linsolver
    precs = if isnothing(linsolver.precs)
        ldiv = !(linsolver isa LinearSolve.KrylovJL) || get(linsolver.kwargs, :ldiv, true)
        DAERowPrecs(_vec(weight); ldiv)
    else
        DeferredPrecs(linsolver.precs)
    end
    # `remake` drops the positional arguments an `IterativeSolversJL` carries.
    return ConstructionBase.setproperties(linsolver, (; precs))
end

# The row scales follow the current iterate: two products per solve, where scales kept from an
# earlier step could hide a row that has shrunk against the others since.
function refresh_row_precs!(linsolve, ::DAEJVPCache)
    alg = linsolve.alg
    if hasproperty(alg, :precs) && alg.precs isa DAERowPrecs
        linsolve.precsisfresh = true
    end
    return nothing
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
    update_coefficients!(J::JVPCache, u, p, t; du = nothing, cj = nothing)

Move the linearization point to `u`. For a `dae_jvp_cache` operator, `du` is the `du` paired
with `u`, and the DAE Newton matrix is linearized at `(du, u)`; `cj` sets its `du`
coefficient as `set_dae_jvp_cj!` does.
"""
function SciMLOperators.update_coefficients!(
        J::JVPCache, u, p, t; du = nothing, cj = nothing
    )
    du === nothing || set_dae_point!(J.jvp_op, du, u)
    cj === nothing || set_dae_jvp_cj!(J, cj)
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
