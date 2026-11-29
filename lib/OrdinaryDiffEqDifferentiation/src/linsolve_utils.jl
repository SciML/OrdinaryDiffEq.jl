"""
    issuccess_W(W) -> Bool

Return whether the factorized system matrix `W` is nonsingular / the factorization
succeeded. For a `Factorization` it forwards to `LinearAlgebra.issuccess`; for a
scalar `W` it checks `!iszero(W)`; otherwise it returns `true`.
"""
issuccess_W(W::LinearAlgebra.Factorization) = LinearAlgebra.issuccess(W)
issuccess_W(W::Number) = !iszero(W)
issuccess_W(::Any) = true

"""
    set_linear_reltol!(linsolve, reltol; default_algorithm = false) -> linsolve

Point the LinearSolve.jl cache `linsolve` at relative tolerance `reltol`.

`SciMLBase.solve!(::LinearCache, alg; kwargs...)` takes its tolerances from the cache and
drops any handed to it as keywords, so `solve!(linsolve; reltol)` sets nothing and an
iterative solve keeps running at LinearSolve's `sqrt(eps)` default however tight or loose
the integrator is. `LinearSolve.update_tolerances!` is the entry point that does take
effect.

Concrete factorization algorithms are left alone because they have no tolerance to set.
When `default_algorithm` is true, the cache may select an iterative algorithm whose
tolerance must be updated; factorization paths safely ignore it. A non-scalar `reltol`
(per-component tolerances) is left alone too — `LinearCache` holds a single scalar
tolerance and the iterative solvers compare against a scalar bound.
"""
function set_linear_reltol!(linsolve, reltol; default_algorithm = false)
    if reltol isa Number &&
            (default_algorithm || !LinearSolve.needs_concrete_A(linsolve.alg)) &&
            linsolve.reltol != reltol
        LinearSolve.update_tolerances!(linsolve; reltol)
    end
    return linsolve
end

"""
    ScaledResidualTolerance(b₁, work, reltol, recompute)

Absolute tolerance `reltol * ‖Pl \\ b₁‖` for an iterative solve, measured in the left
preconditioner `Pl` the solve will use. `work` is scratch of `b₁`'s size. The norm is taken
only once `Pl` is installed, since a `precs` callback may return a different `Pl` for the
system being solved, and is recomputed when `recompute` is true or the preconditioners were
refreshed for this solve; otherwise the cache keeps the tolerance of the earlier solve.
"""
struct ScaledResidualTolerance{B, W, T}
    b₁::B
    work::W
    reltol::T
    recompute::Bool
end

"""
    refresh_precs!(linsolve) -> Bool

Install the preconditioners `linsolve.alg.precs` returns for the cache's current `A` and `p`
if they are stale, as `solve!` would, and return whether it did. `solve!` then finds them
fresh, so a `precs` callback runs once per refresh and the tolerances of the solve can be
measured in the preconditioner it uses.
"""
function refresh_precs!(linsolve)
    (hasproperty(linsolve.alg, :precs) && !isnothing(linsolve.alg.precs)) || return false
    linsolve.precsisfresh || return false
    linsolve.Pl, linsolve.Pr = linsolve.alg.precs(linsolve.A, linsolve.p)
    linsolve.precsisfresh = false
    return true
end

set_linear_abstol!(linsolve, abstol::Number, refreshed) =
    LinearSolve.update_tolerances!(linsolve; abstol)
function set_linear_abstol!(linsolve, tol::ScaledResidualTolerance, refreshed)
    (tol.recompute || refreshed) || return nothing
    LinearAlgebra.ldiv!(tol.work, linsolve.Pl, tol.b₁)
    return LinearSolve.update_tolerances!(linsolve; abstol = tol.reltol * LinearAlgebra.norm(tol.work))
end

"""
    linear_residual!(integrator, linsolve, rlin, work) -> (; residual, bnorm, roundoff, rtol, zero_correction)

Leave the true residual `b - A u` of `linsolve` in `rlin` and return its norm `residual` in
the left preconditioner `Pl`, with `bnorm = ‖Pl \\ b‖`, the `roundoff = 100 eps (‖Pl \\ b‖ +
‖Pl \\ A u‖)` of forming it, the cache's relative tolerance `rtol`, and whether the solution
`u` is exactly zero (`zero_correction`). Only the current right-hand side and product enter:
the first residual of the step is an allowance for the Krylov stopping test
(`ScaledResidualTolerance`) and says nothing about whether this system was solved. `work` is
scratch of `b`'s size. Charges `stats.nf` for the product with `A`.

`A` is applied to `u / ‖u‖` and the product scaled by `‖u‖`, so a finite-difference `A`
perturbs by the same size as in the solve. A finite-difference `A` is linear only to about
`sqrt(eps)`, so `rtol` is floored at `cbrt(eps)` for it; an exact `A` keeps `reltol`.
"""
function linear_residual!(integrator, linsolve, rlin, work)
    (; A, b, u, Pl, reltol) = linsolve
    T = real(eltype(b))
    unorm = LinearAlgebra.norm(u)
    Auscaled = zero(T)
    if iszero(unorm)
        copyto!(rlin, b)
    else
        # `A` is linear, so apply it to the unit vector `u / ‖u‖`, as the solve does to its
        # basis vectors: a finite-difference step sized for a tiny `u` can round away.
        @. work = u / unorm
        LinearAlgebra.mul!(rlin, A, work)
        drain_jvp_count!(integrator, unwrap_alg(integrator, true), A)
        @. rlin = unorm * rlin
        LinearAlgebra.ldiv!(work, Pl, rlin)
        Auscaled = LinearAlgebra.norm(work)
        @. rlin = b - rlin
    end
    LinearAlgebra.ldiv!(work, Pl, rlin)
    residual = LinearAlgebra.norm(work)
    LinearAlgebra.ldiv!(work, Pl, b)
    bnorm = LinearAlgebra.norm(work)
    # Each norm is scaled before the sum, which would overflow for norms near `floatmax`.
    roundoff = 100 * eps(T) * bnorm + 100 * eps(T) * Auscaled
    rtol = uses_finite_differences(A) ? max(reltol, cbrt(eps(T))) : reltol
    return (; residual, bnorm, roundoff, rtol, zero_correction = iszero(unorm))
end

"""
    linear_residual_converged!(integrator, linsolve, rlin, work; evidence = false) -> Bool

Whether `linsolve.u` solves `linsolve.A * u = linsolve.b` to the cache's relative tolerance on
its true residual (see `linear_residual!`): `residual ≤ rtol * ‖Pl \\ b‖ + roundoff`, judged
against the current iterate only. `abstol` and the first residual are deliberately not part of
the bound: a Krylov solve may stop on them, but an allowance taken from another residual can
swallow the whole of this one. A solver can also report convergence on its recurrence residual
while the iterate is far from the solution: a badly scaled preconditioner can end it at
`u = 0` after one iteration. With `evidence = true` the tolerance is `sqrt(rtol)`, a guard
against gross failure that accepts an iterate that clearly reduced the residual.

Either way, nonfinite norms and bound terms are rejected, and for a nonzero `b` so are a zero `u` and a
relative bound `rtol * ‖Pl \\ b‖` below `floatmin`. A bound in the normal range resolves a
residual at it to full precision, and a residual that underflows to zero is then genuinely
below it; below `floatmin` the preconditioned norms are subnormal or flushed to zero (`Pl \\ b`
for a tiny `b` and a large `Pl`), and a zero residual against a zero bound measures nothing.
"""
function linear_residual_converged!(integrator, linsolve, rlin, work; evidence = false)
    (; residual, bnorm, roundoff, rtol, zero_correction) =
        linear_residual!(integrator, linsolve, rlin, work)
    tol = (evidence ? sqrt(rtol) : rtol) * bnorm
    # The terms, not their sum: a sum past `floatmax` is a bound no finite residual exceeds.
    (isfinite(residual) && isfinite(tol) && isfinite(roundoff)) || return false
    if !iszero(linsolve.b)
        (zero_correction || tol < floatmin(tol)) && return false
    end
    return residual <= tol + roundoff
end

"""
    uses_finite_differences(W) -> Bool

Whether the Jacobian-vector products of `W` are finite differences, which are linear only to
about `sqrt(eps)`.
"""
uses_finite_differences(W) = jvp_counter(W) isa JVPCache && jvp_counter(W).jvp_op isa DAESplitPushforward

"""
    dolinsolve(integrator, linsolve; alg = unwrap_alg(integrator, true), A = nothing, linu = nothing, b = nothing, reltol = …, abstol = nothing) -> linres

Solve the linear system with the LinearSolve.jl cache `linsolve`, optionally
resetting its matrix `A`, unknown `linu`, right-hand side `b`, and tolerances
`reltol` (see `set_linear_reltol!`) and `abstol` (left unchanged when `nothing`; set only
for an iterative solver; a `ScaledResidualTolerance` is evaluated once the preconditioners
the solve uses are installed). `alg` is the integrator's concrete member
algorithm; callers holding a cache that stores it (e.g. `cache.alg`) should
pass it so the call stays a static dispatch. Charges `stats.nf` for the
Jacobian-vector products the solve applied (see `drain_jvp_count!`) and
returns the LinearSolve result.
"""
function dolinsolve(
        integrator, linsolve;
        alg = integrator === nothing ? nothing : unwrap_alg(integrator, true),
        A = nothing, linu = nothing, b = nothing,
        reltol = integrator === nothing ? nothing : integrator.opts.reltol,
        abstol = nothing
    )
    b !== nothing && (linsolve.b = b)
    linu !== nothing && (linsolve.u = linu)
    return _dolinsolve(alg, integrator, linsolve, A, reltol, abstol)
end

function _dolinsolve(_alg, integrator, linsolve, A, reltol, abstol)
    if !isnothing(A)
        if integrator isa DEIntegrator
            (; u, p, t) = integrator
            du = hasproperty(integrator, :du) ? integrator.du : nothing
            linsolve.p = (du, u, p, t)
        end
        LinearSolve.reinit!(linsolve; A)
    end

    set_linear_reltol!(
        linsolve, reltol;
        default_algorithm = hasproperty(_alg, :linsolve) && isnothing(_alg.linsolve)
    )
    if abstol !== nothing && !LinearSolve.needs_concrete_A(linsolve.alg)
        set_linear_abstol!(linsolve, abstol, refresh_precs!(linsolve))
    end
    linres = solve!(linsolve)

    # TODO: this ignores the add of the `f` count for add_steps!
    drain_jvp_count!(integrator, _alg, linsolve.A)

    return linres
end

"""
    default_krylov_warm_start(linsolver) -> linsolver

Resolve a Krylov linear solver left at `LinearSolve.WarmStart.Auto` to the mode
appropriate for a Newton-based integrator, `LinearSolve.WarmStart.Hegedus`
(Hegedüs-scaled reuse of the previous solution — the recommended mode for the
sequence of correlated preconditioned solves inside a Newton iteration).

Only the `Auto` default is resolved: an explicit `WarmStart.None`/`Previous`/
`Hegedus` or a non-Krylov solver is returned unchanged. This is called on the
Newton nonlinear-solver path only; Rosenbrock/W-method integrators never call
it, so their `Auto` solver stays a cold start (warm starting is unsafe there —
no outer Newton iteration absorbs the within-tolerance stage-solve
perturbation).

Warm starting the Newton path is only sound because LinearSolve discards a
Hegedüs guess that cannot reduce the residual (SciML/LinearSolve.jl#1123). The
guess is a previous Newton increment, and those converge to round-off; without
that check the rescaling amplified last-ulp input differences by ~1e13
(SciML/OrdinaryDiffEq.jl#4034). The `[compat]` floor on LinearSolve is what
guarantees the check is present.
"""
function default_krylov_warm_start(linsolver)
    (
        linsolver isa LinearSolve.KrylovJL &&
            linsolver.warm_start === LinearSolve.WarmStart.Auto
    ) || return linsolver
    return SciMLBase.remake(linsolver; warm_start = LinearSolve.WarmStart.Hegedus)
end

"""
    wrapprecs(linsolver, W, weight) -> linsolver

Attach a diagonal (`weight`-based) left/right preconditioner to `linsolver` when it
supports `precs` and none was supplied, returning the reconfigured solver;
otherwise return `linsolver` unchanged.

For a matrix-free DAE `W` carrying a row matching (see `dae_row_matching`) and a Krylov
method that `supports_row_matching`, the left preconditioner also permutes and equilibrates
the residual rows onto the unknowns they are matched to.
"""
function wrapprecs(linsolver, W, weight)
    if hasproperty(linsolver, :precs) && isnothing(linsolver.precs)
        w = _vec(weight)
        matching = supports_row_matching(linsolver) ? dae_matching(W) : nothing
        Pl = matching === nothing ? LinearSolve.InvPreconditioner(Diagonal(w)) :
            RowMatchedWeights(w, matching.rowof, matching.rowmagnitude, similar(w))
        Pr = Diagonal(w)
        precs = Returns((Pl, Pr))
        return remake(linsolver; precs)
    else
        return linsolver
    end
end

Base.resize!(p::LinearSolve.LinearCache, i) = p

"""
    supports_row_matching(linsolver) -> Bool

Whether the default preconditioner of the matrix-free DAE Krylov solve `linsolver` is built
on a row matching (see `RowMatchedWeights`): a `KrylovJL` GMRES or FGMRES without `precs`
that applies its left preconditioner with `ldiv!`. BiCGStab's shadow residual is the
unpermuted right-hand side, which a row permutation can make orthogonal to the
preconditioned residual, so that it breaks down at its first iteration.
"""
supports_row_matching(linsolver) = linsolver isa LinearSolve.KrylovJL &&
    isnothing(linsolver.precs) && get(linsolver.kwargs, :ldiv, true) &&
    nameof(linsolver.KrylovAlg) in (:gmres!, :fgmres!)

"""
    RowMatchedWeights(weight, rowof, rowmagnitude, buffer)

Left preconditioner applying `x -> weight .* (x[rowof] ./ rowmagnitude)`: the residual row
`rowof[j]` is moved to position `j`, divided by that row's magnitude `rowmagnitude[j]` and
weighted as unknown `j`. Dividing before weighting keeps a row near `floatmin` finite. With `rowof` a row matching of the DAE Newton
matrix `W`, the permuted `W[rowof, :]` has a structurally nonzero diagonal, which for a DAE
whose residual rows are ordered independently of its unknowns turns a GMRES solve needing
about one iteration per unknown into one needing a handful. Equilibrating the rows keeps a
row scaled orders of magnitude below the others visible to the Krylov stopping test, which
is measured in this preconditioner.
"""
struct RowMatchedWeights{W, P, S}
    weight::W
    rowof::P
    rowmagnitude::S
    buffer::W
end

function LinearAlgebra.ldiv!(y::AbstractVector, P::RowMatchedWeights, x::AbstractVector)
    P.buffer .= view(x, P.rowof)
    y .= P.weight .* (P.buffer ./ P.rowmagnitude)
    return y
end
LinearAlgebra.ldiv!(P::RowMatchedWeights, x::AbstractVector) = LinearAlgebra.ldiv!(x, P, x)

"""
    dae_row_matching(f::DAEFunction, alg, u, p, t) -> (; rowof, rowmagnitude) or nothing

A row matching `rowof` of the DAE Newton matrix `W = ∂F/∂u + cj * ∂F/∂(du)`: `rowof[j]` is
the residual row matched to unknown `j`, and `W[rowof[j], j]` is structurally nonzero.
Entries of `∂F/∂(du)` are matched first, since `cj * ∂F/∂(du)` dominates `W` at the step
sizes a stiff solve takes, and a diagonal entry is preferred to any other, so a DAE whose
rows are already ordered like its unknowns matches to the identity. `rowmagnitude[j]` is
the largest magnitude in row `rowof[j]` of `∂F/∂u` and `∂F/∂(du)` at `u`, `du = 0` (1 for
a row that is zero or not finite there), so that `RowMatchedWeights` judges
every residual row in the same units whatever scale the residual is written in.

The pattern of `W` is `f.sparsity` (which defaults to `f.jac_prototype`) or, failing that,
the one traced by the sparsity detector of an `AutoSparse` `alg_autodiff(alg)`. Automatic
row matching requires a `SparseMatrixCSC` sparsity pattern from the DAE function or the
sparsity detector. Returns `nothing`, and the caller keeps the rows in place, when no such
pattern is available (a dense pattern is declined before any residual is evaluated), when
detecting the pattern or evaluating the Jacobians on it throws,
when `W` is structurally singular, or when the matching is the identity.
"""
function dae_row_matching(f::DAEFunction, alg, u, p, t)
    ad = alg_autodiff(alg)
    (f.sparsity isa AbstractMatrix || ad isa AutoSparse) || return nothing
    return try
        pattern, backend = dae_newton_pattern(f, ad, u, p, t)
        is_sparse_csc(pattern) || return nothing
        J_du = DI.jacobian((res, du) -> f(res, du, u, p, t), similar(u), backend, zero(u))
        rowof = row_matching(pattern, J_du)
        if rowof === nothing || rowof == eachindex(rowof)
            nothing
        else
            J_u = DI.jacobian((res, x) -> f(res, zero(u), x, p, t), similar(u), backend, copy(u))
            magnitude = max.(maximum(abs, J_u; dims = 2), maximum(abs, J_du; dims = 2))
            magnitude = map(m -> isfinite(m) && m > 0 ? m : one(m), collect(vec(magnitude)))
            (; rowof, rowmagnitude = similar(u, eltype(magnitude)) .= view(magnitude, rowof))
        end
    catch
        nothing
    end
end

# The sparsity pattern of `W`, and a sparse backend evaluating Jacobians on it.
function dae_newton_pattern(f, ad, u, p, t)
    pattern = if f.sparsity isa AbstractMatrix
        f.sparsity
    else
        # The Jacobian pattern of `F(x, x)` is that of `∂F/∂u + ∂F/∂(du)`.
        ADTypes.jacobian_sparsity(
            (res, x) -> f(res, x, x, p, t), similar(u), copy(u),
            ADTypes.sparsity_detector(ad)
        )
    end
    backend = AutoSparse(
        ad isa AutoSparse ? ADTypes.dense_ad(ad) : ad;
        sparsity_detector = ADTypes.KnownJacobianSparsityDetector(pattern),
        coloring_algorithm = GreedyColoringAlgorithm()
    )
    return pattern, backend
end

"""
    row_matching(pattern, preferred = nothing) -> Vector{Int} or nothing

Maximum transversal of the square sparse `pattern` (depth-first augmenting paths),
returning `rowof` with `rowof[j]` the row matched to column `j`, or `nothing` when `pattern`
is structurally singular. The nonzero entries of `preferred`, a sub-pattern of `pattern`,
are matched first, and each column tries its diagonal before its other rows. Defined for
`SparseMatrixCSC` by the SparseArrays extension.
"""
row_matching(pattern, preferred = nothing) = nothing
