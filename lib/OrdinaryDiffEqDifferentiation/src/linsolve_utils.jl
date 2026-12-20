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
When `default_algorithm` is true and the cache uses `DefaultLinearSolver`, update the
tolerance for any iterative solver the cache selects. A non-scalar `reltol`
(per-component tolerances) is left alone too — `LinearCache` holds a single scalar
tolerance and the iterative solvers compare against a scalar bound.
"""
function set_linear_reltol!(linsolve, reltol; default_algorithm = false)
    use_default_tolerance = default_algorithm && linsolve.alg isa LinearSolve.DefaultLinearSolver
    if reltol isa Number &&
            (use_default_tolerance || !LinearSolve.needs_concrete_A(linsolve.alg)) &&
            linsolve.reltol != reltol
        LinearSolve.update_tolerances!(linsolve; reltol)
    end
    return linsolve
end

"""
    dolinsolve(integrator, linsolve; alg = unwrap_alg(integrator, true), A = nothing, linu = nothing, b = nothing, reltol = …, mass_matrix = nothing, factorization_workspace = nothing) -> linres

Solve the linear system with the LinearSolve.jl cache `linsolve`, optionally
resetting its matrix `A`, unknown `linu`, right-hand side `b`, and tolerance
`reltol` (see `set_linear_reltol!`). `alg` is the integrator's concrete member
algorithm; callers holding a cache that stores it (e.g. `cache.alg`) should
pass it so the call stays a static dispatch. Charges `stats.nf` for the
Jacobian-vector products the solve applied (see `drain_jvp_count!`) and
returns the LinearSolve result.

For a sparse LU solve with a diagonal `mass_matrix`, callers may pass privately
owned CSC storage as `factorization_workspace`. The solve uses that storage
for the compact factorization input when its dimensions match `A` and the
zero policy is `NonstructuralZeros.Auto`. Explicit policies receive the full
stored pattern and control reduction in LinearSolve. Wrapped caches also
receive the full pattern, as do unchecked sparse LU solvers that already
reduce the matrix in LinearSolve and reuse symbolic analysis.
"""
function dolinsolve(
        integrator, linsolve;
        alg = integrator === nothing ? nothing : unwrap_alg(integrator, true),
        A = nothing, linu = nothing, b = nothing,
        reltol = integrator === nothing ? nothing : integrator.opts.reltol,
        mass_matrix = nothing, factorization_workspace = nothing
    )
    b !== nothing && (linsolve.b = b)
    linu !== nothing && (linsolve.u = linu)
    return _dolinsolve(alg, integrator, linsolve, A, reltol, mass_matrix, factorization_workspace)
end

_factorization_matrix(A, workspace, alg, mass_matrix) = (A, false)

# A wrapper can ignore a one-shot symbolic refresh. A second reduction can
# also change the factor pattern without changing our compact workspace.
function _can_compact_lu(cache)
    cache isa LinearSolve.LinearCache || return false
    cache.assumptions.nonstructural_zeros == LinearSolve.NonstructuralZeros.Auto || return false
    alg = cache.alg
    if alg isa Union{LinearSolve.KLUFactorization, LinearSolve.UMFPACKFactorization} &&
            alg.reuse_symbolic && !alg.check_pattern
        reduction = cache.sparse_reduction
        return isnothing(reduction) || !reduction.active
    end
    return true
end

function _dolinsolve(_alg, integrator, linsolve, A, reltol, mass_matrix, factorization_workspace)
    default_algorithm = hasproperty(_alg, :linsolve) && isnothing(_alg.linsolve)
    refresh_symbolic = false
    if !isnothing(A)
        if integrator isa DEIntegrator
            (; u, p, t) = integrator
            du = hasproperty(integrator, :du) ? integrator.du : nothing
            linsolve.p = (du, u, p, t)
        end
        factorization_A = A
        if mass_matrix isa Diagonal && is_sparse_csc(A) && _can_compact_lu(linsolve)
            factorization_A, refresh_symbolic = _factorization_matrix(
                A, factorization_workspace, default_algorithm ? nothing : linsolve.alg, mass_matrix
            )
        end
        LinearSolve.reinit!(linsolve; A = factorization_A)
    end

    set_linear_reltol!(linsolve, reltol; default_algorithm = true)
    linres = if refresh_symbolic
        solve!(linsolve, SciMLBase.remake(linsolve.alg; reuse_symbolic = false))
    else
        solve!(linsolve)
    end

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
"""
function wrapprecs(linsolver, W, weight)
    if hasproperty(linsolver, :precs) && isnothing(linsolver.precs)
        Pl = LinearSolve.InvPreconditioner(Diagonal(_vec(weight)))
        Pr = Diagonal(_vec(weight))
        precs = Returns((Pl, Pr))
        return remake(linsolver; precs)
    else
        return linsolver
    end
end

Base.resize!(p::LinearSolve.LinearCache, i) = p
