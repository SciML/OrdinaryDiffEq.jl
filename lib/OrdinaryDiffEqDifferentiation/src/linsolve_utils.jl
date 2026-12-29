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
function set_linear_reltol!(linsolve, reltol; default_algorithm = false, _preserve_abstol = false)
    use_default_tolerance = default_algorithm && linsolve.alg isa LinearSolve.DefaultLinearSolver
    if reltol isa Number &&
            (use_default_tolerance || !LinearSolve.needs_concrete_A(linsolve.alg))
        # Left preconditioning can shrink a nonzero residual below any fixed absolute
        # threshold. Keep the floor for fixed-step Newton's machine-epsilon target,
        # which a purely relative solve may never reach, and for absolute-only solves.
        # The Newton Krylov path preserves the floor when it uses the internal
        # weight-based `InvPreconditioner`: clearing it there forces GMRES to iterate
        # to relative accuracy even when the preconditioned residual is already below
        # the absolute threshold, which amplifies one-ULP input differences (#5602).
        # Other paths (Rosenbrock, user-supplied preconditioners) clear the floor so a
        # shrunk residual cannot cause a zero correction.
        relative_only = reltol > eps(real(one(linsolve.reltol))) && !_preserve_abstol
        abstol = relative_only ? zero(linsolve.abstol) : linsolve.abstol
        if linsolve.reltol != reltol || linsolve.abstol != abstol
            LinearSolve.update_tolerances!(linsolve; abstol, reltol)
        end
    end
    return linsolve
end

# Whether the linear solve is a Newton iteration that can absorb a within-tolerance
# linear error via the outer loop and therefore should keep the absolute floor for
# roundoff reproducibility (#5602). Rosenbrock/W-methods have no outer iteration,
# and user-supplied preconditioners need the floor cleared to avoid a shrunk residual.
_is_newton_linsolve(integrator, linsolve) = integrator !== nothing && hasproperty(integrator, :cache) &&
    hasproperty(integrator.cache, :nlsolver)
_preserve_abstol(integrator, linsolve) =
    linsolve.Pl isa LinearSolve.InvPreconditioner && _is_newton_linsolve(integrator, linsolve)

"""
    dolinsolve(integrator, linsolve; alg = unwrap_alg(integrator, true), A = nothing, linu = nothing, b = nothing, reltol = …) -> linres

Solve the linear system with the LinearSolve.jl cache `linsolve`, optionally
resetting its matrix `A`, unknown `linu`, right-hand side `b`, and tolerance
`reltol` (see `set_linear_reltol!`). `alg` is the integrator's concrete member
algorithm; callers holding a cache that stores it (e.g. `cache.alg`) should
pass it so the call stays a static dispatch. Charges `stats.nf` for the
Jacobian-vector products the solve applied (see `drain_jvp_count!`) and
returns the LinearSolve result.
"""
function dolinsolve(
        integrator, linsolve;
        alg = integrator === nothing ? nothing : unwrap_alg(integrator, true),
        A = nothing, linu = nothing, b = nothing,
        reltol = integrator === nothing ? nothing : integrator.opts.reltol
    )
    b !== nothing && (linsolve.b = b)
    linu !== nothing && (linsolve.u = linu)
    return _dolinsolve(alg, integrator, linsolve, A, reltol)
end

function _dolinsolve(_alg, integrator, linsolve, A, reltol)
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
        default_algorithm = true, _preserve_abstol = _preserve_abstol(integrator, linsolve)
    )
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
