```@meta
CollapsedDocStrings = true
```

# OrdinaryDiffEqBDF

Backward Differentiation Formula (BDF) methods are multistep implicit methods specifically designed for solving large stiff systems of differential equations. They are the preferred choice for very large systems (>1000 equations) where other implicit methods become computationally expensive.

## Key Properties

BDF methods offer:

  - **Excellent efficiency for large systems** (>1000 ODEs)
  - **L-stable behavior** for orders 1 and 2 only
  - **Adaptive order and stepsize** control for optimal performance
  - **Alpha-stability** for higher orders (but less stable than L-stable methods for problems with large complex eigenvalues)

## When to Use BDF Methods

BDF methods are recommended for:

  - **Large stiff systems** with more than 1000 equations
  - **Very stiff problems** where other implicit methods struggle
  - **Long-time integration** of stiff systems
  - **Parabolic PDEs** after spatial discretization
  - **Reaction-diffusion systems** and chemical kinetics
  - **Circuit simulation** and other engineering applications with large stiff systems

## Solver Selection Guide

### Recommended methods

  - **`QNDF`**: Adaptive order quasi-constant timestep BDF, best general choice for large systems
  - **`FBDF`**: Fixed-leading coefficient BDF, often more efficient than QNDF

## Matrix-free Krylov solves of DAEs

For an in-place `DAEProblem`, `DFBDF` with its default Newton solver can apply the Newton
matrix without forming it by passing a supported Krylov `linsolve` and leaving `concrete_jac`
unset or false, for example `DFBDF(; linsolve = KrylovJL_GMRES())`. The Newton matrix
`∂F/∂u + (α/(γ h)) ∂F/∂du` is then applied as a Jacobian-vector product, and
`stats.njacs` stays zero. The `cj = α/(γ h)` of the current step is used at every stage. The
matrix-free path uses the selected `autodiff` backend for Jacobian-vector products, including
when `DAEFunction.jvp` is supplied. It never forms the Newton matrix, so the `DAEFunction` fields
`jac`, `jac_u`, `jac_du`, `vjp`, `jac_prototype`, `sparsity` and `colorvec` are not used for it
(`jac` and `jac_prototype` still serve the DAE initialization), and a `DAEFunction` with `Wfact`
or `Wfact_t` throws an `ArgumentError` when the integrator is initialized. A SciMLOperator
`jac_prototype` is not supported for a `DAEFunction` and throws an `ArgumentError`.

The supported combinations of Jacobian-vector product and Krylov solver are:

| `autodiff`                                  | `KrylovJL_GMRES` | `KrylovJL_FGMRES` | `KrylovJL_BICGSTAB` |
|:------------------------------------------- |:----------------:|:-----------------:|:-------------------:|
| `AutoForwardDiff()` (the default)           | yes              | yes               | yes                 |
| `AutoFiniteDiff(; fdtype = Val(:central))`  | yes              | yes               | no                  |
| any other finite-difference backend         | no               | no                | no                  |

Forward finite differences destabilize stiff DAEs such as Robertson's through the matrix-free
operator, and BiCGStab fails with the centered stencil on it, so those combinations throw an
`ArgumentError` when the integrator is initialized; use forward AD or a concrete `linsolve`.
BiCGStab also breaks down at its first iteration when `b' * (W * b)` vanishes, as it does on
`F = [u₂ - u₁, du₁ + u₁]` from consistent initial values; every step is then rejected and the
solve returns `Unstable`. GMRES and FGMRES solve that problem.
The Newton iteration sets the linear tolerances and measures the residual in the left
preconditioner of the solve, so these are also rejected with an `ArgumentError`: other
Krylov.jl methods, `KrylovJL` with `ldiv = false` or the Krylov.jl keywords `M`, `N`, `W`,
`atol` and `rtol`, and any other `linsolve` that does not need a concrete matrix, such as
`SimpleGMRES` and the `IterativeSolversJL*` wrappers. Pass preconditioners through `precs` and tolerances to `solve`.
A Krylov `linsolve` with `concrete_jac = true` or with an out-of-place `DAEProblem` also throws an
`ArgumentError`; `concrete_jac = true` with a factorization `linsolve` uses the assembled Newton matrix.

A Krylov solve takes one scalar relative tolerance. It is the requested `reltol` (also for a
fixed step); a vector `reltol` is reduced to its smallest component, and the result is floored
at working precision (`eps`), so a zero component cannot make the stopping tolerances zero.
For a finite-difference Jacobian product, which is linear only to about `sqrt(eps)`, the
tolerance `r` used below is further floored at `cbrt(eps)`; an AD product keeps `reltol`.
The integration tolerances stay componentwise. A correction is accepted only if its true
left-preconditioned residual `‖Pl \ (b - A u)‖` is at most `r` times `‖Pl \ b‖` for the
current Newton iteration, plus the roundoff of forming it: the right-hand side and product of the
current iterate alone. The allowance taken from the step's first residual only lets the Krylov
solve stop early; it never excuses an unresolved correction. A zero correction is never accepted for
a nonzero right-hand side, nor is a correction whose residual or bound is not finite, or for
which the relative bound `r ‖Pl \ b‖` falls below `floatmin`. Otherwise one cold retry without the allowance decides,
and the step is rejected unless the retry supplies a nonzero correction that clearly reduced the
residual (the same bound with `sqrt(r)` in place of `r`). Every linear solve, a rejected retry included, is counted in
`stats.nsolve`.

!!! warning "Use a preconditioner or well-scaled rows"

    Without a `precs`, nothing rescales the rows of `F`: the default preconditioner applies the
    state weights and, with [row matching](@ref dae_row_matching_docs), moves rows. The
    matrix-free path therefore needs a preconditioner or well-scaled rows of `F`. The row check
    described below bounds each row's linear residual, **not** the solution error, so nearly
    dependent rows at very different scales can still return `Success` with a wrong algebraic
    variable. For
    `F = [1e20 (u₁ - 1 - t), (u₁ - 1 - t) + 1e-8 (u₂ - 1 - t)]`, all variables algebraic, from
    `u = [1, 1]` with `initializealg = NoInit()`, one fixed `DFBDF` step of `0.1` with
    `linsolve = KrylovJL_GMRES()` and `abstol = reltol = 1e-6` returns `Success` at
    `[1.1, 1.0]` (truth `[1.1, 1.1]`). The row-equilibrating
    `KrylovJL_GMRES(precs = Returns((Diagonal([1e20, 1.0]), I)))` gives `[1.1, 1.1]`.

Every one of these tests is on a residual norm, which sees the rows of `F` only at the scale
of the largest: in `F = [1e20 (u₁ - 1 - t), u₂ - 1 - t]` the roundoff of the first row hides
the second, and the Newton iteration converges with `u₂` unchanged. The matrix-free path does
not repair such a problem. Without `precs`, each converged Newton solve is checked instead: for
the last linear residual `r = b - W dz` and the size `eᵢ` of row `i` of the Newton matrix in
the state weights (`W * Diagonal(1 ./ weight)`), `|rᵢ| / eᵢ` estimates the smallest correction
that could remove the residual of row `i`, in units of the error tolerance. The `eᵢ` are
estimated from the products of `W` with up to three fixed pseudorandom vectors: one
Jacobian-vector product per converged solve, and up to two more only while a row looks unresolved
(counted in `stats.nf`). A row whose `rᵢ` is exactly zero counts as resolved, whatever its size
estimate. That includes a residual that is zero only because it underflowed, so a row of `F` at
subnormal scale can return `Success` with a wrong value. If after three products any other row
needs more than one error tolerance, or has a size estimate that is zero, subnormal or not
finite, the solve throws an `ErrorException` that asks for a row-equilibrating `precs` or a
factorization `linsolve`. So `F` above with one fixed `DFBDF`
step of `0.1` from `u = [1, 1]`, and the adaptive solve at `1e16` over `(0, 1)` with the
default tolerances, do not return `Success` with `u₂` wrong: they throw, or with
`KrylovJL_BICGSTAB` on some BLAS kernels return the correct value.

With a user `precs`, `Pl` is used as given and no row is checked, so rows of `Pl \ F` many
orders of magnitude below the others can still return `Success` with a wrong algebraic
variable: for the same `F` with all variables algebraic, `u = [1, 1]`,
`DFBDF(linsolve = KrylovJL_GMRES(precs = Returns((I, I))))`, `dt = 0.1`, `adaptive = false`
and `initializealg = NoInit()`, the step returns `Success` at `[1.1, 1.0]` (truth
`[1.1, 1.1]`). A user `precs` must equilibrate the rows of `F` itself. Complex states are
supported with `AutoFiniteDiff(; fdtype = Val(:central))` (ForwardDiff cannot differentiate
complex numbers). On the matrix-free path the state dimension is
fixed at initialization: `resize!`, `deleteat!` and `addat!` of a `DImplicitEuler`, `DABDF2`,
`DFBDF` or `DNordsieckBDF` integrator throw an `ArgumentError` before changing any state.

## Optional FBDF time filtering

`FBDF(time_filter = true)` adds embedded candidates to the fixed-coefficient
nonlinear solve. Once sufficient history is available, base orders 1–4 can
produce an order-`k+1` candidate. Order 3 also supplies a second-order BDF3-Stab
candidate, including when `max_order = Val(3)`. The maximum order bounds the
accepted candidate; an order-raising candidate is eligible during adaptive
stepping only when the order-change waiting period has elapsed.

The filters follow [DeCaria, Guzel, Layton, and Li](https://arxiv.org/abs/1810.06670),
with an adjusted order-raising weight for FBDF's fixed-coefficient equation on
unequal steps. If `e` is that equation's solution error on the monic polynomial
of degree `k+1` with exact history, and `c` is the newest coefficient in its
`(k+1)`st divided difference, the weight is `e / (1 + c*e)`. This cancels the
leading local error and reduces to the paper's weight on equal steps. The
paper's constant-step stability result should not be read as a stability
guarantee for arbitrary sequences of unequal steps.

Adaptive stepping keeps each candidate's state, derivative, and error estimate
together and ranks eligible candidates by the permitted step size. Step-size
control uses the selected candidate's order. An order-raising selection promotes the
base order for the next step. Selecting BDF3-Stab retains the BDF3 solve so its
embedded candidates remain available; repeated failures can reduce the base
order. STALD's unfiltered derivative
estimates are not applied to filtered candidates. With `adaptive = false`, the
highest available candidate within `max_order` is used; the startup order still
requires enough history. Dense output includes the additional history point
needed by an order-raising candidate.

Time filtering currently requires the identity mass matrix. Use
`FBDF(time_filter = false)` for mass-matrix ODEs and DAEs. Filtering is opt-in
and adds right-hand-side evaluations; compare work at matched achieved accuracy
before choosing it for performance. The default remains `time_filter = false`.

## [Row matching for matrix-free DAE Krylov solves](@id dae_row_matching_docs)

A DAE's residual rows need not be ordered like its unknowns, and its Newton matrix
`∂F/∂u + cj ∂F/∂du` can then have a zero diagonal that leaves GMRES needing about one
iteration per unknown. When `DFBDF` applies that matrix without forming it, with
`KrylovJL_GMRES` or `KrylovJL_FGMRES` and no `precs`, and the sparsity
pattern of the Newton matrix is known, the default left preconditioner matches each
unknown to a residual row and moves that row into its place. Automatic row matching
requires a `SparseMatrixCSC` sparsity pattern from the DAE function or the sparsity
detector: the `sparsity` or `jac_prototype` of the `DAEFunction`, or the detector of an
`AutoSparse` backend, for example
`DFBDF(; autodiff = AutoSparse(AutoForwardDiff(); sparsity_detector = TracerSparsityDetector()), linsolve = KrylovJL_GMRES())`.

The matching only moves rows: it does not rescale them, since a row scale measured once
goes stale when the scale of `F` changes during the solve. Rows written orders of magnitude
apart therefore still need a `precs` that equilibrates them, with or without a matching (see
above). Finding the matching evaluates `F` for `∂F/∂du` on the pattern, and those
evaluations are counted in `stats.nf`. `KrylovJL_BICGSTAB` keeps the rows in place,
since its shadow residual is the unpermuted right-hand side, which a row permutation can make
orthogonal to the preconditioned residual; a solver given `precs` uses the one supplied.

## Performance Characteristics

  - **Most efficient for systems with >1000 equations**
  - **Outperform Runge-Kutta methods** on very large stiff systems
  - **Memory efficient** due to multistep structure
  - **Excel at very low tolerances** (1e-9 and below)
  - **Particularly effective** for problems arising from PDE discretizations

## Comparison with Other Methods

Choose BDF methods over:

  - **Rosenbrock methods**: When system size > 1000 equations
  - **SDIRK methods**: For very large stiff systems where RK methods become expensive
  - **Explicit methods**: For any stiff problem

Choose other methods over BDF when:

  - **System size < 100**: Rosenbrock or SDIRK methods often more efficient
  - **Problems with large complex eigenvalues**: Rosenbrock and L-stable SDIRK methods are more stable due to BDF methods only being alpha-stable
  - **Moderate stiffness**: SDIRK methods may be more robust
  - **Non-stiff problems**: Use explicit methods like Tsit5

```@eval
first_steps = evalfile("./common_first_steps.jl")
first_steps("OrdinaryDiffEqBDF", "QNDF")
```

## Full list of solvers

```@docs
ABDF2
QNDF
QNDF1
QNDF2
QBDF
QBDF1
QBDF2
MEBDF2
FBDF
NordsieckBDF
DNordsieckBDF
```
