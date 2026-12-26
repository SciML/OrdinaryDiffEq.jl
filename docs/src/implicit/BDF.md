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

For an in-place problem with a fixed sparse Jacobian pattern, pass
`FBDF(linsolve = KLUFactorization(), nlsolve = NLNewton(nonstructural_zeros =
NonstructuralZeros.None))` to keep stored zeros during the Newton linear solves.
Import `KLUFactorization` and `NonstructuralZeros` from `LinearSolve` and
`NLNewton` from `OrdinaryDiffEqNonlinearSolve`. The default is `NonstructuralZeros.Auto`.

## Matrix-free Krylov solves of DAEs

For an in-place `DAEProblem`, `DImplicitEuler`, `DABDF2`, `DFBDF` and `DNordsieckBDF` with
their default Newton solver apply the Newton matrix `∂F/∂u + (α/(γ h)) ∂F/∂du` without forming
it when given a Krylov `linsolve` with `concrete_jac` unset or false, for example
`DFBDF(; linsolve = KrylovJL_GMRES())`. The matrix is applied as a Jacobian-vector product
with the selected `autodiff` backend (also when `DAEFunction.jvp` is supplied), the current
step's `cj = α/(γ h)` is used at every stage, and `stats.njacs` stays zero. The `DAEFunction`
fields `jac`, `jac_u`, `jac_du`, `vjp`, `Wfact`, `Wfact_t`, `jac_prototype`, `sparsity` and
`colorvec` are not used for it (`jac` and `jac_prototype` still serve the DAE initialization);
a SciMLOperator `jac_prototype` is not supported. Finite-difference backends throw an
`ArgumentError`: their directional step is sized by the norm of the whole state, so a large
component can make the product wrong and a wrong solution be accepted. A Krylov `linsolve`
with `concrete_jac = true` or with an out-of-place `DAEProblem` throws an `ArgumentError`; `concrete_jac = true` with a factorization `linsolve`
uses the assembled Newton matrix. Complex states are not supported matrix-free (ForwardDiff
cannot differentiate complex numbers); use the assembled matrix with
`AutoFiniteDiff(; fdtype = Val(:central))` and a factorization `linsolve`.

The linear solves work as on the ODE Krylov path: without `precs` the error-weight
preconditioner is installed, the tolerances are set the same way, and a linear solve that
does not converge rejects the step. Before each Krylov solve, `precs` is refreshed against the
unscaled Newton matrix when it is due, and the Newton system is then divided by the norm of
its residual under the refreshed left preconditioner, applied as the Krylov backend applies it. The solver's absolute stopping floors therefore do not depend on the units
of `F`: `F = s (du + u)` gives the same solution for `s = 1`, `1e-14` and `1e-16`. A zero
correction for a nonzero residual rejects the step.

The IterativeSolvers.jl backends, such as `IterativeSolversJL_BICGSTAB()`, need a LinearSolve
release with its tolerance update
([LinearSolve.jl#1484](https://github.com/SciML/LinearSolve.jl/pull/1484)); earlier releases
throw from `update_tolerances!`. IterativeSolvers' `bicgstabl` draws a random shadow residual
and can break down on Robertson's DAE, throwing during its iteration.

!!! warning "Badly row-scaled residuals"

    The error-weight preconditioner scales the columns of the Newton matrix by the state
    tolerances; it does not equilibrate the rows of `F`. Without a `precs` that does, rows of
    `F` many orders of magnitude below the others are not resolved and the solve can return
    `Success` with a wrong algebraic variable. For
    `F = [1e16 (u₁ - 1 - t), u₂ - 1 - t]`, all variables algebraic, from `u = [1, 1]` with
    `initializealg = NoInit()` over `(0, 1)` at the default tolerances,
    `DFBDF(; linsolve = KrylovJL_GMRES())` returns `Success` with `u₂ ≈ 1.0` at `t = 1` (truth 2);
    `KrylovJL_GMRES(precs = Returns((Diagonal([1e16, 1.0]), I)))` returns `[2.0, 2.0]`.

When rejected steps drive the step size very small, `cj = α/(γ h)` scales the rows of the Newton
matrix that contain `du` far above the algebraic rows, the same separation as a badly row-scaled
`F`, even when `F` itself is of ordinary scale. The Newton iteration can then accept steps with
a wrong `du` until the step size collapses, and the solve fails where a larger tolerance
succeeds:

```julia
using OrdinaryDiffEqBDF, LinearSolve
function F!(r, du, u, p, t)
    r[1] = (du[1] + u[1]) * (1 + du[1]^2 + u[2]^2)
    r[2] = u[2] - u[1]^2
    return nothing
end
prob = DAEProblem(F!, [-1.0, -2.0], [1.0, 1.0], (0.0, 1.0); differential_vars = [true, false])
solve(prob, DFBDF(; linsolve = KrylovJL_GMRES()); abstol = 1e-7, reltol = 1e-7).retcode  # Success
solve(prob, DFBDF(; linsolve = KrylovJL_GMRES()); abstol = 1e-8, reltol = 1e-8).retcode  # Unstable
solve(prob, DFBDF(); abstol = 1e-8, reltol = 1e-8).retcode  # Unstable
```

The exact solution is `[exp(-t), exp(-2t)]`; at `1e-7` the matrix-free solve is within `1e-8`
of it. At `1e-8` the matrix-free solve stops near `t = 1e-28` and the assembled `DFBDF()` at
`t = 0`.

Known limits: changing the state size (`resize!`, `deleteat!`, `addat!`) is not supported on
the matrix-free path. Krylov.jl keywords that override the preconditioner or tolerances, such
as `ldiv = false`, `M` or `atol`, are passed through and can return a wrong `Success`, as
`ldiv = false` and `atol` also do on the ODE Krylov path.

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
