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

`KrylovJL_GMRES`, `KrylovJL_FGMRES` and `KrylovJL_BICGSTAB` are the solvers to use. Solvers
that need products with the adjoint of the matrix, such as `KrylovJL_LSMR` and
`KrylovJL_CRAIGMR`, or that LinearSolve hands no left preconditioner, such as
`KrylovJL_MINARES`, `SimpleGMRES`, KrylovKit.jl and `IterativeSolversJL_MINRES`, throw an
`ArgumentError`, as does `IterativeSolversJL_IDRS`.

Without `precs`, a Krylov.jl `linsolve` is preconditioned by the error weights on the right, as
on the ODE Krylov path, and on the left by an estimate of the size of each row of the Newton
matrix, taken with two extra Jacobian-vector products per linear solve. The rows of `F` can
therefore be in different units: `F = s (du + u)` gives the same solution for `s = 1`, `1e-14`
and `1e-16`. A `precs` you supply replaces both and is first called at the first Newton
iterate of the first step, so it always sees the matrix of an actual stage. These solves start
from zero unless you set the `warm_start` of the `linsolve`. A linear solve that
does not converge, or a zero correction for a nonzero residual, rejects the step.

The IterativeSolvers.jl backends, such as `IterativeSolversJL_BICGSTAB()`, need a LinearSolve
release with its tolerance update
([LinearSolve.jl#1484](https://github.com/SciML/LinearSolve.jl/pull/1484)); earlier releases
throw from `update_tolerances!`. IterativeSolvers' `bicgstabl` draws a random shadow residual
and can break down on Robertson's DAE, throwing during its iteration.

!!! warning "Row scaling with your own `precs`"

    A Krylov solve measures its residual in one norm, which sees the rows of `F` only at the
    scale of the largest. A `precs` you supply has to scale the rows itself: with
    `precs = Returns((I, I))`, rows of `F` many orders of magnitude below the others are not
    resolved and the solve can return `Success` with a wrong algebraic variable. The default
    `precs` of the IterativeSolvers.jl backends is the identity, so those solvers throw an
    `ArgumentError` unless you pass `precs`.

Known limits: changing the state size (`resize!`, `deleteat!`, `addat!`) is not supported on
the matrix-free path. Krylov.jl keywords that override the preconditioner or tolerances, such
as `M` or `atol`, are passed through and can return a wrong `Success`, as `atol` also does on
the ODE Krylov path. With `ldiv = false` Krylov.jl multiplies by the preconditioners, so a
`precs` you supply has to return their inverses, and `warm_start` should be left unset:
LinearSolve's warm start applies the left preconditioner with `ldiv!`.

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
