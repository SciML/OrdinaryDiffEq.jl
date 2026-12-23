# Common Interface API

OrdinaryDiffEq re-exports the common problem, callback, solve, and automatic
differentiation interfaces needed to construct and solve ordinary differential
equations. The exact set of
re-exported SciMLBase names, and the rule that decides it, are given in
[Re-exported SciMLBase API](@ref).

## Solve interface

The generic solve interface is selected by the problem and algorithm types; it
does not require callers to depend on an OrdinaryDiffEq implementation module.
Use `solve` for a complete solution, `init` when an integrator must be inspected
or advanced incrementally, `step!` to advance one accepted step, and `solve!` to
finish an initialized integrator. Algorithm-specific constructors are the only
solver-family dependency in the normal user workflow.

```@autodocs
Modules = [CommonSolve, SciMLBase]
Public = true
Private = false
Filter = x -> x in [
    CommonSolve.solve,
    CommonSolve.solve!,
    CommonSolve.init,
    SciMLBase.step!
]
```

## Problem types

Construct a problem with the function signature required by its problem type:
out-of-place functions return the next state, while in-place functions write to
their first argument and return `nothing`. The problem owns the time span and
parameters; solver options belong in `solve` or `init` keyword arguments. Use
`remake` to derive a new problem while preserving the original function and
metadata.

```@autodocs
Modules = [SciMLBase]
Public = true
Private = false
Filter = x -> x in [
    SciMLBase.ODEProblem,
    SciMLBase.ODEFunction,
    SciMLBase.ODENLStepData,
    SciMLBase.ODESolution,
    SciMLBase.SplitODEProblem,
    SciMLBase.SplitFunction,
    SciMLBase.SecondOrderODEProblem,
    SciMLBase.DynamicalODEProblem,
    SciMLBase.DAEProblem,
    SciMLBase.DAEFunction,
    SciMLBase.DAESolution,
    SciMLBase.DiscreteProblem,
    SciMLBase.DiscreteFunction,
    SciMLBase.EnsembleProblem,
    SciMLBase.DynamicalODEFunction,
    SciMLBase.EnsembleContext
]
```

### Ensemble context

## Callbacks

Callbacks are supplied through the problem or solver call. A continuous
condition returns a signed value whose zero crossing triggers `affect!`; a
discrete condition returns a Boolean. Callback effects mutate only through the
integrator interface, and termination should use the generic `terminate!`
operation rather than a solver-specific field update.

For ODE and SDE problems, `solve` and `solve!` finalize callbacks when stepping
throws. `solve` also finalizes eligible callbacks on initialization errors except
during preparation of the first SDE noise step. If that preparation throws, the caller
is responsible for releasing resources acquired by callbacks. A callback becomes
eligible for cleanup as soon as its `initialize` hook is entered, including when that
hook throws. Its `finalize` hook must therefore tolerate partially initialized state
and release only resources that initialization acquired. Callbacks whose initializers
are not entered are not finalized on an initialization abort. Cleanup attempts each
eligible finalizer; a finalizer error is logged and the original solve exception is
rethrown. Exceptions in manual `step!` loops, integrator iteration, user-driven
`reinit!`, and DelayDiffEq solves require cleanup by their caller.

```@autodocs
Modules = [SciMLBase]
Public = true
Private = false
Filter = x -> x in [
    SciMLBase.CallbackSet,
    SciMLBase.ContinuousCallback,
    SciMLBase.DiscreteCallback,
    SciMLBase.VectorContinuousCallback
]
```

## Solution and integrator utilities

Time stops must lie in the integration direction and are reached exactly by the
generic integrator. `successful_retcode` is the portable way to test completion;
applications should inspect `ReturnCode` rather than relying on a solver's
internal status representation.

```@autodocs
Modules = [SciMLBase]
Public = true
Private = false
Filter = x -> x in [
    SciMLBase.ReturnCode,
    SciMLBase.ODEAliasSpecifier,
    SciMLBase.add_tstop!,
    SciMLBase.derivative_discontinuity!,
    SciMLBase.reinit!,
    SciMLBase.remake,
    SciMLBase.set_proposed_dt!,
    SciMLBase.successful_retcode,
    SciMLBase.has_global_error,
    SciMLBase.add_saveat!,
    SciMLBase.auto_dt_reset!
]
```

## Automatic differentiation

```@autodocs
Modules = [ADTypes]
Public = true
Private = false
Filter = x -> nameof(x) in (
    :AutoFiniteDiff,
    :AutoForwardDiff,
    :AutoSparse,
    :AbstractADType,
    :AbstractSparsityDetector,
    :AbstractColoringAlgorithm,
    :mode,
    :AbstractMode,
    :jacobian_sparsity,
    :hessian_sparsity,
    :KnownJacobianSparsityDetector,
    :KnownHessianSparsityDetector,
    :ForwardMode,
    :ReverseMode,
    :ForwardOrReverseMode,
    :SymbolicMode
)
```

The solver-side differentiation interface consumes ADTypes backends and
SciMLOperators for matrix-free Jacobian and linear-solver integrations.

```@autodocs
Modules = [SciMLOperators]
Public = true
Private = false
Filter = x -> x === SciMLOperators.AbstractSciMLOperator
```

## Default algorithm

For stiff in-place ODE systems above 500 states, `DefaultODEAlgorithm`,
`DefaultImplicitODEAlgorithm`, and `solve(prob)` use a two-tier sparse route on
`FBDF` when the Jacobian prototype is a CPU `SparseMatrixCSC`, the mass matrix is
`I` or a scalar multiple of it, and the scalar types are compatible:

- **Sparse LU tier:** `SupernodalLUFactorization(; matching = true)` for systems
  with 501 to 5,000 states and lower fill-in, supporting matching state and
  prototype scalar types among `Float16`, `Float32`, `Float64`, and `BigFloat`,
  including their complex counterparts (when an explicit `jac` callback is supplied
  for complex types).
- **ILU(0)-GMRES tier:** `KrylovJL_GMRES` with an in-place MIT ILU(0) left
  preconditioner and `concrete_jac = true` when `length(u0) > 5_000`, or when the
  prototype has average degree at least 4.5 nonzeros per column and column-profile
  area `∑_j max_{i ∈ col j} |i - j| >= 100_000`. This tier targets `Float32`,
  `Float64`, `ComplexF32`, and `ComplexF64` without `ForwardDiff.Dual` wrapping
  (other eligible types fall through to the sparse LU tier). The preconditioner
  reuses its CSC buffer and factorization workspace in place when the sparsity
  pattern is unchanged, constructs a fresh cache inside `prepare_alg` so `sol.alg`
  reuse does not leak state across problems, and falls back to the identity when a
  column lacks a diagonal entry or ILU(0) encounters a zero pivot or non-finite
  value.

If the factorization is unavailable or the scalar types are incompatible, the default
uses matrix-free GMRES.

Dense or missing Jacobian prototypes, other mass matrices, and ODEs backed by a
linear operator use matrix-free GMRES at this size. For a generated CSC
Jacobian, a complex scalar type selects matrix-free GMRES because sparse automatic
differentiation is disabled for complex states; an explicit `jac` callback keeps
the sparse CSC routes above. For a generated CSC Jacobian, a supplied
`ODEFunction.colorvec` or explicit `autodiff = AutoSparse(...)` also selects GMRES.
The mass-matrix shift, including the shift by `I`, can add entries that invalidate
the supplied sparsity pattern or coloring. A generated Jacobian whose prototype
stores a row in every column also selects GMRES: every pair of columns shares that
row, so a coloring needs one color per state and the concrete Jacobian costs one RHS
evaluation per state. With a `jvp` callback and no `jac` callback, the default
uses matrix-free GMRES with the supplied Jacobian–vector product.

Set `concrete_jac = false` on either default algorithm constructor to use
matrix-free GMRES with the default linear solver even when the sparse prototype
and mass matrix support factorization.
An explicit `linsolve` takes precedence for in-place problems. Passing
`linsolve = nothing` lets each stiff method select its own linear solver.
Out-of-place FBDF factors the shifted matrix directly.

```@docs
OrdinaryDiffEqDefault.DefaultODEAlgorithm
OrdinaryDiffEqDefault.DefaultImplicitODEAlgorithm
```
