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

For stiff in-place ODE systems above 500 states, `DefaultODEAlgorithm` and
`DefaultImplicitODEAlgorithm` use `FBDF` with a storage-specific linear solver when
the Jacobian prototype can store the shifted Jacobian. The same policy applies to
`solve(prob)`. For in-place problems, an explicit `linsolve` takes precedence.
Out-of-place FBDF factors the shifted matrix directly.

| Jacobian prototype | Linear solve for the stiff branch |
|:--|:--|
| `SparseMatrixCSC` | LinearSolve's sparse factorization, including its build-dependent GPL and non-GPL choices |
| CPU strided-vector-backed `Diagonal`, `Bidiagonal`, or `Tridiagonal` | LinearSolve's corresponding diagonal or banded solve |
| CPU `BandedMatrix` with a stored diagonal | Banded QR through LinearSolve |
| CPU `AlmostBandedMatrix` with a stored diagonal | LinearSolve's almost-banded solve |
| CPU `BlockDiagonal` with square dense blocks | Blockwise LU with LinearSolve 5.15 or later |
| `BlockBandedMatrix` or `BandedBlockBandedMatrix` | Block-banded QR for in-place ODE functions with aligned block partitions, a stored diagonal, and a `UniformScaling` mass matrix |
| `CuSparseMatrixCSR` with CUDSS loaded | CUDSS sparse LU |

The optional solver packages activate through extensions when loaded. Matrix-free
GMRES remains the default for dense or missing prototypes, for `CuSparseMatrixCSC`
and GPU CSR without CUDSS, and for storage the Jacobian or shifted-matrix cache
cannot assemble. Fixed-band or block storage must cover the nonzero bands or
blocks of the mass matrix as well as the Jacobian. The listed prototypes support
`I` and scalar multiples of `I`. An unsupported or incompatible mass-matrix
structure defaults to GMRES. For example, a `Diagonal` prototype cannot hold
the shift from a `SymTridiagonal` mass matrix with nonzero off-diagonals.

Unsupported Jacobian prototypes include `Symmetric`, `Hermitian`, `SymTridiagonal`,
triangular wrappers such as `UpperTriangular`, fixed-pattern `FixedSparseCSC`,
and CPU CSR from SparseMatricesCSR.jl. The CPU CSR type's `similar` produces a
dense matrix, and the fixed CSC type's index storage cannot be resized by the
sparse solve cache.

```@docs
OrdinaryDiffEqDefault.DefaultODEAlgorithm
OrdinaryDiffEqDefault.DefaultImplicitODEAlgorithm
```
