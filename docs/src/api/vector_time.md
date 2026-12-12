# Independent trajectory clocks

Pass a tuple of time vectors `(tstarts, tends)` to `ODEProblem` to step the
columns of a state matrix on independent adaptive clocks. Each vector has one
entry per column and uses the same array backend as the floating-point state
matrix. The two endpoints have a common vector type. The in-place right-hand
side receives the state matrix and a [`BatchTime`](@ref OrdinaryDiffEqCore.BatchTime),
whose broadcast shape aligns times with the columns.
Each output column depends on its own state and time.
Vector-time stepping requires `mass_matrix = I`, the default for `ODEFunction`.

```julia
using OrdinaryDiffEq

f!(du, u, p, t) = (@. du = -p * u + t; nothing)
u0 = [1.0 2.0; 3.0 4.0]
prob = ODEProblem(f!, u0, ([0.0, 1.0], [1.0, 3.0]), 0.3)
sol = solve(prob, Tsit5(); dt = [0.01, 0.1])
```

`dt` accepts a scalar or one initial step magnitude per column. Omit it to
start each column at one hundredth of its interval. The step direction and PI
error controller operate independently for each column. `init` returns an
`ODEIntegrator` whose `t`, `tprev`, `dt`, and `dtpropose` use `BatchTime`.
`step!(integrator)` advances until at least one column accepts a step or no
active columns remain. `solve!(integrator)` advances all remaining columns.
[`batch_stats`](@ref OrdinaryDiffEqCore.batch_stats) provides the per-column
counts and return codes.

The solution stores matrix snapshots in `sol.u` and the corresponding vectors
of physical times in `sol.t`. By default it saves the initial and final
snapshots. Set `save_everystep = true` to also save a snapshot after each round
with an accepted step. Columns that do not advance in a round retain their
last accepted time and state. `sol.stats` totals the accepted and rejected
column steps. `sol.retcode` reports success when all columns reach their final
times and reports a failure code otherwise. The vector-time interface supports
adaptive stepping with `dense = false` and `callback = nothing`. Use the saved
snapshots to access states at their recorded clocks.

## Stiff solves and backend integration

`Tsit5` and `Rodas5P` support in-place stepping with independent clocks. The optional
`observer(integrator, accepted, targets)` runs after each trial. It can read
accepted states from `integrator.uprev` and set the next physical stop for
each accepted column in `targets`. For active columns, both the initial target
and the target after each observer call must advance the current clock toward
the endpoint and may equal it. `targets` defaults to a writable copy of `tends`
in the promoted floating-point clock type, so integer endpoints accept
fractional stops.
The optional `active` and `failed` masks are updated in place and may be shared
with the right-hand side. The right-hand side receives the last accepted time
for each inactive column. An active column marked in `failed` during the
initial right-hand-side evaluation keeps its initial state and time and
returns `ReturnCode.InitialFailure`. The other columns continue stepping.
A step method can mark a failure in `failed` and set per-column errors with
`set_EEst!`.

`Rodas5P` uses dense per-column Jacobians and time gradients. Its default
`AutoForwardDiff()` evaluates the right-hand side on dual numbers on the state
array's backend. The `jac` and `tgrad` callbacks can supply either derivative
independently. Pass the backend linear solver as `Rodas5P(; linsolve)`, or set it
on an existing algorithm with `SciMLBase.remake(alg; linsolve)`.

A Rosenbrock linear solver is a callable with three operations.

| Call | Operation |
|:-----|:----------|
| `linsolve(Val(:init), W)` | Allocate and return a reusable factorization cache. |
| `linsolve(Val(:factor), cache, W, active, failed)` | Factor the `W[:, :, j]` block of each active column `j`. Mark singular or nonfinite factorizations in `failed`. |
| `linsolve(Val(:solve), cache, dest, W, rhs, active, failed)` | Solve each active, successful block for `rhs[:, j]` into `dest[:, j]`. Mark linear solve failures in `failed` and zero the destinations of inactive or failed columns. |

`W` has shape `(nstates, nstates, ntrajectories)`. Both `rhs` and `dest` have
shape `(nstates, ntrajectories)`. The factor operation may overwrite the blocks
of `W`. Preserve the factors across the stage solves of a trial, and leave the
status of inactive columns alone.

```@docs
OrdinaryDiffEqCore.batch_stats
OrdinaryDiffEqCore.BatchTime
OrdinaryDiffEqCore.supports_vector_time
```
