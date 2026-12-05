# Batched ODE stepping

The batched stepping interface advances columns of a state matrix with
independent physical clocks in an `ODEIntegrator`. Its `t`, `tprev`, `dt`, and
`dtpropose` hold `BatchTime` values. The integrator runs a trial step for each active
column, applies the PI controller column by column, and commits accepted trials.
It accepts same-backend time vectors and a batched right-hand side. `Tsit5` and
`Rodas5P` provide in-place step methods for this interface. `Rodas5P` uses dense
per-column Jacobians, time gradients, and a backend-provided linear solver.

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
OrdinaryDiffEqCore.solve_batched
OrdinaryDiffEqCore.BatchTime
OrdinaryDiffEqCore.batched_cache
OrdinaryDiffEqCore.batched_fsal
```
