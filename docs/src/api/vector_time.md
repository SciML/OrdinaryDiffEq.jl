# Independent trajectory clocks

Pass a tuple of time vectors `(tstarts, tends)` to `ODEProblem` to step the
columns of a state matrix on independent adaptive clocks. Each vector has one
entry per column and uses the same array backend as the floating-point state
matrix. The two endpoints have a common vector type. The in-place right-hand
side receives a [`BatchState`](@ref OrdinaryDiffEqCore.BatchState) (a thin
matrix wrapper) and a [`BatchTime`](@ref OrdinaryDiffEqCore.BatchTime), whose
broadcast unwrapping inside `BatchState` and [`BatchVec`](@ref OrdinaryDiffEqCore.BatchVec)
aligns times with the columns. Each output column depends on its own state and
time. Vector-time stepping requires `mass_matrix = I`, the default for
`ODEFunction`.

```julia
using OrdinaryDiffEq

f!(du, u, p, t) = (@. du = -p * u + t; nothing)
u0 = [1.0 2.0; 3.0 4.0]
prob = ODEProblem(f!, u0, ([0.0, 1.0], [1.0, 3.0]), 0.3)
sol = solve(prob, Tsit5(); dt = [0.01, 0.1])
```

`dt` accepts a scalar or one initial step magnitude per column. Omit it to
start each column at one hundredth of its interval. The step direction and error
controller operate independently for each column. `init` returns an
`ODEIntegrator` whose `t`, `tprev`, `dt`, and `dtpropose` use `BatchTime` (with
[`BatchStep`](@ref OrdinaryDiffEqCore.BatchStep) carrying exact clipped step
endpoints so `t + dt` lands on `next_t` without per-solver edits).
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

## Shared-layer solver support

Vector clocks are implemented in the shared infrastructure (`OrdinaryDiffEqCore`,
`OrdinaryDiffEqDifferentiation`, and `OrdinaryDiffEqNonlinearSolve`) rather than
modifying individual solver packages:

- **Fixed-stage explicit Runge-Kutta** (`Tsit5`, `DP5`, `BS3`, `BS5`, `DP8`,
  `Vern6`–`Vern9`, `Feagin10`/`12`, `OwrenZen3`–`5`, `SSPRK43`, `RDPK3Sp*`, …)
  work automatically via `BatchTime`, `BatchStep`, `BatchState`, and
  `BatchNormVec`.
- **Rosenbrock and W-methods** (`Rodas4`, `Rodas4P`, `Rodas5`, `Rodas5P`,
  `Rodas5Pr`, `Rosenbrock23`, `Rosenbrock32`, `ROS3P`, `ROS34PW2`, …) work
  automatically via `BatchedBlockMatrix`, `BatchedLUFactorization`,
  and batched `calc_J!` / `calc_tderivative!` / `calc_W!` in
  `OrdinaryDiffEqDifferentiation`.
- **SDIRK / ESDIRK** (`TRBDF2`, `KenCarp3`–`5`, `Kvaerno3`–`5`, `SDIRK2`,
  `ImplicitEuler`, `Cash4`, `Hairer4`, …) work automatically via the masked
  per-lane `NLNewton` driver in `OrdinaryDiffEqNonlinearSolve`.

Families whose `perform_step!` has per-trajectory divergent control flow (such
as variable-order multistep BDF/Adams, coupled-stage FIRK, variable-stage
stabilized RK, extrapolation, and `CompositeAlgorithm`/`AutoSwitch`) are opted
out via [`supports_vector_time`](@ref OrdinaryDiffEqCore.supports_vector_time).

## Backend integration

The optional `observer(integrator, accepted, targets)` runs after each trial. It
can read accepted states from `integrator.uprev` and set the next physical stop
for each accepted column in `targets`. For active columns, both the initial
target and the target after each observer call must advance the current clock
toward the endpoint and may equal it. `targets` defaults to a writable copy of
`tends` in the promoted floating-point clock type, so integer endpoints accept
fractional stops. The optional `active` and `failed` masks are updated in place
and may be shared with the right-hand side. The right-hand side receives the
last accepted time for each inactive column. An active column marked in `failed`
during the initial right-hand-side evaluation keeps its initial state and time
and returns `ReturnCode.InitialFailure`. The other columns continue stepping. A
step method can mark a failure in `failed` and set per-column errors with
`set_EEst!`.

```@docs
OrdinaryDiffEqCore.batch_stats
OrdinaryDiffEqCore.BatchTime
OrdinaryDiffEqCore.BatchStep
OrdinaryDiffEqCore.BatchState
OrdinaryDiffEqCore.BatchVec
OrdinaryDiffEqCore.VectorTimeIntegrator
OrdinaryDiffEqCore.supports_vector_time
```
