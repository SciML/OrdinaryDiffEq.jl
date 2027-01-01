# Delay differential equation solvers

DelayDiffEq solves delay differential equations by reducing successive time
intervals to ordinary differential equation solves.

```@docs
DelayDiffEq.MethodOfSteps
DelayDiffEq.Discontinuity
SciMLBase.addat!(::DelayDiffEq.DDEIntegrator, ::Any)
```

## Changes to the state between steps

A change of the state by a callback is saved in the history of the solution, and the
resulting discontinuity is tracked and propagated by the constant lags. Call
`SciMLBase.derivative_discontinuity!(integrator, false)` in an `affect!` only if it leaves the
state, parameters, time, and dynamics unchanged, so that no discontinuity is recorded.

A change of `integrator.u` between calls of `step!` is handled the same way if it is flagged
with `SciMLBase.derivative_discontinuity!(integrator, true)`:

```julia
integrator.u[1] += 10
SciMLBase.derivative_discontinuity!(integrator, true)
step!(integrator)
```

This does not work yet with a non-trivial `step_limiter` after the first step: the
delayed terms then use the state before the change. Use a `DiscreteCallback` to change the
state in that case.
