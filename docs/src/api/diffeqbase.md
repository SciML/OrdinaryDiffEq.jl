# DiffEqBase API

This page lists the user-facing DiffEqBase API documented with OrdinaryDiffEq.
Solver-author hooks, callback machinery, and cache types are documented separately
in the [developer extension API](https://docs.sciml.ai/OrdinaryDiffEq/stable/devtools/internals/public_api/).

## Specialization levels

DiffEqBase implements parameter-container specialization levels owned and documented by
[SciMLBase](https://docs.sciml.ai/SciMLBase/stable/interfaces/Problems/#specialization_levels).
They are re-exported from OrdinaryDiffEq for use with a plain `using OrdinaryDiffEq`.

`AutoDespecialize` accepts arbitrary parameter objects. During solver concretization,
DiffEqBase stores `p` in a `SciMLBase.DespecializedParameters` container with a stable
outer type. SciML function calls recover the original concrete parameter at a dynamic
function barrier, allowing precompiled solver code to be shared across parameter layouts.
`AutoSpecialize` retains its existing behavior and does not select this container.

`AutoRespecialize` is the constrained, non-dynamic policy. Supported paths pack compatible
parameters into an opaque container and recover the original concrete type without dynamic
dispatch. `AutoDePSpecialize` remains available as a deprecated alias.

OrdinaryDiffEq re-exports `AutoDespecialize`, `AutoRespecialize`, and the deprecated
`AutoDePSpecialize` alias. Their canonical API documentation is on the linked SciMLBase
specialization-level page.

```@docs
OrdinaryDiffEq.AutoDespecialize
OrdinaryDiffEq.AutoRespecialize
OrdinaryDiffEq.AutoDePSpecialize
```

```@autodocs
Modules = [SciMLBase]
Public = true
Private = false
Filter = x -> x === SciMLBase.AutoRespecialize
```

### What each level reuses

The table varies one input type at a time for an in-place `ODEProblem` solved with the
same OrdinaryDiffEq algorithm. It assumes the promoted state and time types stay the
same. Changing the parameter type can promote the state or time to a different type,
which can require a different integrator type even when the parameter container type
is reused. "Reused" means the integrator type stays the same. "Recompiles" means the
second problem requires a distinct solver specialization, which Julia may already
have compiled.

| Level | New RHS callable type | New parameter type | New callback type | New `sys` type |
|---|---|---|---|---|
| `FullSpecialize` | recompiles | recompiles | recompiles | recompiles |
| `AutoSpecialize` | reused | recompiles | reused on Julia 1.12+ | recompiles |
| `AutoDespecialize` | reused | reused | reused on Julia 1.12+ | recompiles |
| `AutoRespecialize` | reused | reused within each packed parameter category | recompiles | recompiles |
| `FunctionWrapperSpecialize` | reused | recompiles | recompiles | recompiles |
| `NoSpecialize` | reused | recompiles | reused on Julia 1.12+ | recompiles |

The automatic levels only wrap `f` when `u0` is an array of unitless numbers, not a
`SubArray`, `t` is unitless and `f` is not a SciMLOperator. With ForwardDiff, the state
array must also support dual-number promotion, and its element type must promote with
the time type. With solvers that do not use ForwardDiff, such as `Tsit5`, `f` must also
have no analytic `jac`. Other problems specialize on `f` as `FullSpecialize` does, and
under `AutoRespecialize` on the parameter type as well.

On supported paths, `AutoRespecialize` packs eligible `isbits` parameters into one container
type and eligible non-`isbits` parameters into another. Switching between the two categories
changes the integrator type. Omitting `p` leaves it as `SciMLBase.NullParameters`, with an
integrator type distinct from either packed category. When `f` has a `sys`, parameters keep
their concrete type and each new parameter type recompiles.

For this in-place `Tsit5` example, omitting `p` gives a different integrator type from passing
a `Float64`. The explicit `Float64` and named tuple share an integrator type.

```@example
using OrdinaryDiffEq

function decay!(du, u, p, t)
    du[1] = -u[1]
    return nothing
end

function integrator_type(p...)
    prob = ODEProblem{true, AutoRespecialize}(decay!, [1.0], (0.0, 1.0), p...)
    return typeof(init(prob, Tsit5()))
end

(
    omitted_matches_scalar = integrator_type() === integrator_type(1.0),
    scalar_matches_named_tuple = integrator_type(1.0) === integrator_type((rate = 1.0,)),
)
```

Callback types are erased only on Julia 1.12 and later. On older versions every level
uses a distinct solver specialization for each new callback type. Erasure lets different
callback types share the integrator loop. Callback-specific methods may still compile. `AutoSpecialize`
and `AutoDespecialize` wrap supported callbacks with default `initialize` and `finalize`
hooks. Callbacks with custom hooks and callback entries under `NoSpecialize` keep their
concrete types.

A new `sys` type, the symbolic container used for symbolic indexing, requires a distinct
solver specialization at every level.

### Precompiling `AutoRespecialize` problems for the default algorithm

The OrdinaryDiffEqDefault precompile workload does not include `AutoRespecialize` problems
by default, so the first `solve(prob)` of such a problem in a session can spend tens of
seconds compiling. To include them, set the `PrecompileAutoDePSpecialize` preference in the
`LocalPreferences.toml` next to your `Project.toml`:

```toml
[OrdinaryDiffEqDefault]
PrecompileAutoDePSpecialize = true
```

Julia only reads preferences for packages that the project lists. If OrdinaryDiffEqDefault
is not a direct dependency, for example when the project lists only OrdinaryDiffEq, also
add this to `Project.toml`:

```toml
[extras]
OrdinaryDiffEqDefault = "50262376-6c5a-4cf5-baba-aaf4f84d72d7"
```

Restart Julia afterwards. Enabling the preference makes OrdinaryDiffEqDefault take longer to
precompile.

## Default callback behavior

```@docs
DiffEqBase.ODE_DEFAULT_ISOUTOFDOMAIN
DiffEqBase.ODE_DEFAULT_NORM
DiffEqBase.ODE_DEFAULT_PROG_MESSAGE
DiffEqBase.ODE_DEFAULT_UNSTABLE_CHECK
DiffEqBase.NAN_CHECK
```

## Event location with a derivative

By default, the time of a `ContinuousCallback` event is found with `ModAB`, which uses
only the condition. When the time derivative of the condition is cheap compared with the
condition itself, for example when each evaluation of the condition interpolates an
expensive dense output, wrapping the condition in `ConditionWithDerivative` finds the event
time with Newton's method safeguarded by `ModAB`, usually in fewer evaluations of the
condition.

```@docs
DiffEqBase.ConditionWithDerivative
```

## Runge-Kutta tableau types

```@docs
DiffEqBase.Tableau
DiffEqBase.ODERKTableau
DiffEqBase.ExplicitRKTableau
DiffEqBase.ImplicitRKTableau
```

## Cost and convergence helpers

```@docs
DiffEqBase.ConvergenceSetup
DiffEqBase.DECostFunction
```

## DAE initialization

```@docs
DiffEqBase.DefaultInit
DiffEqBase.BrownFullBasicInit
DiffEqBase.ShampineCollocationInit
```

## Sensitivity passthrough

```@docs
DiffEqBase.SensitivityADPassThrough
```

## Diagnostic rendering

```@docs
DiffEqBase.truncate_str
```
