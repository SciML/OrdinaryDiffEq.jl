# DiffEqDevTools

Public API for differential equation convergence testing, shootouts,
work-precision extensions, benchmarking profiles, and Runge–Kutta tableau utilities.

The shared cross-domain benchmarking core (work-precision types, tagging, analysis,
catalogs, reports, and persistence) is provided by and re-exported from
[SciMLBenchmarkTools.jl](https://docs.sciml.ai/SciMLBenchmarkTools/stable/).

## v5.0.0 Breaking Changes

In `DiffEqDevTools` v5.0.0 (`v4.0.0` was previously yanked in General, so this breaking
release jumps to `v5.0.0`), the shared cross-domain benchmarking core moved to
[SciMLBenchmarkTools.jl](https://docs.sciml.ai/SciMLBenchmarkTools/stable/) (`>= 1.2`)
and is re-exported from `DiffEqDevTools`. Key breaking changes compared to v3.x:

- `AlgorithmSpec`: the `noise_types` field/keyword moved to `extra.noise_types`
  (e.g., `get(spec.extra, :noise_types, ())` and
  `AlgorithmSpec(...; extra = (; noise_types = (:diagonal,)))`).
  Cross-domain defaults are now `provider = :generic`, `domains = ()`,
  `supports_dense = false`, `supports_mass_matrix = false`, and
  `supports_differential_vars_dense = false`.
- `catalog_specs`: external-solver classification uses `:external in spec.tags` or the
  `internal_providers` keyword (DE/SDE plans pass
  `internal_providers = (:ordinarydiffeq, :stochasticdiffeq)`).
- Plot plans: single-family lanes omit `best_of_families` views and multi-family lanes
  omit per-family plots for single-solver families.

## Convergence

```@docs
DiffEqDevTools.ConvergenceSimulation
DiffEqDevTools.ConvergenceTrajectory
DiffEqDevTools.test_convergence
DiffEqDevTools.analyticless_test_convergence
DiffEqDevTools.appxtrue
DiffEqDevTools.TestSolution
```

## Benchmarks

```@docs
DiffEqDevTools.Shootout
DiffEqDevTools.ShootoutSet
DiffEqDevTools.get_sample_errors
```

For stochastic `WorkPrecisionSet`, `parallel_type = :threads` runs error samples
in parallel. An explicit RNG needs to support drawing `UInt64` seeds, producing
independent copies, and reseeding those copies. Otherwise, error samples run
serially with the supplied RNG.

## Tableaus

```@docs
DiffEqDevTools.stability_region
DiffEqDevTools.imaginary_stability_interval
DiffEqDevTools.check_tableau
DiffEqDevTools.deduce_Butcher_tableau
DiffEqDevTools.residual_order_condition
```

## Differential equation benchmark profiles

```@docs
DiffEqDevTools.NonstiffODE
DiffEqDevTools.StiffODE
DiffEqDevTools.NonstiffDDE
DiffEqDevTools.StiffDDE
DiffEqDevTools.DAE
DiffEqDevTools.NonstiffSDE
DiffEqDevTools.StiffSDE
DiffEqDevTools.benchmark_plan
```
