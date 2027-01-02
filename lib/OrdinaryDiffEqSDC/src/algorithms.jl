@doc generic_solver_docstring(
    "Spectral Deferred Correction.

Solves the collocation problem on `num_nodes` quadrature nodes by preconditioned
iteration. On each step the collocation system

```
u_m = u_n + Δt Σ_j Q[m,j] f(u_j, t_n + τ_j Δt),   m = 1, …, M
```

is not solved directly. Instead `num_sweeps` sweeps of

```
u^{k+1} - Δt QΔ f^{k+1} = u_n + Δt (Q - QΔ) f^k
```

are taken, where `QΔ` is a cheap lower-triangular approximation of the dense
quadrature matrix `Q` chosen by `sweeper`. Because `QΔ` is lower triangular the
sweep decomposes into `M` successive implicit solves of exactly the shape a DIRK
stage solves, so each sweep costs about as much as one `M`-stage DIRK step.

Each sweep raises the order of the method by (at least) one until the order of
the underlying collocation method is reached, so the accuracy is tuned by
`num_sweeps` and `num_nodes` rather than by picking a different tableau.

Adaptive whenever `num_sweeps > 0`. The embedded estimate is the difference between the step updates
formed from the last two sweeps, which costs a handful of `axpy`s because both
iterates are already in the cache.

For scalar decay at `z = λΔt = -1e8`, the table gives the first sweep at which
`SDCStepUpdate.Quadrature` damps the mode (`|R(z)| < 1`).

| Legendre Radau-right nodes | `LU` | `MIN_SR_S` | `BE` |
|:--------------------------|---:|---------:|---:|
| 2 | 2 | 2 | 2 |
| 3 | 3 | 4 | 2 |
| 4 | 4 | 6 | 2 |
| 5 | 5 | 7 | 2 |

The tabulated `MIN_SR_S` coefficients make the stiff-limit iteration matrix
approximately nilpotent, so larger `|z|` can require more sweeps. On the same
Legendre Radau-right nodes, `SDCStepUpdate.LastNode` with `LU` or `BE` has zero
stiff-limit amplification from the first sweep.

On an adaptive trial with `K` sweeps, the embedded update uses sweep `K-1`.
One extra sweep lets that update reach the same damping threshold at the trial
step size. The controller uses the scaled difference between the two updates
and can reduce the step size.

On a `SplitODEProblem` the sweep is semi-implicit: `f1` goes through `QΔ` and a
nonlinear solve per node as above, while `f2` goes through the strictly lower
triangular `explicit_sweeper` and is only ever evaluated at solved node values.

Dense output is the collocation polynomial through the final sweep's node values.",
    "SDC",
    "Spectral Deferred Correction method.",
    """@article{dutt2000spectral,
    title={Spectral deferred correction methods for ordinary differential equations},
    author={Dutt, Alok and Greengard, Leslie and Rokhlin, Vladimir},
    journal={BIT Numerical Mathematics},
    volume={40},
    number={2},
    pages={241--266},
    year={2000},
    publisher={Springer}}
    @article{minion2003semi,
    title={Semi-implicit spectral deferred correction methods for ordinary differential equations},
    author={Minion, Michael L},
    journal={Communications in Mathematical Sciences},
    volume={1},
    number={3},
    pages={471--500},
    year={2003}}
    @article{weiser2015faster,
    title={Faster {SDC} convergence on non-equidistant grids by {DIRK} sweeps},
    author={Weiser, Martin},
    journal={BIT Numerical Mathematics},
    volume={55},
    number={4},
    pages={1219--1241},
    year={2015},
    publisher={Springer}}""",
    """
    - `num_nodes`: number of collocation nodes `M` per step.
    - `node_type`: node distribution, `SDCNodes.Legendre` or `.Equidistant`.
    - `quad_type`: which interval endpoints are nodes, `SDCQuadrature.Gauss`
        (neither), `.RadauLeft` (left), `.RadauRight` (right) or `.Lobatto` (both).
    - `num_sweeps`: number of sweeps `K` per step.
    - `sweeper`: the preconditioner `QΔ`. `SDCSweeper.BE` (implicit Euler between
        the nodes), `.FE` (explicit Euler between the nodes), `.Trapezoid`, `.LU`
        (Weiser's LU trick), `.Picard` (`QΔ = 0`), `.BEpar` (diagonal, implicit
        Euler from the step start to each node), `.MIN_SR_NS` (diagonal,
        `diag(τ)/M`), `.MIN_SR_S` (diagonal, tabulated for stiff problems) or
        `.MIN_SR_FLEX` (diagonal, `diag(τ)/k` on sweep `k`, falling back to
        `.MIN_SR_S` past sweep `M`).
    - `explicit_sweeper`: the preconditioner for `f2` when the problem is a
        `SplitODEProblem`, `SDCSweeper.FE` (explicit Euler between the nodes) or
        `.Picard` (`f2` lagged a whole sweep). Ignored otherwise.
    - `step_update`: how the step solution is formed from the node values,
        `SDCStepUpdate.Quadrature` (`u_n + Δt Σ_m w_m f_m`) or `.LastNode`
        (`u_M`, which requires the last node to be the right endpoint).
    - `threading`: run the `M` node solves of each sweep concurrently on the
        in-place path. `false` (the default) or `true`, or one of
        `OrdinaryDiffEqCore`'s `Sequential()`, `BaseThreads()` and
        `PolyesterThreads()` for control over the backend. Only valid for a
        diagonal `sweeper`, since any other one couples the nodes within a
        sweep. Out-of-place problems sweep serially whatever this is set to. On a
        `SplitODEProblem` it also needs `explicit_sweeper = SDCSweeper.Picard`,
        since explicit Euler couples each node to the ones before it.
    """,
    """
    num_nodes = 3,
    node_type = SDCNodes.Legendre,
    quad_type = SDCQuadrature.RadauRight,
    num_sweeps = 3,
    sweeper = SDCSweeper.BE,
    explicit_sweeper = SDCSweeper.FE,
    step_update = SDCStepUpdate.Quadrature,
    threading = false,
    """
)
struct SDC{AD, F, F2, TO, CJ} <: OrdinaryDiffEqNewtonAdaptiveAlgorithm
    num_nodes::Int
    node_type::SDCNodes.T
    quad_type::SDCQuadrature.T
    num_sweeps::Int
    sweeper::SDCSweeper.T
    explicit_sweeper::SDCSweeper.T
    step_update::SDCStepUpdate.T
    threading::TO
    linsolve::F
    nlsolve::F2
    autodiff::AD
    concrete_jac::CJ
end

function SDC(;
        num_nodes::Int = 3,
        node_type::SDCNodes.T = SDCNodes.Legendre,
        quad_type::SDCQuadrature.T = SDCQuadrature.RadauRight,
        num_sweeps::Int = 3,
        sweeper::SDCSweeper.T = SDCSweeper.BE,
        explicit_sweeper::SDCSweeper.T = SDCSweeper.FE,
        step_update::SDCStepUpdate.T = SDCStepUpdate.Quadrature,
        threading = false,
        autodiff = AutoForwardDiff(), concrete_jac = nothing,
        linsolve = nothing, nlsolve = NLNewton()
    )
    sdc_validate(num_nodes, quad_type, num_sweeps, step_update, sweeper, threading)
    sdc_validate_explicit(explicit_sweeper)
    autodiff = _fixup_ad(autodiff)
    return SDC(
        num_nodes, node_type, quad_type, num_sweeps, sweeper, explicit_sweeper,
        step_update, threading, linsolve, nlsolve, autodiff, _unwrap_val(concrete_jac)
    )
end

if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :ODEAlgSpec)
    SciMLBase.alg_spec(::Type{<:SDC}) = (
        SciMLBase.ODEAlgSpec(
            id = :sdc_fe_4_4,
            name = "SDC-FE (4 nodes, 4 sweeps)",
            families = (:sdc,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:explicit, :order_5),
            dense = true,
            kwargs = (sweeper = SDCSweeper.FE, num_nodes = 4, num_sweeps = 4),
        ),
        SciMLBase.ODEAlgSpec(
            id = :sdc_fe_4_7,
            name = "SDC-FE (4 nodes, 7 sweeps)",
            families = (:sdc,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:explicit, :order_7),
            dense = true,
            kwargs = (sweeper = SDCSweeper.FE, num_nodes = 4, num_sweeps = 7),
        ),
    )
end
