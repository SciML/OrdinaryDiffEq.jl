"""
    GlobalAdjointScope

What [`GlobalAdjoint`](@ref) estimates and reports in `sol.global_error`. One of
[`EndpointError`](@ref) or [`TrajectoryError`](@ref).
"""
@enum GlobalAdjointScope EndpointError TrajectoryError

@doc """
    EndpointError

Estimate the global error 2-norm only at the final time: `sol.global_error[end]`
holds it and earlier entries are zero. The default; one adjoint solve per sample.
""" EndpointError

@doc """
    TrajectoryError

Estimate the global error 2-norm at every saved time: `sol.global_error[i]` is the
estimate at `sol.t[i]` (`sol.global_error[1] = 0`), filled along the whole
trajectory. Costs one reverse-adjoint solve per saved time per sample, and the
returned solution is dense and saved at every solver step.
""" TrajectoryError

"""
    GlobalAdjointControl

How [`GlobalAdjoint`](@ref) drives the solve to meet `gtol`. One of
[`ToleranceRefinement`](@ref) or [`StepGridRefinement`](@ref).
"""
@enum GlobalAdjointControl ToleranceRefinement StepGridRefinement

@doc """
    ToleranceRefinement

Tighten the solver's local `abstol`/`reltol` and re-solve adaptively until the
estimated endpoint error is at most `gtol`. The default.
""" ToleranceRefinement

@doc """
    StepGridRefinement

Tighten tolerances the same way to find a step grid that meets `gtol`, then return
a solution obtained by re-solving **non-adaptively on exactly that grid**
(`adaptive = false`, stepping on the adjoint-informed `dt`s). Yields a
reproducible fixed-step schedule rather than an adaptive solve.
""" StepGridRefinement

"""
    GlobalAdjoint(
        alg; gtol = nothing, adjoint_alg = alg, sensealg = nothing, samples = 2,
        rng = Random.default_rng(), scope = EndpointError,
        control = ToleranceRefinement, maxiters = 6, safety = 0.8,
        adjoint_abstol, adjoint_reltol
    )

Wrap an ODE algorithm with adjoint-based global error estimation and control.
Set the requested absolute endpoint error with the `gtol` constructor keyword:

```julia
using SciMLSensitivity
solve(prob, GlobalAdjoint(Tsit5(); gtol = 1.0e-6))
```

The algorithm solves the ODE with local tolerances, estimates the 2-norm of the
endpoint error using `samples` orthogonal random projections, and tightens the
local tolerances until the estimate is at most `gtol`. The estimate is
probabilistic for systems with more than one state; the default of two samples
is accurate within a factor of ten with probability greater than 99% under the
small-sample estimate in Cao and Petzold (2004).

The estimate is a dual-weighted residual: for a projection direction `v`, the
error component `⟨v, y(T) - P(T)⟩` equals `∫ λ(t)ᵀ (f(P(t)) - P'(t)) dt`, where
`P` is the dense numerical solution, `d(t) = f(P) - P'` its defect, and `λ` the
adjoint with terminal condition `λ(T) = v`. One backward adjoint solve of
SciMLSensitivity computes it: the defect enters the problem as a scalar forcing
`ε d(t)`, and the sensitivity to `ε` is that integral.

When solved with a `gtol`, the returned solution carries the estimate in its
`global_error` field (`SciMLBase.has_global_error` is `true` for `GlobalAdjoint`).
`scope` ([`GlobalAdjointScope`](@ref)) selects what is estimated:
[`EndpointError`](@ref) (default) fills only `sol.global_error[end]`, while
[`TrajectoryError`](@ref) fills `sol.global_error[i]` at every saved time. The
`TrajectoryError` solution is dense and saved at each step. An event time is saved twice,
with the error before and after the event. The state after each event that changes the
state is saved even if the callback's `save_positions` does not save it.
`control` ([`GlobalAdjointControl`](@ref)) selects how `gtol` is met:
[`ToleranceRefinement`](@ref) (default) tightens tolerances and re-solves
adaptively, while [`StepGridRefinement`](@ref) re-solves non-adaptively on the
accepted step grid. Control always targets the endpoint error estimate.

Omit `gtol` when using the algorithm only with [`adjoint_error_estimate`](@ref).
`maxiters` limits the number of forward-solve refinements, while `safety`
controls each local-tolerance reduction. The `adjoint_abstol` and
`adjoint_reltol` constructor keywords control the reverse-time adjoint solves.

The adjoint machinery lives in a package extension: SciMLSensitivity must be
loaded to solve with `GlobalAdjoint`. `sensealg` selects the adjoint sensitivity
algorithm. The default (`nothing`) is `GaussKronrodAdjoint(autojacvec = ReverseDiffVJP())`:
one backward solve of the dual with the jump terms of the knots and the events, and a
Gauss–Kronrod quadrature of the error integral on each adjoint step. If ReverseDiff
cannot run the model, it uses a numerical VJP with a warning, as `adjoint_sensitivities`
does. The `sensealg` also selects the quadrature:

  - `GaussKronrodAdjoint(...)`: Gauss–Kronrod on each adjoint step (DiffEqCallbacks'
    `IntegratingGKSumCallback`).
  - `GaussAdjoint(...)`: Gauss–Legendre on each adjoint step (`IntegratingSumCallback`), a
    little cheaper. The rule has `(p + 1) ÷ 2` points for `p = alg_order(adjoint_alg)` and
    no error control, so its accuracy depends on the adjoint solver. Use an adjoint solver
    of a fixed order of 5 or higher. With a lower order the estimate is less accurate: with
    Rosenbrock23 (the midpoint rule), it can be wrong by much more than the tolerance. A
    variable-order solver such as FBDF reports order 1, so it also gets the midpoint rule.
    The solve warns about an adjoint solver of an order below 5.
  - `InterpolatingAdjoint(...)`: the same as `GaussKronrodAdjoint` with the same settings.
    Its dual is the same, and its own parameter integral is not used.

The adjoint steps stop at each step end of the forward solve, so the integrand is smooth on
each adjoint step and the fixed quadrature rules are accurate relative to the integral.
Other adjoint methods go to `SciMLSensitivity.adjoint_sensitivities`, without jump terms,
events or DAEs. `adjoint_alg` selects the solver for the reverse-time adjoint problems.

The identity also has a term `-⟨λ(tⱼ), M [P]ⱼ⟩` for each jump of the dense output at a
step end. So solvers with a dense output that is not continuous between steps (for
example Rosenbrock32) are supported.

## Events and DAEs

Events (`ContinuousCallback`, `VectorContinuousCallback`, `DiscreteCallback`) and
semi-explicit mass-matrix DAEs (a diagonal mass matrix of zeros and ones) are supported.
At each event, the adjoint jumps with the saltation matrix `S` of the event, `λ ← Sᵀ λ`.
`S` is the linearized map of an error across the event, with the shift of the event time.
A reset that depends on the time (for example `u[1] = 1 + t` at a `ContinuousCallback`)
moves with that shift, so `S` includes its time derivative.

As in SciMLSensitivity's callback adjoints, the `autojacvec` of the `sensealg` selects how
`Sᵀλ` is computed. With a VJP choice (the default `ReverseDiffVJP()`), ReverseDiff and
ForwardDiff products through the affect and the condition give `Sᵀλ` without `S`. The cost
per event then does not grow with the number of states `n`. An event where the affect or
the condition is not differentiable uses finite differences, with a warning. For a DAE,
the products also go through the algebraic projection after each affect, as a nonlinear
solve that AD differentiates with the implicit function theorem. This needs
SimpleNonlinearSolve, which the DAE initialization of OrdinaryDiffEqNonlinearSolve loads;
without it, a DAE uses finite differences. With `autojacvec = false`, finite differences
of the callbacks give `S`: about `n` runs of the affect and the condition per event, and an
`n × n` matrix.

An affect can change the parameters; the adjoint uses the forward parameters on each
interval between events. An affect can also set a parameter from the state or, at a
continuous event, from the event time (for example `p[1] = -3u[1]`). Then the error of the
state before the event gives an error of that parameter after it. The real parameters that
an affect changes are states with `p' = 0` in the linearization: their dual integrates
`fₚᵀλ` between events and jumps with `S` at the events. This works for a vector of numbers
and for parameters with symbols, such as the discrete parameters of a ModelingToolkit model
(through SymbolicIndexingInterface). A changed integer or `Bool` parameter (a mode) has no
derivative. For a DAE, these events use finite differences for `S`. For other parameter
types, such an affect gives an `ArgumentError`, and a reset to a constant or a counter is
supported. As in SciMLSensitivity, an affect must be a function of the
state, the parameters and the time, and it can run more than once. The trial runs use one
copy of the callbacks for the whole solve. An affect that depends on state kept in the
callback (for example a counter) gives an `ArgumentError`; [`GlobalErrorEstimation`](@ref)
supports such affects.

Like the rest of the estimate, this is a linearization at the forward solution. It assumes
that the true solution has the same sequence of events, so it does not see an event that
the forward solve misses or adds. For a DAE, only the differential components of the error
enter the identity. The constraint at the final time moves an algebraic component of a
projection direction to the differential ones. The adjoint problem has the exact
Jacobian, so any implicit `adjoint_alg` works for a DAE.

Events, DAEs and the jump terms need a `GaussKronrodAdjoint` (the default), `GaussAdjoint`
or `InterpolatingAdjoint` `sensealg` without `checkpointing`, because the adjoint must
follow the stored forward solution.
`StepGridRefinement` does not support callbacks.

This implementation supports forward-time problems with real vector states. The wrapped
solver must provide a dense first-derivative interpolation.

Warnings follow the `verbose` keyword of `solve` (a [`DEVerbosity`](@ref)). The toggle
`global_error_ad_fallback` controls the message when ReverseDiff or ForwardDiff cannot run
the model or a callback, and finite differences or a numerical VJP replace it. The toggle
`global_error_grazing_event` controls the message at an event where the vector field is
tangent to the event surface; the saltation matrix then has no time-shift term. The toggle
`global_error_companion_order` controls the message about a `GaussAdjoint` with an adjoint
solver of an order below 5.

## References

  - Y. Cao and L. Petzold, A posteriori error estimation and global error
    control for ordinary differential equations by the adjoint method, SIAM
    Journal on Scientific Computing 26 (2004).
"""
struct GlobalAdjoint{A, AA, S, R, G, V} <: GlobalDiffEqAlgorithm
    alg::A
    adjoint_alg::AA
    sensealg::S
    samples::Int
    rng::R
    scope::GlobalAdjointScope
    control::GlobalAdjointControl
    gtol::G
    options::V
end

function GlobalAdjoint(
        alg;
        adjoint_alg = alg,
        sensealg = nothing,
        samples = 2,
        rng = Random.default_rng(),
        scope = EndpointError,
        control = ToleranceRefinement,
        gtol = nothing,
        maxiters = 6,
        safety = 0.8,
        adjoint_abstol = gtol === nothing ? 1.0e-10 : min(gtol / 100, 1.0e-10),
        adjoint_reltol = gtol === nothing ? 1.0e-8 : min(gtol / 100, 1.0e-8)
    )
    samples isa Integer || throw(ArgumentError("samples must be an integer"))
    samples > 0 || throw(ArgumentError("samples must be positive"))
    scope isa GlobalAdjointScope ||
        throw(ArgumentError("scope must be EndpointError or TrajectoryError"))
    control isa GlobalAdjointControl ||
        throw(ArgumentError("control must be ToleranceRefinement or StepGridRefinement"))
    (gtol === nothing || _positive_finite_real(gtol)) ||
        throw(ArgumentError("gtol must be a positive finite real number"))
    maxiters isa Integer && maxiters > 0 ||
        throw(ArgumentError("maxiters must be a positive integer"))
    safety isa Real && isfinite(safety) && 0 < safety < 1 ||
        throw(ArgumentError("safety must be between zero and one"))
    _validate_tolerances(adjoint_abstol, adjoint_reltol, "adjoint")
    options = (; maxiters = Int(maxiters), safety, adjoint_abstol, adjoint_reltol)
    return GlobalAdjoint(
        alg, adjoint_alg, sensealg, Int(samples), rng, scope, control, gtol, options
    )
end

# Extension hook: GlobalDiffEqSciMLSensitivityExt adds a method for this when
# SciMLSensitivity is loaded.
function _adjoint_defect_projection end

_adjoint_ext_loaded() = !isempty(methods(_adjoint_defect_projection))

function _require_adjoint_ext()
    _adjoint_ext_loaded() || throw(
        ArgumentError(
            "GlobalAdjoint requires the SciMLSensitivity extension: run " *
                "`using SciMLSensitivity` before solving"
        )
    )
    return nothing
end

function _resolve_sensealg(alg::GlobalAdjoint)
    _require_adjoint_ext()
    return alg.sensealg
end

# The events follow the VJP choice of the adjoint method, as in SciMLSensitivity's callback
# adjoints: `autojacvec = false` gives the finite-difference saltation matrix, and any other
# choice a ReverseDiff VJP (see `_saltation_vjp`).
function _event_vjp(alg::GlobalAdjoint)
    sensealg = alg.sensealg
    sensealg === nothing && return true
    return !hasproperty(sensealg, :autojacvec) || sensealg.autojacvec !== false
end

# Only the default, GaussAdjoint, GaussKronrodAdjoint and InterpolatingAdjoint (methods in
# the extension) support DAEs and events that change the state. The others use
# `adjoint_sensitivities` without event terms.
_supports_events(sensealg) = sensealg === nothing

# The order `p` that sets the Gauss rule of the error integral, or `nothing` for a rule with
# error control. The extension adds a method for GaussAdjoint.
_gauss_rule_order(sensealg, adjoint_alg) = nothing

# GaussAdjoint integrates the error with DiffEqCallbacks' `IntegratingSumCallback`, which
# uses (p + 1) ÷ 2 Gauss points for p = `alg_order(adjoint_alg)` and has no error control.
# The integrand has much cancellation inside a step, so below p = 5 the estimate can be much
# less accurate: with Rosenbrock23 (the midpoint rule), it was wrong by up to 100 %. A
# variable-order solver (FBDF, QNDF) reports p = 1, so it gets the midpoint rule too.
function _warn_if_low_order_quadrature(alg::GlobalAdjoint, kwargs)
    order = _gauss_rule_order(alg.sensealg, alg.adjoint_alg)
    (order === nothing || order >= 5) && return nothing
    @SciMLMessage(
        "GlobalAdjoint: GaussAdjoint integrates the error with (p + 1) ÷ 2 Gauss points for " *
            "p = alg_order(adjoint_alg), and $(nameof(typeof(alg.adjoint_alg))) has order " *
            "$order (a variable-order solver reports its lowest order), which can give a poor " *
            "estimate. Use GaussKronrodAdjoint (the default) or an `adjoint_alg` of a fixed " *
            "order of 5 or higher.",
        _verbosity(kwargs), :global_error_companion_order
    )
    return nothing
end

SciMLBase.allows_arbitrary_number_types(::GlobalAdjoint) = false
SciMLBase.allowscomplex(::GlobalAdjoint) = false
SciMLBase.isautodifferentiable(::GlobalAdjoint) = false
# As for GlobalErrorEstimation: without these traits, an implicit inner solver (needed for
# a DAE) finds no dual signature in the wrapper of `f`.
SciMLBase.forwarddiffs_model(alg::GlobalAdjoint) = SciMLBase.forwarddiffs_model(alg.alg)
SciMLBase.forwarddiff_chunksize(alg::GlobalAdjoint) = SciMLBase.forwarddiff_chunksize(alg.alg)
SciMLBase.has_global_error(::GlobalAdjoint) = true

function _validate_adjoint_problem(prob)
    prob.u0 isa AbstractVector{<:AbstractFloat} ||
        throw(ArgumentError("GlobalAdjoint requires a real floating-point vector state"))
    isempty(prob.u0) && throw(ArgumentError("GlobalAdjoint requires a nonempty state"))
    prob.tspan[1] < prob.tspan[2] ||
        throw(ArgumentError("GlobalAdjoint requires a forward-time ODEProblem"))
    _semiexplicit_components(prob, "GlobalAdjoint")
    return nothing
end

function _validate_adjoint_solution(sol)
    SciMLBase.successful_retcode(sol) ||
        throw(ErrorException("the forward solve failed with retcode $(sol.retcode)"))
    _validate_adjoint_problem(sol.prob)
    length(sol.t) >= 2 ||
        throw(ArgumentError("the forward solution must save at least its two endpoints"))
    return nothing
end

function _orthogonal_directions(u0, requested_samples, rng)
    sample_count = min(requested_samples, length(u0))
    T = eltype(u0)
    directions = Vector{Vector{T}}()
    sizehint!(directions, sample_count)

    for _ in 1:sample_count
        accepted = false
        for _ in 1:10
            direction = T[Base.randn(rng) for _ in eachindex(u0)]
            for _ in 1:2, previous in directions
                direction .-= LinearAlgebra.dot(previous, direction) .* previous
            end
            direction_norm = LinearAlgebra.norm(direction)
            if direction_norm > sqrt(eps(T))
                push!(directions, direction ./ direction_norm)
                accepted = true
                break
            end
        end
        accepted || error("failed to generate orthogonal random directions")
    end

    return directions
end

function _sphere_projection_expectation(dimension, ::Type{T}) where {T}
    dimension > 0 || throw(ArgumentError("dimension must be positive"))
    if dimension == 1
        return one(T)
    end

    expectation = isodd(dimension) ? one(T) : T(2) / T(pi)
    first_numerator = isodd(dimension) ? 1 : 2
    for numerator in first_numerator:2:(dimension - 2)
        expectation *= T(numerator) / T(numerator + 1)
    end
    return expectation
end

# `data` is the recorded forward solve (`_recorded_forward_solve`). `terminal_index` is the
# saved entry whose error is estimated.
function _adjoint_error_estimate(
        data, alg, directions;
        adjoint_abstol, adjoint_reltol, terminal_index = lastindex(data.sol.t)
    )
    sol = data.sol
    sensealg = _resolve_sensealg(alg)
    T = eltype(sol.prob.u0)
    sample_count = length(directions)
    factor = _sphere_projection_expectation(sample_count, T) /
        _sphere_projection_expectation(length(sol.prob.u0), T)
    projections = map(directions) do direction
        _adjoint_defect_projection(
            data, sensealg, alg.adjoint_alg, direction;
            abstol = adjoint_abstol, reltol = adjoint_reltol, terminal_index
        )
    end
    return factor * LinearAlgebra.norm(projections)
end

# Per-time global error along the trajectory: the estimate at each saved time,
# obtained by placing the adjoint's discrete cost at that time. `sol.t[1]` (the
# initial time) carries no error. At an event time, the first entry has the error before
# the event and the second the error after it.
function _adjoint_trajectory_errors(data, alg, directions; adjoint_abstol, adjoint_reltol)
    sol = data.sol
    errors = zeros(eltype(sol.prob.u0), length(sol.t))
    for j in 2:length(sol.t)
        # The true solution starts at the saved state, even if a callback initialization
        # changed it.
        sol.t[j] == sol.t[1] && continue
        errors[j] = _adjoint_error_estimate(
            data, alg, directions;
            adjoint_abstol, adjoint_reltol, terminal_index = j
        )
    end
    return errors
end

# Re-solve non-adaptively on exactly `grid`, stepping on its `dt`s. Produces a
# dense solution saved at every grid point, matching the adaptive solve's steps.
function _solve_on_grid(prob, inner_alg, grid, args...; abstol, reltol)
    dts = diff(grid)
    integrator = SciMLBase.init(
        prob, inner_alg, args...;
        adaptive = false, dt = dts[1], dense = true,
        save_everystep = true, save_start = true, save_end = true,
        abstol, reltol
    )
    for dt in dts
        SciMLBase.set_proposed_dt!(integrator, dt)
        SciMLBase.step!(integrator)
    end
    sol = integrator.sol
    if !SciMLBase.successful_retcode(sol) && integrator.t >= grid[end]
        sol = @set sol.retcode = SciMLBase.ReturnCode.Success
    end
    return sol
end

const _DENSE_SOLVE_KWARGS = (;
    dense = true,
    save_everystep = true,
    save_start = true,
    save_end = true,
    saveat = (),
    save_idxs = nothing,
)

"""
    adjoint_error_estimate(prob, alg::GlobalAdjoint; abstol = 1.0e-6, reltol = 1.0e-3, kwargs...)

Solve an ODE problem and estimate the 2-norm of its global error at the final
time. The estimate evaluates the dense interpolation defect and projects it
through reverse-time adjoints constructed by SciMLSensitivity, which must be
loaded to enable the implementation.

`abstol` and `reltol` control the forward solve. `adjoint_abstol` and
`adjoint_reltol` control the reverse-time adjoint solves. The random directions
come from `alg.rng`; their number is `alg.samples`, capped at the state
dimension.
"""
function adjoint_error_estimate(
        prob::SciMLBase.AbstractODEProblem, alg::GlobalAdjoint, args...;
        abstol = 1.0e-6,
        reltol = 1.0e-3,
        adjoint_abstol = alg.options.adjoint_abstol,
        adjoint_reltol = alg.options.adjoint_reltol,
        kwargs...
    )
    _require_adjoint_ext()
    _validate_adjoint_problem(prob)
    _warn_if_low_order_quadrature(alg, kwargs)
    data = _recorded_forward_solve(prob, alg, args...; abstol, reltol, kwargs...)
    _validate_adjoint_solution(data.sol)
    directions = _orthogonal_directions(prob.u0, alg.samples, alg.rng)
    return _adjoint_error_estimate(data, alg, directions; adjoint_abstol, adjoint_reltol)
end

# Endpoint-mode global error: a vector aligned with the saved times carrying the
# estimated endpoint 2-norm in the final slot (earlier times are not estimated in
# endpoint mode).
function _endpoint_global_error(sol, estimate)
    global_error = zeros(typeof(estimate), length(sol.t))
    global_error[end] = estimate
    return global_error
end

function SciMLBase.__solve(
        prob::SciMLBase.AbstractODEProblem, alg::GlobalAdjoint, args...;
        abstol = something(alg.gtol, 1.0e-6),
        reltol = something(alg.gtol, 1.0e-3),
        kwargs...
    )
    alg.gtol === nothing &&
        throw(ArgumentError("GlobalAdjoint requires a positive `gtol` constructor keyword"))
    _require_adjoint_ext()
    _validate_tolerances(abstol, reltol, "local")
    _validate_adjoint_problem(prob)
    _warn_if_low_order_quadrature(alg, kwargs)

    alg.control === StepGridRefinement && _has_callbacks(kwargs) && throw(
        ArgumentError("GlobalAdjoint does not support StepGridRefinement with callbacks")
    )
    # As for GlobalErrorEstimation: the solve pipeline has already merged the problem's
    # callback into `kwargs`, so remove it from the problem.
    prob = @set prob.kwargs = _without_callback(prob.kwargs)
    gtol = alg.gtol
    options = alg.options
    directions = _orthogonal_directions(prob.u0, alg.samples, alg.rng)
    local_abstol = abstol
    local_reltol = reltol
    last_estimate = oftype(float(gtol), Inf)

    for _ in 1:options.maxiters
        trial = _recorded_forward_solve(
            prob, alg, args...;
            abstol = local_abstol, reltol = local_reltol, _with_copied_callback(kwargs)...
        )
        trial_sol = trial.sol
        _validate_adjoint_solution(trial_sol)
        last_estimate = _adjoint_error_estimate(
            trial, alg, directions;
            adjoint_abstol = options.adjoint_abstol, adjoint_reltol = options.adjoint_reltol
        )
        isfinite(last_estimate) ||
            throw(ErrorException("the adjoint global error estimate is not finite"))

        if last_estimate <= gtol
            # The final solution reproduces the accepted grid non-adaptively
            # (StepGridRefinement) or re-solves adaptively with the user's saving
            # options (ToleranceRefinement). TrajectoryError needs the dense,
            # every-step solution to estimate along the whole path.
            final_data = nothing
            final_sol = if alg.control === StepGridRefinement
                _solve_on_grid(
                    prob, alg.alg, trial_sol.t, args...;
                    abstol = local_abstol, reltol = local_reltol
                )
            elseif alg.scope === TrajectoryError
                final_data = _recorded_forward_solve(
                    prob, alg, args...; abstol = local_abstol, reltol = local_reltol, kwargs...
                )
                final_data.sol
            else
                SciMLBase.solve(
                    prob, alg.alg, args...;
                    abstol = local_abstol, reltol = local_reltol, kwargs...
                )
            end
            global_error = if alg.scope === TrajectoryError
                # StepGridRefinement has no callbacks, so no recorded data.
                data = final_data === nothing ? _unrecorded_data(prob, final_sol, _verbosity(kwargs)) : final_data
                _adjoint_trajectory_errors(
                    data, alg, directions;
                    adjoint_abstol = options.adjoint_abstol,
                    adjoint_reltol = options.adjoint_reltol
                )
            else
                _endpoint_global_error(final_sol, last_estimate)
            end
            return @set final_sol.global_error = global_error
        end

        tolerance_scale = min(0.5, options.safety * gtol / last_estimate)
        local_abstol *= tolerance_scale
        local_reltol *= tolerance_scale
        iszero(local_abstol) && iszero(local_reltol) &&
            throw(ErrorException("local tolerances underflowed during global error control"))
    end

    throw(
        ErrorException(
            "failed to meet gtol=$(gtol) after $(options.maxiters) iterations; " *
                "last estimated global error was $(last_estimate)"
        )
    )
end
