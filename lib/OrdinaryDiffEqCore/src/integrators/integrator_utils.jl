# Noise interface functions — no-ops when W/P are nothing (pure ODE).
# StochasticDiffEq extends these with methods for NoiseProcess types.
"""
    accept_noise!(W, dt, u, p, setup)

Advance/accept the noise process `W` over the accepted step of size `dt` (the
Brownian bridge/random values for `[t, t+dt]` are committed). No-op when `W` is
`nothing` (pure ODE). Extended by StochasticDiffEq for `NoiseProcess` types.
"""
accept_noise!(::Nothing, args...) = nothing
"""
    reject_noise!(W, dt, u, p)

Roll back the noise process `W` after a rejected step of size `dt` so it can be
re-sampled consistently on the retry. No-op when `W` is `nothing`.
"""
reject_noise!(::Nothing, args...) = nothing
"""
    save_noise!(W)

Persist the current value of the noise process `W` into its saved history. No-op
when `W` is `nothing`.
"""
save_noise!(::Nothing) = nothing
"""
    noise_curt(W)

Return the current time of the noise process `W`, or `nothing` when `W` is
`nothing`. Used to check whether the noise has already advanced to the current
integrator time.
"""
noise_curt(::Nothing) = nothing
"""
    is_noise_saveable(W) -> Bool

Return whether the noise process `W` supports saving its trajectory
(`false` when `W` is `nothing`).
"""
is_noise_saveable(::Nothing) = false
"""
    reinit_noise!(W, dt)

Reset the noise process `W` to its initial state for a fresh integration with step
`dt` (used by `reinit!`). No-op when `W` is `nothing`.
"""
reinit_noise!(::Nothing, dt) = nothing

# Noise field accessors — safe for any integrator type.
# ODEIntegrator has W/P/sqdt; other integrators (DDEIntegrator) don't.
@inline _get_W(integrator) = hasfield(typeof(integrator), :W) ? getfield(integrator, :W) : nothing
@inline _get_P(integrator) = hasfield(typeof(integrator), :P) ? getfield(integrator, :P) : nothing

# `fix_dt_at_bounds!`/`modify_dt_for_tstops!` can shorten `dt` after the pending
# noise increment was already drawn for the longer step (e.g. `add_tstop!` called
# between `init` and the first `step!`). Shrinking the step from the same start
# time is exactly the situation a step rejection describes, so reuse the rejection
# path: it bridges the drawn increment down to `dt` and keeps the remainder of the
# path on the RSWM stack. Growing the step cannot be bridged, so the increment is
# left alone; `perform_step!` then sees the noise the process was already
# committed to.
function shrink_noise_to_integrator_dt!(integrator)
    W = _get_W(integrator)
    isnothing(W) && return nothing
    if abs(integrator.dt) < abs(W.dt)
        reject_noise!(W, integrator.dt, integrator.u, integrator.p)
        reject_noise!(_get_P(integrator), integrator.dt, integrator.u, integrator.p)
        integrator.sqdt = integrator.tdir * sqrt(abs(integrator.dt))
    end
    return nothing
end

# Trait: does the integrator+solution support dense output k-array storage?
# True for ODEIntegrator (has integrator.k and sol.k), false for SDEIntegrator
# (no integrator.k) and RODESolution/DAESolution (no sol.k).
@inline _has_ks(integrator) = hasfield(typeof(integrator), :k) && hasfield(typeof(integrator.sol), :k)

function save_idxsinitialize(
        integrator, cache::OrdinaryDiffEqCache,
        ::Type{uType}
    ) where {uType}
    error("This algorithm does not have an initialization function")
end

function loopheader!(integrator, step_completed = true)
    # Apply right after iterators / callbacks

    # Manual derivative_discontinuity! (any iter, including after the first step)
    # must reinit DAEs *before* accept/update_uprev, otherwise a broken u is
    # committed into uprev (#3932). Callbacks already call initialize_dae! via
    # reeval_internals_due_to_modification! and leave reeval_fsal=true; skip
    # those so we do not double-init.
    if step_completed && integrator.derivative_discontinuity && !integrator.reeval_fsal
        on_derivative_discontinuity_at_init!(integrator)
    end

    # Accept or reject the step
    accepted = false
    if !step_completed
        if integrator.accept_step
            apply_step!(integrator, false)
            accepted = true
        else
            handle_step_rejection!(integrator)
        end
    elseif integrator.iter > 0
        if (!integrator.force_stepfail) &&
                (
                !integrator.opts.adaptive || integrator.accept_step ||
                    isaposteriori(integrator.alg)
            )
            # ACCEPT
            @SciMLMessage(
                lazy"Step accepted: t = $(integrator.t), dt = $(integrator.dt), EEst = $(get_EEst(integrator))",
                integrator.opts.verbose, :step_accepted
            )
            integrator.success_iter += 1
            apply_step!(integrator)
            accepted = true
        elseif (
                integrator.opts.adaptive && !integrator.accept_step &&
                    !isaposteriori(integrator.alg)
            ) ||
                integrator.force_stepfail
            # REJECT
            handle_step_rejection!(integrator)
        end
    end

    integrator.iter += 1
    choose_algorithm!(integrator, integrator.cache)
    _prepare_dt_at_bounds!(integrator)
    # `apply_step!` already recorded it for an accepted step, before shortening `dt`.
    accepted || _set_dt_before_tstop!(integrator, integrator.dt)
    modify_dt_for_tstops!(integrator)
    shrink_noise_to_integrator_dt!(integrator)
    integrator.force_stepfail = false
    return nothing
end

# Handles step rejection in loopheader: adjust dt, reject noise, and call post_step_reject!.
function handle_step_rejection!(integrator)
    @SciMLMessage(
        lazy"Step rejected: t = $(integrator.t), EEst = $(get_EEst(integrator))",
        integrator.opts.verbose, :step_rejected
    )
    if integrator.isout
        integrator.dt = integrator.dt * get_qmin(integrator)
    elseif !integrator.force_stepfail
        step_reject_controller!(integrator, integrator.alg)
    end
    # Noise rejection (no-op when W/P are nothing for pure ODE)
    W = _get_W(integrator)
    if !isnothing(W)
        _prepare_dt_at_bounds!(integrator)
        modify_dt_for_tstops!(integrator)
        reject_noise!(W, integrator.dt, integrator.u, integrator.p)
        reject_noise!(_get_P(integrator), integrator.dt, integrator.u, integrator.p)
        integrator.sqdt = integrator.tdir * sqrt(abs(integrator.dt))
    end
    return post_step_reject!(integrator)
end

# Called after step rejection handling. Override for DDE discontinuity handling.
post_step_reject!(integrator) = nothing

# Called when derivative_discontinuity! was set manually (not via a callback that
# already ran reeval_internals_due_to_modification!). Runs for any iter, including
# after the first step (#3932). For SDE: isdae=false skips DAE re-init;
# isfsal=false makes update_fsal! a no-op.
function on_derivative_discontinuity_at_init!(integrator)
    if integrator.isdae
        SciMLBase.initialize_dae!(integrator)
    end
    update_uprev!(integrator)
    return update_fsal!(integrator)
end

"""
    apply_step!(integrator)

Commit an accepted step: copy `u` into `uprev`, advance `dt` to the proposed step
size (if allowed), refresh the FSAL derivative, shorten `dt` to the next `tstop`,
and accept any noise process. Called by the integrator loop after a step is
accepted.
"""
function apply_step!(integrator, step_completed = true)
    # Downstream packages specialize the one-argument `update_uprev!` and `update_fsal!`.
    # A clock-only advance computes no new state, so it keeps the extrapolation history.
    if step_completed || !alg_extrapolates(integrator.alg)
        update_uprev!(integrator)
    else
        copy_to_uprev!(integrator)
    end

    #Update dt if adaptive or if fixed and the dt is allowed to change
    if integrator.opts.adaptive || integrator.dtchangeable
        integrator.dt = integrator.dtpropose
    elseif integrator.dt != integrator.dtpropose && !integrator.dtchangeable
        error("The current setup does not allow for changing dt.")
    end
    _set_dt_before_tstop!(integrator, integrator.dt)

    if step_completed
        update_fsal!(integrator)
    else
        update_fsal!(integrator, false)
    end

    # Shorten dt to hit the next tstop after update_fsal!, which for DDEs calls
    # handle_discontinuities! using integrator.dt to track propagated discontinuities
    # in the interval [t, t+dt]. Must come after update_fsal! but before
    # noise acceptance so that SDE noise sees the tstop-adjusted dt.
    modify_dt_for_tstops!(integrator)

    # Noise acceptance (no-op when W/P are nothing for pure ODE)
    W = _get_W(integrator)
    accept_noise!(W, integrator.dt, integrator.u, integrator.p, true)
    accept_noise!(_get_P(integrator), integrator.dt, integrator.u, integrator.p, true)
    if !isnothing(W)
        integrator.dt = W.dt  # RSWM readback
        integrator.sqdt = @fastmath integrator.tdir * sqrt(abs(integrator.dt))
    end

    return nothing
end

# `step_limiter` is applied centrally, once per accepted step, for every method
# (stage limiters are applied per stage inside `perform_step!`). Applying it here
# rather than inside each `perform_step!` keeps a single application point and
# avoids double application when a method borrows another's `perform_step!` (e.g.
# multistep startup steps). A non-trivial step limiter can modify the endpoint, so
# the FSAL derivative must be refreshed before the next step.
@inline function apply_solve_step_limiter!(integrator, t)
    step_limiter! = integrator.opts.step_limiter!
    step_limiter!(integrator.u, integrator, integrator.p, t)
    step_limiter! !== trivial_limiter! && (integrator.reeval_fsal = true)
    return nothing
end

function update_fsal!(integrator, step_completed = true)
    if has_discontinuity(integrator) &&
            first_discontinuity(integrator) == integrator.tdir * integrator.t
        handle_discontinuities!(integrator)
        shift_past_discontinuity!(integrator)
        get_current_isfsal(integrator.alg, integrator.cache) && reset_fsal!(integrator)
    elseif all_fsal(integrator.alg, integrator.cache) ||
            get_current_isfsal(integrator.alg, integrator.cache)
        if integrator.reeval_fsal || integrator.derivative_discontinuity ||
                (isdp8(integrator.alg) && !integrator.opts.calck) ||
                (
                only_diagonal_mass_matrix(integrator.alg) &&
                    !integrator.opts.adaptive
            )
            reset_fsal!(integrator)
        elseif step_completed
            if isinplace(integrator.sol.prob)
                recursivecopy!(integrator.fsalfirst, integrator.fsallast)
            else
                integrator.fsalfirst = integrator.fsallast
            end
        end
    end
    return nothing
end

"""
    last_step_failed(integrator) -> Bool

Return whether the previous step failed and cannot be retried adaptively (i.e. the
step failed while `adaptive` is `false`). Used by the iterator interface to decide
whether to stop.
"""
function last_step_failed(integrator::ODEIntegrator)
    return integrator.last_stepfail && !integrator.opts.adaptive
end

"""
    mark_singular_stepfail!(integrator)

Record that the current step attempt failed due to a singular matrix, Jacobian,
or matrix pencil so `SciMLBase.check_error` can surface `ReturnCode.Singular` if
step shrinkage or retry cannot recover.
"""
mark_singular_stepfail!(integrator::ODEIntegrator) = (integrator.singular_stepfail = true; nothing)
mark_singular_stepfail!(integrator) = nothing

"""
    clear_singular_stepfail!(integrator)

Reset the per-attempt `singular_stepfail` flag on `integrator` before starting a
new step or fresh-Jacobian retry.
"""
clear_singular_stepfail!(integrator::ODEIntegrator) = (integrator.singular_stepfail = false; nothing)
clear_singular_stepfail!(integrator) = nothing

"""
    _step_reciprocal_overflows(dt) -> Bool

Check whether a finite floating-point step scale has a nonfinite reciprocal in
its underlying numeric type.
"""
@inline function _step_reciprocal_overflows(dt)
    dt_val = constvalue(dt)
    T = typeof(real(one(dt_val)))
    return T <: AbstractFloat && isfinite(dt_val) && !isfinite(inv(dt_val))
end

"""
    _singular_retry_overflows(dt, cache) -> Bool

Check whether the proposed retry would overflow the time coefficients in an
implicit solve. Solver caches can specialize this for the scales used to form
the iteration matrix and evaluate the stages.
"""
function _singular_retry_overflows(dt, cache)
    if hasfield(typeof(cache), :nlsolver) && cache.nlsolver isa AbstractNLSolver
        return _singular_retry_overflows(dt, cache.nlsolver)
    end
    if hasfield(typeof(cache), :nlsolvers) && cache.nlsolvers isa AbstractVector{<:AbstractNLSolver}
        return any(solver -> _singular_retry_overflows(dt, solver), cache.nlsolvers)
    end
    return _step_reciprocal_overflows(dt)
end

function _singular_retry_cannot_advance(integrator)
    (; dt, cache) = integrator
    dt_val = constvalue(dt)
    isfinite(dt_val) || return false
    # A proposal that rounds to the current time can still let the controller grow the step.
    iszero(dt_val) && return true
    active_cache = unwrap_cache(integrator, cache isa CompositeCache && cache.current == 2)
    return _singular_retry_overflows(dt_val, active_cache)
end

function SciMLBase.check_error(integrator::ODEIntegrator)
    if integrator.sol.retcode ∉ (ReturnCode.Success, ReturnCode.Default)
        return integrator.sol.retcode
    end
    step_accepted = !hasproperty(integrator, :accept_step) || integrator.accept_step
    if integrator.singular_stepfail && !step_accepted &&
            integrator.opts.adaptive && _singular_retry_cannot_advance(integrator)
        SciMLBase.report_integrator_failure(integrator, Val(:dt_epsilon))
        return ReturnCode.Singular
    end
    if integrator.iter > 0 && integrator.iter <= integrator.opts.maxiters &&
            integrator.t isa AbstractFloat && iszero(integrator.dt) &&
            !integrator.next_step_tstop && has_tstop(integrator)
        SciMLBase.report_integrator_failure(integrator, Val(:dt_min_unstable))
        return ReturnCode.DtLessThanMin
    end
    (; t, dt, opts) = integrator
    if opts.adaptive && !opts.force_dtmin && integrator.iter <= opts.maxiters &&
            t isa AbstractFloat && dt isa AbstractFloat &&
            (abs(dt) == abs(opts.dtmin) || (!step_accepted && abs(dt) <= eps(t)))
        elapsed = abs(step_end_time(integrator, t + dt) - t)
        if !iszero(elapsed) && abs(opts.dtmin) <= elapsed <= abs(opts.dtmax) &&
                abs(opts.dtmin) <= abs(dt) <= abs(opts.dtmax)
            if step_accepted
                if opts.unstable_check(dt, integrator.u, integrator.p, t)
                    SciMLBase.report_integrator_failure(integrator, Val(:instability))
                    return ReturnCode.Unstable
                end
                return ReturnCode.Success
            end
            # accept_step is still false before the first numerical attempt.
            if integrator.iter <= 1 && !integrator.singular_stepfail &&
                    integrator.stats.naccept == 0 && integrator.stats.nreject == 0
                return ReturnCode.Success
            end
        end
    end
    code = invoke(SciMLBase.check_error, Tuple{SciMLBase.DEIntegrator}, integrator)
    if integrator.singular_stepfail && !step_accepted &&
            code in (ReturnCode.DtLessThanMin, ReturnCode.Unstable, ReturnCode.ConvergenceFailure)
        return ReturnCode.Singular
    end
    return code
end

@inline function SciMLBase.report_integrator_failure(
        integrator::ODEIntegrator, reason::Val{failure}
    ) where {failure}
    if integrator.singular_stepfail && !integrator.accept_step &&
            failure in (:dt_min_unstable, :dt_epsilon, :newton_convergence)
        @SciMLMessage(
            () -> "A singular matrix prevented a solver step at t=$(integrator.t).",
            integrator.opts.verbose, failure
        )
        return nothing
    end
    return invoke(
        SciMLBase.report_integrator_failure, Tuple{SciMLBase.DEIntegrator, typeof(reason)},
        integrator, reason
    )
end

# Accessor functions for tstop flag fields with fallbacks for non-ODE integrators
# (e.g. DDEIntegrator in DelayDiffEq.jl which doesn't have these fields)
_get_next_step_tstop(integrator::ODEIntegrator) = integrator.next_step_tstop
_get_next_step_tstop(integrator) = false

function _set_tstop_flag!(integrator::ODEIntegrator, is_tstop::Bool, target = nothing)
    integrator.next_step_tstop = is_tstop
    if is_tstop && target !== nothing
        integrator.tstop_target = target
    end
    return nothing
end
_set_tstop_flag!(integrator, is_tstop::Bool, target = nothing) = nothing

_get_tstop_target(integrator::ODEIntegrator) = integrator.tstop_target

# `modify_dt_for_tstops!` runs in both `apply_step!` and `loopheader!`, so by the time a step is
# taken `dtpropose` already holds the shortened step; `dt_before_tstop` is recorded before either.
function _set_dt_before_tstop!(integrator::ODEIntegrator, dt)
    integrator.dt_before_tstop = dt
    return nothing
end
_set_dt_before_tstop!(integrator, dt) = nothing

function _dt_shortened_for_tstop(integrator::ODEIntegrator)
    (
        integrator.resume_dt_after_tstop && _get_next_step_tstop(integrator) &&
            !integrator.is_disco_step &&
            get_current_resumes_dt_after_tstop(integrator.alg, integrator.cache)
    ) || return nothing
    dt = integrator.tdir * min(abs(integrator.dt_before_tstop), abs(integrator.opts.dtmax))
    return abs(dt) > abs(integrator.dt) ? dt : nothing
end
_dt_shortened_for_tstop(integrator) = nothing

# The controller's factor `dtnew / accepted_dt` from the shortened landing step is applied to
# the step it had asked for, but only to shrink it: a short step's small error does not justify
# growing past that request. The result is never smaller than the controller's own `dtnew`.
function _resume_dt_after_tstop(accepted_dt, dt_before_tstop, dtnew)
    factor = min(one(dtnew / accepted_dt), dtnew / accepted_dt)
    resumed = dt_before_tstop * factor
    return abs(resumed) > abs(dtnew) ? oftype(dtnew, resumed) : dtnew
end

_step_roundoff(dt) = 16 * eps(abs(dt))

function _can_snap_to_tstop(t, tstop, nominal_dt, distance, adaptive)
    (t isa AbstractFloat && isfinite(t) && isfinite(tstop)) || return false
    gap = distance - nominal_dt
    clock_tick = eps(max(abs(t), abs(tstop)))
    if adaptive
        return gap <= min(16 * clock_tick, _step_roundoff(nominal_dt))
    end
    # Accumulated fixed-grid drift can span many ticks. A stop must still be
    # closer to the end of this grid step than to the end of the next one.
    return gap <= 100 * clock_tick && gap < nominal_dt / 2
end

# Align `dt` to the increment `tend - t` of a representable floating-point
# endpoint `tend` in direction `tdir`. `tend` never exceeds `dtmax_abs` or
# crosses `tdir_tstop` when provided; those upper bounds take priority over
# `dtmin_abs` when no representable endpoint fits in `[dtmin_abs, upper]`.
# With `allow_round_up = false`, rounding also does not enlarge `|dt|` past its
# input magnitude (so rejected steps make progress and `dt` is never inflated).
function _clock_aligned_dt(
        t, tdir, dt, dtmin_abs, dtmax_abs, tdir_tstop = nothing;
        allow_round_up::Bool = true
    )
    (t isa AbstractFloat && dt isa AbstractFloat && isfinite(t) && isfinite(dt)) || return dt
    iszero(dt) && return dt
    tdir_pos = tdir > 0
    hard_upper = dtmax_abs
    if tdir_tstop !== nothing && isfinite(tdir_tstop)
        dist = tdir_tstop - tdir * t
        if dist >= zero(dist)
            hard_upper = min(hard_upper, dist)
        end
    end
    round_upper = allow_round_up ? hard_upper : min(hard_upper, abs(dt))
    mag = min(max(abs(dt), dtmin_abs), round_upper)
    dt_clamped = tdir * mag
    tend = t + dt_clamped
    isfinite(tend) || return dt_clamped
    if tend != t && (
            abs(tend - t) > round_upper ||
                (tdir_tstop !== nothing && isfinite(tdir_tstop) && tdir * tend > tdir_tstop)
        )
        tend = tdir_pos ? prevfloat(tend) : nextfloat(tend)
    end
    if abs(tend - t) < dtmin_abs
        cand = tdir_pos ? nextfloat(tend) : prevfloat(tend)
        if isfinite(cand) && abs(cand - t) <= round_upper &&
                (tdir_tstop === nothing || !isfinite(tdir_tstop) || tdir * cand <= tdir_tstop)
            tend = cand
        end
    end
    return oftype(dt, tend - t)
end

_retrying_step(integrator::ODEIntegrator) = integrator.iter > 1 && !integrator.accept_step
_retrying_step(integrator) = false

function _align_non_snapping_dt(integrator, dt, tdir_tstop, dtmax_abs)
    (; t, tdir) = integrator
    if t isa AbstractFloat && dt isa AbstractFloat && isfinite(t) && isfinite(dt)
        tend = t + dt
        elapsed = tend - t
        if isfinite(tend) && (
                abs(elapsed) > dtmax_abs || tdir * tend > tdir_tstop ||
                    (integrator isa ODEIntegrator && iszero(elapsed)) ||
                    (
                    integrator.opts.adaptive && integrator isa ODEIntegrator &&
                        (
                        abs(elapsed) < abs(integrator.opts.dtmin) ||
                            (isnothing(integrator.W) && abs(elapsed - dt) > _step_roundoff(dt))
                    )
                )
            )
            return _clock_aligned_dt(
                t, tdir, dt, timedepentdtmin(integrator), dtmax_abs, tdir_tstop;
                allow_round_up = integrator.opts.adaptive && !_retrying_step(integrator)
            )
        end
    end
    return dt
end

function _prepare_tstop_step(integrator, tdir_tstop, nominal_dt)
    (; t, tdir, opts) = integrator
    distance = abs(tdir_tstop - tdir * t)
    dtmax_abs = opts.adaptive || integrator isa ODEIntegrator ? abs(opts.dtmax) : distance
    snapping = distance <= dtmax_abs && (
        distance <= nominal_dt ||
            (!_retrying_step(integrator) && _can_snap_to_tstop(t, tdir_tstop, nominal_dt, distance, opts.adaptive))
    )
    if distance > dtmax_abs && integrator isa ODEIntegrator && integrator.dtchangeable &&
            isnothing(integrator.W) && !_retrying_step(integrator) &&
            _can_snap_to_tstop(t, tdir_tstop, min(nominal_dt, dtmax_abs), distance, false) &&
            get_current_has_stiff_interpolation(integrator.alg, integrator.cache)
        # Split a capped landing so the final dense interval does not collapse to roundoff.
        midpoint = t + tdir * (distance / 2)
        first_dt = midpoint - t
        final_dt = tdir * tdir_tstop - midpoint
        if timedepentdtmin(integrator) <= tdir * first_dt <= dtmax_abs &&
                timedepentdtmin(midpoint, opts.dtmin) <= tdir * final_dt <= dtmax_abs
            return first_dt, false
        end
    end
    dt = tdir * min(nominal_dt, distance)
    return snapping ? (dt, true) : (_align_non_snapping_dt(integrator, dt, tdir_tstop, dtmax_abs), false)
end

function modify_dt_for_tstops!(integrator)
    if has_tstop(integrator)
        tdir_t = integrator.tdir * integrator.t
        tdir_tstop = first_tstop(integrator)
        distance_to_tstop = abs(tdir_tstop - tdir_t)

        if integrator.opts.adaptive
            original_dt = abs(integrator.dt)
            integrator.dtpropose = integrator.tdir * original_dt
            integrator.dt, snapping = _prepare_tstop_step(integrator, tdir_tstop, original_dt)
            _set_tstop_flag!(integrator, snapping, integrator.tdir * tdir_tstop)
        elseif iszero(integrator.dtcache) && integrator.dtchangeable
            integrator.dt = integrator.tdir * distance_to_tstop
            _set_tstop_flag!(
                integrator, true, integrator.tdir * tdir_tstop
            )
        elseif integrator.dtchangeable && !integrator.force_stepfail
            # always try to step! with dtcache, but lower if a tstop
            # however, if force_stepfail then don't set to dtcache, and no tstop worry
            integrator.dt, snapping = _prepare_tstop_step(integrator, tdir_tstop, abs(integrator.dtcache))
            _set_tstop_flag!(integrator, snapping, integrator.tdir * tdir_tstop)
        else
            _set_tstop_flag!(integrator, false)
        end
    else
        _set_tstop_flag!(integrator, false)
    end
    return nothing
end

function handle_tstop_step!(integrator)
    if integrator.t isa AbstractFloat && abs(integrator.dt) < eps(abs(integrator.t))
        return false
    end
    perform_step!(integrator, integrator.cache)
    return true
end

"""
    OrdinaryDiffEqCore.save_discrete_state!(sys, integrator, i, finalizing)

Record metadata for a system's discrete parameter history. Extend this method
for the symbolic index provider `sys`. The default does nothing.

The solver calls this hook after each state appended by `savevalues!` or endpoint
saving, when discrete saving is enabled and a collection exists. This includes
repeated saves at a single time. The index `i` identifies that saved state.
When `reinit!` keeps the trajectory, the solver also calls this hook with
`i = nothing` before restarting callbacks. This marks a continuation even
if the preceding solve had no finalizer or was still in progress.
For an ODEIntegrator, `finalizing` is true
during finalization, including the automatic endpoint save. A continuation
at the same time starts with `finalizing` false. The initial solution buffer is
constructed separately. For an interpolated save, the saved time `integrator.sol.t[i]` can
differ from `integrator.t`. The integrator contains the live parameters, which
may change again before the next discrete sample. Copy any values you retain.
Do not modify the integrator or issue more saves from this hook.
"""
save_discrete_state!(sys, integrator, i, finalizing) = nothing

@inline function record_discrete_state!(integrator, i = integrator.saveiter)
    sol = integrator.sol
    hasfield(typeof(sol), :discretes) && sol.discretes !== nothing || return nothing
    isdefined(integrator.opts, :save_discretes) && !integrator.opts.save_discretes && return nothing
    finalizing = integrator isa ODEIntegrator && integrator.callback_finalization_started
    save_discrete_state!(SciMLBase.get_root_indp(sol.prob), integrator, i, finalizing)
    return nothing
end

# Want to extend savevalues! for DDEIntegrator
function savevalues!(integrator::ODEIntegrator, force_save = false, reduce_size = true)
    return _savevalues!(integrator, force_save, reduce_size)
end

function _savevalues!(integrator, force_save, reduce_size)::Tuple{Bool, Bool}
    saved, savedexactly = false, false
    !integrator.opts.save_on && return saved, savedexactly
    tdir_t = integrator.tdir * integrator.t
    saveat = integrator.opts.saveat
    while !isempty(saveat) && first(saveat) <= tdir_t # Perform saveat
        integrator.saveiter += 1
        saved = true
        curt = integrator.tdir * pop!(saveat)
        if curt != integrator.t # If <t, interpolate
            Θ = (curt - integrator.tprev) / integrator.dt
            val = interp_at_saveat(Θ, integrator, integrator.opts.save_idxs, Val{0})
            copyat_or_push!(integrator.sol.t, integrator.saveiter, curt)
            save_val = val
            copyat_or_push!(integrator.sol.u, integrator.saveiter, save_val, false)
            if is_composite_algorithm(integrator.alg)
                copyat_or_push!(
                    integrator.sol.alg_choice, integrator.saveiter,
                    integrator.cache.current
                )
            end
        else # ==t, just save
            if skip_saveat_at_tspan_end(integrator, curt)
                integrator.saveiter -= 1
                continue
            end
            savedexactly = true
            copyat_or_push!(integrator.sol.t, integrator.saveiter, integrator.t)
            if integrator.opts.save_idxs === nothing
                copyat_or_push!(integrator.sol.u, integrator.saveiter, integrator.u)
            else
                copyat_or_push!(
                    integrator.sol.u, integrator.saveiter,
                    integrator.u[integrator.opts.save_idxs], false
                )
            end
            save_dense_at_t!(integrator)
            if is_composite_algorithm(integrator.alg)
                copyat_or_push!(
                    integrator.sol.alg_choice, integrator.saveiter,
                    integrator.cache.current
                )
            end
        end
        record_discrete_state!(integrator)
    end
    if force_save || (
            integrator.opts.save_everystep &&
                (
                isempty(integrator.sol.t) ||
                    (integrator.t !== integrator.sol.t[end] || iszero(integrator.dt)) &&
                    (integrator.opts.save_end || integrator.t !== integrator.sol.prob.tspan[2])
            )
        )
        integrator.saveiter += 1
        saved, savedexactly = true, true
        if integrator.opts.save_idxs === nothing
            copyat_or_push!(integrator.sol.u, integrator.saveiter, integrator.u)
        else
            copyat_or_push!(
                integrator.sol.u, integrator.saveiter,
                integrator.u[integrator.opts.save_idxs], false
            )
        end
        copyat_or_push!(integrator.sol.t, integrator.saveiter, integrator.t)
        save_dense_at_t!(integrator)
        if is_composite_algorithm(integrator.alg)
            copyat_or_push!(
                integrator.sol.alg_choice, integrator.saveiter,
                integrator.cache.current
            )
        end
        record_discrete_state!(integrator)
    end
    post_savevalues!(integrator, reduce_size)
    return saved, savedexactly
end

# Interpolation at saveat points.
# ODE: polynomial interpolation via addsteps!/ode_interpolant (always available,
#   regardless of opts.dense which only controls post-solve k-array storage).
# SDE: linear interpolation between uprev and u.
function interp_at_saveat(Θ, integrator, idxs, ::Type{deriv}) where {deriv}
    if isnothing(_get_W(integrator))
        # ODE/DDE: polynomial interpolation
        SciMLBase.addsteps!(integrator)
        return ode_interpolant(Θ, integrator, idxs, deriv)
    else
        # SDE: linear interpolation
        return linear_interpolant(Θ, integrator, idxs, deriv)
    end
end

# Linear interpolation: (1 - Θ) * uprev + Θ * u
@inline function linear_interpolant(Θ, integrator, idxs::Nothing, ::Type{Val{0}})
    return @. (1 - Θ) * integrator.uprev + Θ * integrator.u
end
@inline function linear_interpolant(Θ, integrator, idxs, ::Type{Val{0}})
    return @. (1 - Θ) * integrator.uprev[idxs] + Θ * integrator.u[idxs]
end
@inline function linear_interpolant(Θ, integrator, idxs::Nothing, ::Type{Val{1}})
    return @. (integrator.u - integrator.uprev) / integrator.dt
end
@inline function linear_interpolant(Θ, integrator, idxs, ::Type{Val{1}})
    return @. (integrator.u[idxs] - integrator.uprev[idxs]) / integrator.dt
end

# Skip saveat at tspan end when save_end=false.
# ODE: use the active endpoint, including after reinit!.
# SDE: always save at explicit saveat times (never skip).
@inline _get_tspan_end(integrator::ODEIntegrator) = integrator.tspan_end
@inline _get_tspan_end(integrator) = integrator.sol.prob.tspan[2]
function skip_saveat_at_tspan_end(integrator, curt)
    return isnothing(_get_W(integrator)) && !integrator.opts.save_end &&
        curt == _get_tspan_end(integrator)
end

# Save dense output when saving at exact time t.
# Only stores k-array data when the solution supports it (_has_ks).
function save_dense_at_t!(integrator)
    return if (isdiscretealg(integrator.alg) || integrator.opts.dense) && _has_ks(integrator)
        integrator.saveiter_dense += 1
        if integrator.opts.dense
            if integrator.opts.save_idxs === nothing
                copyat_or_push!(
                    integrator.sol.k, integrator.saveiter_dense,
                    integrator.k
                )
            else
                copyat_or_push!(
                    integrator.sol.k, integrator.saveiter_dense,
                    [k[integrator.opts.save_idxs] for k in integrator.k],
                    false
                )
            end
        end
    end
end

# Cleanup after savevalues: resize k for dense output storage.
# No-op when solution lacks k-array storage (SDE/RODE).
function post_savevalues!(integrator, reduce_size)
    return reduce_size && _has_ks(integrator) &&
        resize!(integrator.k, integrator.kshortsize)
end

# Want to extend postamble! for DDEIntegrator
"""
    postamble!(integrator)

Run the end-of-solve finalization for `integrator`: save the final point, finalize
the noise process, and emit any remaining progress/log messages. Extended for
`DDEIntegrator`; the `ODEIntegrator` method delegates to the internal
`_postamble!`.
"""
function postamble!(integrator::ODEIntegrator)
    integrator.callback_finalization_started = true
    return _postamble!(integrator)
end

function _postamble!(integrator)
    DiffEqBase.finalize!(integrator.opts.callback, integrator.u, integrator.t, integrator)
    solution_endpoint_match_cur_integrator!(integrator)
    resize!(integrator.sol.t, integrator.saveiter)
    resize!(integrator.sol.u, integrator.saveiter)
    finalize_solution_storage!(integrator)
    _finalize_ts_hint!(integrator.sol)
    if integrator.opts.progress
        final_progress(integrator)
    end
    return nothing
end

# Finalize solution storage in postamble: resize arrays, save noise.
function finalize_solution_storage!(integrator)
    sizehint!(integrator.sol.t, integrator.saveiter)
    sizehint!(integrator.sol.u, integrator.saveiter)
    # Dense output arrays (only when solution has k-array storage)
    if integrator.opts.dense && _has_ks(integrator) && !(integrator.sol isa DAESolution)
        resize!(integrator.sol.k, integrator.saveiter_dense)
        sizehint!(integrator.sol.k, integrator.saveiter_dense)
    end
    # Noise finalization (SDE only)
    W = _get_W(integrator)
    if !isnothing(W) && noise_curt(W) != integrator.t
        accept_noise!(W, integrator.dt, integrator.u, integrator.p, false)
        accept_noise!(_get_P(integrator), integrator.dt, integrator.u, integrator.p, false)
    end
    if is_noise_saveable(W) && !W.save_everystep
        save_noise!(W)
    end
    return nothing
end

function final_progress(integrator)
    return @logmsg(
        LogLevel(-1),
        integrator.opts.progress_name,
        _id = integrator.opts.progress_id,
        message = integrator.opts.progress_message(
            integrator.dt, integrator.u,
            integrator.p, integrator.t
        ),
        progress = "done"
    )
end

# Whether the final time is saved wherever the solve stops. A schedule of times does not ask for
# that: a scheduled time which the solve reaches is saved by `savevalues!`.
_saveat_allows_endpoint(saveat) = saveat isa Number || isempty(saveat)
_endpoint_allowed(integrator::ODEIntegrator) = integrator.saveat_allows_endpoint
_endpoint_allowed(integrator) = _saveat_allows_endpoint(integrator.opts.saveat_cache)

function solution_endpoint_match_cur_integrator!(integrator)
    return if integrator.opts.save_end &&
            (
            integrator.saveiter == 0 ||
                integrator.sol.t[integrator.saveiter] != integrator.t &&
                (
                (integrator.opts.save_end_user isa Bool && integrator.opts.save_end_user) ||
                    _endpoint_allowed(integrator) ||
                    integrator.t == _get_tspan_end(integrator)
            )
        )
        integrator.saveiter += 1
        copyat_or_push!(integrator.sol.t, integrator.saveiter, integrator.t)
        if integrator.opts.save_idxs === nothing
            copyat_or_push!(integrator.sol.u, integrator.saveiter, integrator.u)
        else
            copyat_or_push!(
                integrator.sol.u, integrator.saveiter,
                integrator.u[integrator.opts.save_idxs], false
            )
        end
        if (isdiscretealg(integrator.alg) || integrator.opts.dense) && _has_ks(integrator)
            integrator.saveiter_dense += 1
            if integrator.opts.dense
                if integrator.opts.save_idxs === nothing
                    copyat_or_push!(
                        integrator.sol.k, integrator.saveiter_dense,
                        integrator.k
                    )
                else
                    copyat_or_push!(
                        integrator.sol.k, integrator.saveiter_dense,
                        [k[integrator.opts.save_idxs] for k in integrator.k],
                        false
                    )
                end
            end
        end
        if is_composite_algorithm(integrator.alg)
            copyat_or_push!(
                integrator.sol.alg_choice, integrator.saveiter,
                integrator.cache.current
            )
        end
        record_discrete_state!(integrator)
        finalize_endpoint!(integrator)
    end
end

# Called at the end of solution_endpoint_match_cur_integrator!: save final discretes.
function finalize_endpoint!(integrator)
    return if !isdefined(integrator.opts, :save_discretes) || integrator.opts.save_discretes
        SciMLBase.save_final_discretes!(integrator, integrator.opts.callback)
    end
end

"""
    commit_step!(integrator, cache) -> Nothing

Record an accepted numerical step in the cache history. The integrator calls
this once after each completed numerical attempt that it accepts, while
`integrator.dt` still holds the accepted length. This includes successful fixed
steps and adaptive steps accepted by the `force_dtmin` override. Multistep
methods can specialize this hook to keep trial state separate from accepted
history. The default leaves the cache untouched.
"""
commit_step!(integrator, cache) = nothing

function commit_step!(integrator, cache::CompositeCache)
    return if cache.current == 1
        commit_step!(integrator, @inbounds(cache.caches[1]))
    elseif cache.current == 2
        commit_step!(integrator, @inbounds(cache.caches[2]))
    else
        commit_step!(integrator, @inbounds(cache.caches[cache.current]))
    end
end

function commit_step!(integrator, cache::DefaultCache)
    return if cache.current == 1
        commit_step!(integrator, @inbounds(cache.cache1))
    elseif cache.current == 2
        commit_step!(integrator, @inbounds(cache.cache2))
    elseif cache.current == 3
        commit_step!(integrator, @inbounds(cache.cache3))
    elseif cache.current == 4
        commit_step!(integrator, @inbounds(cache.cache4))
    elseif cache.current == 5
        commit_step!(integrator, @inbounds(cache.cache5))
    elseif cache.current == 6
        commit_step!(integrator, @inbounds(cache.cache6))
    end
end

# Want to extend loopfooter! for DDEIntegrator
loopfooter!(integrator::ODEIntegrator) = _loopfooter!(integrator)

"""
    finalize_step!(integrator, cache, accepted)

Commit or restore algorithm state staged by [`perform_step!`](@ref) according to
the integrator's acceptance decision. The default implementation does nothing.
Composite caches forward the decision to the active cache.

The integrator calls this hook once per completed attempt, with the attempted
timestep still in `integrator.dt` and before step limiters and callbacks.
Algorithms that set `integrator.force_stepfail` must restore their own state
before returning from `perform_step!`.
"""
@inline finalize_step!(integrator, cache, accepted) = nothing

function _loopfooter!(integrator, step_completed = true)
    loopfooter_reset!(integrator)
    integrator.do_error_check = true
    ttmp = integrator.t + integrator.dt
    if !step_completed
        # The loop header reserves an iteration for the numerical attempt.
        integrator.iter -= 1
        if integrator.opts.adaptive
            integrator.isout = integrator.opts.isoutofdomain(
                integrator.u, integrator.p, _get_tstop_target(integrator)
            )
            integrator.accept_step = !integrator.isout ||
                (
                integrator.opts.force_dtmin &&
                    abs(integrator.dt) <= timedepentdtmin(integrator)
            )
        else
            integrator.accept_step = true
        end
        if integrator.accept_step
            integrator.tprev = integrator.t
            integrator.t = fixed_t_for_tstop_error!(integrator, ttmp)
            integrator.dtpropose = integrator.dt_before_tstop
            handle_callbacks!(integrator)
        else
            increment_reject!(integrator.stats)
        end
    elseif integrator.force_stepfail
        if integrator.opts.adaptive
            handle_force_stepfail!(integrator)
        elseif integrator.last_stepfail
            return
        end
        integrator.last_stepfail = true
        integrator.accept_step = false
    elseif integrator.opts.adaptive
        q = stepsize_controller!(integrator, integrator.alg)
        integrator.isout = integrator.opts.isoutofdomain(integrator.u, integrator.p, ttmp)
        integrator.accept_step = (
            !integrator.isout &&
                accept_step_controller(
                integrator,
                integrator.alg
            )
        ) ||
            (
            integrator.opts.force_dtmin &&
                abs(integrator.dt) <= timedepentdtmin(integrator)
        )
        finalize_step!(integrator, integrator.cache, integrator.accept_step)
        if integrator.accept_step # Accept
            increment_accept!(integrator.stats)
            commit_step!(integrator, integrator.cache)
            apply_solve_step_limiter!(integrator, ttmp)
            integrator.last_stepfail = false
            integrator.tprev = integrator.t

            accepted_dt = integrator.dt
            dt_before_tstop = _dt_shortened_for_tstop(integrator)
            integrator.t = fixed_t_for_tstop_error!(integrator, ttmp)

            dtnew = SciMLBase.value(
                step_accept_controller!(
                    integrator,
                    integrator.alg,
                    q
                )
            ) *
                oneunit(integrator.dt)
            if dt_before_tstop !== nothing
                dtnew = _resume_dt_after_tstop(accepted_dt, dt_before_tstop, dtnew)
            end
            calc_dt_propose!(integrator, dtnew)
            integrator.dt = accepted_dt
            handle_callbacks!(integrator)
        else # Reject
            increment_reject!(integrator.stats)
        end
    elseif !integrator.opts.adaptive #Not adaptive
        finalize_step!(integrator, integrator.cache, true)
        increment_accept!(integrator.stats)
        commit_step!(integrator, integrator.cache)
        apply_solve_step_limiter!(integrator, ttmp)
        integrator.tprev = integrator.t
        integrator.t = fixed_t_for_tstop_error!(integrator, ttmp)
        integrator.last_stepfail = false
        integrator.accept_step = true
        integrator.dtpropose = integrator.dt
        handle_callbacks!(integrator)
    end
    if integrator.opts.progress && integrator.iter % integrator.opts.progress_steps == 0
        log_step!(
            integrator.opts.progress_name, integrator.opts.progress_id,
            integrator.opts.progress_message, integrator.dt, integrator.u,
            integrator.p, integrator.t, integrator.sol.prob.tspan
        )
    end

    # Take value because if t is dual then maxeig can be dual
    if is_composite_cache(integrator.cache)
        cur_eigen_est = integrator.opts.internalnorm(
            SciMLBase.value(integrator.eigen_est),
            integrator.t
        )
        cur_eigen_est > integrator.stats.maxeig &&
            (integrator.stats.maxeig = cur_eigen_est)
    end
    return nothing
end

# Trait: is this a composite algorithm cache? Override to include SDE composite caches.
"""
    is_composite_cache(cache) -> Bool

Return whether `cache isa CompositeCache`, i.e. whether it wraps several
sub-caches for a composite algorithm.

# Developer API

This inspection trait is for solver implementations extending composite-cache
machinery. End-user code should call `solve` and use solution APIs, rather than
inspect cache constructors or fields.
"""
is_composite_cache(cache) = cache isa CompositeCache

"""
    is_composite_algorithm(alg) -> Bool

Return whether `alg` dispatches between several sub-algorithms at runtime.

# Arguments

- `alg`: An algorithm instance.

# Returns

`true` for an `OrdinaryDiffEqCompositeAlgorithm`, and `false` otherwise.

# Rules

Sibling solver packages with their own composite-algorithm type must extend this
trait to return `true` for that type.

!!! warning "Developer API"
    This trait is for solver-package extensions; application code should not
    dispatch on it.
"""
is_composite_algorithm(alg) = alg isa OrdinaryDiffEqCompositeAlgorithm

# Reset integrator flags at the start of loopfooter.
# For SDE, reeval_fsal is always false so resetting is a no-op.
function loopfooter_reset!(integrator)
    # Carry-over from callback
    # This is set to true if derivative_discontinuity requires callback FSAL reset
    # But not set to false when reset so algorithms can check if reset occurred
    integrator.reeval_fsal = false
    integrator.derivative_discontinuity = false
    return
end

# Handle force_stepfail in adaptive mode: reduce dt after Newton failure.
# post_newton_controller! does dt = dt / failfactor, which works for both ODE and SDE.
handle_force_stepfail!(integrator) = post_newton_controller!(integrator, integrator.alg)

"""
    increment_accept!(stats)

Increment the accepted-step counter `stats.naccept` by one.
"""
function increment_accept!(stats)
    stats.naccept += 1
    return
end

"""
    increment_reject!(stats)

Increment the rejected-step counter `stats.nreject` by one.
"""
function increment_reject!(stats)
    stats.nreject += 1
    return
end


function log_step!(progress_name, progress_id, progress_message, dt, u, p, t, tspan)
    t1, t2 = tspan
    return @logmsg(
        LogLevel(-1), progress_name,
        _id = progress_id,
        message = progress_message(dt, u, p, t),
        progress = (t - t1) / (t2 - t1)
    )
end

"""
    get_fresh_jacobian(integrator, cache)

Return a Jacobian suitable for numerical-instability diagnostics. Cache-specific
packages may specialize this hook when the stored Jacobian is unavailable or
stale. Diagnostic evaluation must not increment solver work statistics.
"""
get_fresh_jacobian(integrator, cache) = cache.J

SciMLBase.has_mtk_sys(integrator::ODEIntegrator) = hasproperty(integrator.sol.prob.f, :sys) && integrator.sol.prob.f.sys !== nothing

#get atmp values by cache, for use in diagnostics
error_estimate_residuals(cache) = hasfield(typeof(cache), :atmp) ? getfield(cache, :atmp) : nothing
error_estimate_residuals(cache::CompositeCache) = error_estimate_residuals(@inbounds cache.caches[cache.current])
function error_estimate_residuals(cache::DefaultCache)
    1 <= cache.current <= 6 || return nothing
    name = (:cache1, :cache2, :cache3, :cache4, :cache5, :cache6)[cache.current]
    return isdefined(cache, name) ? error_estimate_residuals(getfield(cache, name)) : nothing
end

#deal with GPU arrays in the analysis
host_array(x) = ArrayInterface.fast_scalar_indexing(x) ? x : Array(x)

function nonfinite_indices(u::AbstractArray)
    idxs = Int[]
    lin = LinearIndices(u)
    for i in eachindex(u)
        isfinite(u[i]) || push!(idxs, lin[i])
    end
    return idxs
end
nonfinite_indices(u) = isfinite(u) ? Int[] : Int[1]

# %g formats any real, complex values have to show themselves
format_value(v::Real) = @sprintf("%.4g", v)
format_value(v) = DiffEqBase.truncate_str(v)
@noinline function format_indices(idxs::Vector{Int})::String
    length(idxs) <= 10 && return string(idxs) #only keep 10 for display, remainder hidden
    return chop(string(first(idxs, 10))) * ", and $(length(idxs) - 10) more]"
end

function instability_jacobian(integrator)
    W = _get_W(integrator)
    jac = if W !== nothing && hasproperty(W, :J)
        #rosenbrock
        W.J
    elseif hasproperty(integrator.cache, :J)
        #radau
        get_fresh_jacobian(integrator, integrator.cache)
    elseif hasproperty(integrator.cache, :nlsolver) &&
            hasproperty(integrator.cache.nlsolver, :cache) &&
            hasproperty(integrator.cache.nlsolver.cache, :J)
        #BDF
        integrator.cache.nlsolver.cache.J
    else #no jac to analyze
        nothing
    end
    # a scalar problem stores a scalar Jacobian, handled on its own below
    jac isa Number && return jac
    jac isa AbstractMatrix || return nothing
    # device-backed J is not worth fetching
    return ArrayInterface.fast_scalar_indexing(jac) && !_device_sparse(jac) ? jac : nothing
end

# Jacobian entries worth reporting, plus the rows and columns they touch
function jacobian_outliers(jac::AbstractMatrix)
    rows = Set{Int}()
    cols = Set{Int}()
    entries = Tuple{Int, Int, eltype(jac)}[]
    _find_large_jac_entries!(rows, cols, entries, jac)

    # keep only entries within 10 orders of magnitude of the largest finite entry,
    # plus any non-finite entries. filters out large-but-normal model parameters
    max_finite = 0.0
    for (_, _, v) in entries
        if isfinite(v)
            max_finite = max(max_finite, abs(v))
        end
    end
    cutoff = max_finite * 1.0e-10
    filter!(t -> !isfinite(t[3]) || abs(t[3]) >= cutoff, entries) #only keep those vals within 1e10 of max or inf/nan
    sort!(entries, by = t -> (!isfinite(t[3]), abs(t[3])), rev = true)

    # refill the sets from whatever survived the filter
    empty!(rows)
    empty!(cols)
    for (i, j, _) in entries
        push!(rows, i)
        push!(cols, j)
    end
    return entries, sort!(collect(rows)), sort!(collect(cols))
end

# rows and columns holding non-finite or unusually large Jacobian entries
function jacobian_analysis!(msgs::Vector{String}, integrator, sym_eqs, sym_vars)
    jac = instability_jacobian(integrator)
    jac === nothing && return msgs
    # a scalar state has no rows or columns to point at, just the one derivative
    if jac isa Number
        (!isfinite(jac) || abs(jac) > 1.0e6) || return msgs
        desc = isfinite(jac) ? "unusually large" : "non-finite"
        push!(msgs, "the Jacobian df/du = $(format_value(jac)) is $desc, suggesting a singularity in the equation")
        return msgs
    end
    bad_entries, singularity_rows, singularity_cols = jacobian_outliers(jac)
    isempty(bad_entries) && return msgs

    has_nonfinite = false
    has_large = false
    for (_, _, v) in bad_entries
        isfinite(v) ? (has_large = true) : (has_nonfinite = true)
    end
    entry_desc = if has_nonfinite && has_large
        "non-finite and large"
    elseif has_nonfinite
        "non-finite"
    else
        "unusually large"
    end

    example_strs = String[]
    for (i, j, v) in first(bad_entries, 5)
        push!(example_strs, "J[$i,$j] = $(format_value(v))")
    end
    push!(msgs, "row(s) $(format_indices(singularity_rows)) have $entry_desc entries (e.g. $(join(example_strs, ", "))), suggesting a singularity in those equation(s)")
    if sym_eqs !== nothing
        for row in first(singularity_rows, 10)
            if row <= length(sym_eqs)
                push!(msgs, "  in equation #$row, $(DiffEqBase.truncate_str(sym_eqs[row]))") #trace rows back to symbolic eqs
            end
        end
    end
    # jac cols
    if !isempty(singularity_cols)
        push!(msgs, "column(s) $(format_indices(singularity_cols)) have $entry_desc entries, suggesting those state component(s) are diverging")
        if sym_vars !== nothing
            for col in first(singularity_cols, 10)
                if col <= length(sym_vars)
                    push!(msgs, "  in variable #$col, $(DiffEqBase.truncate_str(sym_vars[col]))") #trace cols back to symbolic vars
                end
            end
        end
    end
    return msgs
end

function residual_analysis!(error_analysis::Vector{String}, atmp::AbstractArray, u, uprev)
    nonfinite = count(!isfinite, atmp)
    nonfinite > 0 && push!(error_analysis, "$nonfinite of $(length(atmp)) weighted residuals are non-finite (NaN/Inf)")
    idxs = collect(eachindex(atmp))
    n = min(3, length(idxs))
    # sort NaN residuals along Inf
    partialsort!(idxs, 1:n, by = i -> (v = abs(atmp[i]); isnan(v) ? typemax(v) : v), rev = true)

    with_state = u isa AbstractArray && eachindex(u) == eachindex(atmp)
    contributors = String[]
    for i in idxs[1:n]
        line = "  atmp[$i] = $(format_value(atmp[i]))"
        if with_state
            line *= ", u[$i] = $(format_value(u[i]))"
            line *= ", uprev[$i] = $(format_value(uprev[i]))"
        end
        push!(contributors, line)
    end
    push!(error_analysis, "largest contributors to EEst = internalnorm(atmp), where atmp is the tolerance-weighted local error per state component:\n" * join(contributors, "\n"))
    return error_analysis
end

function SciMLBase.log_numerical_instability(integrator::ODEIntegrator; jacobian_logging = true)
    u = host_array(integrator.u)
    u0 = host_array(integrator.sol.prob.u0)

    # State analysis: NaN/Inf components, and components that have blown up
    nan_inf_idxs = nonfinite_indices(u)
    blown_idxs = Int[]
    if length(u) == length(u0)
        # a complex state compares by magnitude, so the floor is a magnitude too
        floor_mag = abs(oneunit(eltype(u)))
        for i in eachindex(u)
            ref = max(abs(u0[i]), floor_mag)
            abs(u[i]) > 1.0e6 * ref && push!(blown_idxs, i)
        end
        # keep only components within 20 orders of magnitude of the largest
        if !isempty(blown_idxs)
            max_blown = maximum(abs(u[i]) for i in blown_idxs)
            cutoff = max_blown * 1.0e-20
            filter!(i -> abs(u[i]) >= cutoff, blown_idxs)
            sort!(blown_idxs, by = i -> abs(u[i]), rev = true)
        end
    end

    # trace Jacobian rows/cols back to equations/variables
    f = integrator.sol.prob.f
    sys = (hasproperty(f, :sys) && f.sys !== nothing) ? f.sys : nothing
    sym_eqs = (sys !== nothing && hasfield(typeof(sys), :eqs)) ? getfield(sys, :eqs) : nothing
    sym_vars = (sys !== nothing && hasfield(typeof(sys), :unknowns)) ? getfield(sys, :unknowns) : nothing

    # each analysis gets its own section
    state_analysis = String[]
    jacobian_analysis = String[]
    error_analysis = String[]

    # state diagnostics message
    if !isempty(nan_inf_idxs) #state vars
        if u isa AbstractArray
            n_nan = length(nan_inf_idxs)
            n_total = length(u)
            if n_nan == n_total
                push!(state_analysis, "All $n_total state variables are non-finite (NaN/Inf)")
            elseif n_nan > 3
                push!(state_analysis, "$n_nan of $n_total state variables are non-finite (NaN/Inf): indices $(format_indices(nan_inf_idxs))")
            else
                for i in nan_inf_idxs
                    push!(state_analysis, "u[$i] = $(format_value(u[i])) is non-finite (NaN/Inf)")
                end
            end
        else
            push!(state_analysis, "u = $(format_value(u)) is non-finite (NaN/Inf)")
        end
    elseif !isempty(blown_idxs)
        if u isa AbstractArray
            for i in first(blown_idxs, 10)
                push!(state_analysis, "u[$i] = $(format_value(u[i])) has grown >1e6× its initial value")
            end
            length(blown_idxs) > 10 && push!(
                state_analysis,
                "and $(length(blown_idxs) - 10) further state variable(s) have grown >1e6× their initial value"
            )
        else
            push!(state_analysis, "u = $(format_value(u)) has grown >1e6× its initial value")
        end
    end

    # fetching the Jacobian can mean recomputing it, so skip when the symbolic half covered it
    jacobian_logging && jacobian_analysis!(jacobian_analysis, integrator, sym_eqs, sym_vars)

    # error estimate analysis, only when the local error is what actually rejected the step.
    EEst = get_EEst(integrator)
    error_rejected = integrator.opts.adaptive && !integrator.accept_step &&
        (!isfinite(EEst) || EEst > 1)
    if error_rejected
        push!(error_analysis, "step error estimate EEst = $(format_value(EEst)) (a step is accepted when EEst <= 1)")
        atmp = error_estimate_residuals(integrator.cache)
        if atmp isa AbstractArray && !isempty(atmp) && eltype(atmp) <: Number
            residual_analysis!(error_analysis, host_array(atmp), u, host_array(integrator.uprev))
        end
    end

    # assemble the message, one titled section per non-empty analysis
    sections = (
        ("State Analysis", state_analysis),
        ("Jacobian Analysis", jacobian_analysis),
        ("Error Analysis", error_analysis),
    )
    all(isempty(msgs) for (_, msgs) in sections) && return ""

    diagnostic = "\n\nDiagnostics:"
    for (title, msgs) in sections
        isempty(msgs) && continue
        body = join(("  " * replace(msg, "\n" => "\n  ") for msg in msgs), "\n")
        diagnostic *= "\n\n$title:\n$body"
    end

    return diagnostic
end

"""
    step_end_time(integrator, proposed_time)

Return the exact target when the current step is set to land on a time stop,
or `proposed_time` otherwise. Endpoint stages can call this without consuming the stop.
"""
function step_end_time(integrator, proposed_time)
    return _get_next_step_tstop(integrator) ? _get_tstop_target(integrator) : proposed_time
end

"""
    committed_step(integrator::ODEIntegrator)

Return the signed time increment of an ODE step if the integrator accepts it.
Call this during the step or its step limiter, before continuous callbacks can
change the endpoint. Before the first step, this previews the step prepared from
the current proposal and the next time stop.

The increment uses the prepared stop when snapping and the rounded sum of the
current time and step size otherwise. The stop and `dtmax` take precedence over
`dtmin` when a representable step cannot satisfy both bounds.
For a fixed mesh supplied solely through `tstops`, the time-stop grid determines
the increment.
"""
function committed_step(integrator::ODEIntegrator)
    (; t, dt, tdir, opts) = integrator
    if iszero(integrator.iter) && !_get_next_step_tstop(integrator) && has_tstop(integrator)
        stop = first_tstop(integrator)
        if opts.adaptive || integrator.dtchangeable
            nominal_dt = opts.adaptive ? abs(_align_bounded_dt(integrator, _bounded_dt(integrator))) :
                abs(integrator.dtcache)
            if !opts.adaptive && iszero(nominal_dt)
                return tdir * stop - t
            end
            prepared_dt, snapping = _prepare_tstop_step(integrator, stop, nominal_dt)
            return (snapping ? tdir * stop : t + prepared_dt) - t
        end
    end
    return step_end_time(integrator, t + dt) - t
end

function fixed_t_for_tstop_error!(integrator, ttmp)
    tend = step_end_time(integrator, ttmp)
    _set_tstop_flag!(integrator, false)
    return tend
end

# Type-stable check: did the callback that fired have maybe_discontinuity = true?
@generated function _fired_cb_maybe_discontinuity(
        cb_idx,
        callbacks::NTuple{N, Union{ContinuousCallback, VectorContinuousCallback}}
    ) where {N}
    ex = :(false)
    for i in N:-1:1
        ex = :(cb_idx == $i ? callbacks[$i].maybe_discontinuity : $ex)
    end
    return ex
end

function _fired_cb_maybe_discontinuity(cb_idx, callbacks::AbstractVector)
    return callbacks[cb_idx].maybe_discontinuity::Bool
end

# Use a generated function to call apply_callback! in a type-stable way
@generated function apply_ith_callback!(
        integrator,
        time, upcrossing, event_idx, cb_idx,
        callbacks::NTuple{
            N,
            Union{
                ContinuousCallback,
                VectorContinuousCallback,
            },
        }
    ) where {N}
    ex = quote
        throw(BoundsError(callbacks, cb_idx))
    end
    for i in 1:N
        # N.B: doing this as an explicit if (return) else (rest of expression)
        # means that LLVM compiles this into a switch.
        # This seemingly isn't the case with just if (return) end (rest of expression)
        ex = quote
            if (cb_idx == $i)
                return DiffEqBase.apply_callback!(
                    integrator, callbacks[$i], time,
                    upcrossing, event_idx
                )
            else
                $ex
            end
        end
    end
    return ex
end

function apply_ith_callback!(
        integrator, time, upcrossing, event_idx, cb_idx,
        callbacks::AbstractVector
    )
    return Base.invokelatest(
        DiffEqBase.apply_callback!, integrator, callbacks[cb_idx], time, upcrossing, event_idx
    )::Tuple{Bool, Bool}
end

function handle_callbacks!(integrator)
    discrete_callbacks = integrator.opts.callback.discrete_callbacks
    continuous_callbacks = integrator.opts.callback.continuous_callbacks
    atleast_one_callback = false

    continuous_modified = false
    discrete_modified = false
    saved_in_cb = false
    if !isempty(continuous_callbacks)
        time, upcrossing, event_occurred, event_idx, idx, counter =
        if continuous_callbacks isa AbstractVector
            DiffEqBase.find_first_continuous_callback(integrator, continuous_callbacks, Val(true))::Tuple{
                typeof(integrator.t), Int8, Bool, Int, Int, Int,
            }
        else
            DiffEqBase.find_first_continuous_callback(integrator, continuous_callbacks...)
        end
        if event_occurred
            integrator.event_last_time = idx
            integrator.vector_event_last_time = event_idx
            continuous_modified,
                saved_in_cb = apply_ith_callback!(
                integrator,
                time, upcrossing,
                event_idx,
                idx,
                continuous_callbacks
            )
            if _discontinuity_detection_enabled(integrator.controller_cache) &&
                    _fired_cb_maybe_discontinuity(idx, continuous_callbacks)
                reinit_controller!(integrator, integrator.controller_cache)
            end
        else
            integrator.event_last_time = 0
            integrator.vector_event_last_time = 1
        end
    end
    if !integrator.force_stepfail && !isempty(discrete_callbacks)
        discrete_modified, saved_in_cb = if discrete_callbacks isa AbstractVector
            DiffEqBase.apply_discrete_callback!(integrator, discrete_callbacks)
        else
            DiffEqBase.apply_discrete_callback!(integrator, discrete_callbacks...)
        end
    end
    if !saved_in_cb
        savevalues!(integrator)
    end

    integrator.derivative_discontinuity = continuous_modified | discrete_modified
    on_callbacks_complete!(integrator)
    return nothing
end

# Called after all callbacks have been applied.
# ODE/FSAL: trigger FSAL re-evaluation and DDE discontinuity handling.
# SDE: Poisson rate update when u is modified.
function on_callbacks_complete!(integrator)
    if isfsal(integrator.alg)
        integrator.reeval_fsal && handle_callback_modifiers!(integrator)
    elseif integrator.derivative_discontinuity && !isnothing(_get_W(integrator))
        integrator.do_error_check = false
        handle_callback_modifiers!(integrator)
    end
    return nothing
end

function update_uprev!(integrator)
    if alg_extrapolates(integrator.alg)
        if isinplace(integrator.sol.prob)
            recursivecopy!(integrator.uprev2, integrator.uprev)
        else
            integrator.uprev2 = integrator.uprev
        end
    end
    return copy_to_uprev!(integrator)
end

function copy_to_uprev!(integrator)
    if isinplace(integrator.sol.prob)
        recursivecopy!(integrator.uprev, integrator.u)
        if integrator.alg isa DAEAlgorithm
            recursivecopy!(integrator.duprev, integrator.du)
        end
    else
        integrator.uprev = integrator.u
        if integrator.alg isa DAEAlgorithm
            integrator.duprev = integrator.du
        end
    end
    return nothing
end

handle_discontinuities!(integrator) = pop_discontinuity!(integrator)

"""
    shift_past_discontinuity!(integrator)

Advance `integrator.t` by one ULP in the `integrator.tdir` direction. Called
right after `handle_discontinuities!` so that subsequent RHS evaluations —
including the FSAL re-evaluation that follows in `update_fsal!` — take place
on the post-discontinuity side of `t`-dependent branches in the user's `f`.

By convention, a `d_discontinuities` entry at `t_d` marks the vector field as
right-discontinuous there: `f` evaluated at `t_d` is the "old" regime, and
`f` at `nextfloat(t_d)` is the "new" regime. This pairs with user code
written as `if t > t_d; new; else; old; end` and lets starting-time
discontinuities (`t_d == t0`) work by advancing forward into the tspan.

The state `u` is continuous across `t_d` (only the vector field changes), so
it is left untouched. For non-`AbstractFloat` time types (e.g. `Rational`),
there is no ULP to shift to and the call is a no-op.
"""
@inline function shift_past_discontinuity!(integrator)
    _shift_past_discontinuity!(integrator, integrator.t, integrator.tdir)
    return nothing
end
@inline function _shift_past_discontinuity!(integrator, t::AbstractFloat, tdir)
    integrator.t = tdir > 0 ? nextfloat(t) : prevfloat(t)
    return nothing
end
@inline _shift_past_discontinuity!(integrator, t, tdir) = nothing

function calc_dt_propose!(integrator, dtnew)
    dtnew = if has_dtnew_modification(integrator.alg) &&
            integrator.opts.adaptive && (integrator.iter >= 1)
        dtnew_modification(integrator, integrator.alg, dtnew)
    else
        dtnew
    end
    if integrator.opts.adaptive && integrator.t isa AbstractFloat && dtnew isa AbstractFloat &&
            isfinite(integrator.t) && isfinite(dtnew)
        # Use the same interval for the state update and the floating-point clock.
        # Otherwise, rounding t + dt can accumulate a drift in the integrated time.
        integrator.dtpropose = _clock_aligned_dt(
            integrator.t, integrator.tdir, integrator.tdir * abs(dtnew),
            timedepentdtmin(integrator), abs(integrator.opts.dtmax)
        )
    else
        dtpropose = integrator.tdir * min(abs(integrator.opts.dtmax), abs(dtnew))
        dtpropose = integrator.tdir * max(abs(dtpropose), timedepentdtmin(integrator))
        integrator.dtpropose = dtpropose
    end
    return nothing
end

function _bounded_dt(integrator)
    (; dt, tdir, opts) = integrator
    dtmin = timedepentdtmin(integrator)
    return tdir > 0 ? max(min(opts.dtmax, dt), dtmin) : min(max(opts.dtmax, dt), -dtmin)
end

"""
    fix_dt_at_bounds!(integrator)

Clamp `integrator.dt` to the active `dtmin` and `dtmax` bounds while preserving
the integration direction.

# Arguments

- `integrator`: An OrdinaryDiffEq integrator with `dt`, `tdir`, and time-step bound options.

# Returns

- `nothing`

# Rules

- Call this from a solver-specific stepping or initialization path after modifying `dt`
  directly.
- The result lies between the active `dtmin` and `dtmax` bounds in the direction of
  integration.

!!! warning "Developer API, not user API"
    Application code should configure `dtmin` and `dtmax` through `solve` or
    `init`, rather than mutating an integrator's time step.

# Example
```julia
integrator.dt = proposed_dt
fix_dt_at_bounds!(integrator)
```
"""
function fix_dt_at_bounds!(integrator)
    integrator.dt = _bounded_dt(integrator)
    return nothing
end

_prepare_dt_at_bounds!(integrator) = fix_dt_at_bounds!(integrator)

function _prepare_dt_at_bounds!(integrator::ODEIntegrator)
    fix_dt_at_bounds!(integrator)
    integrator.dt = _align_bounded_dt(integrator, integrator.dt)
    return nothing
end

function _align_bounded_dt(integrator::ODEIntegrator, dt)
    t = integrator.t
    # Keep the controller's proposal when it differs from the elapsed time by roundoff.
    if integrator.opts.adaptive && t isa AbstractFloat && dt isa AbstractFloat &&
            (_retrying_step(integrator) || abs(dt) < abs(integrator.dtcache)) &&
            abs((t + dt) - t - dt) > _step_roundoff(dt)
        return _clock_aligned_dt(
            integrator.t, integrator.tdir, dt, timedepentdtmin(integrator),
            abs(integrator.opts.dtmax); allow_round_up = false
        )
    end
    return dt
end

"""
    handle_tstop!(integrator)

Process the current time stop after a solver step. This removes reached stops,
sets `integrator.just_hit_tstop`, and handles a fixed-step integrator that
crossed a stop by interpolating back to it.

# Arguments

- `integrator`: An OrdinaryDiffEq integrator that has just advanced its time state.

# Returns

- `nothing`

# Rules

- Solver authors that own a stepping loop should call this after advancing time.
- Duplicate stops at the current time are consumed together.
- A fixed-step integrator that crosses a stop is interpolated back to the stop; a
  time-step-changeable integrator crossing a stop is an invariant violation.

!!! warning "Developer API, not user API"
    Application code should manage time stops with `add_tstop!` or the `tstops`
    keyword, not call this hook.

# Example
```julia
perform_step!(integrator, cache, false)
handle_tstop!(integrator)
```
"""
function handle_tstop!(integrator)
    if has_tstop(integrator)
        tdir_t = integrator.tdir * integrator.t
        tdir_tstop = first_tstop(integrator)
        if tdir_t == tdir_tstop
            while tdir_t == tdir_tstop #remove all redundant copies
                res = pop_tstop!(integrator)
                has_tstop(integrator) ? (tdir_tstop = first_tstop(integrator)) : break
            end
            integrator.just_hit_tstop = true
        elseif tdir_t > tdir_tstop
            if !integrator.dtchangeable
                SciMLBase.change_t_via_interpolation!(
                    integrator,
                    integrator.tdir *
                        pop_tstop!(integrator), Val{true}
                )
                integrator.just_hit_tstop = true
            else
                error("Something went wrong. Integrator stepped past tstops but the algorithm was dtchangeable. Please report this error.")
            end
        end
    end
    return nothing
end

"""
    handle_callback_modifiers!(integrator)

Hook invoked after a callback modifies the integrator state, letting the algorithm
react (e.g. re-evaluate FSAL). No-op for a plain `ODEIntegrator`; extended by
integrators that need to respond to callback-induced changes.
"""
handle_callback_modifiers!(integrator::ODEIntegrator) = nothing

reset_fsal!(integrator) = reset_fsal!(integrator, integrator.cache)

function reset_fsal!(integrator, _cache)
    # Under these conditions, these algorithms are not FSAL anymore
    increment_nf!(integrator.stats, 1)

    # Ignore DAEs but they already re-ran initialization
    # Mass matrix DAEs do need to reset FSAL if available
    return if !(integrator.sol.prob isa DAEProblem)
        if ismutablecache(integrator.cache)
            integrator.f(integrator.fsalfirst, integrator.u, integrator.p, integrator.t)
        else
            integrator.fsalfirst = integrator.f(integrator.u, integrator.p, integrator.t)
        end
    end

    # Do not set false here so it can be checked in the algorithm
    # integrator.reeval_fsal = false
end

"""
    nlsolve_f(f, alg)

Return the RHS function that the nonlinear solver should use for `alg`. For split
problems (e.g. IMEX) this selects the implicit part `f.f1`; otherwise it returns
`f` unchanged.
"""
function nlsolve_f(f, alg::OrdinaryDiffEqAlgorithm)
    return f isa SplitFunction && issplit(alg) ? f.f1 : f
end
nlsolve_f(f, alg::DAEAlgorithm) = f
function nlsolve_f(f, alg::StochasticDiffEqAlgorithm)
    return f isa SplitSDEFunction && issplit(alg) ? f.f1 : f
end
function nlsolve_f(integrator::ODEIntegrator)
    return nlsolve_f(integrator.f, unwrap_alg(integrator, true))
end

function (integrator::ODEIntegrator)(
        t, ::Type{deriv} = Val{0};
        idxs = nothing
    ) where {deriv}
    if SciMLBase.has_symbolic_idxs(idxs)
        return SciMLBase.symbolic_interpolation(integrator, t, idxs, deriv)
    end
    return current_interpolant(t, integrator, idxs, deriv)
end

function (integrator::ODEIntegrator)(
        val::AbstractArray, t::Union{Number, AbstractArray},
        ::Type{deriv} = Val{0}; idxs = nothing
    ) where {deriv}
    return current_interpolant!(val, t, integrator, idxs, deriv)
end

has_discontinuity(integrator) = !isempty(integrator.opts.d_discontinuities)
first_discontinuity(integrator) = first(integrator.opts.d_discontinuities)
pop_discontinuity!(integrator) = pop!(integrator.opts.d_discontinuities)
