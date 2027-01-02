# accept/reject computed integration step, propose next step, and apply callbacks
function OrdinaryDiffEqCore.loopfooter!(integrator::DDEIntegrator)
    # apply same logic as in OrdinaryDiffEqCore
    OrdinaryDiffEqCore._loopfooter!(integrator)

    if !integrator.accept_step
        # track propagated discontinuities for dependent delays
        if integrator.opts.adaptive && integrator.iter > 0 && has_dependent_lags(integrator)
            track_propagated_discontinuities!(integrator)
        end
    end

    return nothing
end

# Reset the ODE integrator after a failed step only once the step size controller is done:
# its discontinuity search reads the history over the failed step.
OrdinaryDiffEqCore.post_step_reject!(integrator::DDEIntegrator) =
    move_back_ode_integrator!(integrator)

# save current state of the integrator
function DiffEqBase.savevalues!(
        integrator::HistoryODEIntegrator, force_save = false,
        reduce_size = false
    )::Tuple{Bool, Bool}
    integrator.saveiter += 1
    # TODO: save history only for a subset of components
    copyat_or_push!(integrator.sol.t, integrator.saveiter, integrator.t)
    copyat_or_push!(integrator.sol.u, integrator.saveiter, integrator.u)

    integrator.saveiter_dense += 1
    copyat_or_push!(integrator.sol.k, integrator.saveiter_dense, integrator.k)

    if iscomposite(integrator.alg)
        copyat_or_push!(
            integrator.sol.alg_choice, integrator.saveiter,
            integrator.cache.current
        )
    end

    return true, true
end

function DiffEqBase.savevalues!(
        integrator::DDEIntegrator, force_save = false,
        reduce_size = false
    )::Tuple{Bool, Bool}
    ode_integrator = integrator.integrator

    # Align the history clock after the step has been snapped to a tstop.
    # OrdinaryDiffEqCore.get_EEst(integrator) has unitless type of integrator.t
    if OrdinaryDiffEqCore.get_EEst(integrator) isa AbstractFloat
        if ode_integrator.t != integrator.t
            scale = max(abs(integrator.t), abs(ode_integrator.t), abs(ode_integrator.tprev))
            # Match the nominal snap budget in modify_dt_for_tstops!.
            tol = 100 * eps(scale)
            if integrator.t isa AbstractFloat && isfinite(scale)
                # Allow for the four rounded sums and differences in the tstop comparison,
                # history clock, and discrepancy check.
                roundoff_scale = max(
                    scale, abs(integrator.t - ode_integrator.tprev), abs(ode_integrator.dt) + tol
                )
                isinf(roundoff_scale) && (roundoff_scale = prevfloat(roundoff_scale))
                tol += 4 * eps(roundoff_scale)
            end
            abs(integrator.t - ode_integrator.t) <= tol ||
                error("unexpected time discrepancy detected")

            ode_integrator.t = integrator.t
            ode_integrator.dt = ode_integrator.t - ode_integrator.tprev
        end
    end

    # if forced, then the user or an event changed the state u directly.
    if force_save
        if isinplace(integrator.sol.prob)
            ode_integrator.u .= integrator.u
        else
            ode_integrator.u = integrator.u
        end
    end

    # update history
    saved, savedexactly = DiffEqBase.savevalues!(
        ode_integrator, force_save,
        false
    ) # reduce_size = false

    # check that history was actually updated
    saved || error("dense history could not be updated")

    # update prev2_idx to indices of tprev and u(tprev) in solution
    # allows reset of ODE integrator (and hence history function) to the last
    # successful time step after failed steps
    integrator.prev2_idx = integrator.prev_idx

    # cache dt of interval [tprev, t] of ODE integrator since it can only be retrieved by
    # a possibly incorrect subtraction
    # NOTE: does not interfere with usual use of dtcache for non-adaptive methods since ODE
    # integrator is only used for inter- and extrapolation of future values and saving of
    # the solution but does not affect the size of time steps
    ode_integrator.dtcache = ode_integrator.dt

    # update solution
    return OrdinaryDiffEqCore._savevalues!(integrator, force_save, reduce_size)
end

# clean up the solution of the integrator
function SciMLBase.postamble!(integrator::HistoryODEIntegrator)
    if integrator.saveiter == 0 || integrator.sol.t[integrator.saveiter] != integrator.t
        integrator.saveiter += 1
        copyat_or_push!(integrator.sol.t, integrator.saveiter, integrator.t)
        copyat_or_push!(integrator.sol.u, integrator.saveiter, integrator.u)

        integrator.saveiter_dense += 1
        copyat_or_push!(integrator.sol.k, integrator.saveiter_dense, integrator.k)

        if iscomposite(integrator.alg)
            copyat_or_push!(
                integrator.sol.alg_choice, integrator.saveiter,
                integrator.cache.current
            )
        end
    end

    resize!(integrator.sol.t, integrator.saveiter)
    resize!(integrator.sol.u, integrator.saveiter)
    resize!(integrator.sol.k, integrator.saveiter_dense)

    return nothing
end

function SciMLBase.postamble!(integrator::DDEIntegrator)
    # clean up solution of the ODE integrator
    SciMLBase.postamble!(integrator.integrator)

    # clean solution of the DDE integrator
    return OrdinaryDiffEqCore._postamble!(integrator)
end

# perform next integration step
function OrdinaryDiffEqCore.perform_step!(integrator::DDEIntegrator)
    (; cache, history) = integrator

    # reset boolean which indicates if the history function was evaluated at a time point
    # past the final point of the current solution
    history.isout = false

    # perform always at least one calculation of the stages
    OrdinaryDiffEqCore.perform_step!(integrator, cache)

    # if the history function was evaluated at time points past the final time point of the
    # solution, i.e. returned extrapolated values, continue with a fixed-point iteration
    if history.isout
        # perform fixed-point iteration
        OrdinaryDiffEqNonlinearSolve.nlsolve!(integrator.fpsolver, integrator)
    end

    # update ODE integrator to next time interval together with correct interpolation
    advance_or_update_ode_integrator!(integrator)

    return nothing
end

# DefaultCache sumtype does lazy initializations of sub-caches
# Need to overload this function so that the history function has initialized caches
# https://github.com/SciML/DelayDiffEq.jl/issues/329
function OrdinaryDiffEqCore.perform_step!(
        integrator::DDEIntegrator,
        cache::OrdinaryDiffEqCore.DefaultCache, repeat_step = false
    )
    algs = integrator.alg.algs
    OrdinaryDiffEqCore.init_ith_default_cache(cache, algs, cache.current)
    history_cache = integrator.history.integrator.cache
    if cache.current == 1
        share_history_cache!(history_cache, Val(:cache1), cache.cache1, algs, 1)
        OrdinaryDiffEqCore.perform_step!(integrator, @inbounds(cache.cache1), repeat_step)
    elseif cache.current == 2
        share_history_cache!(history_cache, Val(:cache2), cache.cache2, algs, 2)
        OrdinaryDiffEqCore.perform_step!(integrator, @inbounds(cache.cache2), repeat_step)
    elseif cache.current == 3
        share_history_cache!(history_cache, Val(:cache3), cache.cache3, algs, 3)
        OrdinaryDiffEqCore.perform_step!(integrator, @inbounds(cache.cache3), repeat_step)
    elseif cache.current == 4
        share_history_cache!(history_cache, Val(:cache4), cache.cache4, algs, 4)
        OrdinaryDiffEqCore.perform_step!(integrator, @inbounds(cache.cache4), repeat_step)
    elseif cache.current == 5
        share_history_cache!(history_cache, Val(:cache5), cache.cache5, algs, 5)
        OrdinaryDiffEqCore.perform_step!(integrator, @inbounds(cache.cache5), repeat_step)
    elseif cache.current == 6
        share_history_cache!(history_cache, Val(:cache6), cache.cache6, algs, 6)
        OrdinaryDiffEqCore.perform_step!(integrator, @inbounds(cache.cache6), repeat_step)
    end
    return
end

# The history integrator's sub-caches wrap `prob.h` instead of the history function, so a
# sub-cache that stores `f` has a different type and the history needs its own instance.
function share_history_cache!(history_cache, ::Val{name}, subcache, algs, i) where {name}
    if fieldtype(typeof(history_cache), name) === typeof(subcache)
        setfield!(history_cache, name, subcache)
    else
        OrdinaryDiffEqCore.init_ith_default_cache(history_cache, algs, i)
    end
    return nothing
end

# initialize the integrator
function DiffEqBase.initialize!(integrator::DDEIntegrator)
    ode_integrator = integrator.integrator

    # initialize the cache
    DiffEqBase.initialize!(integrator, integrator.cache)

    # copy interpolation data to the ODE integrator
    @inbounds for i in 1:length(integrator.k)
        copyat_or_push!(ode_integrator.k, i, integrator.k[i])
    end

    return nothing
end

# signal the integrator of a derivative discontinuity
"""
    derivative_discontinuity!(integrator::DDEIntegrator, bool::Bool)

Flag whether the current callback introduced a derivative discontinuity. Behaves
identically to the `ODEIntegrator` method, including the order-independent,
any-`true`-wins merge across simultaneous callbacks; see that method for details.
"""
function SciMLBase.derivative_discontinuity!(integrator::DDEIntegrator, bool::Bool)
    # See ODEIntegrator counterpart: plain assignment; the order-independent merge
    # lives in apply_callback! / apply_discrete_callback!.
    integrator.derivative_discontinuity = bool
    return bool
end

# return next integration time step
DiffEqBase.get_proposed_dt(integrator::DDEIntegrator) = integrator.dtpropose

# set next integration time step
function DiffEqBase.set_proposed_dt!(integrator::DDEIntegrator, dt)
    integrator.dtpropose = dt
    return nothing
end

# obtain caches
function DiffEqBase.get_tmp_cache(integrator::DDEIntegrator)
    return get_tmp_cache(integrator, integrator.alg, integrator.cache)
end
DiffEqBase.user_cache(integrator::DDEIntegrator) = user_cache(integrator.cache)
DiffEqBase.u_cache(integrator::DDEIntegrator) = u_cache(integrator.cache)
DiffEqBase.du_cache(integrator::DDEIntegrator) = du_cache(integrator.cache)
DiffEqBase.full_cache(integrator::DDEIntegrator) = dde_state_caches(integrator.cache, integrator.alg)

# DelayDiffEq also supports Core releases without the algorithm-aware full_cache overloads.
dde_state_caches(cache, alg) = full_cache(cache)

function dde_state_caches(cache::OrdinaryDiffEqCore.CompositeCache, alg)
    return Iterators.flatten(map(dde_state_caches, cache.caches, alg.algs))
end

function dde_state_caches(cache::OrdinaryDiffEqCore.DefaultCache, alg)
    caches = ntuple(Val(6)) do i
        OrdinaryDiffEqCore.init_ith_default_cache(cache, alg.algs, i)
        getfield(cache, Symbol(:cache, i))
    end
    return Iterators.flatten(map(dde_state_caches, caches, alg.algs))
end

# Each distinct array is visited once: buffers alias and `deleteat!`/`addat!` are not idempotent.
function foreach_state_buffer(f, integrator::DDEIntegrator, cache = integrator.cache)
    ode_integrator = integrator.integrator
    seen = Any[]
    for c in Iterators.flatten(
            (
                (integrator.u, integrator.uprev, integrator.uprev2, ode_integrator.u),
                ode_integrator.k, integrator.k, dde_state_caches(cache, integrator.alg),
                (integrator.fsalfirst, integrator.fsallast),
            )
        )
        (c isa AbstractArray && !any(s -> s === c, seen)) || continue
        push!(seen, c)
        f(c)
    end
    return nothing
end

# The next step reads the step history, so grown entries must not keep leftover memory.
function fill_grown_step_history!(
        integrator::DDEIntegrator, cache, oldlen, val = zero(eltype(integrator.u))
    )
    if cache isa OrdinaryDiffEqCore.CompositeCache
        for subcache in cache.caches
            fill_grown_step_history!(integrator, subcache, oldlen, val)
        end
        return nothing
    end
    if cache isa OrdinaryDiffEqCore.DefaultCache
        for i in 1:6
            name = Symbol(:cache, i)
            isdefined(cache, name) || continue
            fill_grown_step_history!(integrator, getfield(cache, name), oldlen, val)
        end
        return nothing
    end
    uprev2 = isdefined(cache, :uprev2) ? cache.uprev2 : nothing
    uprev3 = isdefined(cache, :uprev3) ? cache.uprev3 : nothing
    uprev4 = isdefined(cache, :uprev4) ? cache.uprev4 : nothing
    for v in (integrator.uprev, integrator.uprev2, uprev2, uprev3, uprev4)
        (v isa AbstractArray && v !== integrator.u && length(v) > oldlen) || continue
        view(v, (oldlen + 1):length(v)) .= val
    end
    return nothing
end

function resize_solver_internals!(integrator::DDEIntegrator, cache, i)
    if cache === integrator.cache && isdefined(cache, :nlsolver)
        # Older NonlinearSolve releases provide only the top-level hook.
        OrdinaryDiffEqCore.resize_nlsolver!(integrator, i)
    else
        resize_dde_nlsolver!(integrator, cache, i)
    end
    OrdinaryDiffEqCore.resize_J_W!(cache, integrator, i)
    resize_fpsolver!(integrator, i)
    return nothing
end

function resize_dde_nlsolver!(integrator, cache, i)
    isdefined(cache, :nlsolver) || return nothing
    nlsolver = cache.nlsolver
    for solver in (nlsolver isa AbstractArray ? nlsolver : (nlsolver,))
        resize!(solver, integrator, i)
    end
    return nothing
end

# change number of components
Base.resize!(integrator::DDEIntegrator, i::Int) = resize!(integrator, integrator.cache, i)
function Base.resize!(integrator::DDEIntegrator, cache, i)
    oldlen = length(integrator.u)
    # Skipping arrays at the target length avoids "cannot resize array with shared data".
    foreach_state_buffer(c -> length(c) != i && resize!(c, i), integrator, cache)
    resize_solver_internals!(integrator, cache, i)
    resize_non_user_cache!(integrator, cache, i)
    fill_grown_step_history!(integrator, cache, oldlen)
    return nothing
end

DiffEqBase.resize_non_user_cache!(integrator::DDEIntegrator, cache, i) = nothing

function DiffEqBase.resize_non_user_cache!(integrator::DDEIntegrator, cache::OrdinaryDiffEqCore.CompositeCache, i)
    for subcache in cache.caches
        resize_dde_nlsolver!(integrator, subcache, i)
        resize_non_user_cache!(integrator, subcache, i)
    end
    return nothing
end

function DiffEqBase.resize_non_user_cache!(integrator::DDEIntegrator, cache::OrdinaryDiffEqCore.DefaultCache, i)
    for k in 1:6
        name = Symbol(:cache, k)
        isdefined(cache, name) || continue
        subcache = getfield(cache, name)
        resize_dde_nlsolver!(integrator, subcache, i)
        resize_non_user_cache!(integrator, subcache, i)
    end
    return nothing
end

function DiffEqBase.resize_non_user_cache!(
        integrator::DDEIntegrator,
        cache::RosenbrockMutableCache, i
    )
    # jac and grad configs after DI integration are Tuples, and resizing needs cache
    # before DI integration, these just need the config and the integrator
    if cache.jac_config isa Tuple || cache.jac_config === nothing
        OrdinaryDiffEqDifferentiation.resize_jac_config!(cache, integrator, cache.alg)
        OrdinaryDiffEqDifferentiation.resize_grad_config!(cache, integrator, cache.alg)
    else
        OrdinaryDiffEqDifferentiation.resize_jac_config!(cache.jac_config, i)
        OrdinaryDiffEqDifferentiation.resize_grad_config!(cache.grad_config, i)
    end
    OrdinaryDiffEqCore.resize_J_W!(cache, integrator, i, cache.alg)

    return nothing
end

# delete component(s)
function Base.deleteat!(integrator::DDEIntegrator, idxs)
    foreach_state_buffer(c -> deleteat!(c, idxs), integrator)
    resize_solver_internals!(integrator, integrator.cache, length(integrator.u))
    deleteat_non_user_cache!(integrator, integrator.cache, idxs)
    return nothing
end

function DiffEqBase.deleteat_non_user_cache!(integrator::DDEIntegrator, cache, idxs)
    i = length(integrator.u)
    return resize_non_user_cache!(integrator, cache, i)
end

# add component(s)
"""
    SciMLBase.addat!(integrator::DDEIntegrator, idxs)
    SciMLBase.addat!(integrator::DDEIntegrator, idxs, val)

Append `length(idxs)` components to a resizable integrator.
With two arguments, only the number of indices is used and the new components start at zero.
With three arguments, `idxs` must name the consecutive integer indices immediately after the current state.
`val` may be a scalar or an array broadcastable to the new entries.
The state and step history are updated before solver caches are rebuilt.
"""
function SciMLBase.addat!(integrator::DDEIntegrator, idxs)
    n = length(integrator.u)
    return SciMLBase.addat!(integrator, (n + 1):(n + length(idxs)), zero(eltype(integrator.u)))
end

function SciMLBase.addat!(integrator::DDEIntegrator, idxs, val)
    oldlen = length(integrator.u)
    r = (oldlen + 1):(oldlen + length(idxs))
    valid = all(zip(idxs, r)) do (idx, expected)
        return idx isa Integer && !(idx isa Bool) && idx == expected
    end
    valid || throw(ArgumentError("`addat!` appends components, so `idxs` must be $r, got $idxs"))
    isempty(r) && return nothing
    # Converting first means a bad `val` throws before any buffer is grown.
    added = similar(integrator.u, length(r)) .= val
    foreach_state_buffer(c -> addat!(c, r), integrator)
    integrator.u[r] .= added
    fill_grown_step_history!(integrator, integrator.cache, oldlen, added)
    resize_solver_internals!(integrator, integrator.cache, length(integrator.u))
    addat_non_user_cache!(integrator, integrator.cache, r)
    SciMLBase.derivative_discontinuity!(integrator, true)
    return nothing
end

function DiffEqBase.addat_non_user_cache!(integrator::DDEIntegrator, cache, idxs)
    i = length(integrator.u)
    return resize_non_user_cache!(integrator, cache, i)
end

# error check
function SciMLBase.last_step_failed(integrator::DDEIntegrator)
    return integrator.last_stepfail && !integrator.opts.adaptive
end

# terminate integration
function DiffEqBase.terminate!(integrator::DDEIntegrator, retcode = ReturnCode.Terminated)
    integrator.sol = SciMLBase.solution_new_retcode(integrator.sol, retcode)
    integrator.opts.tstops.valtree = typeof(integrator.opts.tstops.valtree)()
    return nothing
end

# integrator can be reinitialized
SciMLBase.has_reinit(::HistoryODEIntegrator) = true
SciMLBase.has_reinit(integrator::DDEIntegrator) = true

function DiffEqBase.reinit!(
        integrator::HistoryODEIntegrator, u0 = integrator.sol.prob.u0;
        t0 = integrator.sol.prob.tspan[1],
        tf = integrator.sol.prob.tspan[end],
        erase_sol = true
    )
    # reinit initial values of the integrator
    if isinplace(integrator.sol.prob)
        recursivecopy!(integrator.u, u0)
        recursivecopy!(integrator.uprev, integrator.u)
    else
        integrator.u = u0
        integrator.uprev = integrator.u
    end
    integrator.t = t0
    integrator.tprev = t0
    integrator.dt = zero(integrator.dt)
    integrator.dtcache = zero(integrator.dtcache)

    # erase solution
    if erase_sol
        # resize vectors in solution
        resize!(integrator.sol.u, 1)
        resize!(integrator.sol.t, 1)
        resize!(integrator.sol.k, 1)
        iscomposite(integrator.alg) && resize!(integrator.sol.alg_choice, 1)

        # save initial values
        copyat_or_push!(integrator.sol.t, 1, integrator.t)
        copyat_or_push!(integrator.sol.u, 1, integrator.u)

        # reset iteration counter
        integrator.saveiter = 1
        integrator.saveiter_dense = 1
    end

    return nothing
end

"""
    reinit!(integrator::DDEIntegrator[, u0 = integrator.sol.prob.u0;
            t0 = integrator.sol.prob.tspan[1],
            tf = integrator.sol.prob.tspan[2],
            erase_sol = true,
            kwargs...])

Reinitialize `integrator` with (optionally) different initial state `u0`, different
integration interval from `t0` to `tf`, and erased solution if `erase_sol = true`.
"""
function DiffEqBase.reinit!(
        integrator::DDEIntegrator, u0 = integrator.sol.prob.u0;
        t0 = integrator.sol.prob.tspan[1],
        tf = integrator.sol.prob.tspan[end],
        erase_sol = true,
        tstops = integrator.opts.tstops_cache,
        saveat = integrator.opts.saveat_cache,
        d_discontinuities = integrator.opts.d_discontinuities_cache,
        order_discontinuity_t0 = t0 == integrator.sol.prob.tspan[1] &&
            u0 == integrator.sol.prob.u0 ?
            integrator.order_discontinuity_t0 : 0,
        reset_dt = iszero(integrator.dtcache) &&
            integrator.opts.adaptive,
        reinit_callbacks = true, initialize_save = true,
        reinit_cache = true,
        reinit_controller = true
    )
    # reinit history
    reinit!(integrator.integrator, u0; t0, tf, erase_sol = true)

    # reinit initial values of the integrator
    if isinplace(integrator.sol.prob)
        recursivecopy!(integrator.u, u0)
        recursivecopy!(integrator.uprev, integrator.u)
    else
        integrator.u = u0
        integrator.uprev = integrator.u
    end

    if OrdinaryDiffEqCore.alg_extrapolates(integrator.alg)
        if isinplace(integrator.sol.prob)
            recursivecopy!(integrator.uprev2, integrator.uprev)
        else
            integrator.uprev2 = integrator.uprev
        end
    end
    integrator.t = t0
    integrator.tprev = t0

    # reinit time stops, time points at which solution is saved, and discontinuities
    tType = typeof(integrator.t)
    tspan = (tType(t0), tType(tf))
    integrator.opts.tstops = OrdinaryDiffEqCore.initialize_tstops(
        tType, tstops,
        d_discontinuities, tspan
    )
    integrator.opts.saveat = OrdinaryDiffEqCore.initialize_saveat(tType, saveat, tspan)
    integrator.opts.d_discontinuities = OrdinaryDiffEqCore.initialize_d_discontinuities(
        Discontinuity{
            tType,
            Int,
        },
        d_discontinuities,
        tspan
    )

    # update order of initial discontinuity and propagated discontinuities
    integrator.order_discontinuity_t0 = order_discontinuity_t0
    maximum_order = OrdinaryDiffEqCore.alg_maximum_order(integrator.alg)
    tstops_propagated,
        d_discontinuities_propagated = initialize_tstops_d_discontinuities_propagated(
        tType,
        tstops,
        d_discontinuities,
        tspan,
        order_discontinuity_t0,
        maximum_order,
        integrator.sol.prob.constant_lags,
        integrator.sol.prob.neutral
    )
    integrator.tstops_propagated = tstops_propagated
    integrator.d_discontinuities_propagated = d_discontinuities_propagated

    # erase solution
    if erase_sol
        # resize vectors in solution
        resize_start = integrator.opts.save_start ? 1 : 0
        resize!(integrator.sol.u, resize_start)
        resize!(integrator.sol.t, resize_start)
        resize!(integrator.sol.k, resize_start)
        iscomposite(integrator.alg) && resize!(integrator.sol.alg_choice, resize_start)
        integrator.sol.u_analytic !== nothing && resize!(integrator.sol.u_analytic, 0)

        # save initial values
        if integrator.opts.save_start
            copyat_or_push!(integrator.sol.t, 1, integrator.t)
            if integrator.opts.save_idxs === nothing
                copyat_or_push!(integrator.sol.u, 1, integrator.u)
            else
                u_initial = integrator.u[integrator.opts.save_idxs]
                copyat_or_push!(integrator.sol.u, 1, u_initial, Val{false})
            end
        end

        # reset iteration counter
        integrator.saveiter = resize_start
        if integrator.opts.dense
            integrator.saveiter_dense = resize_start
        end

        # erase array of tracked discontinuities
        if order_discontinuity_t0 ≤ OrdinaryDiffEqCore.alg_maximum_order(integrator.alg)
            resize!(integrator.tracked_discontinuities, 1)
            integrator.tracked_discontinuities[1] = Discontinuity(
                integrator.tdir * integrator.t, order_discontinuity_t0
            )
        else
            resize!(integrator.tracked_discontinuities, 0)
        end

        # reset history counters
        integrator.prev_idx = 1
        integrator.prev2_idx = 1
    end

    # reset integration counters
    integrator.iter = 0
    integrator.success_iter = 0
    integrator.derivative_discontinuity = false
    integrator.is_disco_step = false
    integrator.disco_checkpoint = zero(integrator.t)

    # full re-initialize the controller in timestepping
    if reinit_controller
        OrdinaryDiffEqCore.reinit_controller!(integrator, integrator.controller_cache)
    end

    if reset_dt
        DiffEqBase.auto_dt_reset!(integrator)
    end

    if reinit_callbacks
        OrdinaryDiffEqCore.initialize_callbacks!(integrator, initialize_save)
    end

    if reinit_cache
        DiffEqBase.initialize!(integrator)
    end

    # Starting-time discontinuity handling: mirrors DDE's __init.
    OrdinaryDiffEqCore.handle_starting_time_discontinuity!(integrator)

    return nothing
end

function DiffEqBase.auto_dt_reset!(integrator::DDEIntegrator)
    (; f, u, t, tdir, opts, sol, stats) = integrator
    (; prob) = sol
    (; abstol, reltol, internalnorm) = opts

    # determine maximal time step
    if has_constant_lags(prob)
        dtmax = tdir * minimum(
            abs, Iterators.filter(!iszero, prob.constant_lags); init = abs(opts.dtmax)
        )
    else
        dtmax = opts.dtmax
    end

    # determine initial time step
    ode_prob = ODEProblem(f, prob.u0, prob.tspan, prob.p)
    integrator.dt = OrdinaryDiffEqCore.ode_determine_initdt(
        u, t, tdir, dtmax, opts.abstol,
        opts.reltol, opts.internalnorm,
        ode_prob, integrator
    )

    # update statistics
    stats.nf += 2

    return nothing
end

function DiffEqBase.add_tstop!(integrator::DDEIntegrator, t)
    integrator.tdir * (t - integrator.t) < 0 &&
        error("Tried to add a tstop that is behind the current time. This is strictly forbidden")
    return push!(integrator.opts.tstops, integrator.tdir * t)
end

function DiffEqBase.add_saveat!(integrator::DDEIntegrator, t)
    integrator.tdir * (t - integrator.t) < 0 &&
        error("Tried to add a saveat that is behind the current time. This is strictly forbidden")
    return push!(integrator.opts.saveat, integrator.tdir * t)
end

@inline function DiffEqBase.get_du(integrator::DDEIntegrator)
    return integrator.fsallast
end

@inline function DiffEqBase.get_du!(out, integrator::DDEIntegrator)
    out .= integrator.fsallast
    return out
end

SciMLBase.has_stats(::DDEIntegrator) = true

function DiffEqBase.addsteps!(integrator::DDEIntegrator, args...)
    return OrdinaryDiffEqCore.ode_addsteps!(integrator, args...)
end

function DiffEqBase.change_t_via_interpolation!(
        integrator::DDEIntegrator,
        t, modify_save_endpoint::Type{Val{T}} = Val{false},
        reinitialize_alg = nothing
    ) where {T}
    return OrdinaryDiffEqCore._change_t_via_interpolation!(integrator, t, modify_save_endpoint, reinitialize_alg)
end

# tstops interface for PeriodicCallback support (issue #341)
DiffEqBase.get_tstops(integrator::DDEIntegrator) = integrator.opts.tstops
function DiffEqBase.get_tstops_array(integrator::DDEIntegrator)
    return DiffEqBase.get_tstops(integrator).valtree
end
function DiffEqBase.get_tstops_max(integrator::DDEIntegrator)
    tstops_array = DiffEqBase.get_tstops_array(integrator)
    return isempty(tstops_array) ? integrator.sol.prob.tspan[end] : maximum(tstops_array)
end

# tstop-target tracking: with these methods modify_dt_for_tstops! records the
# exact next tstop, and fixed_t_for_tstop_error! snaps integrator.t back onto
# it after the step so that floating-point rounding in `tprev + dt` can't
# overshoot the tstop by an ULP (which would otherwise trip the "stepped past
# tstops but algorithm was dtchangeable" error in handle_tstop!). See SciML/
# OrdinaryDiffEq.jl#3636.
OrdinaryDiffEqCore._get_next_step_tstop(integrator::DDEIntegrator) = integrator.next_step_tstop
OrdinaryDiffEqCore._get_tstop_target(integrator::DDEIntegrator) = integrator.tstop_target

function fixed_step_endpoint(integrator::DDEIntegrator)
    (; t, tdir, fixed_step_lag, dtcache) = integrator
    bound = iszero(dtcache) ? fixed_step_lag : min(fixed_step_lag, abs(dtcache))
    return t + tdir * bound
end

function OrdinaryDiffEqCore.modify_dt_for_tstops!(integrator::DDEIntegrator)
    invoke(OrdinaryDiffEqCore.modify_dt_for_tstops!, Tuple{Any}, integrator)
    if !iszero(integrator.fixed_step_lag)
        (; t, tdir, dt, next_step_tstop, tstop_target) = integrator
        endpoint = next_step_tstop ? tstop_target : t + dt
        endpoint = tdir * min(tdir * endpoint, tdir * fixed_step_endpoint(integrator))
        # Align the step before Core prepares the noise for this interval.
        integrator.dt = endpoint - t
    end
    return nothing
end

function OrdinaryDiffEqCore._set_tstop_flag!(
        integrator::DDEIntegrator, is_tstop::Bool, target = nothing
    )
    if is_tstop && target !== nothing
        integrator.tstop_target = target
        is_tstop = iszero(integrator.fixed_step_lag) ||
            integrator.tdir * target <= integrator.tdir * fixed_step_endpoint(integrator)
    end
    integrator.next_step_tstop = is_tstop
    return nothing
end

# update integrator when u is modified by callbacks
function OrdinaryDiffEqCore.handle_callback_modifiers!(integrator::DDEIntegrator)
    integrator.reeval_fsal = true # recalculate fsalfirst after applying step

    # A non-trivial step limiter sets `reeval_fsal` as well, but it does not introduce a
    # discontinuity of the solution
    integrator.derivative_discontinuity || return nothing

    # update heap of discontinuities
    # discontinuity is assumed to be of order 0, i.e. solution x is discontinuous
    push!(
        integrator.opts.d_discontinuities,
        Discontinuity(integrator.tdir * integrator.t, 0)
    )
    return nothing
end

# A change flagged with `derivative_discontinuity!` outside of a callback is handled like a
# change by a callback, so that it is saved in the history and its discontinuity is tracked
function OrdinaryDiffEqCore.on_derivative_discontinuity_at_init!(integrator::DDEIntegrator)
    OrdinaryDiffEqCore.handle_callback_modifiers!(integrator)
    DiffEqBase.reeval_internals_due_to_modification!(integrator, false)
    # Keep the flag for the next step: multistep methods use it to restart from the new state
    integrator.derivative_discontinuity = true
    # After a step, Core accepts it next, which updates `uprev` and the FSAL derivative
    if iszero(integrator.iter)
        OrdinaryDiffEqCore.update_uprev!(integrator)
        OrdinaryDiffEqCore.update_fsal!(integrator)
    end
    return nothing
end

function DiffEqBase.reeval_internals_due_to_modification!(
        integrator::DDEIntegrator, continuous_modification::Bool = true;
        callback_initializealg = nothing
    )
    return DiffEqBase.reeval_internals_due_to_modification!(
        integrator, Val{true}, continuous_modification; callback_initializealg
    )
end

# Update the ODE integrator of the history. The interpolation data is recalculated only after a
# continuous modification, which can change the time of the current step.
function DiffEqBase.reeval_internals_due_to_modification!(
        integrator::DDEIntegrator,
        ::Type{Val{not_initialization}},
        continuous_modification::Bool = true;
        callback_initializealg = nothing
    ) where {not_initialization}
    ode_integrator = integrator.integrator

    if integrator.isdae
        SciMLBase.initialize_dae!(
            integrator,
            isnothing(callback_initializealg) ? integrator.initializealg :
                callback_initializealg
        )
        OrdinaryDiffEqCore.update_uprev!(integrator)
    end
    if not_initialization && continuous_modification
        # update interpolation data of the integrator using the old dense history
        # of the ODE integrator
        resize!(integrator.k, integrator.kshortsize)
        OrdinaryDiffEqCore.ode_addsteps!(integrator, integrator.f, true, true, true)

        # copy interpolation data to the ODE integrator
        recursivecopy!(ode_integrator.k, integrator.k)
    end

    # adjust current interval of the ODE integrator
    ode_integrator.t = integrator.t
    ode_integrator.dt = integrator.dt
    if isinplace(integrator.sol.prob)
        recursivecopy!(ode_integrator.u, integrator.u)
    else
        ode_integrator.u = integrator.u
    end

    # The history is the ODE integrator's solution, so a callback jump is saved there whatever
    # `save_positions` asks of the output. `derivative_discontinuity` is set just before
    # `affect!`, which separates this from the time rewind of a continuous callback.
    if not_initialization && integrator.derivative_discontinuity
        DiffEqBase.savevalues!(ode_integrator, true, false)
    end

    integrator.derivative_discontinuity = false
    # Recompute the FSAL derivative after the modification in the next step. This also tells
    # Core that the modification was handled. At initialization the FSAL derivative is
    # computed afterwards, and a change flagged before the first step must still be handled.
    if not_initialization
        integrator.reeval_fsal = true
    end
    return
end

# perform one step
function DiffEqBase.step!(integrator::DDEIntegrator)
    return @inbounds begin
        if integrator.opts.advance_to_tstop
            while integrator.tdir * integrator.t < first(integrator.opts.tstops)
                OrdinaryDiffEqCore.loopheader!(integrator)
                SciMLBase.check_error!(integrator) == ReturnCode.Success || return
                OrdinaryDiffEqCore.perform_step!(integrator)
                OrdinaryDiffEqCore.loopfooter!(integrator)
            end
        else
            OrdinaryDiffEqCore.loopheader!(integrator)
            SciMLBase.check_error!(integrator) == ReturnCode.Success || return
            OrdinaryDiffEqCore.perform_step!(integrator)
            OrdinaryDiffEqCore.loopfooter!(integrator)

            while !integrator.accept_step
                OrdinaryDiffEqCore.loopheader!(integrator)
                OrdinaryDiffEqCore.perform_step!(integrator)
                OrdinaryDiffEqCore.loopfooter!(integrator)
            end
        end
        OrdinaryDiffEqCore.handle_tstop!(integrator)
    end
end
