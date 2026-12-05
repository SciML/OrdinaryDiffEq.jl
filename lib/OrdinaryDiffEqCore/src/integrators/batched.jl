"""
    BatchTime(values)

A vector of physical times or step sizes with one entry per trajectory. The
`values` field holds the vector. In broadcast expressions it has a singleton
state axis so it scales columns of a batched state matrix.
"""
struct BatchTime{V <: AbstractVector}
    values::V
end

Base.broadcastable(t::BatchTime) = transpose(t.values)
Base.one(t::BatchTime) = one(eltype(t.values))
Base.:*(c::Real, t::BatchTime) = BatchTime(c .* t.values)
Base.:*(t::BatchTime, c::Real) = c * t
Base.:+(x::BatchTime, y::BatchTime) = BatchTime(x.values .+ y.values)

struct BatchControllerCache{E, C, L} <: AbstractControllerCache
    EEst::E
    controller::C
    lanes::L
end

function set_EEst!(cache::BatchControllerCache, error::AbstractVector)
    copyto!(cache.EEst, error)
    return nothing
end

"""
    batched_cache(alg, state, linsolve)

Construct the cache used by the in-place batched step of `alg`. `state` holds
`u`, `uprev`, `t`, `dt`, `f`, `p`, and `opts` for the [`ODEIntegrator`](@ref).
The `linsolve` argument carries an optional backend-specific batched linear
solver. An algorithm opts into `solve_batched` by defining this method.
"""
function batched_cache(alg, state, linsolve)
    throw(ArgumentError("$(nameof(typeof(alg))) does not implement batched ODE steps."))
end

"""
    batched_fsal(cache)

Return the first- and last-stage derivative buffers of a batched FSAL method.
`solve_batched` initializes the first buffer and updates accepted columns from
the last buffer. The default `(nothing, nothing)` leaves derivative evaluation
to the step method.
"""
batched_fsal(cache) = (nothing, nothing)

batch_norm(x::Number, t) = abs(x)
batch_norm(x::AbstractMatrix, t) = vec(sqrt.(sum(abs2, x; dims = 1) ./ size(x, 1)))

@inline function batch_pi_scale(error, previous, first, failed, beta1, beta2, basic)
    (; qmin, qmax, qmax_first_step, gamma, qsteady_min, qsteady_max, failfactor) = basic
    if failed || !isfinite(error)
        return inv(failfactor)
    elseif error > one(error)
        return inv(min(inv(qmin), error^beta1 / gamma))
    end
    qmax = first ? qmax_first_step : qmax
    q = if iszero(error)
        inv(qmax)
    else
        clamp(error^beta1 / (previous^beta2 * gamma), inv(qmax), inv(qmin))
    end
    return qsteady_min <= q <= qsteady_max ? one(q) : inv(q)
end

@inline function batch_retry_limit(t, next_t)
    neighbor = next_t > t ? prevfloat(next_t) : nextfloat(next_t)
    return min(abs(neighbor - t), prevfloat(abs(next_t - t)))
end

@inline function batch_trial_time(t, target, proposed, direction, dtmax)
    next_t = abs(target - t) <= proposed ? target : t + direction * proposed
    abs(next_t - t) <= dtmax && return next_t
    return next_t > t ? prevfloat(next_t) : nextfloat(next_t)
end

function loopheader!(integrator::ODEIntegrator{A, true, U, DU, <:BatchTime}) where {A, U, DU}
    (; active, failed, next_t, retcode) = integrator.controller_cache.lanes
    next = next_t.values
    t = integrator.t.values
    step = integrator.dt.values
    zero_t = zero(eltype(t))
    proposed = integrator.dtpropose.values
    targets = integrator.tstop_target.values
    direction = integrator.tdir
    (; dtmin, dtmax) = integrator.opts
    integrator.iter += 1
    @. proposed = direction * clamp(abs(proposed), dtmin, dtmax)
    @. next = ifelse(active, batch_trial_time(t, targets, abs(proposed), direction, dtmax), t)
    @. retcode = ifelse(active & (next == t), ReturnCode.DtLessThanMin, retcode)
    @. active = active & (next != t)
    @. step = ifelse(active, next - t, zero_t)
    fill!(failed, false)
    return nothing
end

function loopfooter!(integrator::ODEIntegrator{A, true, U, DU, <:BatchTime}) where {A, U, DU}
    (; EEst, controller, lanes) = integrator.controller_cache
    (; active, failed, accepted, next_t, retry_limit, naccept, nreject, retcode, previous_error, targets) = lanes
    (; beta1, beta2, qoldinit, settings) = controller
    (; dtmin, observer) = integrator.opts
    t = integrator.t.values
    tprev = integrator.tprev.values
    step = integrator.dt.values
    proposed = integrator.dtpropose.values
    direction = integrator.tdir
    tf = integrator.tspan_end.values
    next = next_t.values

    finite_state = vec(all(isfinite, integrator.u; dims = 1))
    @. failed = failed | !finite_state
    @. accepted = active & !failed & isfinite(EEst) & (EEst <= 1)
    @. retry_limit = batch_retry_limit(t, next)
    @. retcode = ifelse(
        active & !accepted & ((abs(step) <= dtmin) | iszero(retry_limit) | (retry_limit < dtmin)),
        ReturnCode.DtLessThanMin, retcode
    )
    @. proposed = ifelse(
        active, step * batch_pi_scale(EEst, previous_error, naccept == 0, failed, beta1, beta2, settings), proposed
    )
    @. proposed = ifelse(active & !accepted, direction * min(abs(proposed), retry_limit), proposed)
    @. previous_error = ifelse(accepted, max(EEst, qoldinit), previous_error)
    @. naccept = naccept + accepted
    @. nreject = nreject + (active & !accepted)
    @. tprev = ifelse(accepted, t, tprev)
    @. t = ifelse(accepted, next, t)
    @. retcode = ifelse(accepted & (t == tf), ReturnCode.Success, retcode)
    @. active = active & (retcode == ReturnCode.Default)

    mask = transpose(accepted)
    integrator.uprev .= ifelse.(mask, integrator.u, integrator.uprev)
    if integrator.fsalfirst !== nothing
        integrator.fsalfirst .= ifelse.(mask, integrator.fsallast, integrator.fsalfirst)
    end
    if observer !== nothing
        observer(integrator, accepted, targets)
        target_storage = integrator.tstop_target.values
        targets === target_storage || copyto!(target_storage, targets)
    end
    return nothing
end

function _solve_loop!(integrator::ODEIntegrator{A, true, U, DU, <:BatchTime}) where {A, U, DU}
    (; active, retcode) = integrator.controller_cache.lanes
    while integrator.iter < integrator.opts.maxiters && any(active)
        _solve_step!(integrator, Val(false))
    end
    @. retcode = ifelse(active, ReturnCode.MaxIters, retcode)
    return true
end

"""
    solve_batched(f, alg, u0, p, t0, tf; dt, abstol, reltol, kwargs...)

Advance one [`ODEIntegrator`](@ref) with independent adaptive trajectories in the columns of
`u0`. `f` accepts the full state and a [`BatchTime`](@ref), and `t0` and `tf`
are vectors on the same backend as `u0`. Full-batch callbacks receive the last
accepted time for each inactive column. `dt` is a scalar or vector of initial
step magnitudes. An omitted `dt` starts each trajectory at one hundredth of
its interval. Each column uses the algorithm's default PI controller.

The optional `observer(integrator, accepted, targets)` runs after each trial.
It can read accepted states from `integrator.uprev` and set the next physical
stop of each accepted column in `targets`. The next stop must advance toward
`tf` and may equal `tf`. `targets` defaults to a writable copy of `tf`. The optional
`active` and `failed` masks are updated in place and may be shared with the
batched RHS.

The integrator holds one column per trajectory in `u` and `uprev`. Its time
fields use [`BatchTime`](@ref). `controller_cache.lanes` provides the `active`
and `failed` masks and the exact trial endpoint `next_t`. Step methods may
mark a failed column and provide a vector of errors using `set_EEst!`.

Return the final accepted `u` and `t`, per-column `naccept`, `nreject`, and
`retcode`, and aggregate `stats` for the step kernels.
"""
function solve_batched(
        f, alg, u0::AbstractMatrix, p, t0::AbstractVector{T}, tf::AbstractVector{T};
        dt = nothing, abstol = 1.0e-6, reltol = 1.0e-3, dtmin = zero(T),
        dtmax = T(Inf), maxiters::Integer = 100_000, targets = copyto!(similar(tf), tf),
        active = similar(t0, Bool), failed = similar(active), observer = nothing, linsolve = nothing
    ) where {T <: AbstractFloat}
    isempty(u0) && throw(ArgumentError("Batched ODE states must be nonempty."))
    size(u0, 2) == length(t0) == length(tf) == length(targets) == length(active) == length(failed) ||
        throw(DimensionMismatch("Batched ODE inputs must have one entry per state column."))
    all(isfinite, t0) && all(isfinite, tf) || throw(ArgumentError("Batch times must be finite."))
    isfinite(dtmin) && 0 <= dtmin <= dtmax && dtmax > 0 && maxiters > 0 ||
        throw(ArgumentError("Batched step bounds must be ordered with positive dtmax and maxiters."))
    isfinite(abstol) && isfinite(reltol) && abstol > 0 && reltol >= 0 ||
        throw(ArgumentError("Use a positive absolute tolerance and a nonnegative relative tolerance."))
    dt isa AbstractVector && length(dt) != length(t0) &&
        throw(DimensionMismatch("Pass one initial step size per trajectory."))

    t = copyto!(similar(t0), t0)
    span = tf .- t
    direction = sign.(span)
    proposed = similar(t)
    if dt === nothing
        @. proposed = max(abs(span) / T(100), eps(t))
    else
        @. proposed = abs(dt)
    end
    all(x -> isfinite(x) && x > 0, proposed) ||
        throw(ArgumentError("Initial batch step sizes must be finite and nonzero."))
    @. active = t != tf
    step = similar(t)
    fill!(failed, false)
    accepted = similar(active)
    next_t = BatchTime(copyto!(similar(t), t))
    retry_limit = similar(t)
    naccept = fill!(similar(t, Int), 0)
    nreject = fill!(similar(t, Int), 0)
    retcode = similar(t, ReturnCode.T)
    @. retcode = ifelse(active, ReturnCode.Default, ReturnCode.Success)

    controller = default_controller(T, alg)
    controller isa PIController || throw(ArgumentError("Batched ODE steps require a PI controller."))
    basic = resolve_basic(controller.basic, alg, T)
    # The device closure only captures numeric controller settings.
    knobs = (;
        basic.qmin, basic.qmax, basic.qmax_first_step, basic.gamma,
        basic.qsteady_min, basic.qsteady_max, basic.failfactor,
    )
    settings = Ref(knobs)
    (; beta1, beta2, qoldinit) = controller
    previous_error = fill!(similar(t), qoldinit)
    lanes = (; active, failed, accepted, next_t, retry_limit, naccept, nreject, retcode, previous_error, targets)
    controller_cache = BatchControllerCache(similar(t), (; beta1, beta2, qoldinit, settings), lanes)
    opts = (;
        adaptive = true, abstol, reltol, internalnorm = batch_norm, dtmin = T(dtmin), dtmax = T(dtmax), maxiters, observer,
        stage_limiter! = trivial_limiter!,
    )
    u = copy(u0)
    uprev = copy(u0)
    t_batch = BatchTime(t)
    dt_batch = BatchTime(step)
    target_storage = targets isa typeof(t) ? targets : copyto!(similar(t), targets)
    tspan_end = BatchTime(tf isa typeof(t) ? tf : copyto!(similar(t), tf))
    cache = batched_cache(alg, (; u, uprev, t = t_batch, dt = dt_batch, f, p, opts), linsolve)
    fsalfirst, fsallast = batched_fsal(cache)
    integrator = make_ode_integrator(
        Val(true), typeof(t_batch);
        u, t = t_batch, dt = dt_batch, f, p, uprev, alg, tdir = direction,
        dtpropose = BatchTime(proposed), tprev = BatchTime(copyto!(similar(t), t)),
        eigen_est = zero(T), controller_cache, cache, opts, stats = SciMLBase.DEStats(0), fsalfirst, fsallast,
        last_event_error = zero(T), tstop_target = BatchTime(target_storage), tspan_end, disco_checkpoint = t_batch,
        do_error_check = false,
    )
    if fsalfirst !== nothing && any(active)
        f(fsalfirst, integrator.uprev, p, integrator.t)
        increment_nf!(integrator.stats, 1)
    end

    _solve_loop!(integrator)
    return (; u = integrator.uprev, t, naccept, nreject, retcode, integrator.stats)
end
