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

"""
    BatchedODEIntegrator

The integrator passed to `perform_step!` by [`solve_batched`](@ref). `u` is the
trial state and `uprev` is the last accepted state, with one trajectory per
column. `t`, `dt`, and `next_t` are [`BatchTime`](@ref) values. During a trial,
`next_t` holds the selected endpoint for active columns and the last accepted
time for inactive columns. `active` identifies columns participating in the
trial. A step method can set individual entries of `failed` when it cannot
compute a trial. Use `set_EEst!` to provide one error per column.
"""
struct BatchedODEIntegrator{Alg, U, T, F, P, O, E, A, M} <:
    SciMLBase.AbstractODEIntegrator{Alg, true, U, T}
    alg::Alg
    u::U
    uprev::U
    t::T
    dt::T
    next_t::T
    f::F
    p::P
    opts::O
    controller_cache::E
    active::A
    failed::M
    stats::SciMLBase.DEStats
end

struct BatchErrorCache{E} <: AbstractControllerCache
    EEst::E
end

function set_EEst!(cache::BatchErrorCache, error::AbstractVector)
    copyto!(cache.EEst, error)
    return nothing
end

"""
    batched_cache(integrator::BatchedODEIntegrator, alg, linsolve)

Construct the cache used by the in-place batched step of `alg`. The `linsolve`
argument carries an optional backend-specific batched linear solver. An
algorithm opts into `solve_batched` by defining this method.
"""
function batched_cache(::BatchedODEIntegrator, alg, linsolve)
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

"""
    solve_batched(f, alg, u0, p, t0, tf; dt, abstol, reltol, kwargs...)

Advance one integrator with independent adaptive trajectories in the columns of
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
    next_t = copyto!(similar(t), t)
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
    error = similar(t)
    opts = (;
        adaptive = true, abstol, reltol, internalnorm = batch_norm,
        stage_limiter! = trivial_limiter!,
    )
    integrator = BatchedODEIntegrator(
        alg, copy(u0), copy(u0), BatchTime(t), BatchTime(step), BatchTime(next_t), f, p,
        opts, BatchErrorCache(error), active, failed, SciMLBase.DEStats(0)
    )
    cache = batched_cache(integrator, alg, linsolve)
    fsalfirst, fsallast = batched_fsal(cache)
    if fsalfirst !== nothing && any(active)
        f(fsalfirst, integrator.uprev, p, integrator.t)
        increment_nf!(integrator.stats, 1)
    end

    for _ in 1:maxiters
        any(active) || break
        @. proposed = clamp(proposed, T(dtmin), T(dtmax))
        @. next_t = ifelse(active, batch_trial_time(t, targets, proposed, direction, T(dtmax)), t)
        @. retcode = ifelse(active & (next_t == t), ReturnCode.DtLessThanMin, retcode)
        @. active = active & (next_t != t)
        @. step = ifelse(active, next_t - t, zero(T))
        fill!(failed, false)
        perform_step!(integrator, cache)

        finite_state = vec(all(isfinite, integrator.u; dims = 1))
        @. failed = failed | !finite_state
        @. accepted = active & !failed & isfinite(error) & (error <= one(T))
        @. retry_limit = batch_retry_limit(t, next_t)
        @. retcode = ifelse(
            active & !accepted & ((abs(step) <= T(dtmin)) | iszero(retry_limit) | (retry_limit < T(dtmin))),
            ReturnCode.DtLessThanMin, retcode
        )
        @. proposed = ifelse(
            active, abs(step) * batch_pi_scale(
                error, previous_error, naccept == 0, failed,
                beta1, beta2, settings
            ), proposed
        )
        @. proposed = ifelse(active & !accepted, min(proposed, retry_limit), proposed)
        @. previous_error = ifelse(accepted, max(error, qoldinit), previous_error)
        @. naccept = naccept + accepted
        @. nreject = nreject + (active & !accepted)
        @. t = ifelse(accepted, next_t, t)
        @. retcode = ifelse(accepted & (t == tf), ReturnCode.Success, retcode)
        @. active = active & (retcode == ReturnCode.Default)

        mask = transpose(accepted)
        integrator.uprev .= ifelse.(mask, integrator.u, integrator.uprev)
        if fsalfirst !== nothing
            fsalfirst .= ifelse.(mask, fsallast, fsalfirst)
        end
        observer === nothing || observer(integrator, accepted, targets)
    end
    @. retcode = ifelse(active, ReturnCode.MaxIters, retcode)
    return (; u = integrator.uprev, t, naccept, nreject, retcode, integrator.stats)
end
