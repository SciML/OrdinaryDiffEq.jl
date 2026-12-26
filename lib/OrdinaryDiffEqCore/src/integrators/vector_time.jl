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

const VectorTimeProblem = ODEProblem{U, TS} where {U, TS <: Tuple{AbstractVector, AbstractVector}}
const VectorTimeIntegrator = ODEIntegrator{A, true, U, DU, T} where {A, U, DU, T <: BatchTime}

"""
    supports_vector_time(alg)

Whether `alg` supports independent time vectors in its in-place cache and step.
Solver packages return `true` for methods that support both vector clocks and
per-column error estimates. The default is `false`.
"""
supports_vector_time(alg) = false

struct BatchControllerCache{E, C, L} <: AbstractControllerCache
    EEst::E
    controller::C
    lanes::L
end

function set_EEst!(cache::BatchControllerCache, error::AbstractVector)
    copyto!(cache.EEst, error)
    return nothing
end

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

function check_batch_targets(targets, t, tf, direction, active)
    all(@. !active | ifelse(direction > 0, (t < targets) & (targets <= tf), (tf <= targets) & (targets < t))) ||
        throw(ArgumentError("Active batch targets must advance toward the final time without passing it."))
    return nothing
end

function loopheader!(integrator::VectorTimeIntegrator)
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

function loopfooter!(integrator::VectorTimeIntegrator)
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
        check_batch_targets(target_storage, t, tf, direction, active)
    end
    if integrator.opts.save_everystep && any(accepted) && (integrator.opts.save_end || any(active))
        save_batch!(integrator)
    end
    return nothing
end

function save_batch!(integrator)
    push!(integrator.sol.t, copy(integrator.t.values))
    push!(integrator.sol.u, copy(integrator.uprev))
    return nothing
end

function batch_trial_available!(integrator)
    (; active, retcode) = integrator.controller_cache.lanes
    if integrator.iter >= integrator.opts.maxiters
        @. retcode = ifelse(active, ReturnCode.MaxIters, retcode)
        fill!(active, false)
        return false
    end
    return any(active)
end

@inline function vector_trial!(integrator)
    loopheader!(integrator)
    perform_step!(integrator, integrator.cache)
    loopfooter!(integrator)
    return nothing
end

"""
    batch_stats(integrator)

Return the live `naccept`, `nreject`, and `retcode` vectors for an integrator
initialized with a tuple of time vectors. The vectors share the state backend
and have one entry per trajectory. Each entry is read-only to callers.
"""
function batch_stats(integrator::VectorTimeIntegrator)
    (; naccept, nreject, retcode) = integrator.controller_cache.lanes
    return (; naccept, nreject, retcode)
end

function finish_batch!(integrator::VectorTimeIntegrator)
    (; naccept, nreject, retcode) = batch_stats(integrator)
    copyto!(integrator.u, integrator.uprev)
    integrator.stats.naccept = sum(naccept)
    integrator.stats.nreject = sum(nreject)
    if !any(integrator.controller_cache.lanes.active)
        if integrator.opts.save_end && (isempty(integrator.sol.t) || last(integrator.sol.t) != integrator.t.values)
            save_batch!(integrator)
        end
        code = ReturnCode.T(mapreduce(Int, max, retcode))
        integrator.sol = SciMLBase.solution_new_retcode(integrator.sol, code)
    end
    return integrator.sol
end

function SciMLBase.solve!(integrator::VectorTimeIntegrator)
    while batch_trial_available!(integrator)
        vector_trial!(integrator)
    end
    return finish_batch!(integrator)
end

function SciMLBase.step!(integrator::VectorTimeIntegrator)
    while batch_trial_available!(integrator)
        vector_trial!(integrator)
        any(integrator.controller_cache.lanes.accepted) && break
    end
    finish_batch!(integrator)
    return nothing
end

function SciMLBase.done(integrator::VectorTimeIntegrator)
    batch_trial_available!(integrator) && return false
    integrator.sol.retcode == ReturnCode.Default && finish_batch!(integrator)
    return true
end

struct VectorTimeInterpolation <: SciMLBase.AbstractDiffEqInterpolation end
SciMLBase.interp_summary(::VectorTimeInterpolation) = "No interpolation"
(::VectorTimeInterpolation)(args...) = throw(ArgumentError("Use the saved states and times of the vector-time solution."))

function SciMLBase.init(
        prob::VectorTimeProblem, alg::OrdinaryDiffEqAlgorithm;
        u0 = prob.u0, p = prob.p, tspan = prob.tspan, kwargs...
    )
    if u0 !== prob.u0 || p !== prob.p || tspan !== prob.tspan
        return SciMLBase.init(SciMLBase.remake(prob; u0, p, tspan), alg; kwargs...)
    end
    return init_vector_time(prob, alg; prob.kwargs..., kwargs...)
end

function SciMLBase.solve(prob::VectorTimeProblem, alg::OrdinaryDiffEqAlgorithm; kwargs...)
    return solve!(SciMLBase.init(prob, alg; kwargs...))
end

function init_vector_time(
        prob::VectorTimeProblem, alg::OrdinaryDiffEqAlgorithm;
        dt = nothing, abstol = 1.0e-6, reltol = 1.0e-3, dtmin = 0, dtmax = Inf,
        maxiters::Integer = 100_000, targets = nothing, active = nothing, failed = nothing,
        observer = nothing, adaptive = true, dense = false, callback = nothing,
        save_start = true, save_end = true, save_everystep = false, save_on = true,
        verbose = Standard(), kwargs...
    )
    supports_vector_time(alg) ||
        throw(ArgumentError("$(nameof(typeof(alg))) does not support independent time vectors."))
    isempty(kwargs) || throw(ArgumentError("Unsupported vector-time solve options: $(keys(kwargs))."))
    adaptive && !dense && callback === nothing ||
        throw(ArgumentError("Vector-time stepping requires adaptive = true, dense = false, and callback = nothing."))
    (; f, u0, p) = prob
    t0, tf = prob.tspan
    endpoint_type = promote_type(eltype(t0), eltype(tf))
    T = endpoint_type <: Integer ? float(endpoint_type) : endpoint_type
    isinplace(prob) && u0 isa AbstractMatrix{<:AbstractFloat} && T <: AbstractFloat ||
        throw(ArgumentError("Vector-time stepping requires an in-place ODE with a floating-point state matrix and time vectors."))
    f isa ODEFunction && f.mass_matrix === I && !SciMLBase.has_initialization_data(f) ||
        throw(ArgumentError("Vector-time stepping requires a plain ODE with an identity mass matrix."))
    targets = isnothing(targets) ? copyto!(similar(tf, T), tf) : targets
    active = isnothing(active) ? similar(t0, Bool) : active
    failed = isnothing(failed) ? similar(active) : failed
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

    t = copyto!(similar(t0, T), t0)
    tf = copyto!(similar(t), tf)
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
    target_storage = targets isa typeof(t) ? targets : copyto!(similar(t), targets)
    check_batch_targets(target_storage, t, tf, direction, active)
    step = direction .* proposed
    fill!(failed, false)
    accepted = similar(active)
    next_t = BatchTime(copyto!(similar(t), t))
    retry_limit = similar(t)
    naccept = fill!(similar(t, Int), 0)
    nreject = fill!(similar(t, Int), 0)
    retcode = similar(t, ReturnCode.T)
    @. retcode = ifelse(active, ReturnCode.Default, ReturnCode.Success)

    error_type = promote_type(eltype(u0), T)
    controller = default_controller(error_type, alg)
    controller isa PIController || throw(ArgumentError("Batched ODE steps require a PI controller."))
    basic = resolve_basic(controller.basic, alg, error_type)
    # The device closure only captures numeric controller settings.
    knobs = (;
        basic.qmin, basic.qmax, basic.qmax_first_step, basic.gamma,
        basic.qsteady_min, basic.qsteady_max, basic.failfactor,
    )
    settings = Ref(knobs)
    (; beta1, beta2, qoldinit) = controller
    EEst = similar(t, error_type)
    previous_error = fill!(similar(EEst), qoldinit)
    lanes = (; active, failed, accepted, next_t, retry_limit, naccept, nreject, retcode, previous_error, targets)
    controller_cache = BatchControllerCache(EEst, (; beta1, beta2, qoldinit, settings), lanes)
    opts = (;
        adaptive = true, abstol, reltol, internalnorm = batch_norm, dtmin = T(dtmin), dtmax = T(dtmax), maxiters, observer,
        stage_limiter! = trivial_limiter!, calck = false, save_end = save_on && save_end,
        save_everystep = save_on && save_everystep,
    )
    verbose_spec = _process_verbose_param(verbose)
    limiters = resolve_stage_step_limiters(alg, trivial_limiter!, trivial_limiter!, verbose_spec)
    all(limiter -> limiter === trivial_limiter!, limiters) ||
        throw(ArgumentError("Vector-time stepping requires the default stage and step limiters."))
    u = copy(u0)
    uprev = copy(u0)
    t_batch = BatchTime(t)
    dt_batch = BatchTime(step)
    tspan_end = BatchTime(tf)
    U = eltype(u)
    cache = alg_cache(
        alg, u, u, U, U, T, uprev, uprev, f, t_batch, dt_batch,
        reltol, p, false, Val(true), verbose_spec
    )
    fsalfirst, fsallast = get_fsalfirstlast(cache, u)
    stats = SciMLBase.DEStats(0)
    sol = SciMLBase.build_solution(
        prob, alg, typeof(t)[], typeof(u)[]; stats, interp = VectorTimeInterpolation(), calculate_error = false
    )
    k = typeof(u)[]
    tprev = BatchTime(copyto!(similar(t), t))
    dtpropose = BatchTime(proposed)
    tstop_target = BatchTime(target_storage)
    eigen_est = last_event_error = zero(T)
    integrator = ODEIntegrator{
        typeof(alg), true, typeof(u), Nothing, typeof(t_batch), typeof(p), T,
        typeof(direction), typeof(k), typeof(sol), typeof(f), typeof(cache), typeof(opts),
        typeof(fsalfirst), T, Nothing, Nothing, Nothing, typeof(controller_cache),
        Nothing, Nothing, Nothing, Nothing, Nothing, Nothing, Nothing, Nothing,
    }(
        sol, u, nothing, k, t_batch, dt_batch, f, p,
        uprev, uprev, nothing, tprev, tspan_end, false,
        alg, dt_batch, isdtchangeable(alg), false, 0,
        dtpropose, direction, eigen_est, controller_cache,
        0, 0, 0, 0, cache, nothing,
        0, false, false, false, false, false, tstop_target, dt_batch,
        false, false, 0, 1, last_event_error, false, false, false,
        false, true, false, opts, stats, nothing, nothing,
        fsalfirst, fsallast, nothing, false, t_batch, nothing, nothing, nothing,
        nothing, nothing, nothing, nothing,
    )
    if any(active)
        initialize!(integrator, cache)
        @. retcode = ifelse(active & failed, ReturnCode.InitialFailure, retcode)
        @. active = active & !failed
    end

    save_on && save_start && save_batch!(integrator)
    return integrator
end
