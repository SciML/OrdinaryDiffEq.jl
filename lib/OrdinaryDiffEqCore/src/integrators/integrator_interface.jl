# We want to make sure that the first argument of change_t_via_interpolation!
# is specialized, yet, it needs to take both ODEIntegrator and DDEIntegrator.
# Hence, we need to have two separate functions.

function _change_t_via_interpolation!(
        integrator, t,
        modify_save_endpoint::Type{Val{T}}, reinitialize_alg = nothing
    ) where {T}
    # Can get rid of an allocation here with a function
    # get_tmp_arr(integrator.cache) which gives a pointer to some
    # cache array which can be modified.
    if integrator.tdir * t < integrator.tdir * integrator.tprev
        error("Current interpolant only works between tprev and t")
    elseif T !== true && integrator.saveiter > 0 &&
            integrator.tdir * t <
            integrator.tdir * integrator.sol.t[integrator.saveiter]
        # The solution stores its times in order, so moving behind a point it already
        # holds cannot be represented: the times invert and every later interpolation
        # over that span reads the wrong side. `Val{true}` is the tstop rewind, which
        # repairs the endpoint itself through `solution_endpoint_match_cur_integrator!`.
        error(
            "cannot change t to $t, the solution already holds a point at " *
                "$(integrator.sol.t[integrator.saveiter]). Moving the integrator behind " *
                "a saved point would leave the saved times out of order."
        )
    elseif t != integrator.t
        if is_constant_cache(integrator.cache)
            integrator.u = integrator(t)
        else
            integrator(integrator.u, t)
        end
        # SDE path: reject noise to rewind W/P, update sqdt
        W = _get_W(integrator)
        if !isnothing(W)
            reject_noise!(W, t - integrator.tprev, integrator.u, integrator.p)
            reject_noise!(_get_P(integrator), t - integrator.tprev, integrator.u, integrator.p)
        end
        integrator.t = t
        integrator.dt = integrator.t - integrator.tprev
        if isnothing(W)
            SciMLBase.reeval_internals_due_to_modification!(
                integrator; callback_initializealg = reinitialize_alg
            )
            # Rebuilding interpolation stages does not rebuild multistep history.
            integrator.derivative_discontinuity = true
        else
            integrator.sqdt = sqrt(abs(integrator.dt))
        end
        if T
            solution_endpoint_match_cur_integrator!(integrator)
        end
    end
    return nothing
end
function SciMLBase.change_t_via_interpolation!(
        integrator::ODEIntegrator,
        t,
        modify_save_endpoint::Type{Val{T}} = Val{
            false,
        }, reinitialize_alg = nothing
    ) where {
        T,
    }
    _change_t_via_interpolation!(integrator, t, modify_save_endpoint, reinitialize_alg)
    return nothing
end

function SciMLBase.reeval_internals_due_to_modification!(
        integrator::ODEIntegrator, continuous_modification = true;
        callback_initializealg = nothing
    )
    if integrator.isdae
        # Reinitialization changes the right endpoint; uprev must still describe tprev.
        SciMLBase.initialize_dae!(
            integrator,
            isnothing(callback_initializealg) ? integrator.initializealg :
                callback_initializealg
        )
    end

    if continuous_modification && integrator.opts.calck
        resize!(integrator.k, integrator.kshortsize) # Reset k for next step!
        alg = unwrap_alg(integrator, false)
        # A non-lazy interpolant keeps its extra stages inside kshortsize, so the
        # resize! above cannot drop them and they stay stale for the shortened dt.
        # Force them to be recomputed; lazy interpolants build them on demand.
        force_calc_end = !SciMLBase.has_lazy_interpolation(alg)
        ode_addsteps!(integrator, integrator.f, true, false, force_calc_end)
    end

    integrator.derivative_discontinuity = false
    integrator.reeval_fsal = true
    return
end

@inline function SciMLBase.get_du(integrator::ODEIntegrator)
    isdiscretecache(integrator.cache) &&
        error("Derivatives are not defined for this stepper.")
    return if get_current_isfsal(integrator.alg, integrator.cache) &&
            !get_current_has_stiff_interpolation(integrator.alg, integrator.cache)
        # Special stiff interpolations do not store the
        # right value in fsallast
        integrator.fsallast
    elseif isempty(integrator.k)
        # Before cache initialization, k is empty and interpolation
        # cannot be used. Compute du directly.
        _get_du_fallback(integrator)
    else
        integrator(integrator.t, Val{1})
    end
end

@inline function _get_du_fallback(integrator::ODEIntegrator)
    return if integrator.isdae
        error(
            "get_du is not available for DAE problems before the first step. " *
                "The derivative is not initialized until the solver has taken a step."
        )
    elseif isinplace(integrator.sol.prob)
        du = similar(integrator.u)
        integrator.f(du, integrator.u, integrator.p, integrator.t)
        du
    else
        integrator.f(integrator.u, integrator.p, integrator.t)
    end
end

@inline function SciMLBase.get_du!(out, integrator::ODEIntegrator)
    isdiscretecache(integrator.cache) &&
        error("Derivatives are not defined for this stepper.")
    if isdiscretecache(integrator.cache)
        out .= integrator.cache.tmp
    else
        return if get_current_isfsal(integrator.alg, integrator.cache) &&
                !get_current_has_stiff_interpolation(integrator.alg, integrator.cache)
            # Special stiff interpolations do not store the
            # right value in fsallast
            out .= integrator.fsallast
        elseif isempty(integrator.k)
            # Before cache initialization, k is empty and interpolation
            # cannot be used. Compute du directly.
            _get_du_fallback!(out, integrator)
        else
            integrator(out, integrator.t, Val{1})
        end
    end
end

@inline function _get_du_fallback!(out, integrator::ODEIntegrator)
    return if integrator.isdae
        error(
            "get_du! is not available for DAE problems before the first step. " *
                "The derivative is not initialized until the solver has taken a step."
        )
    elseif isinplace(integrator.sol.prob)
        integrator.f(out, integrator.u, integrator.p, integrator.t)
    else
        out .= integrator.f(integrator.u, integrator.p, integrator.t)
    end
end

"""
    derivative_discontinuity!(integrator::ODEIntegrator, bool::Bool)

Flag whether the current callback introduced a derivative discontinuity (a change to
`u`, `p`, `t`, or `f` that makes `f(u, p, t)` discontinuous). A `true` triggers extra
work at the start of the next step (FSAL re-evaluation, Jacobian recomputation,
extrapolant reset); a `false` lets the integrator skip it. The default when a callback
fires but does not call this is `true`, the conservative choice.

When several callbacks run on the same step (multiple `DiscreteCallback`s, or
simultaneous events in a `VectorContinuousCallback`), the outcome is **order
independent and any-`true`-wins**:

  - if any callback flags `true`, the step is treated as discontinuous, even if other
    callbacks flag `false` and even if a `false` callback runs last;
  - only if every callback that spoke flagged `false` (and none flagged `true`) is the
    recomputation skipped;
  - if no callback calls this at all, the conservative default (`true`) is kept.

A callback may therefore safely call `derivative_discontinuity!(integrator, false)`
without having to account for what sibling callbacks did. Within a single callback the
last call wins.
"""
function SciMLBase.derivative_discontinuity!(integrator::ODEIntegrator, bool::Bool)
    # A plain assignment: a callback may freely set false. The order-independent
    # any-true-wins merge across simultaneous callbacks is handled by the per-callback
    # verdict folding in apply_callback! / apply_discrete_callback!.
    integrator.derivative_discontinuity = bool
    return
end

function get_proposed_dt(integrator::ODEIntegrator)
    return ifelse(integrator.opts.adaptive, integrator.dtpropose, integrator.dtcache)
end
function set_proposed_dt!(integrator::ODEIntegrator, dt::Number)
    (integrator.dtpropose = dt; integrator.dtcache = dt)
end

function set_proposed_dt!(integrator::ODEIntegrator, integrator2::ODEIntegrator)
    integrator.dtpropose = integrator2.dtpropose
    integrator.dtcache = integrator2.dtcache
    sync_controllers!(integrator.controller_cache, integrator2.controller_cache)
    return nothing
end

#TODO: Bigger caches for most algorithms
@inline function SciMLBase.get_tmp_cache(integrator::ODEIntegrator)
    return get_tmp_cache(integrator::ODEIntegrator, integrator.alg, integrator.cache)
end

# the ordering of the cache arrays is important!!!
@inline function SciMLBase.get_tmp_cache(
        integrator, alg::OrdinaryDiffEqAlgorithm,
        cache::OrdinaryDiffEqConstantCache
    )
    return nothing
end
@inline function SciMLBase.get_tmp_cache(
        integrator, alg::OrdinaryDiffEqAlgorithm,
        cache::OrdinaryDiffEqMutableCache
    )
    return (cache.tmp,)
end
@inline function SciMLBase.get_tmp_cache(
        integrator,
        alg::OrdinaryDiffEqNewtonAdaptiveAlgorithm,
        cache::OrdinaryDiffEqMutableCache
    )
    return (cache.nlsolver.tmp, cache.atmp)
end
@inline function SciMLBase.get_tmp_cache(
        integrator, alg::OrdinaryDiffEqNewtonAlgorithm,
        cache::OrdinaryDiffEqMutableCache
    )
    return (cache.nlsolver.tmp, cache.nlsolver.z)
end
@inline function SciMLBase.get_tmp_cache(
        integrator,
        alg::OrdinaryDiffEqRosenbrockAdaptiveAlgorithm,
        cache::OrdinaryDiffEqMutableCache
    )
    return (cache.tmp, cache.linsolve_tmp)
end

@inline function SciMLBase.get_tmp_cache(
        integrator,
        alg::OrdinaryDiffEqAdaptiveExponentialAlgorithm,
        cache::OrdinaryDiffEqMutableCache
    )
    return (cache.tmp, cache.utilde)
end
@inline function SciMLBase.get_tmp_cache(
        integrator,
        alg::OrdinaryDiffEqExponentialAlgorithm,
        cache::OrdinaryDiffEqMutableCache
    )
    return (cache.tmp, cache.dz)
end
@inline function SciMLBase.get_tmp_cache(
        integrator,
        alg::OrdinaryDiffEqLinearExponentialAlgorithm,
        cache::OrdinaryDiffEqMutableCache
    )
    return (cache.tmp,)
end
@inline function SciMLBase.get_tmp_cache(
        integrator, alg::CompositeAlgorithm,
        cache::CompositeCache
    )
    return get_tmp_cache(integrator, alg.algs[1], cache.caches[1])
end
@inline function SciMLBase.get_tmp_cache(
        integrator, alg::CompositeAlgorithm,
        cache::DefaultCache
    )
    init_ith_default_cache(cache, alg.algs, cache.current)
    return if cache.current == 1
        get_tmp_cache(integrator, alg.algs[1], cache.cache1)
    elseif cache.current == 2
        get_tmp_cache(integrator, alg.algs[2], cache.cache2)
    elseif cache.current == 3
        get_tmp_cache(integrator, alg.algs[3], cache.cache3)
    elseif cache.current == 4
        get_tmp_cache(integrator, alg.algs[4], cache.cache4)
    elseif cache.current == 5
        get_tmp_cache(integrator, alg.algs[5], cache.cache5)
    else
        @assert cache.current == 6
        get_tmp_cache(integrator, alg.algs[6], cache.cache6)
    end
end

@inline function SciMLBase.get_tmp_cache(
        integrator, alg::DAEAlgorithm,
        cache::OrdinaryDiffEqMutableCache
    )
    return (cache.nlsolver.cache.dz, cache.atmp)
end

# SDE cache fallbacks — mirror ODE's pattern for SDE types
for AlgType in (StochasticDiffEqAlgorithm, StochasticDiffEqRODEAlgorithm)
    @eval @inline function SciMLBase.get_tmp_cache(
            integrator, alg::$AlgType,
            cache::StochasticDiffEqConstantCache
        )
        return nothing
    end
    @eval @inline function SciMLBase.get_tmp_cache(
            integrator, alg::$AlgType,
            cache::StochasticDiffEqMutableCache
        )
        return (cache.tmp,)
    end
end

function full_cache(integrator::ODEIntegrator)
    return full_cache_for_alg(integrator.cache, integrator.alg)
end
full_cache_for_alg(cache, alg) = full_cache(cache)
full_cache_for_alg(cache::Union{CompositeCache, DefaultCache}, alg) = full_cache(cache, alg)
function full_cache(cache::CompositeCache, alg::CompositeAlgorithm)
    return Iterators.flatten(map(full_cache_for_alg, cache.caches, alg.algs))
end
function full_cache(cache::DefaultCache, alg::CompositeAlgorithm)
    algs = alg.algs
    init_ith_default_cache(cache, algs, 1)
    init_ith_default_cache(cache, algs, 2)
    init_ith_default_cache(cache, algs, 3)
    init_ith_default_cache(cache, algs, 4)
    init_ith_default_cache(cache, algs, 5)
    init_ith_default_cache(cache, algs, 6)
    caches = (cache.cache1, cache.cache2, cache.cache3, cache.cache4, cache.cache5, cache.cache6)
    return Iterators.flatten(map(full_cache_for_alg, caches, algs))
end
function full_cache(cache::CompositeCache)
    return Iterators.flatten(full_cache(c) for c in cache.caches)
end
function full_cache(cache::DefaultCache)
    caches = (
        cache.cache1, cache.cache2, cache.cache3, cache.cache4, cache.cache5, cache.cache6,
    )
    return Iterators.flatten(full_cache(c) for c in caches)
end

function SciMLBase.add_tstop!(integrator::ODEIntegrator, t)
    integrator.tdir * (t - integrator.t) < zero(integrator.t) &&
        error("Tried to add a tstop that is behind the current time. This is strictly forbidden")
    return push!(integrator.opts.tstops, integrator.tdir * t)
end

SciMLBase.has_tstop(integrator::ODEIntegrator) = !isempty(integrator.opts.tstops)
SciMLBase.first_tstop(integrator::ODEIntegrator) = first(integrator.opts.tstops)
SciMLBase.pop_tstop!(integrator::ODEIntegrator) = pop!(integrator.opts.tstops)

function SciMLBase.add_saveat!(integrator::ODEIntegrator, t)
    integrator.tdir * (t - integrator.t) < zero(integrator.t) &&
        error("Tried to add a saveat that is behind the current time. This is strictly forbidden")
    return push!(integrator.opts.saveat, integrator.tdir * t)
end

function resize!(integrator::ODEIntegrator, i::Int)
    (; cache) = integrator

    foreach_unique_state_buffer(c -> resize!(c, i), integrator)
    resize_f!(integrator.f, i)
    resize_nlsolver!(integrator, i)
    resize_J_W!(cache, integrator, i)
    return resize_non_user_cache!(integrator, cache, i)
end
# we can't use resize!(..., i::Union{Int, NTuple{N,Int}}) where {N} because of method ambiguities with DiffEqBase
function resize!(integrator::ODEIntegrator, i::NTuple{N, Int}) where {N}
    (; cache) = integrator

    for c in full_cache(cache)
        resize!(c, i)
    end
    !isnothing(integrator.fsalfirst) && resize!(integrator.fsalfirst, i)
    !isnothing(integrator.fsallast) && resize!(integrator.fsallast, i)
    resize_f!(integrator.f, i)
    # TODO the parts below need to be adapted for implicit methods
    isdefined(integrator.cache, :nlsolver) && resize_nlsolver!(integrator, i)
    resize_J_W!(cache, integrator, i)
    return resize_non_user_cache!(integrator, cache, i)
end

# default fallback
resize_f!(f, i) = nothing

function resize_f!(f::SplitFunction, i)
    resize!(f._func_cache, i)
    return nothing
end

function resize_J_W! end

function resize_non_user_cache!(integrator::ODEIntegrator, i::Int)
    return resize_non_user_cache!(integrator, integrator.cache, i)
end
function deleteat_non_user_cache!(integrator::ODEIntegrator, i)
    return deleteat_non_user_cache!(integrator, integrator.cache, i)
end
function addat_non_user_cache!(integrator::ODEIntegrator, i)
    return addat_non_user_cache!(integrator, integrator.cache, i)
end

resize_non_user_cache!(integrator::ODEIntegrator, cache, i) = nothing

function resize_non_user_cache!(integrator::ODEIntegrator, cache::CompositeCache, i)
    for _cache in cache.caches
        resize_non_user_cache!(integrator, _cache, i)
    end
    return
end

function deleteat_non_user_cache!(integrator::ODEIntegrator, cache::CompositeCache, i)
    for _cache in cache.caches
        deleteat_non_user_cache!(integrator, _cache, i)
    end
    return
end

function addat_non_user_cache!(integrator::ODEIntegrator, cache::CompositeCache, i)
    for _cache in cache.caches
        addat_non_user_cache!(integrator, _cache, i)
    end
    return
end

function default_subcaches(cache::DefaultCache)
    return ntuple(Val(6)) do i
        field = Symbol(:cache, i)
        isdefined(cache, field) ? getfield(cache, field) : nothing
    end
end

function resize_nlsolver!(integrator::SciMLBase.DEIntegrator, cache::CompositeCache, i::Int)
    for subcache in cache.caches
        resize_nlsolver!(integrator, subcache, i)
    end
    return nothing
end

function resize_nlsolver!(integrator::SciMLBase.DEIntegrator, cache::DefaultCache, i::Int)
    for subcache in default_subcaches(cache)
        subcache === nothing || resize_nlsolver!(integrator, subcache, i)
    end
    return nothing
end

# Restricting the integrator type keeps these methods from overlapping the SDE integrator methods.
const DefaultSolverIntegrator = ODEIntegrator{<:OrdinaryDiffEqCompositeAlgorithm}

function resize_non_user_cache!(integrator::DefaultSolverIntegrator, cache::DefaultCache, i)
    for _cache in default_subcaches(cache)
        _cache === nothing || resize_non_user_cache!(integrator, _cache, i)
    end
    return
end

function deleteat_non_user_cache!(integrator::DefaultSolverIntegrator, cache::DefaultCache, i)
    for _cache in default_subcaches(cache)
        _cache === nothing || deleteat_non_user_cache!(integrator, _cache, i)
    end
    return
end

function addat_non_user_cache!(integrator::DefaultSolverIntegrator, cache::DefaultCache, i)
    for _cache in default_subcaches(cache)
        _cache === nothing || addat_non_user_cache!(integrator, _cache, i)
    end
    return
end

function deleteat_non_user_cache!(integrator::ODEIntegrator, cache, idxs)
    # ordering doesn't matter in deterministic cache, so just resize
    # to match the size of u
    i = length(integrator.u)
    return resize_non_user_cache!(integrator, cache, i)
end

function addat_non_user_cache!(integrator::ODEIntegrator, cache, idxs)
    # ordering doesn't matter in deterministic cache, so just resize
    # to match the size of u
    i = length(integrator.u)
    return resize_non_user_cache!(integrator, cache, i)
end

# Cache fields and `fsalfirst`/`fsallast` often alias, and `deleteat!`/`addat!` are not
# idempotent like `resize!`, so each distinct array is visited exactly once.
function foreach_unique_state_buffer(f, integrator::ODEIntegrator)
    seen = Any[]
    for c in Iterators.flatten(
            (
                full_cache(integrator),
                (integrator.u, integrator.uprev, integrator.uprev2, integrator.fsalfirst, integrator.fsallast),
            )
        )
        (c === nothing || any(s -> s === c, seen)) && continue
        push!(seen, c)
        f(c)
    end
    return nothing
end

function resize_solver_internals!(integrator::ODEIntegrator)
    i = length(integrator.u)
    resize_f!(integrator.f, i)
    resize_nlsolver!(integrator, i)
    resize_J_W!(integrator.cache, integrator, i)
    return nothing
end

function deleteat!(integrator::ODEIntegrator, idxs)
    foreach_unique_state_buffer(c -> deleteat!(c, idxs), integrator)
    resize_solver_internals!(integrator)
    return deleteat_non_user_cache!(integrator, integrator.cache, idxs)
end

# `addat!` on the state buffers appends, so `idxs` must name the indices after the end.
function appended_range(integrator, idxs)
    n = length(integrator.u)
    r = (n + 1):(n + length(idxs))
    valid = all(zip(idxs, r)) do (idx, expected)
        return idx isa Integer && !(idx isa Bool) && idx == expected
    end
    valid || throw(ArgumentError("`addat!` appends components, so `idxs` must be $r, got $idxs"))
    return r
end

# The next step starts from the step history, so it gets `val` as well.
function set_added_components!(integrator, r, val)
    for v in (integrator.u, integrator.uprev, integrator.uprev2)
        v isa AbstractArray && (v[r] .= val)
    end
    set_added_step_history!(integrator.cache, r, val)
    return nothing
end

function set_added_step_history!(cache, r, val)
    for name in (:uprev2, :uprev3, :uprev4)
        isdefined(cache, name) || continue
        v = getfield(cache, name)
        v isa AbstractArray && (v[r] .= val)
    end
    return nothing
end

function set_added_step_history!(cache::CompositeCache, r, val)
    for subcache in cache.caches
        set_added_step_history!(subcache, r, val)
    end
    return nothing
end

function set_added_step_history!(cache::DefaultCache, r, val)
    for subcache in default_subcaches(cache)
        subcache === nothing || set_added_step_history!(subcache, r, val)
    end
    return nothing
end

"""
    addat!(integrator::ODEIntegrator, idxs)
    addat!(integrator::ODEIntegrator, idxs, val)

Append `length(idxs)` components to a resizable integrator.
With two arguments, only the number of indices is used and the new components start at zero.
With three arguments, `idxs` must name the consecutive integer indices immediately after the current state.
`val` may be a scalar or an array broadcastable to the new entries.
The state and step history are updated before solver caches are rebuilt.
"""
function addat!(integrator::ODEIntegrator, idxs)
    n = length(integrator.u)
    return addat!(integrator, (n + 1):(n + length(idxs)), zero(eltype(integrator.u)))
end

function addat!(integrator::ODEIntegrator, idxs, val)
    r = appended_range(integrator, idxs)
    isempty(r) && return nothing
    # Converting first means a bad `val` throws before any buffer is grown.
    added = similar(integrator.u, length(r)) .= val
    foreach_unique_state_buffer(c -> addat!(c, r), integrator)
    set_added_components!(integrator, r, added)
    resize_solver_internals!(integrator)
    addat_non_user_cache!(integrator, integrator.cache, r)
    derivative_discontinuity!(integrator, true)
    return nothing
end

function terminate!(integrator::ODEIntegrator, retcode = ReturnCode.Terminated)
    integrator.sol = SciMLBase.solution_new_retcode(integrator.sol, retcode)
    integrator.opts.tstops.valtree = typeof(integrator.opts.tstops.valtree)()
    return
end

const EMPTY_ARRAY_OF_PAIRS = Pair[]

SciMLBase.has_rng(::ODEIntegrator) = true
SciMLBase.get_rng(integrator::ODEIntegrator) = integrator.rng
function SciMLBase.set_rng!(integrator::ODEIntegrator, rng)
    R = typeof(integrator.rng)
    if !isa(rng, R)
        throw(
            ArgumentError(
                "Cannot set RNG of type $(typeof(rng)) on an integrator " *
                    "whose RNG type parameter is $R. " *
                    "Construct a new integrator via `init(prob, alg; rng = your_rng)` instead."
            )
        )
    end
    integrator.rng = rng
    # Sync framework-constructed noise processes (SDE only, no-op when W/P are nothing)
    W = _get_W(integrator)
    if !isnothing(W) && integrator.noise === nothing
        W.rng = rng
    end
    P = _get_P(integrator)
    if !isnothing(P)
        P.rng = rng
    end
    return nothing
end

function reinit_nlsolver!(cache)
    isdefined(cache, :nlsolver) || return nothing
    nlsolver = cache.nlsolver
    for nls in (nlsolver isa AbstractArray ? nlsolver : (nlsolver,))
        hasfield(typeof(nls), :prev_θ) && (nls.prev_θ = one(nls.prev_θ))
        hasfield(typeof(nls), :cache) && hasfield(typeof(nls.cache), :firstcall) &&
            (nls.cache.firstcall = true)
    end
    return nothing
end
reinit_nlsolver!(cache::CompositeCache) = foreach(reinit_nlsolver!, cache.caches)
function reinit_nlsolver!(cache::DefaultCache)
    isdefined(cache, :cache1) && reinit_nlsolver!(cache.cache1)
    isdefined(cache, :cache2) && reinit_nlsolver!(cache.cache2)
    isdefined(cache, :cache3) && reinit_nlsolver!(cache.cache3)
    isdefined(cache, :cache4) && reinit_nlsolver!(cache.cache4)
    isdefined(cache, :cache5) && reinit_nlsolver!(cache.cache5)
    isdefined(cache, :cache6) && reinit_nlsolver!(cache.cache6)
    return nothing
end

SciMLBase.has_reinit(integrator::ODEIntegrator) = true
function SciMLBase.reinit!(integrator::ODEIntegrator; kwargs...)
    prob = integrator.sol.prob
    if prob isa SciMLBase.DAEProblem
        if isinplace(prob)
            recursivecopy!(integrator.du, prob.du0)
        else
            integrator.du = recursivecopy(prob.du0)
        end
    end
    return SciMLBase.reinit!(integrator, prob.u0; kwargs...)
end

function SciMLBase.reinit!(
        integrator::ODEIntegrator, u0;
        t0 = integrator.sol.prob.tspan[1],
        tf = integrator.sol.prob.tspan[2],
        erase_sol = true,
        tstops = integrator.opts.tstops_cache,
        saveat = integrator.opts.saveat_cache,
        d_discontinuities = integrator.opts.d_discontinuities_cache,
        reset_dt = (integrator.dtcache == zero(integrator.dt)) &&
            integrator.opts.adaptive,
        reinit_dae = true,
        reinit_callbacks = true, initialize_save = true,
        reinit_cache = true,
        reinit_controller = true,
        reinit_retcode = true,
        rng = nothing
    )
    if reinit_dae && SciMLBase.has_initializeprob(integrator.sol.prob.f)
        # This is `remake` infrastructure. `reinit!` is somewhat like `remake` for
        # integrators, so we reuse some of the same pieces. If we pass `integrator.p`
        # for `p`, it means we don't want to change it. If we pass `missing`, this
        # function may (correctly) assume `newp` aliases `prob.p` and copy it, which we
        # want to avoid. So we pass an empty array of pairs to make it think this is
        # a symbolic `remake` and it can modify `newp` inplace. The array of pairs is a
        # const global to avoid allocating every time this function is called.
        root_indp = SciMLBase.get_root_indp(integrator.sol.prob)
        u0,
            newp = SciMLBase.late_binding_update_u0_p(
            integrator.sol.prob, root_indp, u0,
            EMPTY_ARRAY_OF_PAIRS, t0, u0, integrator.p
        )
        if newp !== integrator.p
            integrator.p = newp
            sol = integrator.sol
            @reset sol.prob.p = newp
            integrator.sol = sol
        end
    end
    # Null u0 (e.g., MTK systems with only observed/algebraic variables and no state).
    # `init` coerces such a `nothing` to the working state (`Float64[]`), but `prob.u0`
    # (the default here) and `late_binding_update_u0_p` can still hand back `nothing`.
    # There is no state to reinitialize, so fall back to the integrator's current `u`,
    # which downstream copying/saving can handle uniformly.
    if u0 === nothing
        u0 = integrator.u
    end
    if isinplace(integrator.sol.prob)
        recursivecopy!(integrator.u, u0)
        recursivecopy!(integrator.uprev, integrator.u)
    else
        integrator.u = u0
        integrator.uprev = integrator.u
    end

    if alg_extrapolates(integrator.alg)
        if isinplace(integrator.sol.prob)
            recursivecopy!(integrator.uprev2, integrator.uprev)
        else
            integrator.uprev2 = integrator.uprev
        end
    end

    integrator.t = t0
    integrator.tprev = t0

    # Initialization changes the ImplicitDiscrete start state, so run it before
    # save_start and preserve any InitialFailure instead of resetting it below.
    implicit_discrete = integrator.sol.prob isa SciMLBase.ImplicitDiscreteProblem
    if reinit_dae && implicit_discrete
        if reinit_retcode
            integrator.sol = SciMLBase.solution_new_retcode(
                integrator.sol, ReturnCode.Default
            )
        end
        SciMLBase.initialize_dae!(integrator)
        update_uprev!(integrator)
        u0 = integrator.u
    end

    tType = typeof(integrator.t)
    tspan = (tType(t0), tType(tf))
    integrator.tspan_end = tspan[2]
    integrator.saveat_active = saveat
    if integrator.opts.save_end_user === nothing
        integrator.opts.save_end = integrator.opts.save_everystep ||
            isempty(saveat) || saveat isa Number ||
            tspan[2] in saveat
    end
    reinit_tstops!(
        tType, integrator.opts.tstops, tstops, d_discontinuities, tspan;
        p = parameter_values(integrator)
    )
    reinit_saveat!(tType, integrator.opts.saveat, saveat, tspan)
    reinit_d_discontinuities!(tType, integrator.opts.d_discontinuities, d_discontinuities, tspan)
    if erase_sol
        if integrator.opts.save_start
            resize_start = 1
        else
            resize_start = 0
        end
        resize!(integrator.sol.u, resize_start)
        resize!(integrator.sol.t, resize_start)
        if _has_ks(integrator)
            resize!(integrator.sol.k, resize_start)
        end

        if integrator.opts.save_start || (!isempty(saveat) && saveat[1] == tType(t0))
            copyat_or_push!(integrator.sol.t, 1, t0)
            if integrator.opts.save_idxs === nothing
                copyat_or_push!(integrator.sol.u, 1, u0)
            else
                u_initial = u0[integrator.opts.save_idxs]
                copyat_or_push!(integrator.sol.u, 1, u_initial, Val{false})
            end
        end
        if integrator.sol.u_analytic !== nothing
            resize!(integrator.sol.u_analytic, 0)
        end
        if is_composite_algorithm(integrator.alg)
            resize!(integrator.sol.alg_choice, resize_start)
        end
        integrator.saveiter = resize_start
        if integrator.opts.dense
            integrator.saveiter_dense = resize_start
        end
    end
    integrator.iter = 0
    integrator.success_iter = 0
    integrator.derivative_discontinuity = false

    # full re-initialize the controller in timestepping
    if reinit_controller
        reinit_controller!(integrator, integrator.controller_cache)
        set_EEst!(integrator, oneunit(get_EEst(integrator)))
    end

    if rng !== nothing
        SciMLBase.set_rng!(integrator, rng)
    end

    # as in `__init`, the callbacks and the cache are initialized with dt = 0, and the initial dt is
    # chosen after them (for a composite algorithm, with the algorithm `initialize!` selects) unless
    # one of them set it or terminated the integration
    reset_dt && (integrator.dt = zero(integrator.dt))

    if reinit_dae && !implicit_discrete &&
            (integrator.isdae || SciMLBase.has_initializeprob(integrator.sol.prob.f))
        SciMLBase.initialize_dae!(integrator)
        update_uprev!(integrator)
    end

    # before the callbacks are initialized, so that a status one of them sets (`terminate!`) is kept
    if reinit_retcode && !(reinit_dae && implicit_discrete)
        integrator.sol = SciMLBase.solution_new_retcode(integrator.sol, ReturnCode.Default)
    end

    integrator.callback_finalization_started = false
    if reinit_callbacks
        initialize_callbacks!(integrator, initialize_save)
    end

    if reinit_cache
        integrator.eigen_est = inv(one(integrator.eigen_est))
        reinit_choice_function!(integrator.alg)
        reinit_nlsolver!(integrator.cache)
        initialize!(integrator, integrator.cache)
    end

    if reset_dt && iszero(integrator.dt) && !isempty(integrator.opts.tstops)
        auto_dt_reset!(integrator)
    end

    reinit_noise!(_get_W(integrator), integrator.dt)

    # Starting-time discontinuity handling: mirrors `__init`.
    handle_starting_time_discontinuity!(integrator)

    return nothing
end

# Extensible initdt hook: ODE defaults to ode_determine_initdt.
# SDE extends this in StochasticDiffEq to pass the stochastic order.
"""
    _determine_initdt(integrator) -> dt

Convenience wrapper that calls [`ode_determine_initdt`](@ref) with the fields of
`integrator` (state, tolerances, norm, problem).
"""
function _determine_initdt(integrator)
    tdir = integrator.tdir
    dtmax = tdir * min(
        abs(integrator.opts.dtmax), abs(first_tstop(integrator) - tdir * integrator.t)
    )
    return ode_determine_initdt(
        integrator.u, integrator.t,
        tdir, dtmax,
        integrator.opts.abstol, integrator.opts.reltol,
        integrator.opts.internalnorm, integrator.sol.prob,
        integrator
    )
end

function SciMLBase.auto_dt_reset!(integrator::ODEIntegrator)
    integrator.dt = _determine_initdt(integrator)
    integrator.dtpropose = integrator.dt
    return increment_nf!(integrator.stats, 2)
end

"""
    increment_nf!(stats, amt = 1)

Increment the RHS-evaluation counter `stats.nf` by `amt`.
"""
function increment_nf!(stats, amt = 1)
    return stats.nf += amt
end

function SciMLBase.set_t!(integrator::ODEIntegrator, t::Real)
    if integrator.opts.save_everystep
        error(
            "Integrator time cannot be reset unless it is initialized",
            " with save_everystep=false"
        )
    end
    return if alg_extrapolates(integrator.alg) || !isdtchangeable(integrator.alg)
        reinit!(
            integrator, integrator.u;
            t0 = t,
            reset_dt = false,
            reinit_callbacks = false,
            reinit_cache = false,
            reinit_controller = false
        )
    else
        integrator.t = t
    end
end

function SciMLBase.set_u!(integrator::ODEIntegrator, u)
    if integrator.opts.save_everystep
        error(
            "Integrator state cannot be reset unless it is initialized",
            " with save_everystep=false"
        )
    end
    integrator.u = u
    return derivative_discontinuity!(integrator, true)
end

SciMLBase.has_stats(i::ODEIntegrator) = true

DiffEqBase.get_tstops(integ::ODEIntegrator) = integ.opts.tstops
DiffEqBase.get_tstops_array(integ::ODEIntegrator) = get_tstops(integ).valtree
DiffEqBase.get_tstops_max(integ::ODEIntegrator) = maximum(get_tstops_array(integ))
