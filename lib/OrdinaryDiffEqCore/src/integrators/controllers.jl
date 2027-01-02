"""
    AbstractController

Supertype of every step-size controller. A concrete subtype is a small
holder for the controller's tuning knobs — typically just a `basic` field
holding a [`CommonControllerOptions`](@ref) (resolved) or a `NamedTuple`
of user-supplied overrides (unresolved, awaiting [`resolve_basic`](@ref))
plus any controller-specific scalars (like `PIController`'s `beta1` /
`beta2`).

Per-solve mutable state (`q11`, `qold`, `dtacc`, `erracc`, the scalar
error estimate, …) lives on the cache subtype, not on the controller
itself. See [`AbstractControllerCache`](@ref).

Required methods to implement when adding a new controller:
[`setup_controller_cache`](@ref), [`stepsize_controller!`](@ref),
[`step_accept_controller!`](@ref), [`step_reject_controller!`](@ref).
Optional methods: [`accept_step_controller`](@ref),
[`post_newton_controller!`](@ref), [`reinit_controller!`](@ref),
[`sync_controllers!`](@ref), [`reset_alg_dependent_opts!`](@ref).
"""
abstract type AbstractController end

"""
    CommonControllerOptions{T}

Type-stable, fully-resolved bundle of the standard step-size knobs every
adaptive controller uses. All seven fields have concrete element type `T`
(no `Union{Nothing, T}`), so reads in the hot path
(`stepsize_controller!`, accessors like [`get_qmin`](@ref)) are inferable.

The fields are:

- `qmin` / `qmax`: lower / upper bounds on the per-step shrink/grow factor.
- `qmax_first_step`: looser `qmax` applied to the very first accepted step
  (mirrors Sundials CVODE — the initial dt from automatic step-size
  selection is approximate, so a much larger growth is allowed once).
- `gamma`: safety factor applied to the controller's predicted dt change
  (used by `IController`, `PIController`, `PredictiveController`, and the
  algorithm-specific BDF/JVODE controllers; `PIDController` ignores `gamma`
  and limits dt via its `limiter` / `accept_safety` instead).
- `qsteady_min` / `qsteady_max`: deadband — if the proposed factor lies
  inside this interval, dt is held constant.
- `failfactor`: post-Newton-failure shrink factor used by
  [`post_newton_controller!`](@ref).
- 'discontinuity_detection': If `discontinuity_detection` is set to true, the algorithm will run the autonomous
    discontinuity detection to predict the best next timestep after step rejection.
    Otherwise, it follows the default step rejection algorithm. This feature is currently
    defaulted off.
- `disco_probs`: If `discontinuity_detection` is set to true, this field holds the vector of
`IntervalNonlinearProblem`s used for discontinuity detection. Otherwise, it can be left empty.


User-supplied overrides flow through controllers as a `NamedTuple` of
keyword arguments (whatever subset the user passed). At
`setup_controller_cache` time, [`resolve_basic`](@ref) constructs a fresh
`CommonControllerOptions{QT}` by filling in unset entries from the
algorithm-specific defaults (`qmin_default(alg)`, `qmax_default(alg)`, …).
So a user-constructed `BDFController()` picks up BDF-tuned defaults
(`qmax = 5`, `qsteady_min = 9//10`, `qsteady_max = 12//10`, …) while a
user-constructed `IController()` falls back to the generic defaults
(`qmin = 1//5`, `qmax = 10`, …). This matches the historical behavior of
the per-algorithm step-size knobs that used to live on the
`OrdinaryDiffEq` algorithm structs themselves.
"""
struct CommonControllerOptions{T, NLPType}
    qmin::T
    qmax::T
    qmax_first_step::T
    gamma::T
    qsteady_min::T
    qsteady_max::T
    failfactor::T
    discontinuity_detection::Bool
    disco_probs::Vector{NLPType}
end


# Step-size knobs need to hold rational defaults like `1//5`, so an integer
# (when the user passed a plain `Int` like `qmax = 3`) is promoted to a
# float type before resolving.
@inline _floatify_QT(::Type{T}) where {T <: Integer} = float(T)
@inline _floatify_QT(::Type{T}) where {T} = T

"""
    resolve_basic(overrides::NamedTuple, alg, ::Type{QT})
    resolve_basic(opts::CommonControllerOptions, alg, ::Type{QT})

Return a fully-resolved `CommonControllerOptions{QT}` by combining the
user-supplied `overrides` (a NamedTuple containing whatever subset of
`qmin`, `qmax`, `qmax_first_step`, `gamma`, `qsteady_min`, `qsteady_max`,
`failfactor` the user passed) with the algorithm-specific defaults
(`qmin_default(alg)`, `qmax_default(alg)`, …). Each entry is converted to
`QT`. Called from each controller's `setup_controller_cache` method so
that user-constructed controllers (e.g. `BDFController(qmax = 20)`) get
sensible per-algorithm defaults for the knobs they didn't set.

The `CommonControllerOptions`-input form lets already-resolved controllers
be re-resolved against a (possibly new) element type `QT` without going
through the override mechanism — useful when a composite algorithm
re-keys controller caches to a different scalar type.
"""
function resolve_basic(
        overrides::NamedTuple, alg, ::Type{QT};
        disco_probs = IntervalNonlinearProblem[]
    ) where {QT}
    return CommonControllerOptions{QT, eltype(disco_probs)}(
        QT(_override_or_default(overrides, Val(:qmin), qmin_default(alg))),
        QT(_override_or_default(overrides, Val(:qmax), qmax_default(alg))),
        QT(_override_or_default(overrides, Val(:qmax_first_step), qmax_first_step_default(alg))),
        QT(_override_or_default(overrides, Val(:gamma), gamma_default(alg))),
        QT(_override_or_default(overrides, Val(:qsteady_min), qsteady_min_default(alg))),
        QT(_override_or_default(overrides, Val(:qsteady_max), qsteady_max_default(alg))),
        QT(_override_or_default(overrides, Val(:failfactor), failfactor_default(alg))),
        Bool(_override_or_default(overrides, Val(:discontinuity_detection), false)),
        disco_probs
    )
end

# Constant-folds away: `haskey` and the field lookup are both compile-time
# resolvable for a NamedTuple with statically known field names.
@inline function _override_or_default(overrides::NamedTuple, ::Val{key}, default) where {key}
    haskey(overrides, key) || return default
    v = getfield(overrides, key)
    return v === nothing ? default : v
end

function resolve_basic(
        opts::CommonControllerOptions, alg, ::Type{QT};
        disco_probs = opts.disco_probs
    ) where {QT}
    return CommonControllerOptions{QT, eltype(disco_probs)}(
        QT(opts.qmin), QT(opts.qmax), QT(opts.qmax_first_step),
        QT(opts.gamma), QT(opts.qsteady_min), QT(opts.qsteady_max),
        QT(opts.failfactor), opts.discontinuity_detection, disco_probs
    )
end

# Pick a sensible QT (element type) for resolving a controller whose
# `basic` field hasn't been resolved against an algorithm yet. The
# `CommonControllerOptions` branch is hit when a user passed an
# already-resolved options struct directly; the `NamedTuple` branch is
# hit for the keyword-form controllers (e.g. `IController(qmax = 20)`)
# whose overrides are still raw kwargs until `setup_controller_cache`.
@inline _resolved_QT(opts::CommonControllerOptions{T}) where {T} = _floatify_QT(T)
@inline _resolved_QT(::NamedTuple{(), Tuple{}}) = Float64
@inline _resolved_QT(overrides::NamedTuple) =
    _floatify_QT(promote_type(map(typeof, values(overrides))...))

"""
    AbstractControllerCache

Each controller cache is expected to own the scalar error estimate used by the
step-size logic and exposed to users as `get_EEst(integrator)`. The accessors
[`get_EEst`](@ref) and [`set_EEst!`](@ref) read/write that scalar; the default
implementations dispatch on a `EEst` field. Controllers that track multiple
error estimates (e.g. BDF methods with `EEst1`, `EEst2`) can either still hold
a canonical scalar EEst or override the accessors directly.
"""
abstract type AbstractControllerCache end

"""
    get_EEst(controller_cache)
    get_EEst(integrator)

Return the scalar error estimate stored by the controller cache. When passed
an integrator, forwards to its `controller_cache`. The fallback reads the
`EEst` field on the cache; controllers that represent the error estimate
differently can override this method.
"""
@inline get_EEst(cache::AbstractControllerCache) = getfield(cache, :EEst)
@inline get_EEst(integrator::SciMLBase.DEIntegrator) =
    get_EEst(getfield(integrator, :controller_cache))

"""
    set_EEst!(controller_cache, val)
    set_EEst!(integrator, val)

Store `val` as the scalar error estimate on the controller cache. When passed
an integrator, forwards to its `controller_cache`. The fallback writes the
`EEst` field on the cache; controllers that represent the error estimate
differently can override this method.
"""
@inline set_EEst!(cache::AbstractControllerCache, val) =
    setfield!(cache, :EEst, convert(fieldtype(typeof(cache), :EEst), val))
@inline set_EEst!(integrator::SciMLBase.DEIntegrator, val) =
    set_EEst!(getfield(integrator, :controller_cache), val)

"""
    setup_controller_cache(alg, algcache, controller::AbstractController, ::Type{EEstT})::AbstractControllerCache

This function takes a controller together with the time stepping algorithm to
construct and initialize the respective cache for the controller. The
`EEstT` type parameter is the element type of the error estimate stored on
the returned cache (matches what used to live on `get_EEst(integrator)`).
"""
setup_controller_cache

# Back-compat dispatch for any 3-arg or 4-arg implementation still in the ecosystem.
# New code should pass the `EEstT` type parameter and `disco_probs` explicitly.
setup_controller_cache(alg, cache, controller::AbstractController) =
    setup_controller_cache(alg, cache, controller, Float64, IntervalNonlinearProblem[])
setup_controller_cache(alg, cache, controller::AbstractController, ::Type{E}) where {E} =
    setup_controller_cache(alg, cache, controller, E, IntervalNonlinearProblem[])

"""
    accept_step_controller(integrator, alg)::Bool
    accept_step_controller(integrator, controller_cache::AbstractControllerCache, alg)::Bool

This function decides whether the current time step should be accepted or rejected.
A return value of `false` corresponds to a rejection.
"""
accept_step_controller

"""
    stepsize_controller!(integrator, alg)
    stepsize_controller!(integrator, controller_cache::AbstractControllerCache, alg)

Update the cache to compute the new order of the time marching algorithm and prepare
for an update of the time step. The update can be either due to a rejection or acceptance
of the current time step.
"""
stepsize_controller!

"""
    step_accept_controller!(integrator, alg, q)
    step_accept_controller!(integrator, controller_cache::AbstractControllerCache, alg, q)

This function gets called in case of an accepted time step right after [`stepsize_controller!`](@ref).
It returns the proposed new time step length. Please note that the time step length might not be
applied as is and subject to further modification to e.g. match the next time stop.
"""
step_accept_controller!

"""
    step_reject_controller!(integrator, alg)
    step_reject_controller!(integrator, controller_cache::AbstractControllerCache, alg)

This function gets called in case of a rejected time step right after [`stepsize_controller!`](@ref).
It directly sets the time step length (i.e. `integrator.dt`).
"""
step_reject_controller!

# checks whether the controller should accept a step based on the error estimate
@inline function accept_step_controller(integrator, alg)
    return accept_step_controller(integrator, integrator.controller_cache, alg)
end
@inline function accept_step_controller(integrator, cache::Union{AbstractControllerCache, OrdinaryDiffEqCache}, alg)
    return get_EEst(integrator) <= 1
end

@inline function stepsize_controller!(integrator, alg)
    return stepsize_controller!(integrator, integrator.controller_cache, alg)
end
# Current fallback. This should actually dispatch onto the algorithms caches controller cache
@inline function stepsize_controller!(integrator, cache::OrdinaryDiffEqCache, alg)
    return stepsize_controller!(integrator, integrator.controller_cache, alg)
end

@inline function step_accept_controller!(integrator, alg, q)
    return step_accept_controller!(integrator, integrator.controller_cache, alg, q)
end

@inline function step_reject_controller!(integrator, alg)
    step_reject_controller!(integrator, integrator.controller_cache, alg)
    # restart the Newton contraction-rate estimate after a rejected step
    cache = integrator.cache
    if hasfield(typeof(cache), :nlsolver)
        nlsolver = cache.nlsolver
        if hasfield(typeof(nlsolver), :prev_θ)
            nlsolver.prev_θ = one(nlsolver.prev_θ)
        end
    end
    return nothing
end

"""
    get_current_qmax(integrator, qmax)

Return the effective maximum step size growth factor for the current step.
On the first step (before any successful steps), returns `qmax_first_step`
from the controller (defaulting to 10000). This allows a much larger step
size increase on the first step since the initial dt from the automatic
step size selection algorithm is only approximate.

This mirrors the behavior of Sundials CVODE, which limits h_new/h_old to 10
on normal steps but 10^4 on the first step.

See also: https://github.com/SciML/DifferentialEquations.jl/issues/299
"""
@inline function get_current_qmax(integrator, qmax)
    if integrator.success_iter == 0
        return get_qmax_first_step(integrator)
    end
    return qmax
end

"""
    get_qmin(integrator) -> Real

Read the lower step-size shrink bound from the integrator's active controller.

The default dispatch reads `integrator.controller_cache.controller.basic.qmin`
through [`CommonControllerOptions`](@ref). `CompositeControllerCache` delegates
to the currently active sub-cache.

# Arguments

- `integrator`: The active `DEIntegrator`.

# Returns

- `Real`: The controller's lower step-size shrink bound.
"""
function get_qmin end

"""
    get_qmax(integrator) -> Real

Read the upper step-size growth bound from the integrator's active controller.

# Arguments

- `integrator`: The active `DEIntegrator`.

# Returns

- `Real`: The controller's upper step-size growth bound.
"""
function get_qmax end

"""
    get_qmax_first_step(integrator) -> Real

Read the first-step upper growth bound from the integrator's active controller.

# Arguments

- `integrator`: The active `DEIntegrator`.

# Returns

- `Real`: The controller's upper step-size growth bound for the first accepted
    step attempt.
"""
function get_qmax_first_step end

"""
    get_gamma(integrator) -> Real

Read the safety factor from the integrator's active controller.

# Arguments

- `integrator`: The active `DEIntegrator`.

# Returns

- `Real`: The controller's multiplicative safety factor.
"""
function get_gamma end

"""
    get_qsteady_min(integrator) -> Real

Read the lower edge of the steady-step deadband from the active controller.

# Arguments

- `integrator`: The active `DEIntegrator`.

# Returns

- `Real`: The lower edge of the interval in which proposed `dt` changes are
    suppressed.
"""
function get_qsteady_min end

"""
    get_qsteady_max(integrator) -> Real

Read the upper edge of the steady-step deadband from the active controller.

# Arguments

- `integrator`: The active `DEIntegrator`.

# Returns

- `Real`: The upper edge of the interval in which proposed `dt` changes are
    suppressed.
"""
function get_qsteady_max end

"""
    get_failfactor(integrator) -> Real

Read the implicit-solver failure shrink factor from the active controller.

[`post_newton_controller!`](@ref) uses this value to reduce `integrator.dt`
after a nonlinear solver failure.

# Arguments

- `integrator`: The active `DEIntegrator`.

# Returns

- `Real`: The factor used to shrink `dt` after a nonlinear solve failure.
"""
function get_failfactor end

@inline get_qmin(integrator::SciMLBase.DEIntegrator) =
    get_qmin(integrator, integrator.controller_cache)
@inline get_qmax(integrator::SciMLBase.DEIntegrator) =
    get_qmax(integrator, integrator.controller_cache)
@inline get_qmax_first_step(integrator::SciMLBase.DEIntegrator) =
    get_qmax_first_step(integrator, integrator.controller_cache)
@inline get_gamma(integrator::SciMLBase.DEIntegrator) =
    get_gamma(integrator, integrator.controller_cache)
@inline get_qsteady_min(integrator::SciMLBase.DEIntegrator) =
    get_qsteady_min(integrator, integrator.controller_cache)
@inline get_qsteady_max(integrator::SciMLBase.DEIntegrator) =
    get_qsteady_max(integrator, integrator.controller_cache)
@inline get_failfactor(integrator::SciMLBase.DEIntegrator) =
    get_failfactor(integrator, integrator.controller_cache)

# Default dispatch: reach through the controller's CommonControllerOptions.
@inline get_qmin(integrator, cache::AbstractControllerCache) =
    cache.controller.basic.qmin
@inline get_qmax(integrator, cache::AbstractControllerCache) =
    cache.controller.basic.qmax
@inline get_qmax_first_step(integrator, cache::AbstractControllerCache) =
    cache.controller.basic.qmax_first_step
@inline get_gamma(integrator, cache::AbstractControllerCache) =
    cache.controller.basic.gamma
@inline get_qsteady_min(integrator, cache::AbstractControllerCache) =
    cache.controller.basic.qsteady_min
@inline get_qsteady_max(integrator, cache::AbstractControllerCache) =
    cache.controller.basic.qsteady_max
@inline get_failfactor(integrator, cache::AbstractControllerCache) =
    cache.controller.basic.failfactor

"""
    reset_alg_dependent_opts!(cache::AbstractControllerCache, alg_old, alg_new)

Hook called when a `CompositeAlgorithm` switches branches: gives
the controller cache a chance to re-derive any algorithm-specific cached
values (e.g. order-scaled `beta1` / `beta2`). Default is a no-op.
"""
reset_alg_dependent_opts!(controller::AbstractControllerCache, alg1, alg2) = nothing

"""
    reinit_controller!(integrator, cache::AbstractControllerCache)

Hook called from `reinit!(integrator)` so the controller can reset its
per-solve state (`q11`, `qold`, `dtacc`, `erracc`, error history, …) to
the same values it would have at `init`. Default is a no-op.
"""
reinit_controller!(integrator::SciMLBase.DEIntegrator, controller::AbstractControllerCache) = nothing

"""
    sync_controllers!(cache_dst::AbstractControllerCache, cache_src::AbstractControllerCache)

Copy per-solve state from `cache_src` to `cache_dst`. Used by
[`CompositeController`](@ref) when the active branch changes so the new
branch's controller starts from the previous branch's state (e.g.
copying `qold` and `q11` from a `PIController` to a fresh
`IController`). Default is a no-op; override when your controller
carries scratch state worth preserving across switches.
"""
sync_controllers!(::AbstractControllerCache, ::AbstractControllerCache) = nothing

# Remember: Caches can also hold the control algorithm (see e.g. BDF and Nordsieck methods).
reinit_controller!(integrator::SciMLBase.DEIntegrator, cache::OrdinaryDiffEqCache) = nothing
sync_controllers!(::OrdinaryDiffEqCache, ::OrdinaryDiffEqCache) = nothing

"""
    snapshot_controller(cache)

Capture the controller scratch state of `cache` so that
[`restore_controller!`](@ref) can put it back. Solvers use the pair to
pseudo-step the controller, e.g. to compare the step size each candidate
order would get, without leaking that state into the real step.

When a pseudo-step changes `EEst`, save it with [`get_EEst`](@ref) and
restore it with [`set_EEst!`](@ref) after calling [`restore_controller!`](@ref).

The default returns `deepcopy(cache)`, which `restore_controller!` writes
back with [`sync_controllers!`](@ref), so a custom controller only has to
implement `sync_controllers!` for its state to be restored. The built-in
`IController`, `PIController`, `PIDController` and `PredictiveController`
caches return an allocation-free `NamedTuple` of the fields their
`sync_controllers!` copies. These four snapshots omit `EEst`. Override both
methods together when a custom cache can snapshot its state more cheaply than
`deepcopy`.
"""
snapshot_controller(cache) = deepcopy(cache)

"""
    restore_controller!(cache, snapshot)

Write `snapshot`, taken from `cache` by [`snapshot_controller`](@ref), back
into `cache`. The default calls `sync_controllers!(cache, snapshot)`.
Returns `nothing`.

The fallback restores the fields copied by [`sync_controllers!`](@ref).
Restore any saved `EEst` after calling this method.
"""
function restore_controller!(cache, snapshot)
    sync_controllers!(cache, snapshot)
    return nothing
end

"""
    post_newton_controller!(integrator, alg)
    post_newton_controller!(integrator, cache::AbstractControllerCache, alg)

Hook called by implicit-solver perform-step routines after a Newton
iteration fails to converge. The default behavior is to shrink
`integrator.dt` by [`get_failfactor`](@ref)`(integrator)` so the step is
retried with a smaller dt. BDF / Nordsieck controllers override this to
also reduce the working order on repeated Newton failures.
"""
function post_newton_controller!(integrator, alg)
    return post_newton_controller!(integrator, integrator.controller_cache, alg)
end
function post_newton_controller!(integrator, controller, alg)
    integrator.dt = integrator.dt / get_failfactor(integrator)
    return nothing
end

"""
    domain_reject_controller!(integrator, alg)
    domain_reject_controller!(integrator, cache::AbstractControllerCache, alg)

Hook called when a step is rejected because the user's `isoutofdomain`
returned `true`. The default behavior is to shrink `integrator.dt` by
[`get_qmin`](@ref)`(integrator)` so the step is retried with a smaller dt.

This is separate from [`step_reject_controller!`](@ref) because the error
estimate of an out-of-domain step can be small, so an error-based controller
need not reduce `dt`. Multistep methods override it to undo whatever the
rejected step did to their history (e.g. the Nordsieck prediction, or FBDF's
consecutive-failure bookkeeping) while still enforcing a smaller `dt`.
"""
function domain_reject_controller!(integrator, alg)
    return domain_reject_controller!(integrator, integrator.controller_cache, alg)
end
function domain_reject_controller!(integrator, controller, alg)
    integrator.dt = integrator.dt * get_qmin(integrator)
    return nothing
end

"""
    DummyController()

Placeholder controller for algorithms that manage step-size selection
themselves (BDF, Nordsieck, Leaping, …). Selecting it makes
[`setup_controller_cache`](@ref) hand back a `DummyControllerCache`
whose dispatch methods fall through to the algorithm-level
`stepsize_controller!` / `step_accept_controller!` / `step_reject_controller!`
methods that own the actual logic. The per-knob accessors
([`get_qmin`](@ref) etc.) fall back to fields on `integrator.alg` for
SDE algorithms still using this transitional path.

New code should prefer dedicated controllers like
[`OrdinaryDiffEqBDF.BDFController`](@ref) or
[`OrdinaryDiffEqNordsieck.JVODEController`](@ref), which expose the
knobs as real, settable controller fields.

# Rules

Extend the controller dispatch hooks for an algorithm that owns its step-size
logic. Do not select `DummyController` for new algorithms when a dedicated
controller can represent their parameters.

!!! warning "Developer API"
    This transitional controller is intended for solver implementations, not
    application code.
"""
struct DummyController <: AbstractController
end

"""
    DummyControllerCache

Controller cache used by algorithms that manage step-size selection themselves
(BDF, Nordsieck, Leaping, …). Holds the scalar error estimate exposed through
`get_EEst(integrator)` and a reference to the algorithm cache so existing dispatch
on the algorithm cache continues to work.
If `discontinuity_detection` is set to true, the algorithm will run the autonomous
discontinuity detection to predict the best next timestep after step rejection.
Otherwise, it follows the default step rejection algorithm. This feature is currently
defaulted off.
"""
mutable struct DummyControllerCache{T, C, NLPType} <: AbstractControllerCache
    EEst::T
    cache::C
    discontinuity_detection::Bool
    disco_probs::Vector{NLPType}
end

function setup_controller_cache(alg, cache, controller::DummyController, ::Type{E}, disco_probs) where {E}
    discontinuity_detection = false
    return DummyControllerCache{E, typeof(cache), eltype(disco_probs)}(oneunit(E), cache, discontinuity_detection, disco_probs)
end

# Algorithms with integrated controllers (BDF, Nordsieck, …) only define their
# own `stepsize_controller!(integrator, alg)` 2-arg method that reaches for
# `integrator.cache`. When such an algorithm appears as a branch of a
# `CompositeAlgorithm`, the composite dispatch hands us the sub-cache
# (`DummyControllerCache`) explicitly, so fall back to the alg-level method.
@inline stepsize_controller!(integrator, ::DummyControllerCache, alg) =
    stepsize_controller!(integrator, alg)
@inline step_accept_controller!(integrator, ::DummyControllerCache, alg, q) =
    step_accept_controller!(integrator, alg, q)
@inline step_reject_controller!(integrator, ::DummyControllerCache, alg) =
    step_reject_controller!(integrator, alg)
@inline post_newton_controller!(integrator, ::DummyControllerCache, alg) =
    post_newton_controller!(integrator, alg)
# No `domain_reject_controller!` forwarding for `DummyControllerCache`: algorithms
# on this path (e.g. TauLeaping) have no alg-level method, so forwarding would
# recurse forever. They fall through to the generic `dt *= qmin` method instead.
@inline accept_step_controller(integrator, cache::DummyControllerCache, alg) =
    get_EEst(cache) <= 1
# The scratch state belongs to the algorithm cache, which `sync_controllers!` leaves alone.
snapshot_controller(::DummyControllerCache) = nothing
restore_controller!(::DummyControllerCache, ::Nothing) = nothing
# DummyControllerCache is used by some SDE algorithms (e.g.
# StochasticDiffEqLeaping) that haven't been migrated to a proper
# CommonControllerOptions-based controller yet. They keep the step-size knobs as
# fields on the algorithm itself, so accessors fall back to those fields
# when present.
for (accessor, default) in (
        (:get_qmin, :(qmin_default(integrator.alg))),
        (:get_qmax, :(qmax_default(integrator.alg))),
        (:get_qmax_first_step, :(qmax_first_step_default(integrator.alg))),
        (:get_gamma, :(gamma_default(integrator.alg))),
        (:get_qsteady_min, :(qsteady_min_default(integrator.alg))),
        (:get_qsteady_max, :(qsteady_max_default(integrator.alg))),
        (:get_failfactor, :(failfactor_default(integrator.alg))),
    )
    field = Symbol(string(accessor)[5:end]) # strip leading "get_"
    @eval @inline function $accessor(integrator, ::DummyControllerCache)
        alg = integrator.alg
        return hasfield(typeof(alg), $(QuoteNode(field))) ?
            getfield(alg, $(QuoteNode(field))) : $default
    end
end

# Discontinuity-detection helpers
# Shared logic in every step_accept/reject_controller! below.

function handle_disco_accept!(integrator, controller_basic, t, nominal_new_dt)
    controller_basic.discontinuity_detection && integrator.is_disco_step || return nominal_new_dt
    integrator.is_disco_step = false
    return min((integrator.disco_checkpoint - t) / 4, nominal_new_dt)
end

function handle_disco_reject!(integrator, controller_basic)
    controller_basic.discontinuity_detection || return false
    disco_dt = set_discontinuity(integrator)
    disco_dt > zero(disco_dt) || return false
    integrator.dt = disco_dt
    return true
end

# Standard integral (I) step size controller
"""
    IController()

The standard (integral) controller is the most basic step size controller.
This controller is usually the first one introduced in numerical analysis classes
but should only be used rarely in practice because of efficiency problems for
many problems/algorithms.

Construct an integral (I) step size controller adapting the time step
based on the formula

```
Δtₙ₊₁ = εₙ₊₁^(1/k) * Δtₙ
```

where `k = get_current_adaptive_order(alg, integrator.cache) + 1` and `εᵢ` is the
inverse of the error estimate `get_EEst(integrator)` scaled by the tolerance
(Hairer, Nørsett, Wanner, 2008, Section II.4).
The step size factor is multiplied by the safety factor `gamma` and clipped to
the interval `[qmin, qmax]`.
A step will be accepted whenever the estimated error `get_EEst(integrator)` is
less than or equal to unity. Otherwise, the step is rejected and re-tried with
the predicted step size.

## References

  - Hairer, Nørsett, Wanner (2008)
    Solving Ordinary Differential Equations I Nonstiff Problems
    [DOI: 10.1007/978-3-540-78862-1](https://doi.org/10.1007/978-3-540-78862-1)
"""
struct IController{B <: Union{NamedTuple, CommonControllerOptions}} <: AbstractController
    basic::B
end

# Keyword form: the user-supplied overrides ride along as a `NamedTuple`
# until `setup_controller_cache` resolves them against the algorithm into
# a fully-typed `CommonControllerOptions`.
IController(; kwargs...) = IController(NamedTuple(kwargs))

# alg-aware forms: resolve immediately to a fully-typed controller.
IController(alg; kwargs...) = IController(Float64, alg; kwargs...)
IController(::Type{QT}, alg; kwargs...) where {QT} =
    IController(resolve_basic(NamedTuple(kwargs), alg, QT))

"""
    IControllerCache <: AbstractControllerCache

Per-solve cache for the integral ([`IController`](@ref)) step-size controller. It
holds the resolved `controller`, the last rejected step size `dtreject`, and the
scalar error estimate `EEst`.
"""
mutable struct IControllerCache{T, E, NLPType} <: AbstractControllerCache
    controller::IController{CommonControllerOptions{T, NLPType}}
    dtreject::T
    EEst::E
end

function setup_controller_cache(alg, cache, controller::IController, ::Type{E}, disco_probs) where {E}
    QT = _resolved_QT(controller.basic)
    resolved = IController(resolve_basic(controller.basic, alg, QT; disco_probs))
    T = QT
    return IControllerCache{T, E, eltype(disco_probs)}(resolved, T(1 // 10^4), oneunit(E))
end

@inline function stepsize_controller!(integrator, cache::IControllerCache, alg)
    (; qmin, qmax, gamma) = cache.controller.basic
    qmax = get_current_qmax(integrator, qmax)
    EEst = SciMLBase.value(get_EEst(integrator))

    if iszero(EEst)
        q = inv(qmax)
    else
        expo = 1 / (get_current_adaptive_order(alg, integrator.cache) + 1)
        qtmp = fastpower(EEst, expo) / gamma
        @fastmath q = SciMLBase.value(max(inv(qmax), min(inv(qmin), qtmp)))
        # TODO: Shouldn't this be in `step_accept_controller!` as for the PI controller?
        cache.dtreject = SciMLBase.value(integrator.dt) / q
    end
    return q
end

# TODO change signature to remove the q input
function step_accept_controller!(integrator, cache::IControllerCache, alg, q)
    (; qsteady_min, qsteady_max) = cache.controller.basic

    t = integrator.t
    dt = integrator.dt
    if qsteady_min <= q <= qsteady_max
        q = one(q)
    end
    return handle_disco_accept!(integrator, cache.controller.basic, t, dt / q)
end

function step_reject_controller!(integrator, cache::IControllerCache, alg)
    handle_disco_reject!(integrator, cache.controller.basic) && return integrator.dt
    integrator.dt = cache.dtreject # TODO this does not look right.
    return
end

reinit_controller!(integrator::SciMLBase.DEIntegrator, cache::IControllerCache) = nothing

function sync_controllers!(cache1::IControllerCache, cache2::IControllerCache)
    cache1.dtreject = cache2.dtreject
    return nothing
end

snapshot_controller(cache::IControllerCache) = (; dtreject = cache.dtreject)

function restore_controller!(cache::IControllerCache, snapshot::NamedTuple)
    cache.dtreject = snapshot.dtreject
    return nothing
end

# PI step size controller
"""
    PIController(beta1, beta2)

The proportional-integral (PI) controller is a widespread step size controller
with improved stability properties compared to the [`IController`](@ref).
This controller is the default for most algorithms in OrdinaryDiffEq.jl.

Construct a PI step size controller adapting the time step based on the formula

```
Δtₙ₊₁ = εₙ₊₁^β₁ * εₙ^β₂ * Δtₙ
```

where `εᵢ` are inverses of the error estimates scaled by the tolerance
(Hairer, Nørsett, Wanner, 2010, Section IV.2).
The step size factor is multiplied by the safety factor `gamma` and clipped to
the interval `[qmin, qmax]`.
A step will be accepted whenever the estimated error `get_EEst(integrator)` is
less than or equal to unity. Otherwise, the step is rejected and re-tried with
the predicted step size.

!!! note

    The coefficients `beta1, beta2` are not scaled by the order of the method,
    in contrast to the [`PIDController`](@ref). For the `PIController`, this
    scaling by the order must be done when the controller is constructed.

## References

  - Hairer, Nørsett, Wanner (2010)
    Solving Ordinary Differential Equations II Stiff and Differential-Algebraic Problems
    [DOI: 10.1007/978-3-642-05221-7](https://doi.org/10.1007/978-3-642-05221-7)
  - Hairer, Nørsett, Wanner (2008)
    Solving Ordinary Differential Equations I Nonstiff Problems
    [DOI: 10.1007/978-3-540-78862-1](https://doi.org/10.1007/978-3-540-78862-1)
"""
mutable struct PIController{B <: Union{NamedTuple, CommonControllerOptions}, T} <: AbstractController # TODO remove the mutable once AitkenNeville is fixed
    basic::B
    beta1::T
    beta2::T
    qoldinit::T
end

# Two-positional-arg form (beta1, beta2 explicit). Keyword-only knobs ride
# along as a `NamedTuple` of overrides until `setup_controller_cache`
# resolves them against the algorithm into a `CommonControllerOptions`.
function PIController(beta1::Real, beta2::Real; qoldinit = 1 // 10^4, kwargs...)
    T = typeof(beta1)
    basic = NamedTuple(kwargs)
    return PIController{typeof(basic), T}(basic, T(beta1), T(beta2), T(qoldinit))
end

# alg-aware forms: resolve immediately, default beta1/beta2/qoldinit.
function PIController(alg; kwargs...)
    return PIController(Float64, alg; kwargs...)
end

function PIController(
        ::Type{QT}, alg;
        beta1 = nothing, beta2 = nothing, qoldinit = nothing,
        kwargs...
    ) where {QT}
    beta2 = beta2 === nothing ? beta2_default(alg) : beta2
    beta1 = beta1 === nothing ? beta1_default(alg, beta2) : beta1
    qoldinit = qoldinit === nothing ? 1 // 10^4 : qoldinit
    basic = resolve_basic(NamedTuple(kwargs), alg, QT)
    return PIController{typeof(basic), QT}(basic, QT(beta1), QT(beta2), QT(qoldinit))
end

"""
    PIControllerCache <: AbstractControllerCache

Per-solve cache for the PI ([`PIController`](@ref)) step-size controller. In
addition to the resolved `controller` and the scalar `EEst`, it stores the cached
`q11 = εₙ^β₁` factor and the previous error `errold` used by the PI update.
"""
mutable struct PIControllerCache{T, E, NLPType} <: AbstractControllerCache
    controller::PIController{CommonControllerOptions{T, NLPType}, T}
    # Cached εₙ₊₁^β₁
    q11::T
    # Previous EEst
    errold::T
    EEst::E
end

function setup_controller_cache(alg, cache, controller::PIController, ::Type{E}, disco_probs) where {E}
    QT = _resolved_QT(controller.basic)
    basic = resolve_basic(controller.basic, alg, QT; disco_probs)
    resolved = PIController{typeof(basic), QT}(
        basic, QT(controller.beta1), QT(controller.beta2), QT(controller.qoldinit)
    )
    T = QT
    return PIControllerCache{T, E, eltype(disco_probs)}(
        resolved, one(T), T(resolved.qoldinit), oneunit(E),
    )
end

@inline function stepsize_controller!(integrator, cache::PIControllerCache, alg)
    (; errold, controller) = cache
    (; qmin, qmax, gamma) = controller.basic
    qmax = get_current_qmax(integrator, qmax)
    (; beta1, beta2) = controller
    EEst = SciMLBase.value(get_EEst(integrator))

    if iszero(EEst)
        q = inv(qmax)
    else
        q11 = fastpower(EEst, beta1)
        q = q11 / fastpower(errold, beta2)
        cache.q11 = q11
        @fastmath q = clamp(q / gamma, inv(qmax), inv(qmin))
    end
    return q
end

function step_accept_controller!(integrator, cache::PIControllerCache, alg, q)
    (; controller) = cache
    (; qsteady_min, qsteady_max) = controller.basic
    qoldinit = controller.qoldinit
    EEst = SciMLBase.value(get_EEst(integrator))

    t = integrator.t
    dt = integrator.dt
    if qsteady_min <= q <= qsteady_max
        q = one(q)
    end
    cache.errold = max(EEst, qoldinit)
    return handle_disco_accept!(integrator, controller.basic, t, dt / q)
end

function step_reject_controller!(integrator, cache::PIControllerCache, alg)
    (; controller, q11) = cache
    (; qmin, gamma) = controller.basic
    handle_disco_reject!(integrator, controller.basic) && return integrator.dt
    integrator.dt /= min(inv(qmin), q11 / gamma)
    return
end

function reinit_controller!(integrator::SciMLBase.DEIntegrator, cache::PIControllerCache{T}) where {T}
    cache.q11 = one(T)
    cache.errold = T(cache.controller.qoldinit)
    return
end

function sync_controllers!(cache1::PIControllerCache, cache2::PIControllerCache)
    cache1.q11 = cache2.q11
    cache1.errold = cache2.errold
    return nothing
end

snapshot_controller(cache::PIControllerCache) = (; q11 = cache.q11, errold = cache.errold)

function restore_controller!(cache::PIControllerCache, snapshot::NamedTuple)
    cache.q11 = snapshot.q11
    cache.errold = snapshot.errold
    return nothing
end

# PID step size controller
"""
    PIDController(
        beta1, beta2, beta3 = zero(beta1);
        limiter = default_dt_factor_limiter,
        accept_safety = 0.81,
        retry_cap = nothing
    )

The proportional-integral-derivative (PID) controller is a generalization of the
[`PIController`](@ref) and can have improved stability and efficiency properties.

Construct a PID step size controller adapting the time step based on the formula

```
Δtₙ₊₁ = εₙ₊₁^(β₁/k) * εₙ^(β₂/k) * εₙ₋₁^(β₃/ k) * Δtₙ
```

where `k = min(alg_order, alg_adaptive_order) + 1` and `εᵢ` are inverses of
the error estimates scaled by the tolerance (Söderlind, 2003).
The step size factor is limited by the `limiter` with default value

```
limiter(x) = one(x) + atan(x - one(x))
```

as proposed by Söderlind and Wang (2006). A step will be accepted whenever the
predicted step size change is bigger than `accept_safety`. Otherwise, the step
is rejected and re-tried with the predicted step size.

For standalone `QNDF`, `FBDF`, `DFBDF`, `NordsieckBDF`, and `DNordsieckBDF`
solves, the algorithm selects step size and order, so the PID gains and
`limiter` have no effect and a step is accepted when the scaled error estimate
is at most one (see [`pid_uses_error_estimate`](@ref)).

With `retry_cap` in `(0, 1)`, the PID controller bounds its proposed retry factor
by `retry_cap`. A non-finite or non-positive predicted factor uses the cap. Domain
rejection, nonlinear failure, discontinuity handling, and algorithm-managed retries
follow their own step-size rules. The solver applies `dtmin` to the proposed step.
With `retry_cap = nothing`, PID uses its predicted factor.

`retry_cap` must stay inside `(0, 1)` after conversion to the controller's
resolved precision: the beta type at construction, and the common type of the
controller options (such as `qmin`) when the solve initializes. A cap that rounds
to `0` or `1` there throws an `ArgumentError`, for example `prevfloat(1.0)` with
`Float32` options.

The capped retry step is computed in the time type of the integrator. For time types
supporting `prevfloat`, if it rounds back to the rejected step's magnitude there (for
example `retry_cap = prevfloat(1.0)` with `Float32` time), the retry uses the next smaller
representable magnitude, `prevfloat(abs(dt))`. `dtmin` still takes precedence over that
step: a retry at or below `dtmin` ends the solve with `DtLessThanMin`, or is accepted at
`dtmin` with `force_dtmin = true`.

Some standard controller parameters suggested in the literature are

| Controller | `beta1` | `beta2` | `beta3` |
|:---------- | -------:| -------:|:-------:|
| basic      | `1.00`  | `0.00`  | `0`     |
| PI42       | `0.60`  | `-0.20` | `0`     |
| PI33       | `2//3`  | `-1//3` | `0`     |
| PI34       | `0.70`  | `-0.40` | `0`     |
| H211PI     | `1//6`  | `1//6`  | `0`     |
| H312PID    | `1//18` | `1//9`  | `1//18` |

!!! note

    In contrast to the [`PIController`](@ref), the coefficients `beta1, beta2, beta3`
    are scaled by the order of the method. Thus, standard controllers such as PI42
    can use the same coefficients `beta1, beta2, beta3` for different algorithms.

!!! note

    In contrast to other controllers, the `PIDController` does not use the keyword
    arguments `qmin, qmax` to limit the step size change or the safety factor `gamma`.
    These common keyword arguments are replaced by the `limiter` and `accept_safety`
    to guarantee a smooth behavior (Söderlind and Wang, 2006).
    Because of this, a `PIDController` behaves different from a [`PIController`](@ref),
    even if `beta1, beta2` are adapted accordingly and `iszero(beta3)`.

## References

  - Söderlind (2003)
    Digital Filters in Adaptive Time-Stepping
    [DOI: 10.1145/641876.641877](https://doi.org/10.1145/641876.641877)
  - Söderlind, Wang (2006)
    Adaptive time-stepping and computational stability
    [DOI: 10.1016/j.cam.2005.03.008](https://doi.org/10.1016/j.cam.2005.03.008)
  - Ranocha, Dalcin, Parsani, Ketcheson (2021)
    Optimized Runge-Kutta Methods with Automatic Step Size Control for
    Compressible Computational Fluid Dynamics
    [arXiv:2104.06836](https://arxiv.org/abs/2104.06836)    # limiter of the dt factor (before clipping)
"""
struct PIDController{B <: Union{NamedTuple, CommonControllerOptions}, QT, Limiter} <: AbstractController
    basic::B
    beta::NTuple{3, QT} # controller coefficients
    accept_safety::QT   # accept a step if the predicted change of the step size
    # is bigger than this parameter
    limiter::Limiter    # limiter of the dt factor (before clipping)
    retry_cap::Union{Nothing, QT}
end

@inline default_dt_factor_limiter(x) = one(x) + atan(x - one(x))

_pid_retry_cap(::Type, ::Nothing) = nothing
function _pid_retry_cap(::Type{QT}, retry_cap::Real) where {QT}
    converted = QT(retry_cap)
    0 < converted < 1 || throw(
        ArgumentError(
            "`retry_cap` must lie in (0, 1) after conversion to $QT, got $retry_cap ↦ $converted"
        )
    )
    return converted
end

# Two/three-positional form: betas explicit, common-controller-knobs ride
# along as a `NamedTuple` of overrides until `setup_controller_cache`.
function PIDController(
        beta1::Real, beta2::Real, beta3::Real = zero(beta1);
        accept_safety = 0.81, limiter = default_dt_factor_limiter, retry_cap = nothing,
        kwargs...
    )
    beta = map(float, promote(beta1, beta2, beta3))
    QT = typeof(beta[1])
    basic = NamedTuple(kwargs)
    return PIDController{typeof(basic), QT, typeof(limiter)}(
        basic, beta, QT(accept_safety), limiter, _pid_retry_cap(QT, retry_cap),
    )
end

function PIDController(alg; kwargs...)
    return PIDController(Float64, alg; kwargs...)
end

function PIDController(
        ::Type{QT}, alg;
        beta = nothing, accept_safety = 0.81,
        limiter = default_dt_factor_limiter, retry_cap = nothing,
        kwargs...
    ) where {QT}
    if beta === nothing
        beta2 = QT(beta2_default(alg))
        beta1 = QT(beta1_default(alg, beta2))
        beta3 = QT(zero(beta1))
    else
        beta1, beta2, beta3 = beta
    end
    beta = map(float, promote(beta1, beta2, beta3))
    basic = resolve_basic(NamedTuple(kwargs), alg, QT)
    return PIDController{typeof(basic), QT, typeof(limiter)}(
        basic, beta, QT(accept_safety), limiter, _pid_retry_cap(QT, retry_cap),
    )
end

function Base.show(io::IO, controller::PIDController)
    return print(
        io, "PIDController(beta=", controller.beta,
        ", accept_safety=", controller.accept_safety,
        ", limiter=", controller.limiter,
        ", retry_cap=", controller.retry_cap,
        ")"
    )
end

"""
    PIDControllerCache <: AbstractControllerCache

Per-solve cache for the PID ([`PIDController`](@ref)) step-size controller, storing
the resolved `controller`, its limiter, the error history, and the scalar `EEst`.
"""
mutable struct PIDControllerCache{T, Limiter, E, NLPType} <: AbstractControllerCache
    controller::PIDController{CommonControllerOptions{T, NLPType}, T, Limiter}
    err::Vector{T} # history of the error estimates
    dt_factor::T
    EEst::E
end

function reinit_controller!(integrator::SciMLBase.DEIntegrator, cache::PIDControllerCache{T}) where {T}
    cache.err = ones(T, 3)
    cache.dt_factor = one(T)
    return nothing
end

function setup_controller_cache(alg, cache, controller::PIDController, ::Type{E}, disco_probs) where {E}
    QT = _resolved_QT(controller.basic)
    basic = resolve_basic(controller.basic, alg, QT; disco_probs)
    resolved = PIDController{typeof(basic), QT, typeof(controller.limiter)}(
        basic, map(QT, controller.beta), QT(controller.accept_safety), controller.limiter,
        _pid_retry_cap(QT, controller.retry_cap),
    )
    err = ones(QT, 3)
    return PIDControllerCache{QT, typeof(controller.limiter), E, eltype(disco_probs)}(
        resolved, err, one(QT), oneunit(E),
    )
end

@inline function stepsize_controller!(integrator, cache::PIDControllerCache, alg)
    (; controller) = cache
    beta1, beta2, beta3 = controller.beta

    EEst = SciMLBase.value(get_EEst(integrator))

    # If the error estimate is zero, we can increase the step size as much as
    # desired. This additional check fixes problems of the code below when the
    # error estimates become zero
    # -> err1, err2, err3 become Inf
    # -> err1^positive_number * err2^negative_number becomes NaN
    # -> dt becomes NaN
    #
    # `EEst_min` is smaller than PETSC_SMALL used in the equivalent logic in PETSc.
    # For example, `eps(Float64) ≈ 2.2e-16` but `PETSC_SMALL ≈ 1.0e-10` for `double`.
    EEst_min = eps(typeof(EEst))
    # The code below is a bit more robust than
    # ```
    # if iszero(EEst)
    #   EEst = eps(typeof(EEst))
    # end
    # ```
    EEst = max(EEst, EEst_min)

    cache.err[1] = inv(EEst)
    err1, err2, err3 = cache.err

    k = min(alg_order(alg), alg_adaptive_order(alg)) + 1
    dt_factor = err1^(beta1 / k) * err2^(beta2 / k) * err3^(beta3 / k)
    if isnan(dt_factor)
        @warn "unlimited dt_factor" dt_factor err1 err2 err3 beta1 beta2 beta3 k
    end
    cache.dt_factor = controller.limiter(dt_factor)

    # Note: No additional limiting of the form
    #   dt_factor = max(qmin, min(qmax, dt_factor))
    # is necessary since the `limiter` should take care of that. The default limiter
    # ensures
    #   0.21 ≈ limiter(0) <= dt_factor <= limiter(Inf) ≈ 2.57
    # See Söderlind, Wang (2006), Section 6.
    return cache.dt_factor
end

"""
    pid_uses_error_estimate(alg) -> Bool

Return whether `PIDController` accepts steps using the scaled error estimate
(`<= 1`) instead of its predicted step-size factor. Algorithms that choose
their own step size, so that the PID step-size factor is never computed for
them, specialize this hook to return `true`.
"""
pid_uses_error_estimate(alg) = false

_pid_retry_factor(factor, ::Nothing) = factor
_pid_retry_factor(factor, cap) =
    isfinite(factor) && factor > 0 ? min(factor, oftype(factor, cap)) : oftype(factor, cap)

_pid_retry_dt(dt, factor, ::Nothing) = dt * factor
function _pid_retry_dt(dt, factor, cap)
    trial = oftype(dt, dt * _pid_retry_factor(factor, cap))
    !iszero(dt) && abs(trial) >= abs(dt) || return trial
    applicable(prevfloat, abs(dt)) || return trial
    smaller = prevfloat(abs(dt))
    return dt < zero(dt) ? -smaller : smaller
end

@inline function accept_step_controller(integrator, cache::PIDControllerCache, alg)
    return pid_uses_error_estimate(alg) ? get_EEst(integrator) <= 1 :
        cache.dt_factor >= cache.controller.accept_safety
end

function step_accept_controller!(integrator, cache::PIDControllerCache, alg, dt_factor)
    (; controller) = cache
    (; qsteady_min, qsteady_max) = controller.basic

    t = integrator.t
    dt = integrator.dt
    if qsteady_min <= inv(dt_factor) <= qsteady_max
        dt_factor = one(dt_factor)
    end
    @inbounds begin
        cache.err[3] = cache.err[2]
        cache.err[2] = cache.err[1]
    end
    return handle_disco_accept!(integrator, controller.basic, t, dt * dt_factor)
end

function step_reject_controller!(integrator, cache::PIDControllerCache, alg)
    handle_disco_reject!(integrator, cache.controller.basic) && return integrator.dt
    integrator.dt = _pid_retry_dt(integrator.dt, cache.dt_factor, cache.controller.retry_cap)
    return
end

function sync_controllers!(cache1::PIDControllerCache, cache2::PIDControllerCache)
    cache1.err = cache2.err
    cache1.dt_factor = cache2.dt_factor
    return nothing
end

# `err` always has the three entries allocated by `setup_controller_cache` / `reinit_controller!`.
function snapshot_controller(cache::PIDControllerCache)
    (; err) = cache
    return (; err = (err[1], err[2], err[3]), dt_factor = cache.dt_factor)
end

function restore_controller!(cache::PIDControllerCache, snapshot::NamedTuple)
    (; err) = cache
    err[1], err[2], err[3] = snapshot.err
    cache.dt_factor = snapshot.dt_factor
    return nothing
end

# Gustafsson predictive step size controller
"""
    PredictiveController()

The Gustafsson acceleration algorithm accelerates changes so that way algorithms
can more swiftly change to handle quick transients. This algorithm is thus
well-suited for stiff solvers where this can be expected, and is the default
for algorithms like the (E)SDIRK methods.

```julia
(; qmin, qmax, gamma) = controller
qmax = get_current_qmax(integrator, qmax)
niters = integrator.cache.nlsolver.iter
fac = min(
    gamma,
    (1 + 2 * integrator.cache.nlsolver.maxiters) * gamma /
        (niters + 2 * integrator.cache.nlsolver.maxiters)
)
expo = 1 / (get_current_adaptive_order(alg, integrator.cache) + 1)
qtmp = fastpower(get_EEst(integrator), expo) / fac
@fastmath q = max(inv(qmax), min(inv(qmin), qtmp))
cache.qold = q
q
```

where `controller` and `cache` are the controller and its cache stored in
`integrator.controller_cache`. `niters` is the number of Newton iterations
which was required in the most recent step of the algorithm. Note that
these values are used differently depending on acceptance and rejectance.
When the step is accepted, the following logic is applied:

```julia
(; dtacc, erracc) = cache
(; qmin, qmax, gamma, qsteady_min, qsteady_max) = controller
qmax = get_current_qmax(integrator, qmax)
if integrator.success_iter > 0
    expo = 1 / (get_current_adaptive_order(alg, integrator.cache) + 1)
    qgus = (dtacc / integrator.dt) * fastpower((get_EEst(integrator)^2) / erracc, expo)
    qgus = max(inv(qmax), min(inv(qmin), qgus / gamma))
    qacc = max(q, qgus)
else
    qacc = q
end
if qsteady_min <= qacc <= qsteady_max
    qacc = one(qacc)
end
cache.dtacc = integrator.dt
cache.erracc = max(1.0e-2, get_EEst(integrator))
integrator.dt / qacc
```

When it rejects, it's the same as the [`IController`](@ref):
```julia
if integrator.success_iter == 0
    integrator.dt *= 0.1
else
    integrator.dt = integrator.dt / cache.qold
end
```
"""
struct PredictiveController{B <: Union{NamedTuple, CommonControllerOptions}} <: AbstractController
    basic::B
end

PredictiveController(; kwargs...) = PredictiveController(NamedTuple(kwargs))

PredictiveController(alg; kwargs...) = PredictiveController(Float64, alg; kwargs...)
PredictiveController(::Type{QT}, alg; kwargs...) where {QT} =
    PredictiveController(resolve_basic(NamedTuple(kwargs), alg, QT))

"""
    PredictiveControllerCache <: AbstractControllerCache

Per-solve cache for the predictive ([`PredictiveController`](@ref)) step-size
controller (Gustafsson predictive control, common for implicit solvers), holding
the resolved `controller` and the scalar `EEst`.
"""
mutable struct PredictiveControllerCache{T, E, NLPType} <: AbstractControllerCache
    controller::PredictiveController{CommonControllerOptions{T, NLPType}}
    dtacc::T
    erracc::T
    qold::T
    EEst::E
end

function reinit_controller!(integrator::SciMLBase.DEIntegrator, cache::PredictiveControllerCache{T}) where {T}
    cache.dtacc = one(T)
    cache.erracc = one(T)
    cache.qold = one(T)
    return nothing
end

function sync_controllers!(cache1::PredictiveControllerCache, cache2::PredictiveControllerCache)
    cache1.dtacc = cache2.dtacc
    cache1.erracc = cache2.erracc
    cache1.qold = cache2.qold
    return nothing
end

function snapshot_controller(cache::PredictiveControllerCache)
    return (; dtacc = cache.dtacc, erracc = cache.erracc, qold = cache.qold)
end

function restore_controller!(cache::PredictiveControllerCache, snapshot::NamedTuple)
    cache.dtacc = snapshot.dtacc
    cache.erracc = snapshot.erracc
    cache.qold = snapshot.qold
    return nothing
end

function setup_controller_cache(alg, cache, controller::PredictiveController, ::Type{E}, disco_probs) where {E}
    QT = _resolved_QT(controller.basic)
    basic = resolve_basic(controller.basic, alg, QT; disco_probs)
    resolved = PredictiveController(basic)
    T = QT
    return PredictiveControllerCache{T, E, eltype(disco_probs)}(
        resolved, one(T), one(T), one(T), oneunit(E),
    )
end

current_newton_iter(cache) = cache.iter
function current_newton_iter(cache::CompositeCache)
    return _eval_index(current_newton_iter, cache.caches, cache.current)::Int
end
current_nlsolver_iters(cache) = (cache.nlsolver.iter, cache.nlsolver.maxiters)
function current_nlsolver_iters(cache::CompositeCache)
    return _eval_index(current_nlsolver_iters, cache.caches, cache.current)::Tuple{Int, Int}
end

@inline function stepsize_controller!(integrator, cache::PredictiveControllerCache, alg)
    (; qmin, qmax, gamma) = cache.controller.basic
    qmax = get_current_qmax(integrator, qmax)
    EEst = SciMLBase.value(get_EEst(integrator))
    if iszero(EEst)
        q = inv(qmax)
    else
        if fac_default_gamma(alg)
            fac = gamma
        else
            if isfirk(alg)
                iter = current_newton_iter(integrator.cache)
                (; maxiters) = alg
            else
                iter, maxiters = current_nlsolver_iters(integrator.cache)
            end
            fac = min(gamma, (1 + 2 * maxiters) * gamma / (iter + 2 * maxiters))
        end
        expo = 1 / (get_current_adaptive_order(alg, integrator.cache) + 1)
        qtmp = fastpower(EEst, expo) / fac
        @fastmath q = SciMLBase.value(max(inv(qmax), min(inv(qmin), qtmp)))
        cache.qold = q
    end
    return q
end

function step_accept_controller!(integrator, cache::PredictiveControllerCache, alg, q)
    (; dtacc, erracc, controller) = cache
    (; qmin, qmax, gamma, qsteady_min, qsteady_max) = controller.basic
    qmax = get_current_qmax(integrator, qmax)

    EEst = SciMLBase.value(get_EEst(integrator))

    if integrator.success_iter > 0
        expo = 1 / (get_current_adaptive_order(alg, integrator.cache) + 1)
        qgus = (dtacc / integrator.dt) *
            fastpower((EEst^2) / erracc, expo)
        qgus = max(inv(qmax), min(inv(qmin), qgus / gamma))
        qacc = max(q, qgus)
    else
        qacc = q
    end
    if qsteady_min <= qacc <= qsteady_max
        qacc = one(qacc)
    end
    cache.dtacc = SciMLBase.value(integrator.dt)
    cache.erracc = max(1.0e-2, EEst)

    return handle_disco_accept!(integrator, cache.controller.basic, integrator.t, integrator.dt / qacc)
end

function step_reject_controller!(integrator, cache::PredictiveControllerCache, alg)
    (; dt, success_iter) = integrator
    (; qold) = cache
    handle_disco_reject!(integrator, cache.controller.basic) && return integrator.dt
    integrator.dt = success_iter == 0 ? 0.1 * dt : dt / qold
    return
end

"""
    CompositeController(controllers::Tuple)

Controller used by `CompositeAlgorithm` — the per-step dispatch walks
`controllers[integrator.cache.current]` so each branch of the composite
algorithm keeps its own controller and per-step state. The default
policy is to construct one of these from the per-branch
[`default_controller`](@ref) entries, but a user can supply any tuple
of [`AbstractController`](@ref)s of matching length.
"""
struct CompositeController{T} <: AbstractController
    controllers::T
end

"""
    CompositeControllerCache <: AbstractControllerCache

Per-solve cache for the [`CompositeController`](@ref) used by composite algorithms.
Holds the tuple of sub-controller `caches` (one per constituent algorithm) and the
scalar `EEst`; accessor calls delegate to the currently-active sub-cache.
"""
mutable struct CompositeControllerCache{T, E} <: AbstractControllerCache
    caches::T
    EEst::E
end

function setup_controller_cache(alg::CompositeAlgorithm, caches::CompositeCache, cc::CompositeController, ::Type{E}, disco_probs) where {E}
    sub = map((alg, cache, controller) -> setup_controller_cache(alg, cache, controller, E, disco_probs), alg.algs, caches.caches, cc.controllers)
    return CompositeControllerCache{typeof(sub), E}(sub, oneunit(E))
end

# Unrolled dispatch over the heterogeneous `caches` tuple. Runtime indexing
# `caches[current]` is type-unstable and allocates on every composite / default
# step (see `composite_ode_interpolant` and `DefaultCache` perform_step!).
for (fname, extra_args) in (
        (:accept_step_controller, ()),
        (:stepsize_controller!, ()),
        (:step_accept_controller!, (:q,)),
        (:step_reject_controller!, ()),
        (:post_newton_controller!, ()),
        (:domain_reject_controller!, ()),
    )
    @eval begin
        @generated function $fname(
                integrator, cache::CompositeControllerCache{T}, alg::CompositeAlgorithm,
                $(extra_args...)
            ) where {T}
            expr = Expr(:block)
            for i in 1:length(T.types)
                callexpr = Expr(
                    :call, $(QuoteNode(fname)),
                    :(integrator),
                    :(@inbounds(cache.caches[$i])),
                    :(@inbounds(alg.algs[$i])),
                )
                for a in $(QuoteNode(extra_args))
                    push!(callexpr.args, a)
                end
                push!(
                    expr.args,
                    quote
                        if integrator.cache.current == $i
                            return $(callexpr)
                        end
                    end
                )
            end
            push!(
                expr.args,
                quote
                    throw("Cache $(integrator.cache.current) is not available. There are only $(length(cache.caches)) caches.")
                end
            )
            return expr
        end
        @generated function $fname(
                integrator, cache::CompositeControllerCache{T}, alg, $(extra_args...)
            ) where {T}
            expr = Expr(:block)
            for i in 1:length(T.types)
                callexpr = Expr(
                    :call, $(QuoteNode(fname)),
                    :(integrator),
                    :(@inbounds(cache.caches[$i])),
                    :(alg),
                )
                for a in $(QuoteNode(extra_args))
                    push!(callexpr.args, a)
                end
                push!(
                    expr.args,
                    quote
                        if integrator.cache.current == $i
                            return $(callexpr)
                        end
                    end
                )
            end
            push!(
                expr.args,
                quote
                    throw("Cache $(integrator.cache.current) is not available. There are only $(length(cache.caches)) caches.")
                end
            )
            return expr
        end
    end
end
@inline function accept_step_controller(integrator, cache::CompositeCache, alg)
    current_idx = integrator.cache.current
    return accept_step_controller(integrator, @inbounds(cache.caches[current_idx]), alg)
end
@inline function stepsize_controller!(integrator, cache::CompositeCache, alg)
    current_idx = integrator.cache.current
    return stepsize_controller!(integrator, @inbounds(cache.caches[current_idx]), alg)
end
@inline function step_accept_controller!(integrator, cache::CompositeCache, alg, q)
    current_idx = integrator.cache.current
    return step_accept_controller!(integrator, @inbounds(cache.caches[current_idx]), alg, q)
end
@inline function step_reject_controller!(integrator, cache::CompositeCache, alg)
    current_idx = integrator.cache.current
    return step_reject_controller!(integrator, @inbounds(cache.caches[current_idx]), alg)
end
@inline function post_newton_controller!(integrator, cache::CompositeCache, alg)
    current_idx = integrator.cache.current
    return post_newton_controller!(integrator, @inbounds(cache.caches[current_idx]), alg)
end
@inline function domain_reject_controller!(integrator, cache::CompositeCache, alg)
    current_idx = integrator.cache.current
    return domain_reject_controller!(integrator, @inbounds(cache.caches[current_idx]), alg)
end

for accessor in (
        :get_qmin, :get_qmax, :get_qmax_first_step,
        :get_gamma, :get_qsteady_min, :get_qsteady_max,
        :get_failfactor,
    )
    @eval @generated function $accessor(integrator, cache::CompositeControllerCache{T}) where {T}
        expr = Expr(:block)
        for i in 1:length(T.types)
            push!(
                expr.args,
                quote
                    if integrator.cache.current == $i
                        return $($accessor)(integrator, @inbounds(cache.caches[$i]))
                    end
                end
            )
        end
        push!(
            expr.args,
            quote
                throw("Cache $(integrator.cache.current) is not available. There are only $(length(cache.caches)) caches.")
            end
        )
        return expr
    end
end

function setup_controller_cache(alg::CompositeAlgorithm, caches::DefaultCache, controller::CompositeController, ::Type{E}, disco_probs) where {E}
    sub = (
        setup_controller_cache(alg.algs[1], caches, controller.controllers[1], E, disco_probs),
        setup_controller_cache(alg.algs[2], caches, controller.controllers[2], E, disco_probs),
        setup_controller_cache(alg.algs[3], caches, controller.controllers[3], E, disco_probs),
        setup_controller_cache(alg.algs[4], caches, controller.controllers[4], E, disco_probs),
        setup_controller_cache(alg.algs[5], caches, controller.controllers[5], E, disco_probs),
        setup_controller_cache(alg.algs[6], caches, controller.controllers[6], E, disco_probs),
    )
    return CompositeControllerCache{typeof(sub), E}(sub, oneunit(E))
end

function reinit_controller!(integrator::SciMLBase.DEIntegrator, cache::CompositeControllerCache)
    foreach(c -> reinit_controller!(integrator, c), cache.caches)
    cache.EEst = oneunit(cache.EEst)
    return nothing
end

# Recurse into the branches: `deepcopy` of a composite cache reaches the algorithm
# caches and anything they reference, such as the integrator itself.
snapshot_controller(cache::CompositeControllerCache) = map(snapshot_controller, cache.caches)
function restore_controller!(cache::CompositeControllerCache, snapshot::Tuple)
    foreach(restore_controller!, cache.caches, snapshot)
    return nothing
end

# Default alg
function stepsize_controller!(integrator, cache::DefaultCache, alg)
    return if cache.current == 1
        stepsize_controller!(integrator, @inbounds(cache.cache1), alg)
    elseif cache.current == 2
        stepsize_controller!(integrator, @inbounds(cache.cache2), alg)
    elseif cache.current == 3
        stepsize_controller!(integrator, @inbounds(cache.cache3), alg)
    elseif cache.current == 4
        stepsize_controller!(integrator, @inbounds(cache.cache4), alg)
    elseif cache.current == 5
        stepsize_controller!(integrator, @inbounds(cache.cache5), alg)
    elseif cache.current == 6
        stepsize_controller!(integrator, @inbounds(cache.cache6), alg)
    end
end

function step_accept_controller!(integrator, cache::DefaultCache, alg, q)
    return if cache.current == 1
        step_accept_controller!(integrator, @inbounds(cache.cache1), alg, q)
    elseif cache.current == 2
        step_accept_controller!(integrator, @inbounds(cache.cache2), alg, q)
    elseif cache.current == 3
        step_accept_controller!(integrator, @inbounds(cache.cache3), alg, q)
    elseif cache.current == 4
        step_accept_controller!(integrator, @inbounds(cache.cache4), alg, q)
    elseif cache.current == 5
        step_accept_controller!(integrator, @inbounds(cache.cache5), alg, q)
    elseif cache.current == 6
        step_accept_controller!(integrator, @inbounds(cache.cache6), alg, q)
    end
end

function step_reject_controller!(integrator, cache::DefaultCache, alg)
    return if cache.current == 1
        step_reject_controller!(integrator, @inbounds(cache.cache1), alg)
    elseif cache.current == 2
        step_reject_controller!(integrator, @inbounds(cache.cache2), alg)
    elseif cache.current == 3
        step_reject_controller!(integrator, @inbounds(cache.cache3), alg)
    elseif cache.current == 4
        step_reject_controller!(integrator, @inbounds(cache.cache4), alg)
    elseif cache.current == 5
        step_reject_controller!(integrator, @inbounds(cache.cache5), alg)
    elseif cache.current == 6
        step_reject_controller!(integrator, @inbounds(cache.cache6), alg)
    end
end

function domain_reject_controller!(integrator, cache::DefaultCache, alg)
    if cache.current == 1
        domain_reject_controller!(integrator, @inbounds(cache.cache1), alg)
    elseif cache.current == 2
        domain_reject_controller!(integrator, @inbounds(cache.cache2), alg)
    elseif cache.current == 3
        domain_reject_controller!(integrator, @inbounds(cache.cache3), alg)
    elseif cache.current == 4
        domain_reject_controller!(integrator, @inbounds(cache.cache4), alg)
    elseif cache.current == 5
        domain_reject_controller!(integrator, @inbounds(cache.cache5), alg)
    elseif cache.current == 6
        domain_reject_controller!(integrator, @inbounds(cache.cache6), alg)
    end
    return nothing
end

# This is a workaround to make the BDF methods work with composite algorithms
function post_newton_controller!(integrator, cache::DefaultCache, alg)
    if cache.current == 1
        post_newton_controller!(integrator, @inbounds(cache.cache1), alg)
    elseif cache.current == 2
        post_newton_controller!(integrator, @inbounds(cache.cache2), alg)
    elseif cache.current == 3
        post_newton_controller!(integrator, @inbounds(cache.cache3), alg)
    elseif cache.current == 4
        post_newton_controller!(integrator, @inbounds(cache.cache4), alg)
    elseif cache.current == 5
        post_newton_controller!(integrator, @inbounds(cache.cache5), alg)
    elseif cache.current == 6
        post_newton_controller!(integrator, @inbounds(cache.cache6), alg)
    end
    return nothing
end
