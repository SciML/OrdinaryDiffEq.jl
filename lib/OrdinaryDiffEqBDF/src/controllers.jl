"""
    BDFController(;
        qmin, qmax, qsteady_min, qsteady_max, gamma, qmax_first_step, failfactor
    )

Step-size controller for the variable-order BDF family (`QNDF`, `FBDF`,
`DFBDF`). Composes the standard step-size knobs via [`CommonControllerOptions`](@ref);
the adaptive logic is integrated into the algorithm itself, so the cache
falls through to alg-level dispatch (the same way the legacy
`DummyControllerCache` did) but exposes the knobs as a real, settable
controller. Pass it explicitly with `solve(prob, alg; controller = BDFController(...))`,
or rely on the default constructed by `default_controller(QT, alg)`.
"""
struct BDFController{B <: Union{NamedTuple, CommonControllerOptions}} <: AbstractController
    basic::B
end

BDFController(; kwargs...) = BDFController(NamedTuple(kwargs))

BDFController(alg; kwargs...) = BDFController(Float64, alg; kwargs...)
BDFController(::Type{QT}, alg; kwargs...) where {QT} =
    BDFController(resolve_basic(NamedTuple(kwargs), alg, QT))

mutable struct BDFControllerCache{T, E, C, NLPType} <: AbstractControllerCache
    controller::BDFController{CommonControllerOptions{T, NLPType}}
    cache::C
    EEst::E
end

function setup_controller_cache(
        alg::Union{QNDF, FBDF, DFBDF}, cache, controller::BDFController, ::Type{E}, disco_probs
    ) where {E}
    QT = _resolved_QT(controller.basic)
    basic = resolve_basic(controller.basic, alg, QT; disco_probs)
    resolved = BDFController(basic)
    return BDFControllerCache{QT, E, typeof(cache), eltype(disco_probs)}(resolved, cache, oneunit(E))
end

# The BDF stepsize/accept/reject logic lives at the algorithm level — the
# controller cache just delegates back, mirroring how DummyControllerCache did.
@inline OrdinaryDiffEqCore.stepsize_controller!(integrator, ::BDFControllerCache, alg) =
    stepsize_controller!(integrator, alg)
@inline OrdinaryDiffEqCore.step_accept_controller!(integrator, ::BDFControllerCache, alg, q) =
    step_accept_controller!(integrator, alg, q)
@inline OrdinaryDiffEqCore.step_reject_controller!(integrator, ::BDFControllerCache, alg) =
    step_reject_controller!(integrator, alg)
@inline OrdinaryDiffEqCore.post_newton_controller!(integrator, ::BDFControllerCache, alg) =
    post_newton_controller!(integrator, alg)
@inline OrdinaryDiffEqCore.accept_step_controller(
    integrator, cache::BDFControllerCache, alg,
) = get_EEst(integrator) <= 1
# The scratch state belongs to the algorithm cache, which `sync_controllers!` leaves alone.
OrdinaryDiffEqCore.snapshot_controller(::BDFControllerCache) = nothing
OrdinaryDiffEqCore.restore_controller!(::BDFControllerCache, ::Nothing) = nothing

@inline OrdinaryDiffEqCore.pid_uses_error_estimate(
    ::Union{QNDF, FBDF, DFBDF, NordsieckBDFAlgs}
) = true

# Per-algorithm defaults for `CommonControllerOptions` knobs that don't match the
# generic IController defaults. These match the historical alg-struct kwargs
# `QNDF(qmax=5//1, qsteady_min=9//10, qsteady_max=12//10)` etc. and the formerly
# hard-coded `zₛ = 1.2` step-size safety factor in the BDF stepsize logic.
qmax_default(::Union{QNDF, FBDF, DFBDF}) = 5 // 1
qsteady_min_default(::Union{QNDF, QNDF1, QNDF2, FBDF, DFBDF}) = 9 // 10
qsteady_max_default(::Union{QNDF, QNDF1, QNDF2, FBDF, DFBDF}) = 12 // 10
gamma_default(::Union{QNDF, FBDF, DFBDF}) = 12 // 10

function default_controller(QT, alg::Union{QNDF, FBDF, DFBDF})
    # Thread the alg-level kwargs through to the CommonControllerOptions so that
    # `QNDF(qmax = 20)` keeps working (qmax = 20 ends up on the controller).
    return BDFController(
        QT, alg;
        alg.qmax,
        alg.qsteady_min,
        alg.qsteady_max
    )
end

# QNDF
stepsize_controller!(integrator, alg::QNDF) = nothing

# this stepsize and order controller is taken from
# Implementation of an Adaptive BDF2 Formula and Comparison with the MATLAB Ode15s paper
# E. Alberdi Celaya, J. J. Anza Aguirrezabala, and P. Chatzipantelidis

function step_accept_controller!(integrator, alg::QNDF, q)
    return step_accept_controller!(integrator, integrator.cache, alg, q)
end

function step_accept_controller!(integrator, cache::Union{QNDFCache, QNDFConstantCache}, alg::QNDF{max_order}, q) where {max_order}
    #step is accepted, reset count of consecutive failed steps
    cache.consfailcnt = 0
    is_disco = integrator.is_disco_step
    if is_disco
        integrator.is_disco_step = false
        cache.nconsteps = 0
    end
    cache.nconsteps += 1
    new_dt = if iszero(OrdinaryDiffEqCore.get_EEst(integrator))
        integrator.dt * get_current_qmax(integrator, get_qmax(integrator))
    else
        est = OrdinaryDiffEqCore.get_EEst(integrator)
        estₖ₋₁ = cache.EEst1
        estₖ₊₁ = cache.EEst2
        # Work on |dt|: the candidate step sizes below are ranked with `>` and a
        # `0` sentinel marks "this order is not viable".  With a signed dt the
        # sentinel wins every comparison when tdir < 0.
        h = abs(integrator.dt)
        k = cache.order
        prefer_const_step = cache.nconsteps < cache.order + 2
        zₛ = get_gamma(integrator)
        zᵤ = 0.1
        Fᵤ = 10
        expo = 1 / (k + 1)
        z = zₛ * ((est)^expo)
        F = inv(z)
        hₙ = h
        kₙ = k
        if z <= zᵤ
            hₖ = Fᵤ * h
        else
            hₖ = F * h
        end
        hₖ₋₁ = 0.0
        hₖ₊₁ = 0.0

        if k > 1
            expo = 1 / k
            zₖ₋₁ = 1.3 * ((estₖ₋₁)^expo)
            Fₖ₋₁ = inv(zₖ₋₁)
            if zₖ₋₁ <= 0.1
                hₖ₋₁ = 10 * h
            elseif zₖ₋₁ <= 1.3
                hₖ₋₁ = Fₖ₋₁ * h
            end
            if hₖ₋₁ > hₖ
                hₙ = hₖ₋₁
                kₙ = k - 1
            else
                hₙ = hₖ
                kₙ = k
            end
        else
            hₙ = hₖ
            kₙ = k
        end

        if k < max_order
            expo = 1 / (k + 2)
            zₖ₊₁ = 1.4 * ((estₖ₊₁)^expo)
            Fₖ₊₁ = inv(zₖ₊₁)

            if zₖ₊₁ <= 0.1
                hₖ₊₁ = 10 * h
            elseif 0.1 < zₖ₊₁ <= 1.4
                hₖ₊₁ = Fₖ₊₁ * h
            end
            if hₖ₊₁ > hₙ
                hₙ = hₖ₊₁
                kₙ = k + 1
            end
        end
        cache.order = kₙ
        q = h / hₙ

        hnew = if prefer_const_step && 0.6 < q < 1.2
            h
        elseif q <= get_qsteady_max(integrator) && q >= get_qsteady_min(integrator)
            h
        else
            h / q
        end
        integrator.tdir * hnew
    end
    if is_disco
        return min((integrator.disco_checkpoint - integrator.t) / 4, new_dt)
    end
    return new_dt
end

"""
    bdf_restart_estimates!(cache)

Restart the order and constant-step estimates for a step that straddles a derivative
discontinuity, where the history behind it and the solution ahead belong to different
regimes. We do this because the BDF step-size and order logic is based on the history of the solution,
and we have effectively entered a new regime where old estimates no longer apply.
"""
function bdf_restart_estimates!(cache)
    cache.order = 1
    cache.nconsteps = 0
    if hasfield(typeof(cache), :qwait)
        cache.qwait = 3
    end
    return nothing
end

function bdf_step_reject_controller!(integrator, cache, EEst1, error_order = cache.order)
    k = cache.order
    # dt is negative for backward-in-time integration, so all step-size
    # selection below is done on magnitudes and the direction is restored
    # when writing back integrator.dt.
    h = abs(integrator.dt)
    cache.consfailcnt += 1
    cache.nconsteps = 0

    controller_cache = integrator.controller_cache
    discontinuity_detection = if controller_cache isa OrdinaryDiffEqCore.CompositeControllerCache
        current_idx = integrator.cache.current
        controller_cache.caches[current_idx].controller.basic.discontinuity_detection
    else
        controller_cache.controller.basic.discontinuity_detection
    end

    if discontinuity_detection
        disco_dt = set_discontinuity(integrator)
        if disco_dt > zero(disco_dt)
            integrator.dt = disco_dt
            return integrator.dt
        end
    end

    if cache.consfailcnt > 1
        h = h / 2
    end
    zₛ = get_gamma(integrator)
    expo = 1 / (error_order + 1)
    z = zₛ * ((OrdinaryDiffEqCore.get_EEst(integrator))^expo)
    F = inv(z)
    if z <= 10
        hₖ = F * h
    else # z > 10
        hₖ = 0.1 * h
    end
    hₙ = hₖ
    kₙ = k
    if k > 1
        expo = 1 / k
        zₖ₋₁ = 1.3 * (EEst1^expo)
        Fₖ₋₁ = inv(zₖ₋₁)
        if zₖ₋₁ <= 10
            hₖ₋₁ = Fₖ₋₁ * h
        else # zₖ₋₁ > 10
            hₖ₋₁ = 0.1 * h
        end
        if cache.consfailcnt > 2 || abs(hₖ₋₁) > abs(hₖ)
            hₙ = sign(h) * min(abs(h), abs(hₖ₋₁))
            kₙ = k - 1
        end
    end
    # Restart BDf (clear history) when we failed repeatedly
    if kₙ == 1 && cache.consfailcnt > 3
        derivative_discontinuity!(integrator, true)
    end
    integrator.dt = integrator.tdir * hₙ
    cache.order = kₙ
    # `choose_order!` also runs for rejected steps. An order raise there undoes the reduction
    # above, and the restart at order 1 is never reached.
    if hasfield(typeof(cache), :qwait)
        cache.qwait = kₙ + 2
    end
    return
end

function step_reject_controller!(integrator, alg::QNDF)
    return step_reject_controller!(integrator, integrator.cache, alg)
end
function step_reject_controller!(integrator, cache::Union{QNDFCache, QNDFConstantCache}, ::QNDF)
    return bdf_step_reject_controller!(integrator, cache, cache.EEst1)
end

# Without this method, falling through to the generic 2-arg
# `post_newton_controller!(integrator, alg)` in OrdinaryDiffEqCore recurses
# back into the `BDFControllerCache` 3-arg dispatch above, which calls the
# 2-arg again — a StackOverflowError on the first Newton failure.
function post_newton_controller!(integrator, alg::QNDF)
    return post_newton_controller!(integrator, integrator.cache, alg)
end
function post_newton_controller!(integrator, cache::Union{QNDFCache, QNDFConstantCache}, ::QNDF)
    integrator.dt = integrator.dt / get_failfactor(integrator)
    return nothing
end

function step_reject_controller!(integrator, alg::FBDF)
    return step_reject_controller!(integrator, integrator.cache, alg)
end
function step_reject_controller!(integrator, cache::Union{FBDFCache, FBDFConstantCache}, ::FBDF)
    if cache.filter_order > 0
        return bdf_step_reject_controller!(integrator, cache, oftype(cache.terkm1, Inf), cache.filter_order)
    end
    return bdf_step_reject_controller!(integrator, cache, cache.terkm1)
end

function post_newton_controller!(integrator, alg::FBDF)
    return post_newton_controller!(integrator, integrator.cache, alg)
end
function post_newton_controller!(integrator, cache::Union{FBDFCache, FBDFConstantCache}, alg::FBDF)
    if cache.order > 1 && cache.nlsolver.nfails >= 3
        cache.order -= 1
    end
    integrator.dt = integrator.dt / get_failfactor(integrator)
    cache.consfailcnt += 1
    cache.nconsteps = 0
    return nothing
end

function choose_order!(
        alg::FBDF, integrator,
        cache::FBDFCache,
        ::Val{max_order}
    ) where {max_order}
    (; t, dt, u, uprev) = integrator
    (; atmp, ts_tmp, terkm2, terkm1, terk, terkp1, terk_tmp, u_history, fd_weights) = cache
    k = cache.order
    # Use CVODE-style qwait countdown: only consider order increase when qwait reaches 0
    if k < max_order && cache.qwait == 0 &&
            (
            (k == 1 && terk > terkp1) ||
                (k == 2 && terkm1 > terk > terkp1) ||
                (k > 2 && terkm2 > terkm1 > terk > terkp1)
        )
        k += 1
        terk = terkp1
    else
        while !(terkm2 > terkm1 > terk > terkp1) && k > 2
            terkp1 = terk
            terk = terkm1
            terkm1 = terkm2
            calc_finite_difference_weights!(
                fd_weights, ts_tmp, t + dt, k - 2
            )
            @.. broadcast = false terk_tmp = fd_weights[k - 2, 1] * u
            for i in 2:(k - 2)
                @.. broadcast = false terk_tmp += fd_weights[i, k - 2] * u_history[i - 1]
            end
            @.. broadcast = false terk_tmp *= abs(dt^(k - 2))
            calculate_residuals!(
                atmp, terk_tmp, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            terkm2 = integrator.opts.internalnorm(atmp, t)
            k -= 1
        end
    end
    return k, terk
end

function choose_order!(
        alg::FBDF, integrator,
        cache::FBDFConstantCache,
        ::Val{max_order}
    ) where {max_order}
    (; t, dt, u, uprev) = integrator
    (; ts_tmp, terkm2, terkm1, terk, terkp1, u_history, fd_weights) = cache
    k = cache.order
    if k < max_order && cache.qwait == 0 &&
            (
            (k == 1 && terk > terkp1) ||
                (k == 2 && terkm1 > terk > terkp1) ||
                (k > 2 && terkm2 > terkm1 > terk > terkp1)
        )
        k += 1
        terk = terkp1
    else
        while !(terkm2 > terkm1 > terk > terkp1) && k > 2
            terkp1 = terk
            terk = terkm1
            terkm1 = terkm2
            calc_finite_difference_weights!(
                fd_weights, ts_tmp, t + dt, k - 2
            )
            local terk_tmp
            if u isa Number
                terk_tmp = fd_weights[k - 2, 1] * u
                for i in 2:(k - 2)
                    terk_tmp += fd_weights[i, k - 2] * u_history[i - 1]
                end
                terk_tmp *= abs(dt^(k - 2))
            else
                # we need terk_tmp to be mutable.
                # so it can be updated
                terk_tmp = fd_weights[k - 2, 1] * u
                for i in 2:(k - 2)
                    terk_tmp = @.. terk_tmp + fd_weights[i, k - 2] * u_history[i - 1]
                end
                terk_tmp = @.. terk_tmp * abs(dt^(k - 2))
            end
            atmp = calculate_residuals(
                terk_tmp, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            terkm2 = integrator.opts.internalnorm(atmp, t)
            k -= 1
        end
    end
    return k, terk
end

function stepsize_controller!(
        integrator,
        alg::FBDF
    )
    return stepsize_controller!(integrator, integrator.cache, alg)
end

function stepsize_controller!(
        integrator,
        cache::Union{FBDFCache, FBDFConstantCache},
        alg::FBDF{max_order}
    ) where {
        max_order,
    }
    cache.prev_order = cache.order
    if cache.filter_order > 0
        stald_reset!(cache.stald)
        q = get_gamma(integrator) / _filt_step_ratio(OrdinaryDiffEqCore.get_EEst(integrator), cache.filter_order)
        return clamp(q, inv(get_current_qmax(integrator, get_qmax(integrator))), inv(get_qmin(integrator)))
    end
    # CVODE-style Stability Limit Detection (STALD)
    # Collect data and check BEFORE order selection, using the step's order and norms.
    # BDF orders 3-5 are only alpha-stable, so eigenvalues near the imaginary axis
    # can cause instability. STALD detects this and forces order reduction.
    step_order = cache.prev_order
    stald_reduce = false
    if step_order >= 3
        stald_collect_data!(
            cache.stald, step_order,
            cache.terkm2, cache.terkm1, cache.terk
        )
        stald_reduce = stald_check!(cache.stald, step_order)
    end

    k, terk = choose_order!(alg, integrator, cache, Val(max_order))
    if k != cache.order
        cache.nconsteps = 0
        cache.order = k
    end

    if stald_reduce
        # Stability violation detected at the step's order: constrain new order
        k = min(k, step_order - 1)
        cache.order = k
        cache.nconsteps = 0
        terk = cache.terkm1
    end

    if k == 1 && step_order == 1 &&
            (cache.iters_from_event >= 1 || _fbdf_has_first_step_estimate(integrator, cache))
        # At order 1, `terk` is ‖h y′‖, not a local error, and sizing from it shrinks dt
        # until the state barely moves. Size from EEst = ‖terkp1‖ / 2 (terkp1 ≈ h² y″),
        # once the step has history or the first step has the backward-Euler estimate.
        terk = 2 * OrdinaryDiffEqCore.get_EEst(integrator)
    end

    # CVODE-style step size formula: eta = 1 / (BIAS2 * dsm)^(1/(k+1))
    # where dsm = terk / (alpha0 * (k+1)) and alpha0 is the BDF leading coefficient.
    # FBDF uses fixed leading coefficients, so alpha0 = bdf_coeffs[k, 1].
    # BIAS2 = 6 matches CVODE (cvode_impl.h).
    alpha0 = cache.bdf_coeffs[k, 1]
    q = ((6 * terk / (alpha0 * (k + 1)))^(1 / (k + 1)))
    return max(q, inv(_fbdf_max_growth(integrator, cache)))   # terk = 0: the full growth limit
end

# Largest step growth factor: qmax (qmax_first_step after the first step), as the IController
# uses; none after a failed attempt (CVODE sets etamax = 1 after an error test failure),
# otherwise the cap turns each regrowth into a grow-reject cycle whose extrapolated-history
# roundoff accumulates.
function _fbdf_max_growth(integrator, cache)
    qmax = get_current_qmax(integrator, get_qmax(integrator))
    return cache.consfailcnt > 0 ? one(qmax) : qmax
end

# Whether the first step after a (re)start gets the h² y″ estimate `_fbdf_first_step_terkp1(!)`.
# The estimate projects only the algebraic unknowns, so it needs constraint rows and unknowns
# that coincide; otherwise the start stays inconsistent and the estimate rejects every step.
_fbdf_has_first_step_estimate(integrator, cache::FBDFCache) =
    integrator.f.mass_matrix === I ||
    (isnewton(cache.nlsolver) && all(cache.alg_masks[1] .== cache.alg_masks[2]))
_fbdf_has_first_step_estimate(integrator, cache::FBDFConstantCache) =
    integrator.f.mass_matrix === I
_fbdf_use_first_step_estimate(integrator, cache) =
    cache.iters_from_event == 0 && integrator.opts.adaptive &&
    _fbdf_has_first_step_estimate(integrator, cache)

function step_accept_controller!(integrator, alg::FBDF, q)
    return step_accept_controller!(integrator, integrator.cache, alg, q)
end

function step_accept_controller!(
        integrator, cache::Union{FBDFCache, FBDFConstantCache}, alg::FBDF{max_order},
        q
    ) where {max_order}
    growth = _fbdf_max_growth(integrator, cache)   # before consfailcnt is reset
    cache.consfailcnt = 0
    if cache.filter_order > cache.order
        cache.order = min(cache.filter_order, max_order)
        cache.nconsteps = 0
    end
    is_disco = integrator.is_disco_step
    if is_disco
        integrator.is_disco_step = false
        cache.nconsteps = 0
    end
    if q <= get_qsteady_max(integrator) && q >= get_qsteady_min(integrator)
        q = one(q)
    end
    cache.nconsteps += 1
    cache.iters_from_event += 1
    # CVODE-style qwait countdown for order change gating
    if cache.order != cache.prev_order
        cache.qwait = cache.order + 2 # reset after order change, matching nconsteps >= order + 2
    elseif cache.qwait > 0
        cache.qwait -= 1 # countdown
    end
    new_dt = _fbdf_round_within_cap(integrator, integrator.dt / q, integrator.dt * growth)
    if is_disco
        bdf_restart_estimates!(cache)
        return min((integrator.disco_checkpoint - integrator.t) / 4, new_dt)
    end
    return new_dt
end

# `calc_dt_propose!` rounds the proposal to the nearest clock interval at the new `t`, which on
# a coarse clock can exceed the growth limit by part of a tick. When nearest rounding would
# exceed `dt_cap`, return the next shorter clock interval instead, if it is positive (else the
# proposal is kept and the minimum step takes precedence over the cap). The guard mirrors the
# condition under which `calc_dt_propose!` (OrdinaryDiffEqCore) rounds.
function _fbdf_round_within_cap(integrator, new_dt, dt_cap)
    (; t, tdir) = integrator
    (integrator.opts.adaptive && t isa AbstractFloat && new_dt isa AbstractFloat) ||
        return new_dt
    endpoint = t + new_dt
    abs(endpoint - t) <= abs(dt_cap) && return new_dt
    h = (tdir > 0 ? prevfloat(endpoint) : nextfloat(endpoint)) - t
    return tdir * h > 0 ? h : new_dt
end

function step_reject_controller!(integrator, alg::DFBDF)
    return step_reject_controller!(integrator, integrator.cache, alg)
end
function step_reject_controller!(integrator, cache::Union{DFBDFCache, DFBDFConstantCache}, ::DFBDF)
    return bdf_step_reject_controller!(integrator, cache, cache.terkm1)
end

function post_newton_controller!(integrator, alg::DFBDF)
    return post_newton_controller!(integrator, integrator.cache, alg)
end
function post_newton_controller!(integrator, cache::Union{DFBDFCache, DFBDFConstantCache}, alg::DFBDF)
    if cache.order > 1 && cache.nlsolver.nfails >= 3
        cache.order -= 1
    end
    integrator.dt = integrator.dt / get_failfactor(integrator)
    cache.consfailcnt += 1
    cache.nconsteps = 0
    return nothing
end

function choose_order!(
        alg::DFBDF, integrator,
        cache::DFBDFCache,
        ::Val{max_order}
    ) where {max_order}
    (; t, dt, u, uprev) = integrator
    (; atmp, ts_tmp, terkm2, terkm1, terk, terkp1, terk_tmp, u_history, fd_weights) = cache
    k = cache.order
    # Use CVODE-style qwait countdown: only consider order increase when qwait reaches 0
    if k < max_order && cache.qwait == 0 &&
            (
            (k == 1 && terk > terkp1) ||
                (k == 2 && terkm1 > terk > terkp1) ||
                (k > 2 && terkm2 > terkm1 > terk > terkp1)
        )
        k += 1
        terk = terkp1
    else
        while !(terkm2 > terkm1 > terk > terkp1) && k > 2
            terkp1 = terk
            terk = terkm1
            terkm1 = terkm2
            calc_finite_difference_weights!(
                fd_weights, ts_tmp, t + dt, k - 2
            )
            @.. broadcast = false terk_tmp = fd_weights[k - 2, 1] * u
            for i in 2:(k - 2)
                @.. broadcast = false terk_tmp += fd_weights[i, k - 2] * u_history[i - 1]
            end
            @.. broadcast = false terk_tmp *= abs(dt^(k - 2))
            calculate_residuals!(
                atmp, terk_tmp, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            terkm2 = integrator.opts.internalnorm(atmp, t)
            k -= 1
        end
    end
    return k, terk
end

function choose_order!(
        alg::DFBDF, integrator,
        cache::DFBDFConstantCache,
        ::Val{max_order}
    ) where {max_order}
    (; t, dt, u, uprev) = integrator
    (; ts_tmp, terkm2, terkm1, terk, terkp1, u_history, fd_weights) = cache
    k = cache.order
    if k < max_order && cache.qwait == 0 &&
            (
            (k == 1 && terk > terkp1) ||
                (k == 2 && terkm1 > terk > terkp1) ||
                (k > 2 && terkm2 > terkm1 > terk > terkp1)
        )
        k += 1
        terk = terkp1
    else
        while !(terkm2 > terkm1 > terk > terkp1) && k > 2
            terkp1 = terk
            terk = terkm1
            terkm1 = terkm2
            calc_finite_difference_weights!(
                fd_weights, ts_tmp, t + dt, k - 2
            )
            terk_tmp = @.. broadcast = false fd_weights[k - 2, 1] * u
            if u isa Number
                for i in 2:(k - 2)
                    terk_tmp += fd_weights[i, k - 2] * u_history[i - 1]
                end
                terk_tmp *= abs(dt^(k - 2))
            else
                for i in 2:(k - 2)
                    terk_tmp = @.. terk_tmp + fd_weights[i, k - 2] * u_history[i - 1]
                end
                terk_tmp = @.. broadcast = false terk_tmp * abs(dt^(k - 2))
            end
            atmp = calculate_residuals(
                terk_tmp, uprev, u,
                integrator.opts.abstol, integrator.opts.reltol,
                integrator.opts.internalnorm, t
            )
            terkm2 = integrator.opts.internalnorm(atmp, t)
            k -= 1
        end
    end
    return k, terk
end

function stepsize_controller!(
        integrator,
        alg::DFBDF
    )
    return stepsize_controller!(integrator, integrator.cache, alg)
end

function stepsize_controller!(
        integrator,
        cache::Union{DFBDFCache, DFBDFConstantCache},
        alg::DFBDF{max_order}
    ) where {
        max_order,
    }
    cache.prev_order = cache.order
    k, terk = choose_order!(alg, integrator, cache, Val(max_order))
    if k != cache.order
        cache.nconsteps = 0
        cache.order = k
    end
    if iszero(terk)
        q = inv(get_current_qmax(integrator, get_qmax(integrator)))
    else
        # CVODE-style step size formula matching FBDF change
        alpha0 = cache.bdf_coeffs[k, 1]
        q = ((6 * terk / (alpha0 * (k + 1)))^(1 / (k + 1)))
    end
    return q
end

function step_accept_controller!(integrator, alg::DFBDF, q)
    return step_accept_controller!(integrator, integrator.cache, alg, q)
end

function step_accept_controller!(
        integrator, cache::Union{DFBDFCache, DFBDFConstantCache}, alg::DFBDF{max_order},
        q
    ) where {max_order}
    cache.consfailcnt = 0
    is_disco = integrator.is_disco_step
    if is_disco
        integrator.is_disco_step = false
        cache.nconsteps = 0
    end
    if q <= get_qsteady_max(integrator) && q >= get_qsteady_min(integrator)
        q = one(q)
    end
    cache.nconsteps += 1
    cache.iters_from_event += 1
    # CVODE-style qwait countdown for order change gating
    if cache.order != cache.prev_order
        cache.qwait = cache.order + 2 # reset after order change, matching nconsteps >= order + 2
    elseif cache.qwait > 0
        cache.qwait -= 1 # countdown
    end
    new_dt = integrator.dt / q
    if is_disco
        bdf_restart_estimates!(cache)
        return min((integrator.disco_checkpoint - integrator.t) / 4, new_dt)
    end
    return new_dt
end

############################################ NordsieckBDF / DNordsieckBDF
# ================================================================= controllers
# The controller hooks own the Nordsieck bookkeeping: `perform_step!` leaves the
# array in the *predicted* state, accepting commits it with the rank-1 update, and
# rejecting undoes the Pascal shift. `cache.predicted` makes both idempotent, so
# the hooks are safe regardless of the order the integrator calls them in.

_nordsieck_iip(::Union{NordsieckBDFCache, DNordsieckBDFCache}) = Val(true)
_nordsieck_iip(::Union{NordsieckBDFConstantCache, DNordsieckBDFConstantCache}) = Val(false)

stepsize_controller!(integrator, alg::NordsieckBDFAlgs) = nothing

function step_accept_controller!(integrator, alg::NordsieckBDFAlgs, q)
    cache = integrator.cache
    iip = _nordsieck_iip(cache)
    (; dt, u, uprev) = integrator
    T = typeof(cache.eta)
    dsm = OrdinaryDiffEqCore.get_EEst(integrator)
    acor = cache.acor

    # STALD inspects the step that was just taken, so it runs before the array is
    # advanced and before the new order is chosen.
    stald_reduce = nordsieck_stald!(cache, integrator, u, uprev, dsm)

    nordsieck_complete!(cache, dt, acor, iip)
    cache.nef = 0
    cache.ncf = 0
    # dense output data: the committed Nordsieck columns about t_{n+1}
    _nordsieck_store_k!(integrator, cache, iip)

    if cache.etamax == one(T)
        # a failure earlier in this step forbids growth (CVODE cvPrepareNextStep)
        cache.qwait = max(cache.qwait, 2)
        cache.qprime = cache.order
        cache.eta = one(T)
    else
        cache.etaq = inv((NORD_BIAS2 * dsm)^(one(T) / (cache.order + 1)) + NORD_ADDON)
        if cache.qwait != 0
            cache.eta = cache.etaq
            cache.qprime = cache.order
            nordsieck_set_eta!(cache, integrator)
        else
            cache.qwait = 2
            cache.etaqm1 = nordsieck_compute_etaqm1(cache, integrator, u, uprev)
            cache.etaqp1 = nordsieck_compute_etaqp1(cache, integrator, u, uprev, acor, dt)
            nordsieck_choose_eta!(cache, integrator, u, uprev, acor, dt, iip)
            nordsieck_set_eta!(cache, integrator)
        end
    end
    if stald_reduce && cache.qprime > 1
        # a stability violation overrides whatever order the error estimates chose
        cache.qprime = min(cache.qprime, cache.order - 1)
        cache.eta = min(cache.eta, one(T))
    end
    # after the first step the growth cap drops from ETA_MAX_FS to the steady value
    cache.etamax = T(NORD_ETA_MAX_GS)
    eta = min(cache.eta, get_current_qmax(integrator, get_qmax(integrator)))
    return dt * eta
end

function step_reject_controller!(integrator, alg::NordsieckBDFAlgs)
    cache = integrator.cache
    iip = _nordsieck_iip(cache)
    T = typeof(cache.eta)
    dsm = OrdinaryDiffEqCore.get_EEst(integrator)
    nordsieck_restore!(cache, iip)
    cache.nef += 1
    cache.etamax = one(T)

    if cache.nef <= NORD_MXNEF1
        eta = inv((NORD_BIAS2 * dsm)^(one(T) / (cache.order + 1)) + NORD_ADDON)
        eta = max(T(NORD_ETA_MIN_EF), eta)
        if cache.nef >= NORD_SMALL_NEF
            eta = min(eta, T(NORD_ETA_MAX_EF))
        end
        cache.eta = eta
    elseif cache.order > 1
        # after repeated failures drop the order and retry
        cache.eta = T(NORD_ETA_MIN_EF)
        nordsieck_adjust_order!(cache, -1, iip)
        cache.order -= 1
        cache.qprime = cache.order
        cache.qwait = cache.order + 1
    else
        # already at order 1: restart the history from scratch
        cache.eta = T(NORD_ETA_MIN_EF)
        cache.qwait = NORD_LONG_WAIT
        derivative_discontinuity!(integrator, true)
    end
    nordsieck_rescale!(cache, cache.eta, iip)
    integrator.dt = cache.hscale
    return integrator.dt
end

function post_newton_controller!(integrator, alg::NordsieckBDFAlgs)
    cache = integrator.cache
    iip = _nordsieck_iip(cache)
    T = typeof(cache.eta)
    nordsieck_restore!(cache, iip)
    cache.etamax = one(T)
    cache.ncf += 1
    if cache.ncf >= 3 && cache.order > 1
        # repeated corrector failures usually mean the high-order predictor is the
        # problem, so drop the order as well as the step size
        nordsieck_adjust_order!(cache, -1, iip)
        cache.order -= 1
        cache.qprime = cache.order
        cache.qwait = cache.order + 1
        cache.ncf = 0
    end
    cache.eta = T(NORD_ETA_CF)
    nordsieck_rescale!(cache, cache.eta, iip)
    integrator.dt = cache.hscale
    return nothing
end

# generic qsteady band must not also clamp it.
qmax_default(::NordsieckBDFAlgs) = 10 // 1
qsteady_min_default(::NordsieckBDFAlgs) = 1 // 1
qsteady_max_default(::NordsieckBDFAlgs) = 1 // 1
gamma_default(::NordsieckBDFAlgs) = 1 // 1

function default_controller(QT, alg::NordsieckBDFAlgs)
    return BDFController(
        QT, alg; alg.qmax,
        alg.qsteady_min, alg.qsteady_max
    )
end

function setup_controller_cache(
        alg::NordsieckBDFAlgs, cache, controller::BDFController, ::Type{E}, disco_probs
    ) where {E}
    QT = _resolved_QT(controller.basic)
    basic = resolve_basic(controller.basic, alg, QT; disco_probs)
    return BDFControllerCache{QT, E, typeof(cache), eltype(disco_probs)}(
        BDFController(basic), cache, oneunit(E)
    )
end
