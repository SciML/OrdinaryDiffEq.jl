# The eager extra stages live in integrator.k rather than the solver cache.
@inline function resize_verner_extra_stages!(k, stages, rate)
    if axes(k[first(stages)]) != axes(rate)
        for stage in stages
            k[stage] = similar(rate)
        end
    end
    return nothing
end

function initialize!(integrator, cache::Vern6ConstantCache)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t) # Pre-start fsal
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 9) : (integrator.kshortsize = 12)
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)

    # Avoid undefined entries if k is an array of arrays
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = integrator.fsalfirst
    @inbounds for i in 2:8
        integrator.k[i] = zero(integrator.fsalfirst)
    end
    integrator.k[9] = integrator.fsallast

    return if !_unwrap_val(cache.lazy)
        @inbounds for i in 10:12
            integrator.k[i] = zero(integrator.fsalfirst)
        end
    end
end

Base.@noinline @muladd function perform_step!(integrator, cache::Vern6ConstantCache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract Vern6Tableau T T2
    k1 = integrator.fsalfirst
    k2 = f(_verner_lincomb(uprev, dt, (k1,), (a21,)), p, t + c1 * dt)
    k3 = f(_verner_lincomb(uprev, dt, (k1, k2), (a31, a32)), p, t + c2 * dt)
    k4 = f(_verner_lincomb(uprev, dt, (k1, k3), (a41, a43)), p, t + c3 * dt)
    k5 = f(_verner_lincomb(uprev, dt, (k1, k3, k4), (a51, a53, a54)), p, t + c4 * dt)
    k6 = f(_verner_lincomb(uprev, dt, (k1, k3, k4, k5), (a61, a63, a64, a65)), p, t + c5 * dt)
    k7 = f(
        _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6), (a71, a73, a74, a75, a76)), p,
        t + c6 * dt
    )
    g8 = _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6, k7), (a81, a83, a84, a85, a86, a87))
    k8 = f(g8, p, t + dt)
    u = _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8), (a91, a94, a95, a96, a97, a98))
    integrator.fsallast = f(u, p, t + dt)
    k9 = integrator.fsallast
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 8)
    if integrator.alg isa CompositeAlgorithm
        g9 = u
        integrator.eigen_est = integrator.opts.internalnorm(
            maximum(abs.((k9 .- k8) ./ (g9 .- g8))), t
        )
    end
    if integrator.opts.adaptive
        utilde = _verner_scaled_lincomb(dt, (k1, k4, k5, k6, k7, k8, k9), (btilde1, btilde4, btilde5, btilde6, btilde7, btilde8, btilde9))
        atmp = calculate_residuals(
            utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end
    integrator.k[1] = k1
    integrator.k[2] = k2
    integrator.k[3] = k3
    integrator.k[4] = k4
    integrator.k[5] = k5
    integrator.k[6] = k6
    integrator.k[7] = k7
    integrator.k[8] = k8
    integrator.k[9] = k9

    alg = unwrap_alg(integrator, false)
    if !_unwrap_val(cache.lazy) && (
            integrator.opts.adaptive == false ||
                accept_step_controller(integrator, integrator.controller_cache, integrator.alg)
        )
        k = integrator.k
        @OnDemandTableauExtract Vern6ExtraStages T T2
        k[10] = f(
            _verner_lincomb(uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9]), (a1001, a1004, a1005, a1006, a1007, a1008, a1009)),
            p,
            t + c10 * dt
        )
        k[11] = f(
            _verner_lincomb(uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[10]), (a1101, a1104, a1105, a1106, a1107, a1108, a1109, a1110)),
            p,
            t + c11 * dt
        )
        k[12] = f(
            _verner_lincomb(uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[10], k[11]), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1210, a1211)),
            p,
            t + c12 * dt
        )
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 3)
    end

    integrator.u = u
end

function initialize!(integrator, cache::Vern6Cache)
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 9) : (integrator.kshortsize = 12)
    (; k) = integrator
    resize!(k, integrator.kshortsize)
    k[1] = cache.k1
    k[2] = cache.k2
    k[3] = cache.k3
    k[4] = cache.k4
    k[5] = cache.k5
    k[6] = cache.k6
    k[7] = cache.k7
    k[8] = cache.k8
    k[9] = cache.k9 # Set the pointers

    if !_unwrap_val(cache.lazy)
        k[10] = similar(cache.k1)
        k[11] = similar(cache.k1)
        k[12] = similar(cache.k1)
    end

    integrator.f(integrator.fsalfirst, integrator.uprev, integrator.p, integrator.t) # Pre-start fsal
    return OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
end

Base.@noinline @muladd function perform_step!(integrator, cache::Vern6Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    uidx = eachindex(integrator.uprev)
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract Vern6Tableau T T2
    (; k1, k2, k3, k4, k5, k6, k7, k8, k9, utilde, tmp, rtmp, atmp, thread) = cache
    stage_limiter! = integrator.opts.stage_limiter!
    _verner_lincomb!(tmp, uprev, dt, (k1,), (a21,), thread)
    stage_limiter!(tmp, integrator, p, t + c1 * dt)
    f(k2, tmp, p, t + c1 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2), (a31, a32), thread)
    stage_limiter!(tmp, integrator, p, t + c2 * dt)
    f(k3, tmp, p, t + c2 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3), (a41, a43), thread)
    stage_limiter!(tmp, integrator, p, t + c3 * dt)
    f(k4, tmp, p, t + c3 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4), (a51, a53, a54), thread)
    stage_limiter!(tmp, integrator, p, t + c4 * dt)
    f(k5, tmp, p, t + c4 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5), (a61, a63, a64, a65), thread)
    stage_limiter!(tmp, integrator, p, t + c5 * dt)
    f(k6, tmp, p, t + c5 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6), (a71, a73, a74, a75, a76), thread)
    stage_limiter!(tmp, integrator, p, t + c6 * dt)
    f(k7, tmp, p, t + c6 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6, k7), (a81, a83, a84, a85, a86, a87), thread)
    stage_limiter!(tmp, integrator, p, t + dt)
    f(k8, tmp, p, t + dt)
    _verner_lincomb!(u, uprev, dt, (k1, k4, k5, k6, k7, k8), (a91, a94, a95, a96, a97, a98), thread)
    stage_limiter!(u, integrator, p, t + dt)
    f(k9, u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 8)
    if integrator.alg isa CompositeAlgorithm
        g9 = u
        g8 = tmp
        @.. broadcast = false thread = thread rtmp = abs((k9 - k8) / (g9 - g8))
        integrator.eigen_est = integrator.opts.internalnorm(norm(rtmp, Inf), t)
    end
    if integrator.opts.adaptive
        _verner_scaled_lincomb!(utilde, dt, (k1, k4, k5, k6, k7, k8, k9), (btilde1, btilde4, btilde5, btilde6, btilde7, btilde8, btilde9), thread)
        calculate_residuals!(
            atmp, utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t,
            thread
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    alg = unwrap_alg(integrator, false)
    if !_unwrap_val(cache.lazy) && (
            integrator.opts.adaptive == false ||
                accept_step_controller(integrator, integrator.controller_cache, integrator.alg)
        )
        k = integrator.k
        resize_verner_extra_stages!(k, 10:12, cache.k1)
        @OnDemandTableauExtract Vern6ExtraStages T T2
        (; tmp) = cache
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9]), (a1001, a1004, a1005, a1006, a1007, a1008, a1009), thread)
        f(k[10], tmp, p, t + c10 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[10]), (a1101, a1104, a1105, a1106, a1107, a1108, a1109, a1110), thread)
        f(k[11], tmp, p, t + c11 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[10], k[11]), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1210, a1211), thread)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 3)
        f(k[12], tmp, p, t + c12 * dt)
    end
    return nothing
end

function initialize!(integrator, cache::Vern7ConstantCache)
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 10) : (integrator.kshortsize = 16)
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)

    # Avoid undefined entries if k is an array of arrays
    return @inbounds for i in eachindex(integrator.k)
        integrator.k[i] = zero(integrator.uprev) ./ oneunit(integrator.t)
    end
end

Base.@noinline @muladd function perform_step!(integrator, cache::Vern7ConstantCache, repeat_step = false)
    (; t, dt, uprev, u, k, f, p) = integrator
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract Vern7Tableau T T2
    k1 = f(uprev, p, t)
    k2 = f(_verner_lincomb(uprev, dt, (k1,), (a021,)), p, t + c2 * dt)
    k3 = f(_verner_lincomb(uprev, dt, (k1, k2), (a031, a032)), p, t + c3 * dt)
    k4 = f(_verner_lincomb(uprev, dt, (k1, k3), (a041, a043)), p, t + c4 * dt)
    k5 = f(_verner_lincomb(uprev, dt, (k1, k3, k4), (a051, a053, a054)), p, t + c5 * dt)
    k6 = f(_verner_lincomb(uprev, dt, (k1, k3, k4, k5), (a061, a063, a064, a065)), p, t + c6 * dt)
    k7 = f(
        _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6), (a071, a073, a074, a075, a076)), p,
        t + c7 * dt
    )
    k8 = f(
        _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6, k7), (a081, a083, a084, a085, a086, a087)),
        p,
        t + c8 * dt
    )
    g9 = _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6, k7, k8), (a091, a093, a094, a095, a096, a097, a098))
    g10 = _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6, k7), (a101, a103, a104, a105, a106, a107))
    k9 = f(g9, p, t + dt)
    k10 = f(g10, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 10)
    u = _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (b1, b4, b5, b6, b7, b8, b9))
    if integrator.alg isa CompositeAlgorithm
        integrator.eigen_est = integrator.opts.internalnorm(
            maximum(abs.((k10 .- k9) ./ (g10 .- g9))), t
        )
    end
    if integrator.opts.adaptive
        utilde = _verner_scaled_lincomb(dt, (k1, k4, k5, k6, k7, k8, k9, k10), (btilde1, btilde4, btilde5, btilde6, btilde7, btilde8, btilde9, btilde10))
        atmp = calculate_residuals(
            utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end
    integrator.k[1] = k1
    integrator.k[2] = k2
    integrator.k[3] = k3
    integrator.k[4] = k4
    integrator.k[5] = k5
    integrator.k[6] = k6
    integrator.k[7] = k7
    integrator.k[8] = k8
    integrator.k[9] = k9
    integrator.k[10] = k10
    integrator.u = u

    alg = unwrap_alg(integrator, false)
    if !_unwrap_val(cache.lazy) && (
            integrator.opts.adaptive == false ||
                accept_step_controller(integrator, integrator.controller_cache, integrator.alg)
        )
        k = integrator.k
        @OnDemandTableauExtract Vern7ExtraStages T T2
        k[11] = f(
            _verner_lincomb(uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9]), (a1101, a1104, a1105, a1106, a1107, a1108, a1109)),
            p,
            t + c11 * dt
        )
        k[12] = f(
            _verner_lincomb(uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11]), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1211)),
            p,
            t + c12 * dt
        )
        k[13] = f(
            _verner_lincomb(uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12]), (a1301, a1304, a1305, a1306, a1307, a1308, a1309, a1311, a1312)),
            p,
            t + c13 * dt
        )
        k[14] = f(
            _verner_lincomb(uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13]), (a1401, a1404, a1405, a1406, a1407, a1408, a1409, a1411, a1412, a1413)),
            p,
            t + c14 * dt
        )
        k[15] = f(
            _verner_lincomb(uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13]), (a1501, a1504, a1505, a1506, a1507, a1508, a1509, a1511, a1512, a1513)),
            p,
            t + c15 * dt
        )
        k[16] = f(
            _verner_lincomb(uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13]), (a1601, a1604, a1605, a1606, a1607, a1608, a1609, a1611, a1612, a1613)),
            p,
            t + c16 * dt
        )
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 6)
    end
end

function initialize!(integrator, cache::Vern7Cache)
    (; k1, k2, k3, k4, k5, k6, k7, k8, k9, k10) = cache
    (; k) = integrator
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 10) : (integrator.kshortsize = 16)
    resize!(k, integrator.kshortsize)
    k[1] = k1
    k[2] = k2
    k[3] = k3
    k[4] = k4
    k[5] = k5
    k[6] = k6
    k[7] = k7
    k[8] = k8
    k[9] = k9
    k[10] = k10 # Setup pointers

    return if !_unwrap_val(cache.lazy)
        k[11] = similar(cache.k1)
        k[12] = similar(cache.k1)
        k[13] = similar(cache.k1)
        k[14] = similar(cache.k1)
        k[15] = similar(cache.k1)
        k[16] = similar(cache.k1)
    end
end

Base.@noinline @muladd function perform_step!(integrator, cache::Vern7Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract Vern7Tableau T T2
    (; k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, utilde, tmp, rtmp, atmp, thread) = cache
    stage_limiter! = integrator.opts.stage_limiter!
    f(k1, uprev, p, t)
    _verner_lincomb!(tmp, uprev, dt, (k1,), (a021,), thread)
    stage_limiter!(tmp, integrator, p, t + c2 * dt)
    f(k2, tmp, p, t + c2 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2), (a031, a032), thread)
    stage_limiter!(tmp, integrator, p, t + c3 * dt)
    f(k3, tmp, p, t + c3 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3), (a041, a043), thread)
    stage_limiter!(tmp, integrator, p, t + c4 * dt)
    f(k4, tmp, p, t + c4 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4), (a051, a053, a054), thread)
    stage_limiter!(tmp, integrator, p, t + c5 * dt)
    f(k5, tmp, p, t + c5 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5), (a061, a063, a064, a065), thread)
    stage_limiter!(tmp, integrator, p, t + c6 * dt)
    f(k6, tmp, p, t + c6 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6), (a071, a073, a074, a075, a076), thread)
    stage_limiter!(tmp, integrator, p, t + c7 * dt)
    f(k7, tmp, p, t + c7 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6, k7), (a081, a083, a084, a085, a086, a087), thread)
    stage_limiter!(tmp, integrator, p, t + c8 * dt)
    f(k8, tmp, p, t + c8 * dt)
    # Stage 9 is computed in `utilde`, which is unused until the error estimate, so that
    # both stage values are available for the stiffness estimate without modifying
    # `integrator.u`, which stage limiters may read. It must precede stage 10 since
    # `k10` aliases `k3`.
    _verner_lincomb!(utilde, uprev, dt, (k1, k3, k4, k5, k6, k7, k8), (a091, a093, a094, a095, a096, a097, a098), thread)
    stage_limiter!(utilde, integrator, p, t + dt)
    f(k9, utilde, p, t + dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6, k7), (a101, a103, a104, a105, a106, a107), thread)
    stage_limiter!(tmp, integrator, p, t + dt)
    f(k10, tmp, p, t + dt)
    if integrator.alg isa CompositeAlgorithm
        g10 = tmp
        g9 = utilde
        # `rtmp` may alias `utilde`; the update is elementwise, so `g9` is read first.
        @.. broadcast = false thread = thread rtmp = abs((k10 - k9) / (g10 - g9))
        integrator.eigen_est = integrator.opts.internalnorm(norm(rtmp, Inf), t)
    end
    _verner_lincomb!(u, uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (b1, b4, b5, b6, b7, b8, b9), thread)
    stage_limiter!(u, integrator, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 10)
    if integrator.opts.adaptive
        _verner_scaled_lincomb!(utilde, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (btilde1, btilde4, btilde5, btilde6, btilde7, btilde8, btilde9, btilde10), thread)
        calculate_residuals!(
            atmp, utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t,
            thread
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end
    alg = unwrap_alg(integrator, false)
    if !_unwrap_val(cache.lazy) && (
            integrator.opts.adaptive == false ||
                accept_step_controller(integrator, integrator.controller_cache, integrator.alg)
        )
        k = integrator.k
        resize_verner_extra_stages!(k, 11:16, cache.k1)
        (; tmp) = cache
        @OnDemandTableauExtract Vern7ExtraStages T T2
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9]), (a1101, a1104, a1105, a1106, a1107, a1108, a1109), thread)
        f(k[11], tmp, p, t + c11 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11]), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1211), thread)
        f(k[12], tmp, p, t + c12 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12]), (a1301, a1304, a1305, a1306, a1307, a1308, a1309, a1311, a1312), thread)
        f(k[13], tmp, p, t + c13 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13]), (a1401, a1404, a1405, a1406, a1407, a1408, a1409, a1411, a1412, a1413), thread)
        f(k[14], tmp, p, t + c14 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13]), (a1501, a1504, a1505, a1506, a1507, a1508, a1509, a1511, a1512, a1513), thread)
        f(k[15], tmp, p, t + c15 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13]), (a1601, a1604, a1605, a1606, a1607, a1608, a1609, a1611, a1612, a1613), thread)
        f(k[16], tmp, p, t + c16 * dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 6)
    end
    return nothing
end

function initialize!(integrator, cache::Vern8ConstantCache)
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 13) : (integrator.kshortsize = 21)
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)

    # Avoid undefined entries if k is an array of arrays
    return @inbounds for i in eachindex(integrator.k)
        integrator.k[i] = zero(integrator.uprev) ./ oneunit(integrator.t)
    end
end

Base.@noinline @muladd function perform_step!(integrator, cache::Vern8ConstantCache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract Vern8Tableau T T2
    k1 = f(uprev, p, t)
    k2 = f(_verner_lincomb(uprev, dt, (k1,), (a0201,)), p, t + c2 * dt)
    k3 = f(_verner_lincomb(uprev, dt, (k1, k2), (a0301, a0302)), p, t + c3 * dt)
    k4 = f(_verner_lincomb(uprev, dt, (k1, k3), (a0401, a0403)), p, t + c4 * dt)
    k5 = f(_verner_lincomb(uprev, dt, (k1, k3, k4), (a0501, a0503, a0504)), p, t + c5 * dt)
    k6 = f(_verner_lincomb(uprev, dt, (k1, k4, k5), (a0601, a0604, a0605)), p, t + c6 * dt)
    k7 = f(_verner_lincomb(uprev, dt, (k1, k4, k5, k6), (a0701, a0704, a0705, a0706)), p, t + c7 * dt)
    k8 = f(
        _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7), (a0801, a0804, a0805, a0806, a0807)), p,
        t + c8 * dt
    )
    k9 = f(
        _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8), (a0901, a0904, a0905, a0906, a0907, a0908)),
        p,
        t + c9 * dt
    )
    k10 = f(
        _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (a1001, a1004, a1005, a1006, a1007, a1008, a1009)),
        p,
        t + c10 * dt
    )
    k11 = f(
        _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1101, a1104, a1105, a1106, a1107, a1108, a1109, a1110)),
        p,
        t + c11 * dt
    )
    g12 = _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10, k11), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1210, a1211))
    g13 = _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1301, a1304, a1305, a1306, a1307, a1308, a1309, a1310))
    k12 = f(g12, p, t + dt)
    k13 = f(g13, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 13)
    u = _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12), (b1, b6, b7, b8, b9, b10, b11, b12))
    if integrator.alg isa CompositeAlgorithm
        integrator.eigen_est = integrator.opts.internalnorm(
            maximum(abs.((k13 .- k12) ./ (g13 .- g12))), t
        )
    end
    if integrator.opts.adaptive
        utilde = _verner_scaled_lincomb(dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (btilde1, btilde6, btilde7, btilde8, btilde9, btilde10, btilde11, btilde12, btilde13))
        atmp = calculate_residuals(
            utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end
    integrator.k[1] = k1
    integrator.k[2] = k2
    integrator.k[3] = k3
    integrator.k[4] = k4
    integrator.k[5] = k5
    integrator.k[6] = k6
    integrator.k[7] = k7
    integrator.k[8] = k8
    integrator.k[9] = k9
    integrator.k[10] = k10
    integrator.k[11] = k11
    integrator.k[12] = k12
    integrator.k[13] = k13
    integrator.u = u

    alg = unwrap_alg(integrator, false)
    if !_unwrap_val(cache.lazy) && (
            integrator.opts.adaptive == false ||
                accept_step_controller(integrator, integrator.controller_cache, integrator.alg)
        )
        k = integrator.k
        @OnDemandTableauExtract Vern8ExtraStages T T2
        k[14] = f(
            _verner_lincomb(uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12]), (a1401, a1406, a1407, a1408, a1409, a1410, a1411, a1412)),
            p,
            t + c14 * dt
        )
        k[15] = f(
            _verner_lincomb(uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14]), (a1501, a1506, a1507, a1508, a1509, a1510, a1511, a1512, a1514)),
            p,
            t + c15 * dt
        )
        k[16] = f(
            _verner_lincomb(uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15]), (a1601, a1606, a1607, a1608, a1609, a1610, a1611, a1612, a1614, a1615)),
            p,
            t + c16 * dt
        )
        k[17] = f(
            _verner_lincomb(uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16]), (a1701, a1706, a1707, a1708, a1709, a1710, a1711, a1712, a1714, a1715, a1716)),
            p,
            t + c17 * dt
        )
        k[18] = f(
            _verner_lincomb(uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16], k[17]), (a1801, a1806, a1807, a1808, a1809, a1810, a1811, a1812, a1814, a1815, a1816, a1817)),
            p,
            t + c18 * dt
        )
        k[19] = f(
            _verner_lincomb(uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16], k[17]), (a1901, a1906, a1907, a1908, a1909, a1910, a1911, a1912, a1914, a1915, a1916, a1917)),
            p,
            t + c19 * dt
        )
        k[20] = f(
            _verner_lincomb(uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16], k[17]), (a2001, a2006, a2007, a2008, a2009, a2010, a2011, a2012, a2014, a2015, a2016, a2017)),
            p,
            t + c20 * dt
        )
        k[21] = f(
            _verner_lincomb(uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16], k[17]), (a2101, a2106, a2107, a2108, a2109, a2110, a2111, a2112, a2114, a2115, a2116, a2117)),
            p,
            t + c21 * dt
        )
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 8)
    end
end

function initialize!(integrator, cache::Vern8Cache)
    (; k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, k11, k12, k13) = cache
    (; k) = integrator
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 13) : (integrator.kshortsize = 21)
    resize!(k, integrator.kshortsize)
    k[1] = k1
    k[2] = k2
    k[3] = k3
    k[4] = k4
    k[5] = k5
    k[6] = k6
    k[7] = k7
    k[8] = k8
    k[9] = k9
    k[10] = k10
    k[11] = k11
    k[12] = k12
    k[13] = k13 # Setup pointers

    return if !_unwrap_val(cache.lazy)
        for i in 14:21
            k[i] = similar(cache.k1)
        end
    end
end

Base.@noinline @muladd function perform_step!(integrator, cache::Vern8Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    uidx = eachindex(integrator.uprev)
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract Vern8Tableau T T2
    (; k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, k11, k12, k13, utilde, tmp, rtmp, atmp, thread) = cache
    stage_limiter! = integrator.opts.stage_limiter!
    f(k1, uprev, p, t)
    _verner_lincomb!(tmp, uprev, dt, (k1,), (a0201,), thread)
    stage_limiter!(tmp, integrator, p, t + c2 * dt)
    f(k2, tmp, p, t + c2 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2), (a0301, a0302), thread)
    stage_limiter!(tmp, integrator, p, t + c3 * dt)
    f(k3, tmp, p, t + c3 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3), (a0401, a0403), thread)
    stage_limiter!(tmp, integrator, p, t + c4 * dt)
    f(k4, tmp, p, t + c4 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4), (a0501, a0503, a0504), thread)
    stage_limiter!(tmp, integrator, p, t + c5 * dt)
    f(k5, tmp, p, t + c5 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5), (a0601, a0604, a0605), thread)
    stage_limiter!(tmp, integrator, p, t + c6 * dt)
    f(k6, tmp, p, t + c6 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6), (a0701, a0704, a0705, a0706), thread)
    stage_limiter!(tmp, integrator, p, t + c7 * dt)
    f(k7, tmp, p, t + c7 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7), (a0801, a0804, a0805, a0806, a0807), thread)
    stage_limiter!(tmp, integrator, p, t + c8 * dt)
    f(k8, tmp, p, t + c8 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8), (a0901, a0904, a0905, a0906, a0907, a0908), thread)
    stage_limiter!(tmp, integrator, p, t + c9 * dt)
    f(k9, tmp, p, t + c9 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (a1001, a1004, a1005, a1006, a1007, a1008, a1009), thread)
    stage_limiter!(tmp, integrator, p, t + c10 * dt)
    f(k10, tmp, p, t + c10 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1101, a1104, a1105, a1106, a1107, a1108, a1109, a1110), thread)
    stage_limiter!(tmp, integrator, p, t + c11 * dt)
    f(k11, tmp, p, t + c11 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10, k11), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1210, a1211), thread)
    stage_limiter!(tmp, integrator, p, t + dt)
    f(k12, tmp, p, t + dt)
    _verner_lincomb!(u, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1301, a1304, a1305, a1306, a1307, a1308, a1309, a1310), thread)
    stage_limiter!(u, integrator, p, t + dt)
    f(k13, u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 13)
    if integrator.alg isa CompositeAlgorithm
        g13 = u
        g12 = tmp
        @.. broadcast = false thread = thread rtmp = abs((k13 - k12) / (g13 - g12))
        integrator.eigen_est = integrator.opts.internalnorm(norm(rtmp, Inf), t)
    end
    _verner_lincomb!(u, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12), (b1, b6, b7, b8, b9, b10, b11, b12), thread)
    if integrator.opts.adaptive
        _verner_scaled_lincomb!(utilde, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (btilde1, btilde6, btilde7, btilde8, btilde9, btilde10, btilde11, btilde12, btilde13), thread)
        calculate_residuals!(
            atmp, utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t,
            thread
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    alg = unwrap_alg(integrator, false)
    if !_unwrap_val(cache.lazy) && (
            integrator.opts.adaptive == false ||
                accept_step_controller(integrator, integrator.controller_cache, integrator.alg)
        )
        k = integrator.k
        resize_verner_extra_stages!(k, 14:21, cache.k1)
        @OnDemandTableauExtract Vern8ExtraStages T T2
        (; tmp) = cache
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12]), (a1401, a1406, a1407, a1408, a1409, a1410, a1411, a1412), thread)
        f(k[14], tmp, p, t + c14 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14]), (a1501, a1506, a1507, a1508, a1509, a1510, a1511, a1512, a1514), thread)
        f(k[15], tmp, p, t + c15 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15]), (a1601, a1606, a1607, a1608, a1609, a1610, a1611, a1612, a1614, a1615), thread)
        f(k[16], tmp, p, t + c16 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16]), (a1701, a1706, a1707, a1708, a1709, a1710, a1711, a1712, a1714, a1715, a1716), thread)
        f(k[17], tmp, p, t + c17 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16], k[17]), (a1801, a1806, a1807, a1808, a1809, a1810, a1811, a1812, a1814, a1815, a1816, a1817), thread)
        f(k[18], tmp, p, t + c18 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16], k[17]), (a1901, a1906, a1907, a1908, a1909, a1910, a1911, a1912, a1914, a1915, a1916, a1917), thread)
        f(k[19], tmp, p, t + c19 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16], k[17]), (a2001, a2006, a2007, a2008, a2009, a2010, a2011, a2012, a2014, a2015, a2016, a2017), thread)
        f(k[20], tmp, p, t + c20 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12], k[14], k[15], k[16], k[17]), (a2101, a2106, a2107, a2108, a2109, a2110, a2111, a2112, a2114, a2115, a2116, a2117), thread)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 8)
        f(k[21], tmp, p, t + c21 * dt)
    end
    return nothing
end

function initialize!(integrator, cache::Vern9ConstantCache)
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 10) : (integrator.kshortsize = 20)
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)

    # Avoid undefined entries if k is an array of arrays
    return @inbounds for i in eachindex(integrator.k)
        integrator.k[i] = zero(integrator.uprev) ./ oneunit(integrator.t)
    end
end

Base.@noinline @muladd function perform_step!(integrator, cache::Vern9ConstantCache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract Vern9Tableau T T2
    k1 = f(uprev, p, t)
    k2 = f(_verner_lincomb(uprev, dt, (k1,), (a0201,)), p, t + c1 * dt)
    k3 = f(_verner_lincomb(uprev, dt, (k1, k2), (a0301, a0302)), p, t + c2 * dt)
    k4 = f(_verner_lincomb(uprev, dt, (k1, k3), (a0401, a0403)), p, t + c3 * dt)
    k5 = f(_verner_lincomb(uprev, dt, (k1, k3, k4), (a0501, a0503, a0504)), p, t + c4 * dt)
    k6 = f(_verner_lincomb(uprev, dt, (k1, k4, k5), (a0601, a0604, a0605)), p, t + c5 * dt)
    k7 = f(_verner_lincomb(uprev, dt, (k1, k4, k5, k6), (a0701, a0704, a0705, a0706)), p, t + c6 * dt)
    k8 = f(_verner_lincomb(uprev, dt, (k1, k6, k7), (a0801, a0806, a0807)), p, t + c7 * dt)
    k9 = f(_verner_lincomb(uprev, dt, (k1, k6, k7, k8), (a0901, a0906, a0907, a0908)), p, t + c8 * dt)
    k10 = f(
        _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9), (a1001, a1006, a1007, a1008, a1009)),
        p, t + c9 * dt
    )
    k11 = f(
        _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10), (a1101, a1106, a1107, a1108, a1109, a1110)),
        p, t + c10 * dt
    )
    k12 = f(
        _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11), (a1201, a1206, a1207, a1208, a1209, a1210, a1211)),
        p,
        t + c11 * dt
    )
    k13 = f(
        _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12), (a1301, a1306, a1307, a1308, a1309, a1310, a1311, a1312)),
        p,
        t + c12 * dt
    )
    k14 = f(
        _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (a1401, a1406, a1407, a1408, a1409, a1410, a1411, a1412, a1413)),
        p,
        t + c13 * dt
    )
    g15 = _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13, k14), (a1501, a1506, a1507, a1508, a1509, a1510, a1511, a1512, a1513, a1514))
    g16 = _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (a1601, a1606, a1607, a1608, a1609, a1610, a1611, a1612, a1613))
    k15 = f(g15, p, t + dt)
    k16 = f(g16, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 16)
    u = _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15), (b1, b8, b9, b10, b11, b12, b13, b14, b15))
    if integrator.alg isa CompositeAlgorithm
        integrator.eigen_est = integrator.opts.internalnorm(
            maximum(abs.((k16 .- k15) ./ (g16 .- g15))), t
        )
    end
    if integrator.opts.adaptive
        utilde = _verner_scaled_lincomb(dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k16), (btilde1, btilde8, btilde9, btilde10, btilde11, btilde12, btilde13, btilde14, btilde15, btilde16))
        atmp = calculate_residuals(
            utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end
    # k2, k3,k4,k5,k6,k7 are not used in the code (not even in interpolations), we don't need their pointers.
    # So we mapped k[2] (from integrator) with k8 (from cache), k[3] with k9 and so on.
    integrator.k[1] = k1
    integrator.k[2] = k8
    integrator.k[3] = k9
    integrator.k[4] = k10
    integrator.k[5] = k11
    integrator.k[6] = k12
    integrator.k[7] = k13
    integrator.k[8] = k14
    integrator.k[9] = k15
    integrator.k[10] = k16
    integrator.u = u

    alg = unwrap_alg(integrator, false)
    if !_unwrap_val(cache.lazy) && (
            integrator.opts.adaptive == false ||
                accept_step_controller(integrator, integrator.controller_cache, integrator.alg)
        )
        k = integrator.k
        @OnDemandTableauExtract Vern9ExtraStages T T2
        k[11] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9]), (a1701, a1708, a1709, a1710, a1711, a1712, a1713, a1714, a1715)),
            p, t + c17 * dt
        )
        k[12] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11]), (a1801, a1808, a1809, a1810, a1811, a1812, a1813, a1814, a1815, a1817)),
            p,
            t + c18 * dt
        )
        k[13] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12]), (a1901, a1908, a1909, a1910, a1911, a1912, a1913, a1914, a1915, a1917, a1918)),
            p,
            t + c19 * dt
        )
        k[14] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13]), (a2001, a2008, a2009, a2010, a2011, a2012, a2013, a2014, a2015, a2017, a2018, a2019)),
            p,
            t + c20 * dt
        )
        k[15] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14]), (a2101, a2108, a2109, a2110, a2111, a2112, a2113, a2114, a2115, a2117, a2118, a2119, a2120)),
            p,
            t + c21 * dt
        )
        k[16] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2201, a2208, a2209, a2210, a2211, a2212, a2213, a2214, a2215, a2217, a2218, a2219, a2220, a2221)),
            p,
            t + c22 * dt
        )
        k[17] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2301, a2308, a2309, a2310, a2311, a2312, a2313, a2314, a2315, a2317, a2318, a2319, a2320, a2321)),
            p,
            t + c23 * dt
        )
        k[18] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2401, a2408, a2409, a2410, a2411, a2412, a2413, a2414, a2415, a2417, a2418, a2419, a2420, a2421)),
            p,
            t + c24 * dt
        )
        k[19] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2501, a2508, a2509, a2510, a2511, a2512, a2513, a2514, a2515, a2517, a2518, a2519, a2520, a2521)),
            p,
            t + c25 * dt
        )
        k[20] = f(
            _verner_lincomb(uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2601, a2608, a2609, a2610, a2611, a2612, a2613, a2614, a2615, a2617, a2618, a2619, a2620, a2621)),
            p,
            t + c26 * dt
        )
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 10)
    end
end

function initialize!(integrator, cache::Vern9Cache)
    (; k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, k11, k12, k13, k14, k15, k16) = cache
    (; k) = integrator
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 10) : (integrator.kshortsize = 20)
    resize!(k, integrator.kshortsize)
    # k2, k3,k4,k5,k6,k7 are not used in the code (not even in interpolations), we don't need their pointers.
    # So we mapped k[2] (from integrator) with k8 (from cache), k[3] with k9 and so on.
    k[1] = k1
    k[2] = k8
    k[3] = k9
    k[4] = k10
    k[5] = k11
    k[6] = k12
    k[7] = k13
    k[8] = k14
    k[9] = k15
    k[10] = k16 # Setup pointers

    return if !_unwrap_val(cache.lazy)
        for i in 11:20
            k[i] = similar(cache.k1)
        end
    end
end

Base.@noinline @muladd function perform_step!(integrator, cache::Vern9Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    uidx = eachindex(integrator.uprev)
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract Vern9Tableau T T2
    (; k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, k11, k12, k13, k14, k15, k16, utilde, tmp, rtmp, atmp, thread) = cache
    stage_limiter! = integrator.opts.stage_limiter!
    f(k1, uprev, p, t)
    _verner_lincomb!(tmp, uprev, dt, (k1,), (a0201,), thread)
    stage_limiter!(tmp, integrator, p, t + c1 * dt)
    f(k2, tmp, p, t + c1 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2), (a0301, a0302), thread)
    stage_limiter!(tmp, integrator, p, t + c2 * dt)
    f(k3, tmp, p, t + c2 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3), (a0401, a0403), thread)
    stage_limiter!(tmp, integrator, p, t + c3 * dt)
    f(k4, tmp, p, t + c3 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4), (a0501, a0503, a0504), thread)
    stage_limiter!(tmp, integrator, p, t + c4 * dt)
    f(k5, tmp, p, t + c4 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5), (a0601, a0604, a0605), thread)
    stage_limiter!(tmp, integrator, p, t + c5 * dt)
    f(k6, tmp, p, t + c5 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6), (a0701, a0704, a0705, a0706), thread)
    stage_limiter!(tmp, integrator, p, t + c6 * dt)
    f(k7, tmp, p, t + c6 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7), (a0801, a0806, a0807), thread)
    stage_limiter!(tmp, integrator, p, t + c7 * dt)
    f(k8, tmp, p, t + c7 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8), (a0901, a0906, a0907, a0908), thread)
    stage_limiter!(tmp, integrator, p, t + c8 * dt)
    f(k9, tmp, p, t + c8 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9), (a1001, a1006, a1007, a1008, a1009), thread)
    stage_limiter!(tmp, integrator, p, t + c9 * dt)
    f(k10, tmp, p, t + c9 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10), (a1101, a1106, a1107, a1108, a1109, a1110), thread)
    stage_limiter!(tmp, integrator, p, t + c10 * dt)
    f(k11, tmp, p, t + c10 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11), (a1201, a1206, a1207, a1208, a1209, a1210, a1211), thread)
    stage_limiter!(tmp, integrator, p, t + c11 * dt)
    f(k12, tmp, p, t + c11 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12), (a1301, a1306, a1307, a1308, a1309, a1310, a1311, a1312), thread)
    stage_limiter!(tmp, integrator, p, t + c12 * dt)
    f(k13, tmp, p, t + c12 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (a1401, a1406, a1407, a1408, a1409, a1410, a1411, a1412, a1413), thread)
    stage_limiter!(tmp, integrator, p, t + c13 * dt)
    f(k14, tmp, p, t + c13 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13, k14), (a1501, a1506, a1507, a1508, a1509, a1510, a1511, a1512, a1513, a1514), thread)
    stage_limiter!(tmp, integrator, p, t + dt)
    f(k15, tmp, p, t + dt)
    _verner_lincomb!(u, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (a1601, a1606, a1607, a1608, a1609, a1610, a1611, a1612, a1613), thread)
    stage_limiter!(u, integrator, p, t + dt)
    f(k16, u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 16)
    if integrator.alg isa CompositeAlgorithm
        g16 = u
        g15 = tmp
        @.. broadcast = false thread = thread rtmp = abs((k16 - k15) / (g16 - g15))
        integrator.eigen_est = integrator.opts.internalnorm(norm(rtmp, Inf), t)
    end
    _verner_lincomb!(u, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15), (b1, b8, b9, b10, b11, b12, b13, b14, b15), thread)
    if integrator.opts.adaptive
        _verner_scaled_lincomb!(utilde, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k16), (btilde1, btilde8, btilde9, btilde10, btilde11, btilde12, btilde13, btilde14, btilde15, btilde16), thread)
        calculate_residuals!(
            atmp, utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t,
            thread
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    alg = unwrap_alg(integrator, false)
    if !_unwrap_val(cache.lazy) && (
            integrator.opts.adaptive == false ||
                accept_step_controller(integrator, integrator.controller_cache, integrator.alg)
        )
        k = integrator.k
        resize_verner_extra_stages!(k, 11:20, cache.k1)
        (; tmp) = cache
        @OnDemandTableauExtract Vern9ExtraStages T T2
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9]), (a1701, a1708, a1709, a1710, a1711, a1712, a1713, a1714, a1715), thread)
        f(k[11], tmp, p, t + c17 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11]), (a1801, a1808, a1809, a1810, a1811, a1812, a1813, a1814, a1815, a1817), thread)
        f(k[12], tmp, p, t + c18 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12]), (a1901, a1908, a1909, a1910, a1911, a1912, a1913, a1914, a1915, a1917, a1918), thread)
        f(k[13], tmp, p, t + c19 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13]), (a2001, a2008, a2009, a2010, a2011, a2012, a2013, a2014, a2015, a2017, a2018, a2019), thread)
        f(k[14], tmp, p, t + c20 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14]), (a2101, a2108, a2109, a2110, a2111, a2112, a2113, a2114, a2115, a2117, a2118, a2119, a2120), thread)
        f(k[15], tmp, p, t + c21 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2201, a2208, a2209, a2210, a2211, a2212, a2213, a2214, a2215, a2217, a2218, a2219, a2220, a2221), thread)
        f(k[16], tmp, p, t + c22 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2301, a2308, a2309, a2310, a2311, a2312, a2313, a2314, a2315, a2317, a2318, a2319, a2320, a2321), thread)
        f(k[17], tmp, p, t + c23 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2401, a2408, a2409, a2410, a2411, a2412, a2413, a2414, a2415, a2417, a2418, a2419, a2420, a2421), thread)
        f(k[18], tmp, p, t + c24 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2501, a2508, a2509, a2510, a2511, a2512, a2513, a2514, a2515, a2517, a2518, a2519, a2520, a2521), thread)
        f(k[19], tmp, p, t + c25 * dt)
        @inbounds _verner_lincomb!(tmp, uprev, dt, (k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9], k[11], k[12], k[13], k[14], k[15]), (a2601, a2608, a2609, a2610, a2611, a2612, a2613, a2614, a2615, a2617, a2618, a2619, a2620, a2621), thread)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 10)
        f(k[20], tmp, p, t + c26 * dt)
    end
    return nothing
end

function initialize!(integrator, cache::RKV76IIaConstantCache)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t) # Pre-start fsal
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 10) : (integrator.kshortsize = 10)
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)

    # Avoid undefined entries if k is an array of arrays
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = zero(integrator.fsalfirst)
    @inbounds for i in 2:(integrator.kshortsize - 1)
        integrator.k[i] = zero(integrator.fsalfirst)
    end
    integrator.k[integrator.kshortsize] = zero(integrator.fsallast)
    return
end

Base.@noinline @muladd function perform_step!(integrator, cache::RKV76IIaConstantCache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract RKV76IIaTableau T T2

    k1 = f(uprev, p, t)
    k2 = f(_verner_lincomb(uprev, dt, (k1,), (a21,)), p, t + c2 * dt)
    k3 = f(_verner_lincomb(uprev, dt, (k1, k2), (a31, a32)), p, t + c3 * dt)
    k4 = f(_verner_lincomb(uprev, dt, (k1, k2, k3), (a41, a42, a43)), p, t + c4 * dt)
    k5 = f(_verner_lincomb(uprev, dt, (k1, k2, k3, k4), (a51, a52, a53, a54)), p, t + c5 * dt)
    k6 = f(_verner_lincomb(uprev, dt, (k1, k2, k3, k4, k5), (a61, a62, a63, a64, a65)), p, t + c6 * dt)
    k7 = f(_verner_lincomb(uprev, dt, (k1, k2, k3, k4, k5, k6), (a71, a72, a73, a74, a75, a76)), p, t + c7 * dt)
    k8 = f(_verner_lincomb(uprev, dt, (k1, k2, k3, k4, k5, k6, k7), (a81, a82, a83, a84, a85, a86, a87)), p, t + c8 * dt)
    k9 = f(_verner_lincomb(uprev, dt, (k1, k2, k3, k4, k5, k6, k7, k8), (a91, a92, a93, a94, a95, a96, a97, a98)), p, t + c9 * dt)
    k10 = f(_verner_lincomb(uprev, dt, (k1, k2, k3, k4, k5, k6, k7, k8, k9), (a101, a102, a103, a104, a105, a106, a107, a108, a109)), p, t + c10 * dt)

    u = _verner_lincomb(uprev, dt, (k1, k2, k3, k4, k5, k6, k7, k8, k9, k10), (b1, b2, b3, b4, b5, b6, b7, b8, b9, b10))

    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 10)

    if integrator.opts.adaptive
        uhat = _verner_lincomb(uprev, dt, (k1, k2, k3, k4, k5, k6, k7, k8, k9, k10), (bh1, bh2, bh3, bh4, bh5, bh6, bh7, bh8, bh9, bh10))
        atmp = calculate_residuals(
            u .- uhat, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    integrator.k[1] = k1
    integrator.k[2] = k2
    integrator.k[3] = k3
    integrator.k[4] = k4
    integrator.k[5] = k5
    integrator.k[6] = k6
    integrator.k[7] = k7
    integrator.k[8] = k8
    integrator.k[9] = k9
    integrator.k[10] = k10

    integrator.u = u
end

function initialize!(integrator, cache::RKV76IIaCache)
    alg = unwrap_alg(integrator, false)
    _unwrap_val(cache.lazy) ? (integrator.kshortsize = 10) : (integrator.kshortsize = 10)
    (; k) = integrator
    resize!(k, integrator.kshortsize)
    k[1] = cache.k1
    k[2] = cache.k2
    k[3] = cache.k3
    k[4] = cache.k4
    k[5] = cache.k5
    k[6] = cache.k6
    k[7] = cache.k7
    k[8] = cache.k8
    k[9] = cache.k9
    k[10] = cache.k10
    return
end

Base.@noinline @muladd function perform_step!(integrator, cache::RKV76IIaCache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    @OnDemandTableauExtract RKV76IIaTableau T T2
    (; k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, utilde, tmp, atmp) = cache
    (; thread) = cache

    f(k1, uprev, p, t)
    _verner_lincomb!(tmp, uprev, dt, (k1,), (a21,), thread)
    f(k2, tmp, p, t + c2 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2), (a31, a32), thread)
    f(k3, tmp, p, t + c3 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2, k3), (a41, a42, a43), thread)
    f(k4, tmp, p, t + c4 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2, k3, k4), (a51, a52, a53, a54), thread)
    f(k5, tmp, p, t + c5 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2, k3, k4, k5), (a61, a62, a63, a64, a65), thread)
    f(k6, tmp, p, t + c6 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2, k3, k4, k5, k6), (a71, a72, a73, a74, a75, a76), thread)
    f(k7, tmp, p, t + c7 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2, k3, k4, k5, k6, k7), (a81, a82, a83, a84, a85, a86, a87), thread)
    f(k8, tmp, p, t + c8 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2, k3, k4, k5, k6, k7, k8), (a91, a92, a93, a94, a95, a96, a97, a98), thread)
    f(k9, tmp, p, t + c9 * dt)
    _verner_lincomb!(tmp, uprev, dt, (k1, k2, k3, k4, k5, k6, k7, k8, k9), (a101, a102, a103, a104, a105, a106, a107, a108, a109), thread)
    f(k10, tmp, p, t + c10 * dt)

    _verner_lincomb!(u, uprev, dt, (k1, k2, k3, k4, k5, k6, k7, k8, k9, k10), (b1, b2, b3, b4, b5, b6, b7, b8, b9, b10), thread)

    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 10)

    if integrator.opts.adaptive
        _verner_lincomb!(utilde, uprev, dt, (k1, k2, k3, k4, k5, k6, k7, k8, k9, k10), (bh1, bh2, bh3, bh4, bh5, bh6, bh7, bh8, bh9, bh10), thread)
        @.. broadcast = false thread = thread atmp = u - utilde
        calculate_residuals!(
            atmp, atmp, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t, thread
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end
end
