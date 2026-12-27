# Saved intervals can have a different state shape from the live solver cache.
@inline function verner_interp_buffer(buffer, uprev)
    return axes(buffer) == axes(uprev) ? buffer : similar(buffer, axes(uprev))
end

@inline function verner_interp_buffers(buffers, uprev)
    return axes(first(buffers)) == axes(uprev) ? buffers : map(b -> similar(b, axes(uprev)), buffers)
end

# Pre-size `k` once for mutable caches so stage evaluations write directly into
# `k` without interleaved `copyat_or_push!` growth branches.
@inline function _ensure_verner_k!(k, n::Int, proto)
    oldlen = length(k)
    if oldlen < n
        resize!(k, n)
        @inbounds for i in (oldlen + 1):n
            k[i] = similar(proto)
        end
    end
    @inbounds for i in 1:n
        if axes(k[i]) != axes(proto)
            k[i] = similar(proto)
        end
    end
    return nothing
end

@inline function _copy_stage!(dst, src)
    dst === src || recursivecopy!(dst, src)
    return nothing
end

Base.@noinline @muladd function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::Vern6Cache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    if length(k) < 9 || always_calc_begin
        @OnDemandTableauExtract Vern6Tableau T T2
        k1, k2, k3, k4, k5, k6, k7, k8, k9, tmp = verner_interp_buffers((cache.k1, cache.k2, cache.k3, cache.k4, cache.k5, cache.k6, cache.k7, cache.k8, cache.k9, cache.tmp), uprev)
        axes(cache.k1) == axes(uprev) || f(k1, uprev, p, t)
        _verner_lincomb!(tmp, uprev, dt, (k1,), (a21,))
        f(k2, tmp, p, t + c1 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k2), (a31, a32))
        f(k3, tmp, p, t + c2 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3), (a41, a43))
        f(k4, tmp, p, t + c3 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4), (a51, a53, a54))
        f(k5, tmp, p, t + c4 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5), (a61, a63, a64, a65))
        f(k6, tmp, p, t + c5 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6), (a71, a73, a74, a75, a76))
        f(k7, tmp, p, t + c6 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6, k7), (a81, a83, a84, a85, a86, a87))
        f(k8, tmp, p, t + dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8), (a91, a94, a95, a96, a97, a98))
        f(k9, tmp, p, t + dt)
        _ensure_verner_k!(k, 9, k1)
        @inbounds begin
            _copy_stage!(k[1], k1)
            _copy_stage!(k[2], k2)
            _copy_stage!(k[3], k3)
            _copy_stage!(k[4], k4)
            _copy_stage!(k[5], k5)
            _copy_stage!(k[6], k6)
            _copy_stage!(k[7], k7)
            _copy_stage!(k[8], k8)
            _copy_stage!(k[9], k9)
        end
    end
    if (allow_calc_end && length(k) < 12) || force_calc_end # Have not added the extra stages yet
        @OnDemandTableauExtract Vern6ExtraStages T T2
        tmp = verner_interp_buffer(cache.tmp, uprev)
        _ensure_verner_k!(k, 12, k[1])
        @inbounds begin
            k1, k4, k5, k6, k7, k8, k9 = k[1], k[4], k[5], k[6], k[7], k[8], k[9]
            k10, k11, k12 = k[10], k[11], k[12]
        end
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (a1001, a1004, a1005, a1006, a1007, a1008, a1009))
        f(k10, tmp, p, t + c10 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1101, a1104, a1105, a1106, a1107, a1108, a1109, a1110))
        f(k11, tmp, p, t + c11 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10, k11), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1210, a1211))
        f(k12, tmp, p, t + c12 * dt)
    end
    return nothing
end

Base.@noinline @muladd function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::Vern7Cache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    if length(k) < 10 || always_calc_begin
        @OnDemandTableauExtract Vern7Tableau T T2
        k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, tmp = verner_interp_buffers((cache.k1, cache.k2, cache.k3, cache.k4, cache.k5, cache.k6, cache.k7, cache.k8, cache.k9, cache.k10, cache.tmp), uprev)
        f(k1, uprev, p, t)
        _verner_lincomb!(tmp, uprev, dt, (k1,), (a021,))
        f(k2, tmp, p, t + c2 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k2), (a031, a032))
        f(k3, tmp, p, t + c3 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3), (a041, a043))
        f(k4, tmp, p, t + c4 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4), (a051, a053, a054))
        f(k5, tmp, p, t + c5 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5), (a061, a063, a064, a065))
        f(k6, tmp, p, t + c6 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6), (a071, a073, a074, a075, a076))
        f(k7, tmp, p, t + c7 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6, k7), (a081, a083, a084, a085, a086, a087))
        f(k8, tmp, p, t + c8 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6, k7, k8), (a091, a093, a094, a095, a096, a097, a098))
        f(k9, tmp, p, t + dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4, k5, k6, k7), (a101, a103, a104, a105, a106, a107))
        f(k10, tmp, p, t + dt)
        _ensure_verner_k!(k, 10, k1)
        @inbounds begin
            _copy_stage!(k[1], k1)
            _copy_stage!(k[2], k2)
            _copy_stage!(k[3], k3)
            _copy_stage!(k[4], k4)
            _copy_stage!(k[5], k5)
            _copy_stage!(k[6], k6)
            _copy_stage!(k[7], k7)
            _copy_stage!(k[8], k8)
            _copy_stage!(k[9], k9)
            _copy_stage!(k[10], k10)
        end
    end
    if (allow_calc_end && length(k) < 16) || force_calc_end # Have not added the extra stages yet
        tmp = verner_interp_buffer(cache.tmp, uprev)
        @OnDemandTableauExtract Vern7ExtraStages T T2
        _ensure_verner_k!(k, 16, k[1])
        @inbounds begin
            k1, k4, k5, k6, k7, k8, k9 = k[1], k[4], k[5], k[6], k[7], k[8], k[9]
            k11, k12, k13, k14, k15, k16 = k[11], k[12], k[13], k[14], k[15], k[16]
        end
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (a1101, a1104, a1105, a1106, a1107, a1108, a1109))
        f(k11, tmp, p, t + c11 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1211))
        f(k12, tmp, p, t + c12 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11, k12), (a1301, a1304, a1305, a1306, a1307, a1308, a1309, a1311, a1312))
        f(k13, tmp, p, t + c13 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11, k12, k13), (a1401, a1404, a1405, a1406, a1407, a1408, a1409, a1411, a1412, a1413))
        f(k14, tmp, p, t + c14 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11, k12, k13), (a1501, a1504, a1505, a1506, a1507, a1508, a1509, a1511, a1512, a1513))
        f(k15, tmp, p, t + c15 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11, k12, k13), (a1601, a1604, a1605, a1606, a1607, a1608, a1609, a1611, a1612, a1613))
        f(k16, tmp, p, t + c16 * dt)
    end
    return nothing
end

Base.@noinline @muladd function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::Vern8Cache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    if length(k) < 13 || always_calc_begin
        @OnDemandTableauExtract Vern8Tableau T T2
        k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, k11, k12, k13, tmp = verner_interp_buffers((cache.k1, cache.k2, cache.k3, cache.k4, cache.k5, cache.k6, cache.k7, cache.k8, cache.k9, cache.k10, cache.k11, cache.k12, cache.k13, cache.tmp), uprev)
        f(k1, uprev, p, t)
        _verner_lincomb!(tmp, uprev, dt, (k1,), (a0201,))
        f(k2, tmp, p, t + c2 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k2), (a0301, a0302))
        f(k3, tmp, p, t + c3 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3), (a0401, a0403))
        f(k4, tmp, p, t + c4 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4), (a0501, a0503, a0504))
        f(k5, tmp, p, t + c5 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5), (a0601, a0604, a0605))
        f(k6, tmp, p, t + c6 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6), (a0701, a0704, a0705, a0706))
        f(k7, tmp, p, t + c7 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7), (a0801, a0804, a0805, a0806, a0807))
        f(k8, tmp, p, t + c8 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8), (a0901, a0904, a0905, a0906, a0907, a0908))
        f(k9, tmp, p, t + c9 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (a1001, a1004, a1005, a1006, a1007, a1008, a1009))
        f(k10, tmp, p, t + c10 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1101, a1104, a1105, a1106, a1107, a1108, a1109, a1110))
        f(k11, tmp, p, t + c11 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10, k11), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1210, a1211))
        f(k12, tmp, p, t + dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1301, a1304, a1305, a1306, a1307, a1308, a1309, a1310))
        f(k13, tmp, p, t + dt)
        _ensure_verner_k!(k, 13, k1)
        @inbounds begin
            _copy_stage!(k[1], k1)
            _copy_stage!(k[2], k2)
            _copy_stage!(k[3], k3)
            _copy_stage!(k[4], k4)
            _copy_stage!(k[5], k5)
            _copy_stage!(k[6], k6)
            _copy_stage!(k[7], k7)
            _copy_stage!(k[8], k8)
            _copy_stage!(k[9], k9)
            _copy_stage!(k[10], k10)
            _copy_stage!(k[11], k11)
            _copy_stage!(k[12], k12)
            _copy_stage!(k[13], k13)
        end
    end
    if (allow_calc_end && length(k) < 21) || force_calc_end # Have not added the extra stages yet
        @OnDemandTableauExtract Vern8ExtraStages T T2
        tmp = verner_interp_buffer(cache.tmp, uprev)
        _ensure_verner_k!(k, 21, k[1])
        @inbounds begin
            k1, k6, k7, k8, k9, k10, k11, k12 = k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12]
            k14, k15, k16, k17, k18, k19, k20, k21 = k[14], k[15], k[16], k[17], k[18], k[19], k[20], k[21]
        end
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12), (a1401, a1406, a1407, a1408, a1409, a1410, a1411, a1412))
        f(k14, tmp, p, t + c14 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14), (a1501, a1506, a1507, a1508, a1509, a1510, a1511, a1512, a1514))
        f(k15, tmp, p, t + c15 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15), (a1601, a1606, a1607, a1608, a1609, a1610, a1611, a1612, a1614, a1615))
        f(k16, tmp, p, t + c16 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16), (a1701, a1706, a1707, a1708, a1709, a1710, a1711, a1712, a1714, a1715, a1716))
        f(k17, tmp, p, t + c17 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16, k17), (a1801, a1806, a1807, a1808, a1809, a1810, a1811, a1812, a1814, a1815, a1816, a1817))
        f(k18, tmp, p, t + c18 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16, k17), (a1901, a1906, a1907, a1908, a1909, a1910, a1911, a1912, a1914, a1915, a1916, a1917))
        f(k19, tmp, p, t + c19 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16, k17), (a2001, a2006, a2007, a2008, a2009, a2010, a2011, a2012, a2014, a2015, a2016, a2017))
        f(k20, tmp, p, t + c20 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16, k17), (a2101, a2106, a2107, a2108, a2109, a2110, a2111, a2112, a2114, a2115, a2116, a2117))
        f(k21, tmp, p, t + c21 * dt)
    end
    return nothing
end

Base.@noinline @muladd function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::Vern9Cache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    if length(k) < 10 || always_calc_begin
        @OnDemandTableauExtract Vern9Tableau T T2
        k1, k2, k3, k4, k5, k6, k7, k8, k9, k10, k11, k12, k13, k14, k15, k16, tmp = verner_interp_buffers((cache.k1, cache.k2, cache.k3, cache.k4, cache.k5, cache.k6, cache.k7, cache.k8, cache.k9, cache.k10, cache.k11, cache.k12, cache.k13, cache.k14, cache.k15, cache.k16, cache.tmp), uprev)
        f(k1, uprev, p, t)
        _verner_lincomb!(tmp, uprev, dt, (k1,), (a0201,))
        f(k2, tmp, p, t + c1 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k2), (a0301, a0302))
        f(k3, tmp, p, t + c2 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3), (a0401, a0403))
        f(k4, tmp, p, t + c3 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k3, k4), (a0501, a0503, a0504))
        f(k5, tmp, p, t + c4 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5), (a0601, a0604, a0605))
        f(k6, tmp, p, t + c5 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k4, k5, k6), (a0701, a0704, a0705, a0706))
        f(k7, tmp, p, t + c6 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7), (a0801, a0806, a0807))
        f(k8, tmp, p, t + c7 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8), (a0901, a0906, a0907, a0908))
        f(k9, tmp, p, t + c8 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9), (a1001, a1006, a1007, a1008, a1009))
        f(k10, tmp, p, t + c9 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10), (a1101, a1106, a1107, a1108, a1109, a1110))
        f(k11, tmp, p, t + c10 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11), (a1201, a1206, a1207, a1208, a1209, a1210, a1211))
        f(k12, tmp, p, t + c11 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12), (a1301, a1306, a1307, a1308, a1309, a1310, a1311, a1312))
        f(k13, tmp, p, t + c12 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (a1401, a1406, a1407, a1408, a1409, a1410, a1411, a1412, a1413))
        f(k14, tmp, p, t + c13 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13, k14), (a1501, a1506, a1507, a1508, a1509, a1510, a1511, a1512, a1513, a1514))
        f(k15, tmp, p, t + dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (a1601, a1606, a1607, a1608, a1609, a1610, a1611, a1612, a1613))
        f(k16, tmp, p, t + dt)
        _ensure_verner_k!(k, 10, k1)
        @inbounds begin
            _copy_stage!(k[1], k1)
            _copy_stage!(k[2], k8)
            _copy_stage!(k[3], k9)
            _copy_stage!(k[4], k10)
            _copy_stage!(k[5], k11)
            _copy_stage!(k[6], k12)
            _copy_stage!(k[7], k13)
            _copy_stage!(k[8], k14)
            _copy_stage!(k[9], k15)
            _copy_stage!(k[10], k16)
        end
    end
    if (allow_calc_end && length(k) < 20) || force_calc_end # Have not added the extra stages yet
        tmp = verner_interp_buffer(cache.tmp, uprev)
        @OnDemandTableauExtract Vern9ExtraStages T T2
        _ensure_verner_k!(k, 20, k[1])
        @inbounds begin
            k1, k8, k9, k10, k11, k12, k13, k14, k15 = k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9]
            k17, k18, k19, k20, k21, k22, k23, k24, k25, k26 = k[11], k[12], k[13], k[14], k[15], k[16], k[17], k[18], k[19], k[20]
        end
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15), (a1701, a1708, a1709, a1710, a1711, a1712, a1713, a1714, a1715))
        f(k17, tmp, p, t + c17 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17), (a1801, a1808, a1809, a1810, a1811, a1812, a1813, a1814, a1815, a1817))
        f(k18, tmp, p, t + c18 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18), (a1901, a1908, a1909, a1910, a1911, a1912, a1913, a1914, a1915, a1917, a1918))
        f(k19, tmp, p, t + c19 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19), (a2001, a2008, a2009, a2010, a2011, a2012, a2013, a2014, a2015, a2017, a2018, a2019))
        f(k20, tmp, p, t + c20 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20), (a2101, a2108, a2109, a2110, a2111, a2112, a2113, a2114, a2115, a2117, a2118, a2119, a2120))
        f(k21, tmp, p, t + c21 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2201, a2208, a2209, a2210, a2211, a2212, a2213, a2214, a2215, a2217, a2218, a2219, a2220, a2221))
        f(k22, tmp, p, t + c22 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2301, a2308, a2309, a2310, a2311, a2312, a2313, a2314, a2315, a2317, a2318, a2319, a2320, a2321))
        f(k23, tmp, p, t + c23 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2401, a2408, a2409, a2410, a2411, a2412, a2413, a2414, a2415, a2417, a2418, a2419, a2420, a2421))
        f(k24, tmp, p, t + c24 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2501, a2508, a2509, a2510, a2511, a2512, a2513, a2514, a2515, a2517, a2518, a2519, a2520, a2521))
        f(k25, tmp, p, t + c25 * dt)
        _verner_lincomb!(tmp, uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2601, a2608, a2609, a2610, a2611, a2612, a2613, a2614, a2615, a2617, a2618, a2619, a2620, a2621))
        f(k26, tmp, p, t + c26 * dt)
    end
    return nothing
end

Base.@noinline @muladd function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::Vern6ConstantCache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    if length(k) < 9 || always_calc_begin
        @OnDemandTableauExtract Vern6Tableau T T2
        k1 = f(uprev, p, t)
        k2 = f(_verner_lincomb(uprev, dt, (k1,), (a21,)), p, t + c1 * dt)
        k3 = f(_verner_lincomb(uprev, dt, (k1, k2), (a31, a32)), p, t + c2 * dt)
        k4 = f(_verner_lincomb(uprev, dt, (k1, k3), (a41, a43)), p, t + c3 * dt)
        k5 = f(_verner_lincomb(uprev, dt, (k1, k3, k4), (a51, a53, a54)), p, t + c4 * dt)
        k6 = f(_verner_lincomb(uprev, dt, (k1, k3, k4, k5), (a61, a63, a64, a65)), p, t + c5 * dt)
        k7 = f(
            _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6), (a71, a73, a74, a75, a76)),
            p, t + c6 * dt
        )
        k8 = f(
            _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6, k7), (a81, a83, a84, a85, a86, a87)),
            p, t + dt
        )
        k9 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8), (a91, a94, a95, a96, a97, a98)),
            p, t + dt
        )
        length(k) < 9 && resize!(k, 9)
        @inbounds begin
            k[1] = k1
            k[2] = k2
            k[3] = k3
            k[4] = k4
            k[5] = k5
            k[6] = k6
            k[7] = k7
            k[8] = k8
            k[9] = k9
        end
    end
    if (allow_calc_end && length(k) < 12) || force_calc_end # Have not added the extra stages yet
        @OnDemandTableauExtract Vern6ExtraStages T T2
        @inbounds k1, k4, k5, k6, k7, k8, k9 = k[1], k[4], k[5], k[6], k[7], k[8], k[9]
        k10 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (a1001, a1004, a1005, a1006, a1007, a1008, a1009)),
            p, t + c10 * dt
        )
        k11 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1101, a1104, a1105, a1106, a1107, a1108, a1109, a1110)),
            p, t + c11 * dt
        )
        k12 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10, k11), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1210, a1211)),
            p, t + c12 * dt
        )
        length(k) < 12 && resize!(k, 12)
        @inbounds begin
            k[10] = k10
            k[11] = k11
            k[12] = k12
        end
    end
    return nothing
end

Base.@noinline @muladd function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::Vern7ConstantCache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    if length(k) < 10 || always_calc_begin
        @OnDemandTableauExtract Vern7Tableau T T2
        k1 = f(uprev, p, t)
        k2 = f(_verner_lincomb(uprev, dt, (k1,), (a021,)), p, t + c2 * dt)
        k3 = f(_verner_lincomb(uprev, dt, (k1, k2), (a031, a032)), p, t + c3 * dt)
        k4 = f(_verner_lincomb(uprev, dt, (k1, k3), (a041, a043)), p, t + c4 * dt)
        k5 = f(_verner_lincomb(uprev, dt, (k1, k3, k4), (a051, a053, a054)), p, t + c5 * dt)
        k6 = f(_verner_lincomb(uprev, dt, (k1, k3, k4, k5), (a061, a063, a064, a065)), p, t + c6 * dt)
        k7 = f(
            _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6), (a071, a073, a074, a075, a076)),
            p, t + c7 * dt
        )
        k8 = f(
            _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6, k7), (a081, a083, a084, a085, a086, a087)),
            p, t + c8 * dt
        )
        k9 = f(
            _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6, k7, k8), (a091, a093, a094, a095, a096, a097, a098)),
            p, t + dt
        )
        k10 = f(
            _verner_lincomb(uprev, dt, (k1, k3, k4, k5, k6, k7), (a101, a103, a104, a105, a106, a107)),
            p, t + dt
        )
        length(k) < 10 && resize!(k, 10)
        @inbounds begin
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
        end
    end
    if (allow_calc_end && length(k) < 16) || force_calc_end # Have not added the extra stages yet
        @OnDemandTableauExtract Vern7ExtraStages T T2
        @inbounds k1, k4, k5, k6, k7, k8, k9 = k[1], k[4], k[5], k[6], k[7], k[8], k[9]
        k11 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (a1101, a1104, a1105, a1106, a1107, a1108, a1109)),
            p, t + c11 * dt
        )
        k12 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1211)),
            p, t + c12 * dt
        )
        k13 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11, k12), (a1301, a1304, a1305, a1306, a1307, a1308, a1309, a1311, a1312)),
            p, t + c13 * dt
        )
        k14 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11, k12, k13), (a1401, a1404, a1405, a1406, a1407, a1408, a1409, a1411, a1412, a1413)),
            p, t + c14 * dt
        )
        k15 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11, k12, k13), (a1501, a1504, a1505, a1506, a1507, a1508, a1509, a1511, a1512, a1513)),
            p, t + c15 * dt
        )
        k16 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k11, k12, k13), (a1601, a1604, a1605, a1606, a1607, a1608, a1609, a1611, a1612, a1613)),
            p, t + c16 * dt
        )
        length(k) < 16 && resize!(k, 16)
        @inbounds begin
            k[11] = k11
            k[12] = k12
            k[13] = k13
            k[14] = k14
            k[15] = k15
            k[16] = k16
        end
    end
    return nothing
end

Base.@noinline @muladd function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::Vern8ConstantCache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    if length(k) < 13 || always_calc_begin
        @OnDemandTableauExtract Vern8Tableau T T2
        k1 = f(uprev, p, t)
        k2 = f(_verner_lincomb(uprev, dt, (k1,), (a0201,)), p, t + c2 * dt)
        k3 = f(_verner_lincomb(uprev, dt, (k1, k2), (a0301, a0302)), p, t + c3 * dt)
        k4 = f(_verner_lincomb(uprev, dt, (k1, k3), (a0401, a0403)), p, t + c4 * dt)
        k5 = f(_verner_lincomb(uprev, dt, (k1, k3, k4), (a0501, a0503, a0504)), p, t + c5 * dt)
        k6 = f(_verner_lincomb(uprev, dt, (k1, k4, k5), (a0601, a0604, a0605)), p, t + c6 * dt)
        k7 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6), (a0701, a0704, a0705, a0706)),
            p, t + c7 * dt
        )
        k8 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7), (a0801, a0804, a0805, a0806, a0807)),
            p, t + c8 * dt
        )
        k9 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8), (a0901, a0904, a0905, a0906, a0907, a0908)),
            p, t + c9 * dt
        )
        k10 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9), (a1001, a1004, a1005, a1006, a1007, a1008, a1009)),
            p, t + c10 * dt
        )
        k11 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1101, a1104, a1105, a1106, a1107, a1108, a1109, a1110)),
            p, t + c11 * dt
        )
        k12 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10, k11), (a1201, a1204, a1205, a1206, a1207, a1208, a1209, a1210, a1211)),
            p, t + dt
        )
        k13 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6, k7, k8, k9, k10), (a1301, a1304, a1305, a1306, a1307, a1308, a1309, a1310)),
            p, t + dt
        )
        length(k) < 13 && resize!(k, 13)
        @inbounds begin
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
            k[13] = k13
        end
    end
    if (allow_calc_end && length(k) < 21) || force_calc_end # Have not added the extra stages yet
        @OnDemandTableauExtract Vern8ExtraStages T T2
        @inbounds k1, k6, k7, k8, k9, k10, k11, k12 = k[1], k[6], k[7], k[8], k[9], k[10], k[11], k[12]
        k14 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12), (a1401, a1406, a1407, a1408, a1409, a1410, a1411, a1412)),
            p, t + c14 * dt
        )
        k15 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14), (a1501, a1506, a1507, a1508, a1509, a1510, a1511, a1512, a1514)),
            p, t + c15 * dt
        )
        k16 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15), (a1601, a1606, a1607, a1608, a1609, a1610, a1611, a1612, a1614, a1615)),
            p, t + c16 * dt
        )
        k17 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16), (a1701, a1706, a1707, a1708, a1709, a1710, a1711, a1712, a1714, a1715, a1716)),
            p, t + c17 * dt
        )
        k18 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16, k17), (a1801, a1806, a1807, a1808, a1809, a1810, a1811, a1812, a1814, a1815, a1816, a1817)),
            p, t + c18 * dt
        )
        k19 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16, k17), (a1901, a1906, a1907, a1908, a1909, a1910, a1911, a1912, a1914, a1915, a1916, a1917)),
            p, t + c19 * dt
        )
        k20 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16, k17), (a2001, a2006, a2007, a2008, a2009, a2010, a2011, a2012, a2014, a2015, a2016, a2017)),
            p, t + c20 * dt
        )
        k21 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k14, k15, k16, k17), (a2101, a2106, a2107, a2108, a2109, a2110, a2111, a2112, a2114, a2115, a2116, a2117)),
            p, t + c21 * dt
        )
        length(k) < 21 && resize!(k, 21)
        @inbounds begin
            k[14] = k14
            k[15] = k15
            k[16] = k16
            k[17] = k17
            k[18] = k18
            k[19] = k19
            k[20] = k20
            k[21] = k21
        end
    end
    return nothing
end

Base.@noinline @muladd function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::Vern9ConstantCache,
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    T = constvalue(recursive_unitless_bottom_eltype(u))
    T2 = constvalue(typeof(one(t)))
    if length(k) < 10 || always_calc_begin
        @OnDemandTableauExtract Vern9Tableau T T2
        k1 = f(uprev, p, t)
        k2 = f(_verner_lincomb(uprev, dt, (k1,), (a0201,)), p, t + c1 * dt)
        k3 = f(_verner_lincomb(uprev, dt, (k1, k2), (a0301, a0302)), p, t + c2 * dt)
        k4 = f(_verner_lincomb(uprev, dt, (k1, k3), (a0401, a0403)), p, t + c3 * dt)
        k5 = f(_verner_lincomb(uprev, dt, (k1, k3, k4), (a0501, a0503, a0504)), p, t + c4 * dt)
        k6 = f(_verner_lincomb(uprev, dt, (k1, k4, k5), (a0601, a0604, a0605)), p, t + c5 * dt)
        k7 = f(
            _verner_lincomb(uprev, dt, (k1, k4, k5, k6), (a0701, a0704, a0705, a0706)),
            p, t + c6 * dt
        )
        k8 = f(_verner_lincomb(uprev, dt, (k1, k6, k7), (a0801, a0806, a0807)), p, t + c7 * dt)
        k9 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8), (a0901, a0906, a0907, a0908)),
            p, t + c8 * dt
        )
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
            p, t + c11 * dt
        )
        k13 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12), (a1301, a1306, a1307, a1308, a1309, a1310, a1311, a1312)),
            p, t + c12 * dt
        )
        k14 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (a1401, a1406, a1407, a1408, a1409, a1410, a1411, a1412, a1413)),
            p, t + c13 * dt
        )
        k15 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13, k14), (a1501, a1506, a1507, a1508, a1509, a1510, a1511, a1512, a1513, a1514)),
            p, t + dt
        )
        k16 = f(
            _verner_lincomb(uprev, dt, (k1, k6, k7, k8, k9, k10, k11, k12, k13), (a1601, a1606, a1607, a1608, a1609, a1610, a1611, a1612, a1613)),
            p, t + dt
        )
        length(k) < 10 && resize!(k, 10)
        @inbounds begin
            k[1] = k1
            k[2] = k8
            k[3] = k9
            k[4] = k10
            k[5] = k11
            k[6] = k12
            k[7] = k13
            k[8] = k14
            k[9] = k15
            k[10] = k16
        end
    end
    if (allow_calc_end && length(k) < 20) || force_calc_end # Have not added the extra stages yet
        @OnDemandTableauExtract Vern9ExtraStages T T2
        @inbounds k1, k8, k9, k10, k11, k12, k13, k14, k15 = k[1], k[2], k[3], k[4], k[5], k[6], k[7], k[8], k[9]
        k17 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15), (a1701, a1708, a1709, a1710, a1711, a1712, a1713, a1714, a1715)),
            p, t + c17 * dt
        )
        k18 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17), (a1801, a1808, a1809, a1810, a1811, a1812, a1813, a1814, a1815, a1817)),
            p, t + c18 * dt
        )
        k19 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18), (a1901, a1908, a1909, a1910, a1911, a1912, a1913, a1914, a1915, a1917, a1918)),
            p, t + c19 * dt
        )
        k20 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19), (a2001, a2008, a2009, a2010, a2011, a2012, a2013, a2014, a2015, a2017, a2018, a2019)),
            p, t + c20 * dt
        )
        k21 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20), (a2101, a2108, a2109, a2110, a2111, a2112, a2113, a2114, a2115, a2117, a2118, a2119, a2120)),
            p, t + c21 * dt
        )
        k22 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2201, a2208, a2209, a2210, a2211, a2212, a2213, a2214, a2215, a2217, a2218, a2219, a2220, a2221)),
            p, t + c22 * dt
        )
        k23 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2301, a2308, a2309, a2310, a2311, a2312, a2313, a2314, a2315, a2317, a2318, a2319, a2320, a2321)),
            p, t + c23 * dt
        )
        k24 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2401, a2408, a2409, a2410, a2411, a2412, a2413, a2414, a2415, a2417, a2418, a2419, a2420, a2421)),
            p, t + c24 * dt
        )
        k25 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2501, a2508, a2509, a2510, a2511, a2512, a2513, a2514, a2515, a2517, a2518, a2519, a2520, a2521)),
            p, t + c25 * dt
        )
        k26 = f(
            _verner_lincomb(uprev, dt, (k1, k8, k9, k10, k11, k12, k13, k14, k15, k17, k18, k19, k20, k21), (a2601, a2608, a2609, a2610, a2611, a2612, a2613, a2614, a2615, a2617, a2618, a2619, a2620, a2621)),
            p, t + c26 * dt
        )
        length(k) < 20 && resize!(k, 20)
        @inbounds begin
            k[11] = k17
            k[12] = k18
            k[13] = k19
            k[14] = k20
            k[15] = k21
            k[16] = k22
            k[17] = k23
            k[18] = k24
            k[19] = k25
            k[20] = k26
        end
    end
    return nothing
end
