function _ode_addsteps!(
        k, t, uprev, u, dt, f, p,
        cache::Union{
            SSPRK22ConstantCache, SSPRK33ConstantCache,
            SSPRK43ConstantCache, SSPRK432ConstantCache,
        },
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false
    )
    if length(k) < 1 || always_calc_begin
        copyat_or_push!(k, 1, f(uprev, p, t))
    end
    return nothing
end

function _ode_addsteps!(
        k, t, uprev, u, dt, f, p,
        cache::Union{
            SSPRK22Cache, SSPRK33Cache, SSPRK43Cache,
            SSPRK432Cache,
        }, always_calc_begin = false,
        allow_calc_end = true, force_calc_end = false
    )
    if length(k) < 1 || always_calc_begin
        f(cache.k, uprev, p, t)
        copyat_or_push!(k, 1, cache.k)
    end
    return nothing
end

function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::KYKSSPRK42ConstantCache,
        always_calc_begin = false, allow_calc_end = true, force_calc_end = false
    )
    if isempty(k) || always_calc_begin
        copyat_or_push!(k, 1, f(uprev, p, t))
    end
    if force_calc_end || (allow_calc_end && (length(k) < 2 || always_calc_begin))
        copyat_or_push!(k, 2, f(u, p, t + dt))
    end
    return nothing
end

function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::KYKSSPRK42Cache,
        always_calc_begin = false, allow_calc_end = true, force_calc_end = false
    )
    calc_begin = isempty(k) || always_calc_begin
    calc_end = force_calc_end || (allow_calc_end && (length(k) < 2 || always_calc_begin))
    (calc_begin || calc_end) || return nothing

    rtmp = similar(u, eltype(eltype(k)))
    if calc_begin
        f(rtmp, uprev, p, t)
        copyat_or_push!(k, 1, rtmp)
    end
    if calc_end
        f(rtmp, u, p, t + dt)
        copyat_or_push!(k, 2, rtmp)
    end
    return nothing
end
