function _ode_addsteps!(
        k, t, uprev, u, dt, f, p,
        cache::Union{
            SSPRK22ConstantCache, SSPRK33ConstantCache,
            SSPRK43ConstantCache, SSPRK432ConstantCache,
        },
        always_calc_begin = false, allow_calc_end = true,
        force_calc_end = false, t_end = t + dt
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
        allow_calc_end = true, force_calc_end = false, t_end = t + dt
    )
    if length(k) < 1 || always_calc_begin
        f(cache.k, uprev, p, t)
        copyat_or_push!(k, 1, cache.k)
    end
    return nothing
end

function _ode_addsteps!(
        k, t, uprev, u, dt, f, p,
        cache::Union{SSPRKConstantCache, SSPRKMutableCache, KYK2014DGSSPRK_3S2_ConstantCache, KYK2014DGSSPRK_3S2_Cache},
        always_calc_begin, allow_calc_end, force_calc_end, t_end
    )
    return OrdinaryDiffEqCore._hermite_addsteps!(
        k, t, t_end, uprev, u, f, p, cache, always_calc_begin
    )
end
