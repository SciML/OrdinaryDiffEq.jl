module DelayDiffEqOrdinaryDiffEqSSPRKExt

import DelayDiffEq
using OrdinaryDiffEqSSPRK: KYKSSPRK42
using DiffEqBase: calculate_residuals
using RecursiveArrayTools: copyat_or_push!
using SciMLBase: isinplace

function DelayDiffEq.refresh_history_derivatives!(integrator, ::KYKSSPRK42, always_calc_begin)
    (; f, u, t, p, k, dt, uprev) = integrator
    calc_begin = isempty(k) || always_calc_begin
    if isinplace(integrator.sol.prob)
        slope = similar(u, eltype(eltype(k)))
        if calc_begin
            f(slope, uprev, p, t)
            copyat_or_push!(k, 1, slope)
        end
        f(slope, u, p, t + dt)
        copyat_or_push!(k, 2, slope)
    else
        if calc_begin
            copyat_or_push!(k, 1, f(uprev, p, t))
        end
        copyat_or_push!(k, 2, f(u, p, t + dt))
    end
    return nothing
end

function DelayDiffEq.history_residual(residual, integrator, ::KYKSSPRK42)
    (; dt, opts, t, u, fsallast) = integrator
    history = integrator.integrator

    # Endpoint-only delays can change the Hermite slope without changing the
    # step value. Scale the slope residual to state units for the same tolerance.
    dz = abs(dt) .* (fsallast .- history.k[2])
    atmp = calculate_residuals(dz, history.u, u, opts.abstol, opts.reltol, opts.internalnorm, t)
    return max(residual, opts.internalnorm(atmp, t))
end

# A slope-only update can leave the state residual unchanged. That would add
# a zero column to the Anderson least-squares system built from state residuals.
DelayDiffEq.can_accelerate_history(cache, ::KYKSSPRK42) = cache.dz != cache.dzold

end
