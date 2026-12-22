# `J * f(uprev)` for the drift error estimate when the nonlinear solver keeps no `J`: a
# forward difference along `fprev = f(uprev, p, t)`, which costs one drift evaluation.

function drift_difference_step(integrator, fprev)
    (; uprev, t, opts) = integrator
    fnorm = opts.internalnorm(fprev, t)
    scale = one(fnorm) + opts.internalnorm(uprev, t)
    return iszero(fnorm) ? scale : sqrt(eps(typeof(scale))) * scale / fnorm
end

function drift_jacobian_action(integrator, fprev)
    (; uprev, p, t, f) = integrator
    h = drift_difference_step(integrator, fprev)
    increment_nf!(integrator.stats, 1)
    return (f(uprev + h * fprev, p, t) - fprev) / h
end

function drift_jacobian_action!(Jf, integrator, fprev, scratch)
    (; uprev, p, t, f) = integrator
    h = drift_difference_step(integrator, fprev)
    increment_nf!(integrator.stats, 1)
    @.. Jf = uprev + h * fprev
    f(scratch, Jf, p, t)
    @.. Jf = (scratch - fprev) / h
    return nothing
end
