# `J * f(uprev)` for the drift error estimate, where `fprev = f(uprev, p, t)`. A supplied
# Jacobian action or Jacobian comes first, then the Jacobian calculation the nonlinear solver
# is configured with, and last a forward difference, which costs one drift evaluation.

# The step along `fprev` moves no component by more than `sqrt(eps)` of its own size, so an
# unrelated large component cannot hide a small one and a positive state stays positive. A
# component at zero has no size and sets no limit. The lower bound, relative to `dt`, keeps
# roundoff out of the difference when a component passes through zero.
function drift_difference_step(integrator, fprev)
    (; uprev, dt) = integrator
    T = real(eltype(uprev))
    τ = mapreduce(min, uprev, fprev; init = T(Inf)) do u, du
        iszero(u) || iszero(du) ? T(Inf) : abs(u / du)
    end
    h = T(abs(dt))
    isinf(τ) || (h = max(τ, T(eps(T)^(1 // 4)) * h))
    return sqrt(eps(T)) * h
end

function drift_jacobian_action(integrator, nlsolver, fprev)
    (; uprev, p, t, f) = integrator
    (; cache) = nlsolver
    SciMLBase.has_jvp(f) && return f.jvp(fprev, uprev, p, t)
    if SciMLBase.has_jac(f) || (hasproperty(cache, :uf) && cache.uf !== nothing)
        return _reshape(calc_J(integrator, cache) * _vec(fprev), axes(fprev))
    end
    h = drift_difference_step(integrator, fprev)
    increment_nf!(integrator.stats, 1)
    return (f(uprev + h * fprev, p, t) - fprev) / h
end

# For a nonlinear solver that stores no `J`.
function drift_jacobian_action!(Jf, integrator, nlsolver, fprev, scratch)
    (; uprev, p, t, f) = integrator
    if SciMLBase.has_jvp(f)
        f.jvp(Jf, fprev, uprev, p, t)
    elseif SciMLBase.has_jac(f)
        J = f.jac_prototype === nothing ? false .* _vec(uprev) .* _vec(uprev)' :
            deepcopy(f.jac_prototype)
        calc_J!(J, integrator, nlsolver.cache)
        mul!(_vec(Jf), J, _vec(fprev))
    else
        h = drift_difference_step(integrator, fprev)
        increment_nf!(integrator.stats, 1)
        @.. Jf = uprev + h * fprev
        f(scratch, Jf, p, t)
        @.. Jf = (scratch - fprev) / h
    end
    return nothing
end
