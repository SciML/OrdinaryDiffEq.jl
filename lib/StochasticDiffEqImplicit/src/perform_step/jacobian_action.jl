# `J * f(uprev)` for the drift error estimate, where `fprev = f(uprev, p, t)` and `J` is the
# Jacobian of the whole drift at `uprev`. Only products are formed, never a matrix that was
# not supplied.
#
# These methods step a split drift as `f1 + f2`, but its `jvp` and `jac` are those of `f1`.
# With one of them, `f2` adds a forward difference. The drift need not accept dual numbers
# then, which can be the reason the derivative was supplied.

function drift_jacobian_action(integrator, fprev)
    (; uprev, p, t, f) = integrator
    if SciMLBase.has_jvp(f)
        Jf = f.jvp(fprev, uprev, p, t)
    elseif SciMLBase.has_jac(f)
        integrator.stats.njacs += 1
        Jf = _reshape(f.jac(uprev, p, t) * _vec(fprev), axes(fprev))
    else
        return directional_derivative(integrator, fprev)
    end
    return f isa SplitSDEFunction ? Jf + f2_action(integrator, fprev) : Jf
end

# For a nonlinear solver that stores no `J`.
function drift_jacobian_action!(Jf, integrator, fprev)
    (; uprev, p, t, f) = integrator
    if SciMLBase.has_jvp(f)
        f.jvp(Jf, fprev, uprev, p, t)
    elseif SciMLBase.has_jac(f)
        J = f.jac_prototype === nothing ? false .* _vec(uprev) .* _vec(uprev)' :
            deepcopy(f.jac_prototype)
        f.jac(J, uprev, p, t)
        integrator.stats.njacs += 1
        mul!(_vec(Jf), J, _vec(fprev))
    else
        Jf .= directional_derivative(integrator, fprev)
        return nothing
    end
    f isa SplitSDEFunction && (Jf .+= f2_action(integrator, fprev))
    return nothing
end

# Whether the `J` that the nonlinear solver stores comes from the derivative of `f1` alone.
function omits_f2(f, J)
    f isa SplitSDEFunction || return false
    return SciMLBase.has_jac(f) || (SciMLBase.has_jvp(f) && !(J isa AbstractMatrix))
end

function directional_derivative(integrator, fprev)
    (; uprev, f) = integrator
    if ADTypes.dense_ad(alg_autodiff(unwrap_alg(integrator, true))) isa AutoForwardDiff
        increment_nf!(integrator.stats, 1)
        # A split function called in place writes to a cache that may not hold dual numbers.
        drift(u) = SciMLBase.isinplace(f) && f isa SplitSDEFunction ?
            evaluate(f.f1, integrator, u) + evaluate(f.f2, integrator, u) :
            evaluate(f, integrator, u)
        return ForwardDiff.derivative(h -> drift(uprev + h * fprev), zero(real(eltype(uprev))))
    end
    return forward_difference(f, integrator, fprev, fprev)
end

function f2_action(integrator, fprev)
    (; f2) = integrator.f
    increment_nf!(integrator.stats, 1)
    return forward_difference(f2, integrator, fprev, evaluate(f2, integrator, integrator.uprev))
end

function evaluate(f, integrator, u)
    (; p, t) = integrator
    SciMLBase.isinplace(integrator.sol.prob) || return f(u, p, t)
    du = zero(u)
    f(du, u, p, t)
    return du
end

# The step moves no component by more than `sqrt(eps)` of its own size, or of the distance it
# covers in `dt` if it is at zero. So a large or slow component cannot hide a small or fast
# one, and a positive state stays positive. The lower bound keeps roundoff out of the
# difference when a component passes through zero.
function forward_difference(f, integrator, v, f0)
    (; uprev, dt) = integrator
    T = real(eltype(uprev))
    τmax = T(abs(dt))
    τ = mapreduce(min, uprev, v; init = T(Inf)) do u, du
        iszero(du) ? T(Inf) : iszero(u) ? τmax : abs(u / du)
    end
    h = sqrt(eps(T)) * (isinf(τ) ? τmax : max(τ, T(eps(T)^(1 // 4)) * τmax))
    increment_nf!(integrator.stats, 1)
    return (evaluate(f, integrator, uprev + h * v) - f0) / h
end
