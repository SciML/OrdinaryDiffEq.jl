# `J * f(uprev)` for the drift error estimate, where `fprev = f(uprev, p, t)` and `J` is the
# Jacobian of the whole drift at `uprev`. A supplied Jacobian action or Jacobian is used
# first, and otherwise the drift is differentiated with the algorithm's `autodiff`.

# These methods step a split drift as `f1 + f2`, but its `jvp` and `jac` are those of `f1`.
covers_drift(f) = !(f isa SplitSDEFunction)

# The Jacobian the nonlinear solver stores, unless it leaves out part of the drift.
function stored_drift_jacobian(f, nlsolver)
    return covers_drift(f) || !SciMLBase.has_jac(f) ? current_jacobian(nlsolver) : nothing
end

function drift_jacobian_action(integrator, fprev)
    (; uprev, p, t, f) = integrator
    covers_drift(f) && SciMLBase.has_jvp(f) && return f.jvp(fprev, uprev, p, t)
    integrator.stats.njacs += 1
    J = if covers_drift(f) && SciMLBase.has_jac(f)
        f.jac(uprev, p, t)
    else
        jacobian(UDerivativeWrapper(f, t, p), uprev, integrator)
    end
    return _reshape(J * _vec(fprev), axes(fprev))
end

function drift_jacobian_action!(Jf, integrator, fprev, scratch)
    (; uprev, p, t, f) = integrator
    if covers_drift(f) && SciMLBase.has_jvp(f)
        f.jvp(Jf, fprev, uprev, p, t)
    elseif covers_drift(f) && SciMLBase.has_jac(f)
        J = f.jac_prototype === nothing ? false .* _vec(uprev) .* _vec(uprev)' :
            deepcopy(f.jac_prototype)
        f.jac(J, uprev, p, t)
        integrator.stats.njacs += 1
        mul!(_vec(Jf), J, _vec(fprev))
    else
        alg = unwrap_alg(integrator, true)
        J = JVPCache(whole_drift(f), scratch, uprev, p, t; autodiff = alg_autodiff(alg))
        mul!(Jf, J, fprev)
        drain_jvp_count!(integrator, alg, J)
    end
    return nothing
end

whole_drift(f) = f
# Drops the `jvp` of `f1`, and gives `f2` a buffer that can hold dual numbers.
function whole_drift(f::SplitSDEFunction)
    function drift(du, u, p, t)
        f.f1(du, u, p, t)
        du2 = zero(du)
        f.f2(du2, u, p, t)
        @.. du += du2
        return nothing
    end
    return SDEFunction{true}(drift, f.g)
end
