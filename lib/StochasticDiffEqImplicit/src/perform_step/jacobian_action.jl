# `J * f(uprev)` for the drift error estimate, where `fprev = f(uprev, p, t)`. A supplied
# derivative is used first. `AutoForwardDiff` then needs one directional derivative, and any
# other `autodiff` assembles `J` as the nonlinear solver would, with the options it was given.
#
# These methods step a split drift as `f1 + f2`, but its `jvp` and `jac` are those of `f1`.
# Its `jvp` is therefore not used. Its `jac` is, which leaves `f2` out of the estimate:
# https://github.com/SciML/OrdinaryDiffEq.jl/issues/5465

supplies_action(f) = SciMLBase.has_jvp(f) && !(f isa SplitSDEFunction)

function uses_dual_numbers(f, alg)
    return !SciMLBase.has_jac(f) && ADTypes.dense_ad(alg_autodiff(alg)) isa AutoForwardDiff
end

function drift_jacobian_action(integrator, fprev)
    (; uprev, p, t, f) = integrator
    alg = unwrap_alg(integrator, true)
    supplies_action(f) && return f.jvp(fprev, uprev, p, t)
    uses_dual_numbers(f, alg) && return directional_derivative(u -> f(u, p, t), integrator, fprev)
    J = calc_J(integrator, (; uf = build_uf(alg, f, t, p, Val(false))))
    return _reshape(J * _vec(fprev), axes(fprev))
end

# For a nonlinear solver that stores no `J`.
function drift_jacobian_action!(Jf, integrator, fprev)
    (; uprev, p, t, f) = integrator
    alg = unwrap_alg(integrator, true)
    if supplies_action(f)
        f.jvp(Jf, fprev, uprev, p, t)
    elseif uses_dual_numbers(f, alg)
        # The cache of a split function may not hold dual numbers.
        parts = f isa SplitSDEFunction ? (f.f1, f.f2) : (f,)
        Jf .= directional_derivative(integrator, fprev) do u
            sum(parts) do part
                du = zero(u)
                part(du, u, p, t)
                du
            end
        end
    else
        J = f.jac_prototype === nothing ? false .* _vec(uprev) .* _vec(uprev)' :
            deepcopy(f.jac_prototype)
        calc_J!(J, integrator, jacobian_cache(integrator, alg))
        mul!(_vec(Jf), J, _vec(fprev))
    end
    return nothing
end

function directional_derivative(drift, integrator, fprev)
    (; uprev) = integrator
    increment_nf!(integrator.stats, 1)
    return ForwardDiff.derivative(h -> drift(uprev + h * fprev), zero(real(eltype(uprev))))
end

function jacobian_cache(integrator, alg)
    (; uprev, p, t, f) = integrator
    SciMLBase.has_jac(f) && return (;)
    uf = build_uf(alg, f, t, p, Val(true))
    du1 = zero(uprev)
    jac_config = build_jac_config(alg, f, uf, du1, uprev, copy(uprev), zero(uprev), zero(uprev))
    return (; uf, du1, jac_config)
end
