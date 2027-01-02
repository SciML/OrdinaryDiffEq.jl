# The `jac` and `jvp` of a `SplitSDEFunction` belong to `f1` alone, but the implicit
# methods step `f1 + f2`, so the drift error estimate needs the `f2` term added.
function lacks_f2_derivative(f, J)
    f isa SplitSDEFunction || return false
    if SciMLBase.isinplace(f) && J isa AbstractSciMLOperator && !(J isa typeof(f.jac_prototype))
        # A generated matrix-free operator differentiates the full drift unless given a JVP.
        return SciMLBase.has_jvp(f)
    end
    return SciMLBase.has_jac(f)
end

# dt^2 / 2 * J2 * fprev, differenced over an Euler step so `f2` needs no dual numbers
f2_drift_error(f, fprev, uprev, p, t, dt) =
    dt * (f.f2(uprev + dt * fprev, p, t) - f.f2(uprev, p, t)) / 2

function add_f2_drift_error!(Ed, f, fprev, uprev, p, t, dt, utmp, dutmp)
    @.. utmp = uprev + dt * fprev
    fill!(dutmp, zero(eltype(dutmp)))
    f.f2(dutmp, utmp, p, t)
    @.. Ed += dt * dutmp / 2
    fill!(dutmp, zero(eltype(dutmp)))
    f.f2(dutmp, uprev, p, t)
    @.. Ed -= dt * dutmp / 2
    return nothing
end
