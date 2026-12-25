# `jac` and `jvp` of a `SplitSDEFunction` are those of `f1`, while these methods step
# `f1 + f2`. When the estimator used that supplied derivative, add `Df2 * f(uprev)`.
function uses_split_f1_derivative(f, J)
    f isa SplitSDEFunction || return false
    (SciMLBase.has_jac(f) || has_Wfact(f)) && return true
    return SciMLBase.has_jvp(f) && !(J isa AbstractMatrix)
end

function add_split_f2_action(Jf, integrator, fprev, J)
    uses_split_f1_derivative(integrator.f, J) || return Jf
    return Jf .+ f2_drift_action(integrator, fprev)
end

function add_split_f2_action!(Jf, integrator, fprev, J, scratch)
    uses_split_f1_derivative(integrator.f, J) || return nothing
    f2_drift_action!(scratch, integrator, fprev)
    @.. Jf += scratch
    return nothing
end

function f2_drift_action(integrator, fprev)
    (; uprev, p, t, f, dt) = integrator
    return fd_directional(integrator, f.f2, uprev, fprev, p, t, dt)
end

function f2_drift_action!(Jf, integrator, fprev)
    Jf .= f2_drift_action(integrator, fprev)
    return nothing
end

function eval_f2(f2, u, p, t)
    if SciMLBase.isinplace(f2)
        du = similar(u)
        f2(du, u, p, t)
        return du
    end
    return f2(u, p, t)
end

function fd_directional(integrator, f2, u, v, p, t, dt)
    fu = eval_f2(f2, u, p, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    nv = direction_norm(v)
    iszero(nv) && return zero(fu)

    ε = fd_step(u, v, dt)
    up = perturb(u, ε, v)
    if !iszero(ε) && up != u && !any_underresolved(u, up, v)
        fp = safe_eval_f2(f2, up, p, t)
        if fp !== nothing
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            return (fp .- fu) ./ ε
        end
    end

    # One shared step lost a moving component or left the domain. Difference the
    # remaining directions on their own scale and add the products.
    return fd_directional_split(integrator, f2, u, v, fu, p, t)
end

direction_norm(v::Number) = abs(v)
direction_norm(v) = norm(v)

function fd_step(u, v, dt)
    T = real(eltype(u))
    relstep = sqrt(eps(T))
    nu = direction_norm(u)
    nv = direction_norm(v)
    isfinite(nu) || (nu = zero(nu))
    ε = max(relstep * nu, relstep) / nv
    dtcap = abs(dt)
    if !iszero(dtcap)
        ε = min(ε, dtcap)
    end
    return ε
end

perturb(u::Number, ε, v) = u + ε * v
perturb(u, ε, v) = u .+ ε .* v

any_underresolved(u::Number, up, v) = !iszero(v) && up == u
function any_underresolved(u, up, v)
    @inbounds for i in eachindex(u, up, v)
        if !iszero(v[i]) && up[i] == u[i]
            return true
        end
    end
    return false
end

function safe_eval_f2(f2, u, p, t)
    try
        return eval_f2(f2, u, p, t)
    catch err
        err isa DomainError || rethrow()
        return nothing
    end
end

function fd_directional_split(integrator, f2, u, v, fu, p, t)
    if u isa Number
        return fd_component_sum(integrator, f2, u, v, fu, p, t, nothing)
    end
    Jv = zero(fu)
    resolved = copy(v)
    lost = falses(length(v))
    ε = fd_step(u, v, zero(t))
    up = perturb(u, ε, v)
    @inbounds for i in eachindex(v)
        if !iszero(v[i]) && up[i] == u[i]
            lost[i] = true
            resolved[i] = zero(v[i])
        end
    end
    if direction_norm(resolved) > 0
        Jv .+= fd_directional_once(integrator, f2, u, resolved, fu, p, t)
    end
    if any(lost)
        Jv .+= fd_component_sum(integrator, f2, u, v, fu, p, t, lost)
    end
    return Jv
end

function fd_directional_once(integrator, f2, u, v, fu, p, t)
    ε = fd_step(u, v, zero(integrator.dt))
    up = perturb(u, ε, v)
    fp = eval_f2(f2, up, p, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    return (fp .- fu) ./ ε
end

function fd_component_sum(integrator, f2, u, v, fu, p, t, lost)
    T = real(eltype(u))
    relstep = sqrt(eps(T))
    if u isa Number
        h = relstep * max(abs(u), one(T))
        up = u + h
        actual = up - u
        iszero(actual) && return zero(fu)
        fp = eval_f2(f2, up, p, t)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
        return v * (fp - fu) / actual
    end
    Jv = zero(fu)
    up = copy(u)
    @inbounds for i in eachindex(u)
        (lost === nothing || lost[i]) || continue
        iszero(v[i]) && continue
        h = relstep * max(abs(u[i]), one(T))
        up[i] = u[i] + h
        actual = up[i] - u[i]
        if !iszero(actual)
            fp = eval_f2(f2, up, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            Jv .+= v[i] .* (fp .- fu) ./ actual
        end
        up[i] = u[i]
    end
    return Jv
end
