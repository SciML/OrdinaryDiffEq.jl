# `jac` and `jvp` of a `SplitSDEFunction` are those of `f1`, while these methods step
# `f1 + f2`. When the estimator used that supplied derivative, add `Df2 * f(uprev)`.
function uses_split_f1_derivative(f, J)
    f isa SplitSDEFunction || return false
    if J isa Union{AbstractMatrix, Number}
        return SciMLBase.has_jac(f) || has_Wfact(f)
    end
    return SciMLBase.has_jvp(f)
end

function add_split_f2_action(Jf, integrator, fprev, J)
    uses_split_f1_derivative(integrator.f, J) || return Jf
    return Jf .+ f2_drift_action(integrator, fprev)
end

function add_split_f2_action!(Jf, integrator, fprev, J, buf_fu, buf_fp, buf_up)
    uses_split_f1_derivative(integrator.f, J) || return nothing
    (; uprev, p, t, f, dt) = integrator
    fp = typeof(buf_fp) === typeof(buf_fu) ? buf_fp : similar(buf_fu)
    fd_directional!(Jf, integrator, f.f2, uprev, fprev, p, t, dt, buf_fu, fp, buf_up)
    return nothing
end

function f2_drift_action(integrator, fprev)
    (; uprev, p, t, f, dt) = integrator
    return fd_directional(integrator, f.f2, uprev, fprev, p, t, dt, SciMLBase.isinplace(f))
end

function eval_f2!(du, f2, u, p, t)
    fill!(du, zero(eltype(du)))
    f2(du, u, p, t)
    return du
end

function safe_eval_f2!(du, f2, u, p, t)
    try
        eval_f2!(du, f2, u, p, t)
        return true
    catch err
        err isa DomainError || rethrow()
        return false
    end
end

function eval_f2(f2, u, p, t, iip::Bool = SciMLBase.isinplace(f2))
    if iip
        du = similar(u)
        return eval_f2!(du, f2, u, p, t)
    end
    return f2(u, p, t)
end

function safe_eval_f2(f2, u, p, t, iip::Bool = SciMLBase.isinplace(f2))
    try
        return eval_f2(f2, u, p, t, iip)
    catch err
        err isa DomainError || rethrow()
        return nothing
    end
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

_is_underresolved(ui, upi, vi) = !iszero(vi) && upi == ui

any_underresolved(u::Number, up, v) = _is_underresolved(u, up, v)
function any_underresolved(u, up, v)
    @inbounds for i in eachindex(u, up, v)
        if _is_underresolved(u[i], up[i], v[i])
            return true
        end
    end
    return false
end

function _component_step_candidates(ui, relstep, T)
    h1 = relstep * max(abs(ui), oneunit(T))
    h2 = (!iszero(ui) && abs(ui) < oneunit(T)) ? relstep * abs(ui) : zero(h1)
    return (h1, -h1, h2, -h2)
end

function fd_directional(integrator, f2, u, v, p, t, dt, iip::Bool = SciMLBase.isinplace(f2))
    nv = direction_norm(v)
    iszero(nv) && return zero(v)

    fu = eval_f2(f2, u, p, t, iip)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    ε = fd_step(u, v, dt)
    if !iszero(ε)
        up = perturb(u, ε, v)
        if up != u && !any_underresolved(u, up, v)
            fp = safe_eval_f2(f2, up, p, t, iip)
            if fp !== nothing
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                return (fp .- fu) ./ ε
            end
            up_back = perturb(u, -ε, v)
            if up_back != u && !any_underresolved(u, up_back, v)
                fp_back = safe_eval_f2(f2, up_back, p, t, iip)
                if fp_back !== nothing
                    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                    return (fu .- fp_back) ./ ε
                end
            end
            return fd_component_sum(integrator, f2, u, v, fu, p, t, nothing, iip)
        end
    end

    return fd_directional_split(integrator, f2, u, v, fu, p, t, dt, iip)
end

function fd_directional_split(
        integrator, f2, u, v, fu, p, t, dt, iip::Bool = SciMLBase.isinplace(f2)
    )
    if u isa Number
        return fd_component_sum(integrator, f2, u, v, fu, p, t, nothing, iip)
    end
    ε = fd_step(u, v, dt)
    if iszero(ε)
        return fd_component_sum(integrator, f2, u, v, fu, p, t, nothing, iip)
    end
    up = perturb(u, ε, v)
    lost = _is_underresolved.(u, up, v)
    resolved = ifelse.(lost, zero.(v), v)
    Jv = zero(fu)
    if direction_norm(resolved) > 0
        Jv = Jv .+ fd_directional_once(integrator, f2, u, resolved, fu, p, t, dt, iip)
    end
    if any(lost)
        Jv = Jv .+ fd_component_sum(integrator, f2, u, v, fu, p, t, lost, iip)
    end
    return Jv
end

function fd_directional_once(
        integrator, f2, u, v, fu, p, t, dt, iip::Bool = SciMLBase.isinplace(f2)
    )
    ε = fd_step(u, v, dt)
    if !iszero(ε)
        up = perturb(u, ε, v)
        if up != u && !any_underresolved(u, up, v)
            fp = safe_eval_f2(f2, up, p, t, iip)
            if fp !== nothing
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                return (fp .- fu) ./ ε
            end
        end
        up_back = perturb(u, -ε, v)
        if up_back != u && !any_underresolved(u, up_back, v)
            fp_back = safe_eval_f2(f2, up_back, p, t, iip)
            if fp_back !== nothing
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                return (fu .- fp_back) ./ ε
            end
        end
    end
    return fd_component_sum(integrator, f2, u, v, fu, p, t, nothing, iip)
end

function fd_component_sum(
        integrator, f2, u, v, fu, p, t, lost, iip::Bool = SciMLBase.isinplace(f2)
    )
    T = real(eltype(u))
    relstep = sqrt(eps(T))
    if u isa Number
        for h in _component_step_candidates(u, relstep, T)
            iszero(h) && continue
            up = u + h
            actual = up - u
            iszero(actual) && continue
            fp = safe_eval_f2(f2, up, p, t, iip)
            if fp !== nothing
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                return v * (fp - fu) / actual
            end
        end
        return zero(fu)
    end
    Jv = zero(fu)
    if u isa SArray
        @inbounds for i in eachindex(u)
            (lost === nothing || lost[i]) || continue
            vi = v[i]
            iszero(vi) && continue
            ui = u[i]
            for h in _component_step_candidates(ui, relstep, T)
                iszero(h) && continue
                upi = ui + h
                actual = upi - ui
                iszero(actual) && continue
                up = StaticArrays.setindex(u, upi, i)
                fp = safe_eval_f2(f2, up, p, t, iip)
                if fp !== nothing
                    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                    Jv = Jv .+ vi .* (fp .- fu) ./ actual
                    break
                end
            end
        end
        return Jv
    end
    up = copy(u)
    @inbounds for i in eachindex(u)
        (lost === nothing || lost[i]) || continue
        vi = v[i]
        iszero(vi) && continue
        ui = u[i]
        for h in _component_step_candidates(ui, relstep, T)
            iszero(h) && continue
            upi = ui + h
            actual = upi - ui
            iszero(actual) && continue
            up[i] = upi
            fp = safe_eval_f2(f2, up, p, t, iip)
            if fp !== nothing
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                Jv = Jv .+ vi .* (fp .- fu) ./ actual
                break
            end
        end
        up[i] = ui
    end
    return Jv
end

function fd_directional!(Jf, integrator, f2, u, v, p, t, dt, fu, fp, up)
    nv = direction_norm(v)
    iszero(nv) && return nothing

    eval_f2!(fu, f2, u, p, t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    ε = fd_step(u, v, dt)
    if !iszero(ε)
        @.. up = u + ε * v
        if up != u && !any_underresolved(u, up, v)
            if safe_eval_f2!(fp, f2, up, p, t)
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                @.. Jf += (fp - fu) / ε
                return nothing
            end
            @.. up = u - ε * v
            if up != u && !any_underresolved(u, up, v) && safe_eval_f2!(fp, f2, up, p, t)
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                @.. Jf += (fu - fp) / ε
                return nothing
            end
            fd_component_sum!(Jf, integrator, f2, u, v, fu, fp, up, p, t, nothing)
            return nothing
        end
    end

    fd_directional_split!(Jf, integrator, f2, u, v, fu, fp, up, p, t, dt)
    return nothing
end

function fd_directional_split!(Jf, integrator, f2, u, v, fu, fp, up, p, t, dt)
    ε = fd_step(u, v, dt)
    if iszero(ε)
        fd_component_sum!(Jf, integrator, f2, u, v, fu, fp, up, p, t, nothing)
        return nothing
    end
    @.. up = u + ε * v
    lost = _is_underresolved.(u, up, v)
    resolved = ifelse.(lost, zero.(v), v)
    if direction_norm(resolved) > 0
        fd_directional_once!(Jf, integrator, f2, u, resolved, fu, fp, up, p, t, dt)
    end
    if any(lost)
        fd_component_sum!(Jf, integrator, f2, u, v, fu, fp, up, p, t, lost)
    end
    return nothing
end

function fd_directional_once!(Jf, integrator, f2, u, v, fu, fp, up, p, t, dt)
    ε = fd_step(u, v, dt)
    if !iszero(ε)
        @.. up = u + ε * v
        if up != u && !any_underresolved(u, up, v) && safe_eval_f2!(fp, f2, up, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            @.. Jf += (fp - fu) / ε
            return nothing
        end
        @.. up = u - ε * v
        if up != u && !any_underresolved(u, up, v) && safe_eval_f2!(fp, f2, up, p, t)
            OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
            @.. Jf += (fu - fp) / ε
            return nothing
        end
    end
    fd_component_sum!(Jf, integrator, f2, u, v, fu, fp, up, p, t, nothing)
    return nothing
end

function fd_component_sum!(Jf, integrator, f2, u, v, fu, fp, up, p, t, lost)
    T = real(eltype(u))
    relstep = sqrt(eps(T))
    copyto!(up, u)
    @inbounds for i in eachindex(u)
        (lost === nothing || lost[i]) || continue
        vi = v[i]
        iszero(vi) && continue
        ui = u[i]
        for h in _component_step_candidates(ui, relstep, T)
            iszero(h) && continue
            upi = ui + h
            actual = upi - ui
            iszero(actual) && continue
            up[i] = upi
            if safe_eval_f2!(fp, f2, up, p, t)
                OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
                @.. Jf += vi * (fp - fu) / actual
                break
            end
        end
        up[i] = ui
    end
    return nothing
end
