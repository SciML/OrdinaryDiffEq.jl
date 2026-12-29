# A supplied split derivative is that of f1, whereas a generated JVP
# differentiates the full drift.
function uses_split_f1_derivative(f, J)
    f isa SplitSDEFunction || return false
    if !SciMLBase.isinplace(f) || J isa Union{AbstractMatrix, Number} || J isa typeof(f.jac_prototype)
        return SciMLBase.has_jac(f) || has_Wfact(f)
    end
    return SciMLBase.has_jvp(f)
end

function add_split_f2_action(Jf, integrator, fprev, J)
    uses_split_f1_derivative(integrator.f, J) || return Jf
    (; uprev, p, t, f, dt) = integrator
    return fd_directional(integrator, f.f2, uprev, fprev, p, t, dt, false, Jf)
end

function add_split_f2_action!(Jf, integrator, fprev, J, fu, fp, up)
    uses_split_f1_derivative(integrator.f, J) || return nothing
    (; uprev, p, t, f, dt, stats) = integrator
    fd_directional_add(Jf, stats, f.f2, uprev, fprev, p, t, dt, true, fu, fp, up)
    return nothing
end

function eval_f2!(du, f2, u, p, t)
    fill!(du, zero(eltype(du)))
    f2(du, u, p, t)
    return du
end

function eval_f2(f2, u, p, t, iip::Bool = SciMLBase.isinplace(f2))
    return iip ? eval_f2!(similar(u), f2, u, p, t) : f2(u, p, t)
end

function eval_f2_in(buf, f2::F, u, p, t, iip) where {F}
    return buf === nothing ? eval_f2(f2, u, p, t, iip) : eval_f2!(buf, f2, u, p, t)
end

function probe_f2(buf, f2::F, u, p, t, iip) where {F}
    try
        return eval_f2_in(buf, f2, u, p, t, iip)
    catch err
        err isa Union{DomainError, ArgumentError} || rethrow()
        return err
    end
end

direction_norm(v::Number) = abs(v)
direction_norm(v) = norm(v)

function fd_step(u, nv, dt)
    relstep = sqrt(eps(real(eltype(u))))
    nu = direction_norm(u)
    isfinite(nu) || (nu = zero(nu))
    ε = max(relstep * nu, relstep) / nv
    dtcap = abs(dt)
    return iszero(dtcap) ? ε : min(ε, dtcap)
end

function accumulate_difference(Jv, fp, fu, h, weight, buf)
    if buf === nothing
        return Jv .+ (weight .* (fp .- fu)) ./ h
    end
    @.. Jv += (weight * (fp - fu)) / h
    return Jv
end

keep_all(ui, vi) = !iszero(vi)
function shifted(ui, vi, h, keep)
    return keep(ui, vi) ? ui + h * vi : ui
end

perturb(::Nothing, u::Number, h, v, keep) = shifted(u, v, h, keep)
perturb(::Nothing, u, h, v, keep::F) where {F} = broadcast((ui, vi) -> shifted(ui, vi, h, keep), u, v)
function perturb(up, u, h, v, keep::F) where {F}
    return broadcast!((ui, vi) -> shifted(ui, vi, h, keep), up, u, v)
end

is_underresolved(u::Number, up, v, keep) = keep(u, v) && up == u
function is_underresolved(u, up, v, keep)
    @inbounds for i in eachindex(u, up, v)
        if up[i] == u[i] && keep(u[i], v[i])
            return true
        end
    end
    return false
end

function fd_directional(
        integrator, f2::F, u, v, p, t, dt, iip::Bool = SciMLBase.isinplace(f2), Jv = zero(v)
    ) where {F}
    return fd_directional_add(
        Jv, integrator.stats, f2, u, v, p, t, dt, iip, nothing, nothing, nothing
    )
end

function fd_directional_add(Jv, stats, f2::F, u, v, p, t, dt, iip, buf_fu, fp, up) where {F}
    nv = direction_norm(v)
    iszero(nv) && return Jv
    fu = eval_f2_in(buf_fu, f2, u, p, t, iip)
    OrdinaryDiffEqCore.increment_nf!(stats, 1)

    ε = fd_step(u, nv, dt)
    if !iszero(ε)
        forward = perturb(up, u, ε, v, keep_all)
        if !is_underresolved(u, forward, v, keep_all)
            return probe_group(Jv, stats, f2, u, v, fu, p, t, iip, fp, up, keep_all, ε, forward)
        end
    end
    return fd_unresolved(Jv, stats, f2, u, v, fu, p, t, iip, fp, up, ε)
end

function probe_group(
        Jv, stats, f2::F, u, v, fu, p, t, iip, fp, up, keep::K, ε,
        forward = perturb(up, u, ε, v, keep)
    ) where {F, K}
    first_error = nothing
    for h in (ε, -ε)
        trial = h == ε ? forward : perturb(up, u, h, v, keep)
        is_underresolved(u, trial, v, keep) && continue
        OrdinaryDiffEqCore.increment_nf!(stats, 1)
        result = probe_f2(fp, f2, trial, p, t, iip)
        if result isa Exception
            first_error = something(first_error, result)
        else
            return accumulate_difference(Jv, result, fu, h, true, fp)
        end
    end
    return probe_components(Jv, stats, f2, u, v, fu, p, t, iip, fp, up, keep, first_error)
end

function fd_unresolved(Jv, stats, f2::F, u::Number, v, fu, p, t, iip, fp, up, ε) where {F}
    return probe_components(Jv, stats, f2, u, v, fu, p, t, iip, fp, up, keep_all, nothing)
end

component_scale(ui, vi) = abs(vi) / max(abs(ui), oneunit(ui))

function fd_unresolved(Jv, stats, f2::F, u, v, fu, p, t, iip, fp, up, ε) where {F}
    resolved = (ui, vi) -> !iszero(vi) && shifted(ui, vi, ε, keep_all) != ui
    if any(i -> resolved(u[i], v[i]), eachindex(u, v))
        Jv = probe_group(Jv, stats, f2, u, v, fu, p, t, iip, fp, up, resolved, ε)
    end

    relstep = sqrt(eps(real(eltype(u))))
    ceiling = nothing
    # One perturbation serves components whose relative drift scales differ by at most two.
    while true
        largest = nothing
        @inbounds for i in eachindex(u, v)
            ui, vi = u[i], v[i]
            (iszero(vi) || resolved(ui, vi)) && continue
            scale = component_scale(ui, vi)
            (ceiling === nothing || scale < ceiling) || continue
            largest = largest === nothing ? scale : max(largest, scale)
        end
        largest === nothing && return Jv

        floor = largest / 2
        keep = let upper = largest
            (ui, vi) -> !iszero(vi) && !resolved(ui, vi) && floor <= component_scale(ui, vi) <= upper
        end
        h = relstep / largest
        if isfinite(h) && !iszero(h)
            Jv = probe_group(Jv, stats, f2, u, v, fu, p, t, iip, fp, up, keep, h)
        else
            Jv = probe_components(Jv, stats, f2, u, v, fu, p, t, iip, fp, up, keep, nothing)
        end
        iszero(floor) && return Jv
        ceiling = floor
    end
    return
end

component_state(::Nothing, u::Number, i, ui) = ui
component_state(::Nothing, u::SArray, i, ui) = StaticArrays.setindex(u, ui, i)
function component_state(::Nothing, u, i, ui)
    up = copy(u)
    up[i] = ui
    return up
end
function component_state(up, u, i, ui)
    copyto!(up, u)
    up[i] = ui
    return up
end

function probe_components(Jv, stats, f2::F, u, v, fu, p, t, iip, fp, up, keep, first_error) where {F}
    relstep = sqrt(eps(real(eltype(u))))
    @inbounds for i in eachindex(u)
        ui, vi = u[i], v[i]
        keep(ui, vi) || continue
        h = relstep * abs(ui)
        h_default = relstep * max(abs(ui), oneunit(ui))
        component_error = nothing
        for step in (h_default, -h_default, h, -h)
            target = ui + step
            actual = target - ui
            iszero(actual) && continue
            trial = component_state(up, u, i, target)
            OrdinaryDiffEqCore.increment_nf!(stats, 1)
            result = probe_f2(fp, f2, trial, p, t, iip)
            if result isa Exception
                component_error = something(component_error, result)
            else
                Jv = accumulate_difference(Jv, result, fu, actual, vi, fp)
                component_error = nothing
                break
            end
        end
        component_error === nothing || throw(something(first_error, component_error))
    end
    return Jv
end
