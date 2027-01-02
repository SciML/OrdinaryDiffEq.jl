# Experimental automatic FBDF switching policy. The configuration is immutable;
# mutable state lives in each integrator's AutoSwitchCache, not in the module.
struct NativeFallbackPolicy end

Base.@kwdef mutable struct EntryPersistence
    anchor_accept::Int = -1
    anchor_reject::Int = 0
    previous_accept::Int = 0
    previous_reject::Int = 0
    rejection_streak::Int = 0
    calls::Int = 0
    wait::Int = 16
    status::Symbol = :inactive
end

struct SwitchWorkSnapshot
    t::Float64
    accepted::Int
    rejected::Int
    rhs::Int
    jacobians::Int
    solves::Int
end
SwitchWorkSnapshot() = SwitchWorkSnapshot(0.0, 0, 0, 0, 0, 0)
function switch_snapshot(integrator)
    stats = integrator.stats
    return SwitchWorkSnapshot(
        Float64(integrator.t), stats.naccept, stats.nreject, stats.nf, stats.njacs, stats.nsolve
    )
end

Base.@kwdef mutable struct FBDFWorkProbe
    active::Bool = false
    mature_ready::Bool = false
    explicit_anchor::SwitchWorkSnapshot = SwitchWorkSnapshot()
    entry::SwitchWorkSnapshot = SwitchWorkSnapshot()
    mature::SwitchWorkSnapshot = SwitchWorkSnapshot()
    mature_wbuilds::Int = 0
    calls::Int = 0
    cooldown_until::Int = 0
    explicit_accepted::Int = 0
    explicit_rhs::Int = 0
    explicit_progress::Float64 = 0.0
    return_step::Float64 = NaN
end

Base.@kwdef mutable struct FBDFRecovery
    pending::Bool = false
    entry_accept::Int = 0
    previous_accept::Int = 0
    previous_reject::Int = 0
    calls::Int = 0
    clean_steps::Int = 0
    attempted::Bool = false
    refreshed::Bool = false
    # Extra Jacobian work is deliberately separate from solver-cache stats.
    evaluations::Int = 0
end

Base.@kwdef mutable struct NativeFallbackState
    guard::EntryPersistence = EntryPersistence()
    probe::FBDFWorkProbe = FBDFWorkProbe()
    recovery::FBDFRecovery = FBDFRecovery()
    entry_accept::Int = 0
    last_exit_accept::Int = -1
    last_exit_refreshed::Bool = false
    bad_cycles::Int = 0
    native::Bool = false
    fallback_accept::Int = -1
end

autoswitch_policy_cache(::NativeFallbackPolicy) = NativeFallbackState()

function reinit_autoswitch_policy!(state::NativeFallbackState)
    fresh = NativeFallbackState()
    for field in fieldnames(NativeFallbackState)
        setfield!(state, field, getfield(fresh, field))
    end
    return nothing
end

is_fbdf_choice(index) = index == Int(DefaultSolverChoice.FBDF) ||
    index == Int(DefaultSolverChoice.KrylovFBDF)
is_safety_release(reason) = reason in (
    :release_nonfinite, :release_dtmin, :release_iterbudget,
    :release_reject_streak, :release_reject_budget, :release_calls,
)

function native_fallback_supported(AS, integrator)
    # The frozen experiments used real, Float64 vector ODEs and scalar
    # tolerances. Do not run the heuristic on unvalidated GPU, AD, exotic
    # array/time, DDE, mass-matrix, or stiff-first configurations.
    return !AS.stiffalgfirst && integrator.f isa SciMLBase.ODEFunction &&
        integrator.u isa Vector{Float64} && length(integrator.u) > SMALLSIZE &&
        integrator.t isa Float64 && integrator.dt isa Float64 &&
        integrator.eigen_est isa Float64 && integrator.opts.reltol isa Float64 &&
        _is_identity_massmatrix(integrator.f.mass_matrix)
end

function persistence_blocks!(state, AS, integrator)
    g = state.guard
    na, nr = integrator.stats.naccept, integrator.stats.nreject
    if AS.is_stiffalg
        g.anchor_accept = -1
        g.calls = 0
        g.rejection_streak = 0
        g.previous_accept, g.previous_reject = na, nr
        g.status = :inactive
        return false
    end

    # Keep error checking on while delaying an otherwise eligible entry.
    integrator.do_error_check = true
    if na > g.previous_accept
        g.rejection_streak = 0
    end
    g.rejection_streak += max(0, nr - g.previous_reject)
    g.previous_accept, g.previous_reject = na, nr
    if AS.count <= AS.maxstiffstep
        g.status = g.anchor_accept >= 0 ? :cancel : :clear
        g.anchor_accept = -1
        return false
    end
    if g.anchor_accept < 0
        g.anchor_accept, g.anchor_reject = na, nr
        g.calls = 0
        g.wait = max(16, state.probe.cooldown_until - na)
    end
    g.calls += 1
    age, rejects = na - g.anchor_accept, nr - g.anchor_reject
    dt = integrator.dt
    g.status = if !isfinite(dt) || iszero(dt) || !isfinite(integrator.eigen_est)
        :release_nonfinite
    elseif abs(dt) <= abs(integrator.opts.dtmin)
        :release_dtmin
    elseif integrator.opts.maxiters - integrator.iter <= g.wait + 4
        :release_iterbudget
    elseif g.rejection_streak >= 3
        :release_reject_streak
    elseif rejects >= 4
        :release_reject_budget
    elseif age >= g.wait
        :persist
    elseif g.calls >= g.wait + 4
        :release_calls
    else
        :defer
    end
    if g.status === :defer
        return true
    end
    g.anchor_accept = -1
    return false
end

function work_probe_on_entry!(state, integrator)
    p = state.probe
    now, old = switch_snapshot(integrator), p.explicit_anchor
    p.active = false
    p.mature_ready = false
    p.cooldown_until = 0
    p.calls = 0
    p.return_step = NaN
    p.explicit_accepted = now.accepted - old.accepted
    p.explicit_rhs = now.rhs - old.rhs
    p.explicit_progress = abs(now.t - old.t)
    if state.guard.status === :persist && p.explicit_accepted >= 8 &&
            p.explicit_rhs > 0 && isfinite(p.explicit_progress) && p.explicit_progress > 0
        p.entry = now
        p.active = true
    end
    return nothing
end

function work_probe_exit!(state, AS, integrator)
    p = state.probe
    if !AS.is_stiffalg
        if AS.count > AS.maxstiffstep && state.guard.anchor_accept < 0
            p.explicit_anchor = switch_snapshot(integrator)
        end
        return false
    end
    (!p.active || !is_fbdf_choice(AS.current)) && return false
    now = switch_snapshot(integrator)
    p.calls += 1
    if p.calls >= 72 # 3 * (8 startup + 16 mature accepted steps)
        p.active = false
        return false
    end
    if !p.mature_ready
        if now.accepted - p.entry.accepted >= 8
            p.mature = now
            p.mature_ready = true
            p.mature_wbuilds = integrator.stats.nw
        end
        return false
    end
    ia = now.accepted - p.mature.accepted
    ia < 16 && return false
    nf = now.rhs - p.mature.rhs
    nj = now.jacobians - p.mature.jacobians
    ns = now.solves - p.mature.solves
    iw = nf + 8 * ns + 8 * nj
    ip = abs(now.t - p.mature.t)
    nr = now.rejected - p.mature.rejected
    nw = integrator.stats.nw - p.mature_wbuilds
    rho = abs(Float64(integrator.eigen_est))
    radius = Float64(STABILITY_SIZES[nonstiffchoice(integrator.opts.reltol)])
    dt = Float64(integrator.dt)
    dtfac = Float64(AS.dtfac)
    dtmin = Float64(integrator.opts.dtmin)
    p.active = false
    if !(
            p.explicit_accepted >= 8 && p.explicit_rhs > 0 &&
                p.explicit_progress > 0 && ia >= 8 && iw > 0 && ip > 0 &&
                isfinite(p.explicit_progress) && isfinite(ip) && isfinite(rho) &&
                rho > 0 && isfinite(dt) && !iszero(dt) && isfinite(radius) &&
                radius > 0 && dtfac > 0 && integrator.opts.maxiters - integrator.iter > 36
        )
        return false
    end
    h = min(p.explicit_progress / p.explicit_accepted, 0.8 * radius / rho, abs(dt / dtfac))
    if !(isfinite(h) && h > abs(dtmin))
        return false
    end
    ratio = (h / (Float64(p.explicit_rhs) / p.explicit_accepted)) / (ip / Float64(iw))
    p.return_step = h
    return isfinite(ratio) && nf >= 0 && nj >= 0 && ns >= 0 && nr >= 0 && nw >= 0 && ratio >= 1.25
end

function recovery_on_entry!(state, integrator)
    r = state.recovery
    r.pending = false
    # A refresh belongs to this FBDF episode, not to an earlier episode.
    r.attempted = false
    r.refreshed = false
    is_safety_release(state.guard.status) || return nothing
    na, nr = integrator.stats.naccept, integrator.stats.nreject
    r.entry_accept = na
    r.previous_accept, r.previous_reject = na, nr
    r.calls = 0
    r.clean_steps = 0
    r.pending = !isfinite(integrator.eigen_est)
    return nothing
end

function independent_jacobian_norm!(r, integrator)
    f, u = integrator.f, integrator.u
    if !(
            f isa SciMLBase.ODEFunction && SciMLBase.isinplace(f) &&
                u isa Vector{Float64} && f.jac !== nothing
        )
        return NaN
    end
    n = length(u)
    prototype = f.jac_prototype
    J = if prototype isa AbstractMatrix{Float64} && size(prototype) == (n, n)
        copy(prototype)
    elseif prototype === nothing && n <= 512
        zeros(Float64, n, n)
    else
        return NaN
    end
    # Use a private matrix and accepted state; leave the solver's J/W cache alone.
    r.evaluations += 1
    f.jac(J, integrator.uprev, integrator.p, integrator.t)
    rho = Float64(opnorm(J, Inf))
    return isfinite(rho) && rho > 0 ? rho : NaN
end

function recovery_before_switch!(state, AS, integrator)
    r = state.recovery
    if !AS.is_stiffalg || !is_fbdf_choice(AS.current)
        r.pending = false
        return nothing
    end
    r.pending || return nothing
    na, nr = integrator.stats.naccept, integrator.stats.nreject
    fresh = na > r.previous_accept
    r.clean_steps = nr > r.previous_reject ? 0 : r.clean_steps + (fresh ? na - r.previous_accept : 0)
    r.previous_accept, r.previous_reject = na, nr
    r.calls += 1
    age = na - r.entry_accept
    if age > 64 || r.calls > 128 || integrator.opts.maxiters - integrator.iter <= 36
        r.pending = false
        return nothing
    end
    if !fresh || age < 8 || r.clean_steps < 3 ||
            !isfinite(integrator.dt) || abs(integrator.dt) <= abs(integrator.opts.dtmin)
        return nothing
    end
    if !r.attempted && !isfinite(integrator.eigen_est)
        r.attempted = true
        rho = try
            independent_jacobian_norm!(r, integrator)
        catch err
            err isa InterruptException && rethrow()
            NaN
        end
        if isfinite(rho) && rho > 0
            integrator.eigen_est = convert(typeof(integrator.eigen_est), rho)
            r.refreshed = true
        end
    end
    if r.attempted || isfinite(integrator.eigen_est)
        r.pending = false
    end
    return nothing
end

function check_recovery_cycle!(state, na)
    bad = state.last_exit_refreshed && state.last_exit_accept >= 0 &&
        0 <= na - state.last_exit_accept <= 32 && is_safety_release(state.guard.status)
    state.bad_cycles = bad ? state.bad_cycles + 1 : 0
    state.last_exit_accept = -1
    state.last_exit_refreshed = false
    if bad && state.bad_cycles >= 2
        # Finish the already selected stiff transition. Native switching starts
        # at the next decision; the integration is not restarted or rewound.
        state.native = true
        state.fallback_accept = na
        state.recovery.pending = false
    end
    return nothing
end

function default_autoswitch(
        AS::AutoSwitchCache{N, S, Tol, D, NativeFallbackState}, integrator
    ) where {N, S, Tol, D}
    state = AS.policy
    if state.native || !native_fallback_supported(AS, integrator)
        state.native = true
        return _native_default_autoswitch(AS, integrator)
    end

    recovery_before_switch!(state, AS, integrator)
    na = integrator.stats.naccept
    if AS.current == 0
        state.entry_accept = na
        return _native_default_autoswitch(AS, integrator)
    end

    before = AS.current
    dt = integrator.dt
    AS.count = is_stiff(
            integrator, AS.nonstiffalg, AS.nonstifftol, AS.stifftol, AS.is_stiffalg, AS.current
        ) ? (AS.count < 0 ? 1 : AS.count + 1) : (AS.count > 0 ? -1 : AS.count - 1)
    cost_exit = work_probe_exit!(state, AS, integrator)
    blocked = persistence_blocks!(state, AS, integrator)

    if !AS.is_stiffalg && AS.count > AS.maxstiffstep && !blocked
        next = stiffchoice(integrator.opts.reltol, length(integrator.u), integrator.f.mass_matrix)
        work_probe_on_entry!(state, integrator)
        recovery_on_entry!(state, integrator)
        integrator.dt = dt * 0.25
        state.entry_accept = na
        AS.is_stiffalg = true
        AS.current = next
    elseif cost_exit
        integrator.dt = sign(dt) * state.probe.return_step
        integrator.do_error_check = true
        AS.is_stiffalg = false
        AS.current = nonstiffchoice(integrator.opts.reltol)
        AS.count = 0
        state.probe.cooldown_until = na + 128
    elseif AS.is_stiffalg && AS.count < -AS.maxnonstiffstep && na - state.entry_accept >= 32
        state.probe.active = false
        integrator.dt = dt / AS.dtfac
        AS.is_stiffalg = false
        AS.current = nonstiffchoice(integrator.opts.reltol)
    end

    if before != AS.current
        if is_fbdf_choice(before) && AS.current <= NUM_NONSTIFF
            state.last_exit_accept = na
            state.last_exit_refreshed = state.recovery.refreshed
        elseif before <= NUM_NONSTIFF && is_fbdf_choice(AS.current)
            check_recovery_cycle!(state, na)
        end
    end
    return AS.current
end
