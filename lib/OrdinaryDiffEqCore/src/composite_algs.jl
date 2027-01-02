### AutoSwitch
### Designed to switch between two solvers, stiff and non-stiff

function AutoSwitch(
        nonstiffalg, stiffalg;
        maxstiffstep = 10, maxnonstiffstep = 3,
        nonstifftol = 9 // 10, stifftol = 9 // 10, dtfac = 2,
        stiffalgfirst = false,
        switch_max = 5, policy = nothing
    )
    return AutoSwitch(
        nonstiffalg, stiffalg, maxstiffstep, maxnonstiffstep,
        promote(nonstifftol, stifftol)..., dtfac, stiffalgfirst, switch_max, policy
    )
end

function is_stiff(integrator, alg, ntol, stol, is_stiffalg)
    eigen_est, dt = integrator.eigen_est, integrator.dt
    stiffness = abs(eigen_est * dt / alg_stability_size(alg)) # `abs` here is just for safety
    tol = is_stiffalg ? stol : ntol
    os = oneunit(stiffness)
    bool = !(stiffness <= os * tol)

    if bool
        @SciMLMessage(
            lazy"Stiffness detected at t = $(integrator.t)",
            integrator.opts.verbose, :stiff_detection
        )
    end

    if !bool
        integrator.alg.choice_function.successive_switches += 1
    else
        integrator.alg.choice_function.successive_switches = 0
    end

    integrator.do_error_check = (
        integrator.alg.choice_function.successive_switches >
            integrator.alg.choice_function.switch_max || !bool
    ) ||
        is_stiffalg
    return bool
end

"""
    default_autoswitch(AS::AutoSwitchCache, integrator) -> Int

Choose, for the automatic default solver, the index of the algorithm to use next
given the auto-switch state `AS` and the current `integrator`. Extended by the
default-solver sublibrary; the generic method is only a stub.
"""
function default_autoswitch end

"""
    autoswitch_policy_cache(policy)

Construct the policy state associated with one automatic-switching integrator.
Solver sublibraries may extend this function for an immutable policy configuration.
Return a fresh state for each integrator; do not share mutable state between solves.
The native policy (`nothing`) requires no additional state.
"""
autoswitch_policy_cache(::Nothing) = nothing

"""
    reinit_autoswitch_policy!(state)

Reset the per-integrator automatic-switching policy state to its initial state
when the integrator's algorithm cache is reinitialized. Implementations must
reset the state in place, leave other integrators untouched, and return `nothing`.
"""
reinit_autoswitch_policy!(::Nothing) = nothing

reinit_choice_function!(alg) = nothing
function reinit_choice_function!(alg::CompositeAlgorithm)
    AS = alg.choice_function
    AS isa AutoSwitchCache || return nothing
    AS.count = 0
    AS.successive_switches = 0
    AS.is_stiffalg = AS.stiffalgfirst
    AS.current = 0
    reinit_autoswitch_policy!(AS.policy)
    return nothing
end

function (AS::AutoSwitchCache)(integrator)
    #horrible awful hack
    isdefault = isdefaultalg(integrator.alg)
    if isdefault
        return default_autoswitch(AS, integrator)
    end
    if AS.current == 0
        AS.current = Int(AS.stiffalgfirst) + 1
        return AS.current
    end

    dt = integrator.dt
    # Successive stiffness test positives are counted by a positive integer,
    # and successive stiffness test negatives are counted by a negative integer
    AS.count = is_stiff(
            integrator, AS.nonstiffalg, AS.nonstifftol, AS.stifftol,
            AS.is_stiffalg
        ) ?
        AS.count < 0 ? 1 : AS.count + 1 :
        AS.count > 0 ? -1 : AS.count - 1
    if (!AS.is_stiffalg && AS.count > AS.maxstiffstep)
        @SciMLMessage(
            lazy"Switching from $(nameof(typeof(AS.nonstiffalg))) to $(nameof(typeof(AS.stiffalg))) at t = $(integrator.t)",
            integrator.opts.verbose, :alg_switch
        )
        integrator.dt = dt * AS.dtfac
        AS.is_stiffalg = true
    elseif (AS.is_stiffalg && AS.count < -AS.maxnonstiffstep)
        @SciMLMessage(
            lazy"Switching from $(nameof(typeof(AS.stiffalg))) to $(nameof(typeof(AS.nonstiffalg))) at t = $(integrator.t)",
            integrator.opts.verbose, :alg_switch
        )
        integrator.dt = dt / AS.dtfac
        AS.is_stiffalg = false
    end
    AS.current = Int(AS.is_stiffalg) + 1
    return AS.current
end

"""
    AutoAlgSwitch(nonstiffalg, stiffalg; kwargs...)
    AutoAlgSwitch(nonstiffalgs::Tuple, stiffalgs::Tuple; kwargs...)

Build a [`CompositeAlgorithm`](@ref) whose choice function is an
[`AutoSwitch`](@ref), i.e. an algorithm that automatically switches between a
nonstiff and a stiff solver based on runtime stiffness detection. Keyword
arguments are forwarded to [`AutoSwitch`](@ref).
"""
function AutoAlgSwitch(
        nonstiffalg::OrdinaryDiffEqAlgorithm, stiffalg::OrdinaryDiffEqAlgorithm; kwargs...
    )
    AS = AutoSwitch(nonstiffalg, stiffalg; kwargs...)
    return CompositeAlgorithm((nonstiffalg, stiffalg), AS)
end

function AutoAlgSwitch(nonstiffalg::Tuple, stiffalg::Tuple; kwargs...)
    AS = AutoSwitch(nonstiffalg, stiffalg; kwargs...)
    return CompositeAlgorithm((nonstiffalg..., stiffalg...), AS)
end
