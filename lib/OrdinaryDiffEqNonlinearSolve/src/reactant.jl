function _reactant_relax_factor(method, isdae, γdt, W_γdt)
    factor = stale_W_scale(method, isdae, γdt, W_γdt)
    return ifelse(
        abs(W_γdt - γdt) <= 1.0e-8 * max(abs(W_γdt), abs(γdt)), one(factor), factor
    )
end

function _reactant_nlsolve_step!(
        integrator, γW, κ, check_div′,
        iter, ndz, ndzprev, prev_θ, θ_saved, η, zold, converged, done
    )
    nlsolver = integrator.cache.nlsolver
    iter += 1
    isfirst = iter == 1
    copyto!(zold, nlsolver.z)
    ndzprev = ndz
    ndz = compute_step!(nlsolver, integrator, γW)
    nonfinite = !isfinite(ndz)

    prev_θ = ifelse(
        isfirst,
        ifelse(integrator.accept_step, prev_θ, one(prev_θ)),
        max(0.3 * prev_θ, ndz / ndzprev)
    )
    θ = prev_θ

    # θ ≈ 1: at the precision limit, call it convergence/divergence from `ndz`.
    floatlimit = !isfirst & (abs(θ - one(θ)) <= eps_around_one(θ))
    fl_break = floatlimit & ((ndz <= one(ndz)) | check_div′)
    conv_limit = fl_break & (ndz <= one(ndz))
    div_theta = !isfirst & check_div′ & (θ > 2)
    brk_early = nonfinite | fl_break | div_theta

    apply_step!(nlsolver, integrator)
    nlsolver.z .= ifelse.(brk_early, zold, nlsolver.z)

    η_new = θ / (1 - θ)
    conv_eta = (isfirst & (ndz < 1.0e-5)) | ((η_new >= 0) & (η_new * ndz < κ))
    η = ifelse(brk_early, η, η_new)
    θ_saved = ifelse(brk_early, θ_saved, prev_θ)

    converged = converged | conv_limit | (!brk_early & conv_eta)
    done = brk_early | conv_eta

    OrdinaryDiffEqCore._dealias_traced!(nlsolver)
    return iter, ndz, ndzprev, prev_θ, θ_saved, η, converged, done
end

# Traced Newton iteration for in-place problems. The control flow of `nlsolve!` is expressed
# with predicated updates inside a single `@trace while` so that `enzyme.batch` can run
# every batch element's iteration in lock step (an element that has converged or diverged
# stops updating its state). A fresh `W` is formed and factorized once per solve
# (`do_newJW` always returns `(true, true)` while compiling), so there is no stale-Jacobian
# retry; a failed solve sets the traced `integrator.force_stepfail`.
function _reactant_nlsolve!(nlsolver, integrator, cache, repeat_step)
    cache isa SciMLBase.DECache ||
        throw(ArgumentError("`nlsolve!` expects the integrator cache in its third argument"))
    γW = if nlsolver.method === DIRK
        nlsolver.γ * integrator.dt
    else
        nlsolver.γ * integrator.dt / nlsolver.α
    end
    update_W!(nlsolver, integrator, cache, γW, repeat_step)
    reactant_factorize!(nlsolver.cache.linsolve, get_W(nlsolver))

    (; maxiters) = nlsolver
    check_div′ = check_div(nlsolver)
    apply_predictor!(nlsolver, integrator)
    initialize!(nlsolver, integrator)

    γW_val = γW * one(γW)
    κ_val = nlsolver.κ * one(nlsolver.κ)
    η = initial_η(nlsolver, integrator) * one(nlsolver.ηold)
    ndz = one(η)
    ndzprev = ndz * one(ndz)
    prev_θ = nlsolver.prev_θ * one(nlsolver.prev_θ)
    θ_saved = prev_θ * one(prev_θ)
    zold = nlsolver.z .* one(eltype(nlsolver.z))
    iter = ReactantCore.promote_to_traced(0)
    done = ReactantCore.promote_to_traced(false)
    converged = ReactantCore.promote_to_traced(false)

    OrdinaryDiffEqCore._dealias_traced!(nlsolver)
    ReactantCore.@trace track_numbers = false while !done & (iter < maxiters)
        iter, ndz, ndzprev, prev_θ, θ_saved, η, converged, done =
            _reactant_nlsolve_step!(
                integrator, γW_val, κ_val, check_div′,
                iter, ndz, ndzprev, prev_θ, θ_saved, η, zold, converged, done
            )
    end

    nl = integrator.cache.nlsolver
    nl.ηold = η
    nl.prev_θ = θ_saved
    integrator.force_stepfail = check_div′ ? (integrator.force_stepfail | !converged) :
        integrator.force_stepfail
    setfirststage!(nl, false)
    nl.cache.firstcall = false
    return nl.z
end
