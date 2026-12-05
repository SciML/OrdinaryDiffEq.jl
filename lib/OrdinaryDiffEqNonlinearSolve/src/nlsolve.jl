@inline eps_around_one(θ::T) where {T} = 100sqrt(eps(one(θ)))

# A globalized inner solver can return from `step!` with the iterate all but unmoved: a
# TrustRegion that rejected its trial step and only shrank its radius (#3817), a line search
# that collapsed to a near-zero step length. The convergence tests below would read that
# displacement as a perfect solve (`ndz < 1e-5` on the first iteration, `η·ndz ≈ 0 < κ` on
# later ones) and accept the stage with no correction applied.
#
# Two disjoint symptoms. An exactly unmoved iterate from a cache that has not terminated has
# decided nothing yet (a cache that terminated at zero displacement either reached the root
# exactly or failed, and `compute_step!` turns failures into `Inf`). A displacement that is
# merely below roundoff is not self-evidently either, so `compute_step!` puts the question to
# the residual — see `stalled_inner_step`.
_uninformative_step(nlsolver, ndz) = false
function _uninformative_step(nlsolver::NLSolver{<:NonlinearSolveAlg}, ndz)
    nlcache = nlsolver.cache.cache
    # A no-init cache is `solve!`-driven, so it has no trial-step state to reject (and no
    # `force_stop`/`nsteps` for `not_terminated` to read): a zero `ndz` there means a
    # complete inner solve returned the iterate unchanged, which is genuine convergence.
    nlcache isa NonlinearSolveNoInitCache && return false
    return (iszero(ndz) && NonlinearSolveBase.not_terminated(nlcache)) ||
        nlsolver.cache.stalled
end

"""
    exhausted_stage_solved(nlsolver, integrator, ndz) -> Bool

Whether the iterate left by an exhausted iteration budget solves the stage equation. The next
Newton correction estimates its error, so every component of that correction must fit within
the nonlinear tolerance or the roundoff of the terms that form the stage. `ndz` is the norm of
the last step taken, from which the contraction rate `θ` follows.
"""
function exhausted_stage_solved(nlsolver, integrator, ndz)
    # Every iteration of a no-init cache is a complete inner solve that succeeded.
    nlsolver.cache.cache isa NonlinearSolveNoInitCache && return true
    # A final step vetoed by `_uninformative_step` has not reached `z` yet.
    apply_step!(nlsolver, integrator)
    dz = newton_correction(nlsolver, integrator)
    dz === nothing && return false
    (; z, tmp, γ, κ, method) = nlsolver
    (; uprev, t, opts) = integrator
    (; abstol, reltol, internalnorm) = opts
    isdae = integrator.f isa DAEFunction
    u = _stage_of_z(nlsolver, integrator)
    base = isdae ? get_dae_uprev(integrator, uprev) : tmp
    nlstep_data = get_nlstep_data(integrator.f)
    if nlstep_data !== nothing
        idx = nlstep_data.u0perm
        z, u, uprev, base = view(z, idx), view(u, idx), view(uprev, idx), view(base, idx)
    end
    ndznext = internalnorm(
        calculate_residuals(dz, uprev, u, abstol, reltol, internalnorm, t), t
    )
    if has_special_newton_error(integrator.alg)
        ndznext *= error_constant(integrator, alg_order(integrator.alg))
    end
    θ = iszero(ndznext) ? zero(ndznext) : ndznext / ndz
    slack = κ * max(zero(θ), one(θ) - θ)
    z_is_stage = !isdae && method === COEFFICIENT_MULTISTEP
    scale = isdae || z_is_stage ? one(γ) : γ
    terms = z_is_stage ? abs.(z) : abs.(base) .+ abs.(scale .* z)
    tolerance = abstol .+ reltol .* max.(internalnorm.(uprev, t), internalnorm.(u, t))
    return all(
        abs.(scale .* dz) .<= roundoff_level(real(eltype(u))) .* terms .+ slack .* tolerance
    )
end

# The Newton correction at the current iterate, or `nothing` when the linear system has no
# solution. A globalized or quasi-Newton inner solver holds no factorized stage Jacobian, so a
# plain Newton iteration on the same equation supplies it.
function newton_correction(nlsolver, integrator)
    nlcache = nlsolver.cache.cache
    if takes_newton_steps(nlcache)
        sync_inner_residual!(nlcache)
        fu = get_fu(nlcache)
    else
        nlcache = plain_newton_cache(nlsolver, integrator)
        fu = copy(get_fu(nlcache))
        step!(nlcache)
    end
    inner_solve_failed(nlcache) && return nothing
    iszero(fu) && return zero(fu)
    b = _vec(fu)
    J = NonlinearSolveBase.reused_jacobian(nlcache.jac_cache, get_u(nlcache))
    linsolve = get_linear_cache(nlcache)
    dz = if linsolve === nothing
        J \ b
    else
        # Normalized so that an iterative solver's absolute tolerance cannot end it at zero.
        bnorm = maxabs(b)
        linsolve.b = b ./ bnorm
        linsolve.u = zero(linsolve.u)
        solve!(linsolve).u .* bnorm
    end
    integrator.stats.nsolve += 1
    all(isfinite, dz) || return nothing
    # A singular system can come back as a least-squares solution that leaves `fu` in place.
    Jdz = b isa Union{Number, StaticArray} ? J * dz : mul!(similar(b), J, dz)
    maxabs(Jdz .- b) <= maxabs(b) / 2 || return nothing
    return _restructure_state(fu, dz)
end

function takes_newton_steps(nlcache)
    alg = nlcache.alg
    return alg isa GeneralizedFirstOrderAlgorithm && alg.descent isa NewtonDescent &&
        alg.linesearch isa Union{Missing, Nothing} &&
        alg.trustregion isa Union{Missing, Nothing}
end

function plain_newton_cache(nlsolver::NLSolver{<:Any, iip}, integrator) where {iip}
    (; z, tmp, γ, α, method, cache) = nlsolver
    (; f, p, dt, uprev) = integrator
    (; ustep, tstep, k, invγdt) = cache
    nlstep_data = get_nlstep_data(f)
    prob = if nlstep_data !== nothing
        nlprob = nlstep_data.nlprob
        NonlinearProblem(nlprob.f, z[nlstep_data.u0perm], nlprob.p)
    else
        buffers = iip ? (ustep,) : ()
        rates = iip ? (k,) : ()
        params = if f isa DAEFunction
            (tmp, buffers..., α, tstep, rates..., invγdt, p, get_dae_uprev(integrator, uprev), f)
        else
            (tmp, buffers..., γ, α, tstep, rates..., invγdt, method, p, dt, f)
        end
        NonlinearProblem(cache.prob.f, copy(z), params)
    end
    inner = cache.cache.alg
    autodiff = hasproperty(inner, :autodiff) ? inner.autodiff : nothing
    alg = _nlalg_with_linsolve(
        NewtonRaphson(; autodiff), unwrap_alg(integrator, true).linsolve
    )
    uT = real(eltype(z))
    return init(
        prob, alg; verbose = integrator.opts.verbose.nonlinear_verbosity,
        abstol = zero(uT), reltol = zero(uT), termination_condition = _inner_termination(),
        linsolve_kwargs = (; abstol = _inner_lintol(uT), reltol = _inner_lintol(uT))
    )
end

"""
    compute_step!(nlsolver, integrator[, γW]) -> residual_norm

Compute one candidate nonlinear iteration and return its scaled residual or
increment norm.

# Arguments

  - `nlsolver`: the nonlinear solver whose candidate iterate and workspace are
    updated.
  - `integrator`: the differential-equation integrator that supplies the current
    state, tolerances, right-hand side, and statistics.
  - `γW`: the current `γ * dt` scaling for Newton-type methods. Fixed-point
    methods omit this argument.

# Returns

A finite, nonnegative norm when a candidate iteration was computed. Returning a
non-finite value reports divergence to [`nlsolve!`](@ref). This function mutates
the candidate iterate and its workspace and may update the integrator's nonlinear
evaluation statistics. The shared driver calls
[`OrdinaryDiffEqCore.apply_step!`](@ref) after accepting the candidate.

Solver packages that subtype [`OrdinaryDiffEqCore.AbstractNLSolver`](@ref) extend
this function to participate in the shared [`nlsolve!`](@ref) convergence loop.
"""
function compute_step! end

"""
    nlsolve!(
        nlsolver::AbstractNLSolver, integrator, cache = nothing,
        repeat_step = false
    )

Solve

```math
dt⋅f(innertmp + γ⋅z, p, t + c⋅dt) + outertmp = z
```

where `dt` is the step size and `γ` and `c` are stage constants.

# Arguments

  - `nlsolver`: a solver returned by [`build_nlsolver`](@ref), or another
    [`OrdinaryDiffEqCore.AbstractNLSolver`](@ref) implementation of this driver
    contract.
  - `integrator`: the current differential-equation integrator.
  - `cache`: the owning implicit algorithm's cache. Newton-type solvers require
    it for `W` updates; fixed-point solvers may leave it as `nothing`.
  - `repeat_step`: whether this solve is retrying the same integrator step after
    a rejection.

# Mutation and return value

The solve updates the nonlinear iterate, convergence estimate, status, failure
counters, and solver workspace. It may update the integrator state while forming
a new `W`, and its postamble updates integrator statistics and
`force_stepfail`. The return value is the result of the solver's
`SciMLBase.postamble!` method; the solvers constructed by [`build_nlsolver`](@ref)
return the converged stage increment `z`.

# Failure behavior

Non-convergence is recorded in the solver status rather than thrown: inspect it
with [`nlsolvefail`](@ref). A stale-Jacobian failure is retried once with a fresh
Jacobian. Calling a Newton-type solver without `cache` throws `ArgumentError`,
and exceptions raised by residual, Jacobian, or linear-solver evaluations
propagate.

# Extension contract

Custom nonlinear solvers extend [`compute_step!`](@ref) and [`initial_η`](@ref),
and provide the `AbstractNLSolver` state queried by the documented
`OrdinaryDiffEqCore` nonlinear-solver hooks. Candidate acceptance and finalization
are dispatched through `OrdinaryDiffEqCore.apply_step!` and `SciMLBase.postamble!`.

Whether `innertmp` and `outertmp` is used for the evaluation is controlled by setting `nlsolver.method`.
In both cases the variable name is actually `nlsolver.tmp`.
"""
function nlsolve!(
        nlsolver::NL, integrator::SciMLBase.DEIntegrator,
        cache = nothing, repeat_step = false
    ) where {NL <: AbstractNLSolver}
    always_new = is_always_new(nlsolver)
    check_div′ = check_div(nlsolver)
    @label REDO
    # Initialize γW for JET
    γW = one(integrator.dt)
    if isnewton(nlsolver)
        # Checking the type, not just `nothing`: passing something else entirely
        # in this slot went unnoticed because `update_W!` happens not to read it
        # on the out-of-place path.
        cache isa Union{SciMLBase.DECache, Nothing} ||
            throw(
            ArgumentError(
                "`nlsolve!` expects the integrator cache in its third argument, got a " *
                    "$(typeof(cache))"
            )
        )
        cache === nothing &&
            throw(ArgumentError("cache is not passed to `nlsolve!` when using NLNewton"))
        if nlsolver.method === DIRK
            γW = nlsolver.γ * integrator.dt
        else
            γW = nlsolver.γ * integrator.dt / nlsolver.α
        end
        always_new || update_W!(nlsolver, integrator, cache, γW, repeat_step)
    end

    (; maxiters, κ, fast_convergence_cutoff) = nlsolver

    apply_predictor!(nlsolver, integrator)
    initialize!(nlsolver, integrator)
    # `VerySlowConvergence` marks a wrapped solve that spends its budget without a verdict.
    nlsolver.status = if check_div′
        Divergence
    elseif nlsolver.alg isa NonlinearSolveAlg
        VerySlowConvergence
    else
        Convergence
    end
    η = get_new_W!(nlsolver) ? initial_η(nlsolver, integrator) : nlsolver.ηold

    ndz = one(η)
    for iter in 1:maxiters
        if always_new && isnewton(nlsolver)
            # An out-of-place integrator's `u` may alias `uprev`, so it is rebound, never written.
            if integrator isa SciMLBase.DEIntegrator{<:Any, true}
                _stage_of_z!(integrator.u, nlsolver, integrator)
            else
                integrator.u = _stage_of_z(nlsolver, integrator)
            end
            update_W!(nlsolver, integrator, cache, γW, repeat_step, (true, true))
        end
        nlsolver.iter = iter

        # compute next step and calculate norm of residuals
        ndzprev = ndz
        if isnewton(nlsolver)
            # Newton solve requires γW in order to update W
            ndz = compute_step!(nlsolver, integrator, γW)
        else
            ndz = compute_step!(nlsolver, integrator)
        end
        if !isfinite(ndz)
            @SciMLMessage(
                lazy"Newton iteration diverged: residual norm is not finite (ndz = $(ndz))",
                integrator.opts.verbose, :newton_convergence
            )
            nlsolver.status = Divergence
            nlsolver.nfails += 1
            break
        end

        if _uninformative_step(nlsolver, ndz)
            @SciMLMessage(
                lazy"Inner nonlinear solver made no progress (iter = $(iter)); the unmoved iterate is not treated as convergence",
                integrator.opts.verbose, :newton_convergence
            )
            # No new iterate exists to judge: skip the convergence and divergence
            # bookkeeping (a near-zero `ndz` would also poison the next iteration's
            # `θ`) and let the inner solver retry with its shrunken trust region. If
            # it never moves, the loop runs out and the step fails as unconverged.
            ndz = ndzprev
            continue
        end

        has_prev_θ = hasfield(NL, :prev_θ)
        prev_θ = has_prev_θ ? nlsolver.prev_θ : one(ndz)

        # check divergence (not in initial step)
        if iter > 1
            θ = prev_θ = has_prev_θ ? max(0.3 * prev_θ, ndz / ndzprev) : ndz / ndzprev

            # When one Newton iteration basically does nothing, it's likely that we
            # are at the precision limit of floating point number. Thus, we just call
            # it convergence/divergence according to `ndz` directly.
            if abs(θ - one(θ)) <= eps_around_one(θ)
                if ndz <= one(ndz)
                    @SciMLMessage(
                        lazy"Newton iteration converged at floating point limit: θ ≈ 1.0, ndz = $(ndz)",
                        integrator.opts.verbose, :convergence_limit
                    )
                    nlsolver.status = Convergence
                    nlsolver.nfails = 0
                    break
                elseif check_div′
                    nlsolver.status = Divergence
                    nlsolver.nfails += 1
                    break
                end
            end

            # divergence
            if check_div′ && θ > 2
                @SciMLMessage(
                    lazy"Newton iteration diverging: θ = $(θ) > 2, ndz = $(ndz), ndzprev = $(ndzprev)",
                    integrator.opts.verbose, :newton_convergence
                )
                nlsolver.status = Divergence
                nlsolver.nfails += 1
                break
            end
        else
            if !integrator.accept_step
                prev_θ = one(prev_θ)
            end
            θ = prev_θ
        end

        if has_prev_θ
            nlsolver.prev_θ = prev_θ
        end

        apply_step!(nlsolver, integrator)

        # check for convergence
        η = SciMLBase.value(θ / (1 - θ))
        # don't trust θ for non-adaptive on first iter because the solver doesn't provide feedback
        # for us to know whether our previous nlsolve converged sufficiently well
        check_η_convergence = (
            iter > 1 ||
                (
                integrator.opts.adaptive &&
                    (
                    isnewton(nlsolver) ||
                        (
                        nlsolver.alg isa NonlinearSolveAlg &&
                            nlsolver.cache.W !== nothing
                    )
                )
            )
        )
        if (iter == 1 && ndz < 1.0e-5) ||
                (check_η_convergence && η >= zero(η) && η * ndz < κ)
            @SciMLMessage(
                lazy"Newton iteration converged in $(iter) iterations: η = $(η), ndz = $(ndz)",
                integrator.opts.verbose, :newton_iterations
            )
            nlsolver.status = Convergence
            nlsolver.nfails = 0
            break
        end
    end

    if nlsolver.status == VerySlowConvergence
        if maxiters > 0 && exhausted_stage_solved(nlsolver, integrator, ndz)
            nlsolver.status = Convergence
            nlsolver.nfails = 0
        else
            nlsolver.status = Divergence
            nlsolver.nfails += 1
        end
    end

    if tracks_J_age(nlsolver) && nlsolver.status == Divergence &&
            !isJcurrent(nlsolver, integrator)
        @SciMLMessage(
            lazy"Newton iteration failed with stale Jacobian, retrying with fresh Jacobian",
            integrator.opts.verbose, :newton_convergence
        )
        nlsolver.status = TryAgain
        nlsolver.nfails += 1
        always_new || @goto REDO
    end

    nlsolver.ηold = η
    return postamble!(nlsolver, integrator)
end

## default implementations

initialize!(::AbstractNLSolver, integrator::SciMLBase.DEIntegrator) = nothing

"""
    apply_predictor!(nlsolver, integrator)

Seed the stage solve's iterate from the nonlinear-solver algorithm's `predictor`
callable, when one was supplied. The callable guesses the stage *value* —
`predictor(uprev, p, t + c*dt, dt)` out of place and
`predictor(upred, uprev, p, t + c*dt, dt)` in place — and the guess is mapped
back onto the stage increment `z` through the inverse of the `ustep` map the
residual uses (`tmp + γ⋅z` for `DIRK`, `z` for `COEFFICIENT_MULTISTEP`,
`u₀ + z` for `DAEFunction`), so it applies uniformly to every implicit stage of
any algorithm driven through [`nlsolve!`](@ref). Runs once per solve attempt,
before [`initialize!`](@ref) — including a `TryAgain` retry, which restarts from
the seed rather than the diverged iterate.
"""
apply_predictor!(::AbstractNLSolver, integrator::SciMLBase.DEIntegrator) = nothing

function apply_predictor!(nlsolver::NLSolver{<:Any, false}, integrator::SciMLBase.DEIntegrator)
    pred = stage_predictor(nlsolver.alg)
    pred === nothing && return nothing
    (; uprev, p, t, dt) = integrator
    upred = pred(uprev, p, t + nlsolver.c * dt, dt)
    nlsolver.z = _z_of_stage_guess(nlsolver, integrator, upred)
    return nothing
end

function apply_predictor!(nlsolver::NLSolver{<:Any, true}, integrator::SciMLBase.DEIntegrator)
    pred = stage_predictor(nlsolver.alg)
    pred === nothing && return nothing
    (; uprev, p, t, dt) = integrator
    # `ztmp` is the next-iterate buffer; before the iteration it is scratch.
    upred = nlsolver.ztmp
    pred(upred, uprev, p, t + nlsolver.c * dt, dt)
    _z_of_stage_guess!(nlsolver, integrator, upred)
    return nothing
end

function _z_of_stage_guess(nlsolver, integrator, upred)
    if integrator.f isa DAEFunction
        return upred - get_dae_uprev(integrator, integrator.uprev)
    elseif nlsolver.method === COEFFICIENT_MULTISTEP
        return upred
    else
        return (upred - nlsolver.tmp) * inv(nlsolver.γ)
    end
end

function _z_of_stage_guess!(nlsolver, integrator, upred)
    z = nlsolver.z
    if integrator.f isa DAEFunction
        _uprev = get_dae_uprev(integrator, integrator.uprev)
        @.. broadcast = false z = upred - _uprev
    elseif nlsolver.method === COEFFICIENT_MULTISTEP
        copyto!(z, upred)
    else
        invγ = inv(nlsolver.γ)
        @.. broadcast = false z = (upred - nlsolver.tmp) * invγ
    end
    return z
end

# The stage value the residual evaluates at the current iterate `z`: the
# inverse of `_z_of_stage_guess`.
function _stage_of_z(nlsolver, integrator)
    (; z, tmp, γ) = nlsolver
    if integrator.f isa DAEFunction
        return get_dae_uprev(integrator, integrator.uprev) + z
    elseif nlsolver.method === COEFFICIENT_MULTISTEP
        return z
    else
        return @.. tmp + γ * z
    end
end

function _stage_of_z!(u, nlsolver, integrator)
    (; z, tmp, γ) = nlsolver
    if integrator.f isa DAEFunction
        _uprev = get_dae_uprev(integrator, integrator.uprev)
        @.. broadcast = false u = _uprev + z
    elseif nlsolver.method === COEFFICIENT_MULTISTEP
        copyto!(u, z)
    else
        @.. broadcast = false u = tmp + γ * z
    end
    return u
end

"""
    initial_η(nlsolver, integrator) -> η

Return the initial convergence-rate estimate `η` for a fresh nonlinear solve.
Functional/Anderson solvers reuse the previous `ηold`; the Newton solver method
derives it from the tolerance. The return value must be a finite nonnegative
number compatible with the integrator tolerances.

Solver packages that define an [`OrdinaryDiffEqCore.AbstractNLSolver`](@ref)
subtype extend this function when their initial estimate differs from the default
tolerance-based rule. The function does not mutate the solver or integrator and
is consumed by [`nlsolve!`](@ref).
"""
function initial_η(nlsolver::NLSolver, integrator)
    return max(nlsolver.ηold, eps(eltype(integrator.opts.reltol)))^(0.8)
end

function apply_step!(
        nlsolver::NLSolver{algType, iip},
        integrator::SciMLBase.DEIntegrator
    ) where {algType, iip}
    if iip
        @.. broadcast = false nlsolver.z = nlsolver.ztmp
    else
        nlsolver.z = nlsolver.ztmp
    end

    return nothing
end

function SciMLBase.postamble!(nlsolver::NLSolver, integrator::SciMLBase.DEIntegrator)
    if SciMLBase.has_stats(integrator)
        integrator.stats.nnonliniter += nlsolver.iter

        if nlsolvefail(nlsolver)
            integrator.stats.nnonlinconvfail += 1
        end
    end
    integrator.force_stepfail = nlsolvefail(nlsolver)
    setfirststage!(nlsolver, false)
    isnewton(nlsolver) && (nlsolver.cache.firstcall = false)

    return nlsolver.z
end
