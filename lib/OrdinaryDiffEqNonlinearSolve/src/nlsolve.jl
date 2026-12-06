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

checks_exhausted_stage(nlsolver) = false
checks_exhausted_stage(nlsolver::NLSolver{<:NonlinearSolveAlg}) = true

# Only a direct Newton step has a next correction that certifies its iterate. Any other
# stepped inner solver is judged by the residual at the iterate it accepted.
function certifies_exhausted_stage(nlsolver)
    alg = nlsolver.alg.alg
    alg isa GeneralizedFirstOrderAlgorithm && alg.descent isa NewtonDescent || return false
    return alg.linesearch isa Union{Missing, Nothing} && alg.trustregion isa Union{Missing, Nothing}
end

function exhausted_stage_solved(nlsolver, integrator)
    nlcache = nlsolver.cache.cache
    nlcache isa NonlinearSolveNoInitCache && return true
    (; ztmp, tmp, γ, κ, method, cache) = nlsolver
    (; f, uprev, t, opts, stats) = integrator
    nlstep = get_nlstep_data(f)
    if cache.precondition === nothing
        sync_inner_residual!(nlcache)
        fu = get_fu(nlcache)
    else
        prob = raw_stage_problem(nlsolver, integrator)
        fu = evaluate_raw_stage(prob)
        stats.nf += 1
    end
    all(isfinite, fu) || return false
    iszero(fu) && return true
    nlstep === nothing || return false

    isdae = f isa DAEFunction
    multistep = method === COEFFICIENT_MULTISTEP
    scale = isdae || multistep ? one(γ) : γ
    base = isdae ? get_dae_uprev(integrator, uprev) : tmp
    u = isdae ? base .+ ztmp : compute_ustep(tmp, γ, ztmp, method)
    terms = !isdae && multistep ? abs.(ztmp) : abs.(base) .+ abs.(scale .* ztmp)
    (; abstol, reltol, internalnorm) = opts
    tolerance = κ .* (abstol .+ reltol .* max.(internalnorm.(uprev, t), internalnorm.(u, t)))
    roundoff = roundoff_level(real(eltype(ztmp)))
    bound = tolerance .+ roundoff .* terms
    b = _vec(fu)

    # A residual already small in increment units needs no new linearization.
    small_defect = !isdae && f.mass_matrix === I && all(
        abs.(scale * residual_to_z_scale(nlsolver, false) .* b) .<=
            _vec(tolerance .+ roundoff .* abs.(scale .* ztmp))
    )
    certifies_exhausted_stage(nlsolver) || return small_defect
    lincache = get_linear_cache(nlcache)
    if lincache !== nothing && !NonlinearSolveBase.needs_concrete_A(lincache.alg)
        return matrix_free_stage_solved(nlsolver, integrator, fu, b, scale, bound, lincache, small_defect)
    end
    cache.precondition === nothing || (lincache = nothing)
    lincache === nothing && small_defect && return true
    stats.nsolve += 1
    J = lincache === nothing ? current_stage_jacobian(nlsolver, integrator, fu) : nothing
    if J !== nothing
        dz = solve_stage_defect(J, b)
    else
        lincache.b = copy(b)
        correction = solve!(lincache)
        SciMLBase.successful_retcode(correction) || return false
        dz = correction.u
    end
    dz === nothing && return false
    all(isfinite, dz) && all(abs.(scale .* dz) .<= _vec(bound)) || return false
    small_defect && return true

    # The factorization may represent a chord iteration. Check its correction against
    # the current raw equation, in each row and at the iterate that will be accepted.
    J === nothing && (J = current_stage_jacobian(nlsolver, integrator, fu))
    return resolves_stage_defect(J, dz, b, roundoff)
end

function matrix_free_stage_solved(nlsolver, integrator, fu, b, scale, bound, lincache, small_defect)
    J = current_stage_jacobian(nlsolver, integrator, fu, lincache.alg)
    # Normalize the residual so the Krylov solve resolves the correction near roundoff.
    magnitude = maximum(abs, b)
    rhs = b ./ magnitude
    reltol = _inner_lintol(eltype(rhs))
    correction = solve(
        LinearProblem(J, rhs, lincache.p; u0 = zero(rhs)), lincache.alg;
        abstol = zero(reltol), reltol
    )
    integrator.stats.nsolve += 1
    SciMLBase.successful_retcode(correction) || return false
    dz = correction.u
    all(isfinite, dz) && all(abs.((scale * magnitude) .* dz) .<= _vec(bound)) || return false
    predicted = mul!(similar(rhs), J, dz)
    all(isfinite, predicted) || return false
    small_defect && return true
    # The Krylov solve stops at `reltol` of the unit residual, so every row may keep that much.
    J isa AbstractMatrix && return resolves_stage_defect(J, dz, rhs, roundoff_level(real(eltype(rhs))), reltol)
    return all(abs.(predicted .- rhs) .<= abs.(rhs) ./ 2 .+ reltol)
end

solve_stage_defect(J::Number, b::Number) = b / J
function solve_stage_defect(J, b)
    correction = solve(LinearProblem(J, b))
    return SciMLBase.successful_retcode(correction) ? correction.u : nothing
end

function resolves_stage_defect(J::Number, dz::Number, b::Number, roundoff, slack = false)
    return abs(J * dz - b) <= abs(b) / 2 + slack
end
function resolves_stage_defect(J, dz, b, roundoff, slack = false)
    predicted = J * dz
    return all(eachindex(b)) do i
        allowance = roundoff * sum(j -> abs(J[i, j] * dz[j]), axes(J, 2))
        isfinite(allowance) && abs(predicted[i] - b[i]) <= abs(b[i]) / 2 + allowance + slack
    end
end

function resolves_stage_defect(J::SparseMatrixCSC, dz, b, roundoff, slack = false)
    predicted = J * dz
    allowance = zero(abs.(predicted))
    rows, values = rowvals(J), nonzeros(J)
    for j in axes(J, 2), index in nzrange(J, j)
        allowance[rows[index]] += abs(values[index] * dz[j])
    end
    return all(eachindex(b)) do i
        isfinite(allowance[i]) &&
            abs(predicted[i] - b[i]) <= abs(b[i]) / 2 + roundoff * allowance[i] + slack
    end
end

function current_stage_jacobian(nlsolver::NLSolver{<:NonlinearSolveAlg, iip}, integrator, fu, linsolve = nothing) where {iip}
    f = SciMLBase.unwrapped_f(integrator.f)
    if f.jac_prototype isa AbstractSciMLOperator && !(f isa DAEFunction)
        integrator.stats.njacs += 1
        return operator_stage_jacobian(nlsolver, integrator, f, linsolve)
    end
    if SciMLBase.has_jac(f) && !(f.jac_prototype isa AbstractSciMLOperator)
        integrator.stats.njacs += 1
        return analytic_stage_jacobian(Val(iip), nlsolver, integrator, f)
    end
    prob = raw_stage_problem(nlsolver, integrator)
    alg = nlsolver.alg.alg
    # A reused `W` comes from the integrator's own differentiation, not the inner solver's.
    reuses_W = nlsolver.cache.W !== nothing
    autodiff = NonlinearSolveBase.select_jacobian_autodiff(
        prob, reuses_W ? ADTypes.dense_ad(alg_autodiff(integrator.alg)) : alg.autodiff
    )
    stats = SciMLBase.NLStats(0, 0, 0, 0, 0)
    jvp_autodiff = vjp_autodiff = nothing
    if linsolve !== nothing
        jvp_backend = reuses_W ? autodiff : alg.jvp_autodiff
        if jvp_backend === nothing && (
                autodiff isa AutoFiniteDiff ||
                    ADTypes.mode(autodiff) isa Union{ADTypes.ForwardMode, ADTypes.ForwardOrReverseMode}
            )
            jvp_backend = autodiff
        end
        jvp_autodiff = NonlinearSolveBase.select_forward_mode_autodiff(prob, jvp_backend)
        vjp_autodiff = NonlinearSolveBase.select_reverse_mode_autodiff(prob, alg.vjp_autodiff)
    end
    jac = NonlinearSolveBase.construct_jacobian_cache(
        prob, alg, prob.f, fu; stats, autodiff, jvp_autodiff, vjp_autodiff, linsolve
    )
    J = jac(prob.u0)
    integrator.stats.njacs += stats.njacs
    return J
end

function operator_stage_jacobian(nlsolver, integrator, f, linsolve)
    (; ztmp, tmp, γ, α, method, cache) = nlsolver
    (; invγdt, tstep) = cache
    J = deepcopy(f.jac_prototype)
    J isa AbstractMatrix && (J = MatrixOperator(J; update_func! = f.jac))
    update_coefficients!(J, compute_ustep(tmp, γ, ztmp, method), integrator.p, tstep)
    linsolve === nothing && (J = convert(AbstractMatrix, J))
    if method === COEFFICIENT_MULTISTEP
        return J - (α * invγdt) * f.mass_matrix
    end
    return (integrator.dt * γ * invγdt) * J - invγdt * f.mass_matrix
end

function analytic_stage_jacobian(iip, nlsolver, integrator, f)
    (; ztmp, tmp, γ, α, method, cache) = nlsolver
    (; invγdt, tstep) = cache
    u = compute_ustep(tmp, γ, ztmp, method)
    J = evaluate_stage_jacobian(iip, f, u, u, integrator.p, tstep)
    if method === COEFFICIENT_MULTISTEP
        return J - (α * invγdt) * f.mass_matrix
    end
    return (integrator.dt * γ * invγdt) * J - invγdt * f.mass_matrix
end

function analytic_stage_jacobian(iip, nlsolver, integrator, f::DAEFunction)
    (; ztmp, tmp, α, cache) = nlsolver
    (; invγdt, tstep) = cache
    u = get_dae_uprev(integrator, integrator.uprev) .+ ztmp
    du = @. (tmp + α * ztmp) * invγdt
    return evaluate_stage_jacobian(iip, f, u, du, u, integrator.p, α * invγdt, tstep)
end

evaluate_stage_jacobian(::Val{false}, f, u, args...) = f.jac(args...)
function evaluate_stage_jacobian(::Val{true}, f, u, args...)
    prototype = f.jac_prototype
    J = prototype === nothing ? ArrayInterface.zeromatrix(u) : copy(prototype)
    f.jac(J, args...)
    return J
end

function stage_jacobian_prototype(f)
    prototype = f.jac_prototype
    prototype isa SparseMatrixCSC || return nothing
    f isa DAEFunction && return prototype
    mass = f.mass_matrix
    pattern = copy(prototype)
    fill!(nonzeros(pattern), one(eltype(pattern)))
    mass isa UniformScaling && return pattern + one(eltype(pattern)) * I
    mass isa Union{SparseMatrixCSC, LinearAlgebra.Diagonal} || return nothing
    mass_pattern = copy(sparse(mass))
    fill!(nonzeros(mass_pattern), one(eltype(mass_pattern)))
    return pattern + mass_pattern
end

function raw_stage_problem(nlsolver::NLSolver{<:NonlinearSolveAlg, iip}, integrator) where {iip}
    (; ztmp, tmp, γ, α, method, cache) = nlsolver
    (; f, p, dt, uprev) = integrator
    (; tstep, invγdt) = cache
    f = SciMLBase.unwrapped_f(f)
    jac_prototype = stage_jacobian_prototype(f)
    if f isa DAEFunction
        base = get_dae_uprev(integrator, uprev)
        params = (tmp, α, tstep, invγdt, p, base, f)
        nlf = NonlinearFunction{iip}(iip ? raw_daenlf! : oopdaenlf; jac_prototype)
        return NonlinearProblem(nlf, ztmp, params)
    end
    params = (tmp, γ, α, tstep, invγdt, method, p, dt, f)
    nlf = NonlinearFunction{iip}(iip ? raw_odenlf! : oopodenlf; jac_prototype)
    return NonlinearProblem(nlf, ztmp, params)
end

function raw_odenlf!(out, z, p)
    tmp, γ, α, tstep, invγdt, method, ode_p, dt, f = p
    return _compute_rhs!(
        tmp, out, similar(out), γ, α, tstep, similar(out), invγdt, method, ode_p, dt, f, z
    )[1]
end

function raw_daenlf!(out, z, p)
    tmp, α, tstep, invγdt, dae_p, uprev, f = p
    _compute_rhs!(tmp, similar(out), similar(out), α, tstep, out, invγdt, dae_p, uprev, f, z)
    return out
end

evaluate_raw_stage(prob::NonlinearProblem{<:Any, false}) = prob.f(prob.u0, prob.p)
function evaluate_raw_stage(prob::NonlinearProblem{<:Any, true})
    fu = similar(prob.u0)
    prob.f(fu, prob.u0, prob.p)
    return fu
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
    nlsolver.status = if check_div′
        Divergence
    elseif checks_exhausted_stage(nlsolver)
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
        if maxiters > 0 && exhausted_stage_solved(nlsolver, integrator)
            apply_step!(nlsolver, integrator)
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
