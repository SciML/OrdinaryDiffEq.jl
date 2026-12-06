function initialize!(integrator, cache::ExplicitRKConstantCache)
    # When a B_interp matrix is present we keep every stage derivative in
    # integrator.k so the dense-output addsteps! is a no-op (no re-evaluation
    # of f). Otherwise only the two FSAL endpoints are needed for the Hermite
    # fallback.
    integrator.kshortsize = isnothing(cache.B_interp) ? 2 : cache.stages
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)

    # Avoid undefined entries if k is an array of arrays
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = integrator.fsalfirst
    @inbounds for i in 2:(integrator.kshortsize - 1)
        integrator.k[i] = zero(integrator.fsalfirst)
    end
    integrator.k[integrator.kshortsize] = integrator.fsallast
    return nothing
end

# Componentwise quotient of the stiffness estimate when some state difference `Δu`
# is zero. Such a difference may have rounded to zero against a large state while
# the derivative moved with another component. `δu`, the same difference taken
# from the stage increments before they are added to the state, then stands in
# for it if it exceeds `ρ`, a bound on its roundoff. Adding `ρ` to the denominator
# keeps the quotient no larger than with the exact difference of the increments.
# The largest observed state difference `Δumax` (see `stiffness_floor`) bounds that
# denominator below: a derivative that moved with another, larger displacement is
# measured against it, and the recovered quotient is at most the max-norm quotient
# |Δk|∞ / |Δu|∞ rather than a rate against a small displacement of its own.
# Otherwise the component contributes zero, as it does when both differences
# vanish (0/0), and the other components carry the estimate. A non-finite
# derivative difference still propagates. The checks come before any division,
# which throws for 0//0 with exact types such as `Rational`.
@inline function stiffness_quotient(Δk, Δu, δu, ρ, Δumax)
    stiffness_iszero(Δu) || return Δk / Δu
    isfinite(Δk) || return Δk / oneunit(Δu)
    abs(δu) > ρ || return zero(Δk) / oneunit(Δu)
    d = abs(δu) + ρ
    return Δk / (Δumax === nothing ? d : max(d, Δumax))
end

# Whether a state difference counts as zero above. A dual number counts by its
# value: where the value rounds to zero its partials need not, and dividing by it
# would give an infinite rate.
stiffness_iszero(Δu) = iszero(SciMLBase.value(Δu))

# `Δumax` for `stiffness_quotient`: the largest observed state difference, for arrays
# of one concrete number type, whose components share a unit and can be compared.
# `nothing` otherwise, which leaves the recovered denominator unbounded below. Exact
# number types skip the reduction: there `δu == Δu`, so no component is recovered.
stiffness_floor(Δu::AbstractArray{T}) where {T <: Number} =
    isconcretetype(T) && !stiffness_isexact(T) ? maximum(abs, Δu) : nothing
stiffness_floor(Δu) = nothing

# Componentwise bound on the roundoff of `δu = dt * (utilde_last - utilde_penultimate)`:
# twice the stage count times the unit roundoff times `|dt|` times the absolute
# stage terms of both increments. Zero for exact number types such as `Rational`,
# also with units: the precision comes from the unitless number type.
function stiffness_roundoff(A, kk, dt, stages)
    T = typeof(zero(eltype(A)) * abs(zero(eltype(kk[1]))))
    e = 2 * stages * stiffness_eps(T) * abs(dt)
    ρ = (e * (abs(A[1, end]) + abs(A[1, end - 1]))) .* abs.(kk[1])
    iszero(e) && return ρ
    for j in 2:(stages - 1)
        ρ = ρ .+ (e * (abs(A[j, end]) + abs(A[j, end - 1]))) .* abs.(kk[j])
    end
    return ρ
end
# The unitless number type of `T`: `T` itself if real, without building `one(T)`
# (which allocates for `BigInt`), else the type of `one(T)`, which drops units.
stiffness_numbertype(::Type{T}) where {T} = T <: Real ? T : typeof(one(T))
stiffness_isexact(::Type{T}) where {T} = stiffness_numbertype(T) <: Union{Integer, Rational}
function stiffness_eps(::Type{T}) where {T}
    N = stiffness_numbertype(T)
    return stiffness_isexact(N) ? zero(N) : eps(N)
end

@muladd function perform_step!(
        integrator, cache::ExplicitRKConstantCache,
        repeat_step = false
    )
    (; t, dt, uprev, u, f, p) = integrator
    alg = unwrap_alg(integrator, false)
    (; A, c, α, αEEst, stages, B_interp) = cache
    (; kk) = cache

    # Calc First
    kk[1] = integrator.fsalfirst

    # Calc Middle
    # `u_penultimate` is the state the second-to-last stage is evaluated at and
    # `utilde_penultimate` its increment, both kept for the stiffness estimate
    # below. Each stage sum starts from its first term rather than from zero, so
    # keeping the increment adds no array.
    u_penultimate = uprev
    utilde_penultimate = zero(kk[1])
    for i in 2:(stages - 1)
        utilde = A[1, i] * kk[1]
        for j in 2:(i - 1)
            utilde = utilde + A[j, i] * kk[j]
        end
        utilde_penultimate = utilde
        u_penultimate = uprev + dt * utilde
        kk[i] = f(u_penultimate, p, t + c[i] * dt)
    end

    #Calc Last
    utilde_last = A[1, end] * kk[1]
    for j in 2:(stages - 1)
        utilde_last = utilde_last + A[j, end] * kk[j]
    end
    u_beforefinal = uprev + dt * utilde_last
    kk[end] = f(u_beforefinal, p, t + c[end] * dt)
    integrator.stats.nf += stages - 1
    integrator.fsallast = kk[end] # Uses fsallast as temp even if not fsal

    # Accumulate Result
    accum = α[1] * kk[1]
    for i in 2:stages
        accum = accum + α[i] * kk[i]
    end
    u = uprev + dt * accum

    if integrator.alg isa CompositeAlgorithm
        # Hairer II, page 22 modified to use Inf norm. An FSAL tableau whose
        # last two stages share a time has `u == u_beforefinal`, so divide by
        # the difference of the states those two stages were evaluated at,
        # componentwise as in the in-place path. Where that difference is zero,
        # possibly rounded, the one recovered from the stage increments can
        # stand in, bounded below by the largest observed difference (see
        # `stiffness_quotient`).
        n = if isfsal(alg.tableau) && c[end] == c[end - 1]
            Δu = u_beforefinal .- u_penultimate
            if any(stiffness_iszero, Δu)
                ρ = stiffness_roundoff(A, kk, dt, stages)
                maximum(
                    abs.(
                        stiffness_quotient.(
                            kk[end] .- kk[end - 1], Δu,
                            dt .* (utilde_last .- utilde_penultimate), ρ,
                            stiffness_floor(Δu)
                        )
                    )
                )
            else
                maximum(abs.((kk[end] .- kk[end - 1]) ./ Δu))
            end
        else
            maximum(abs.((kk[end] .- kk[end - 1]) / (u .- u_beforefinal)))
        end
        integrator.eigen_est = integrator.opts.internalnorm(n, t)
    end

    has_limiter = integrator.opts.stage_limiter! !== trivial_limiter!
    if has_limiter
        integrator.opts.stage_limiter!(u, integrator, p, t + dt)
        integrator.fsallast = f(u, p, t + dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    elseif !isfsal(alg.tableau)
        integrator.fsallast = f(u, p, t + dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end

    if integrator.opts.adaptive
        utilde = αEEst[1] .* kk[1]
        for i in 2:stages
            utilde = utilde + αEEst[i] * kk[i]
        end
        atmp = calculate_residuals(
            dt * utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end

    if isnothing(B_interp)
        integrator.k[1] = integrator.fsalfirst
        integrator.k[2] = integrator.fsallast
    else
        # Retain the stage derivatives so dense-output addsteps! is a no-op
        # rather than re-evaluating f for every stage.
        @inbounds for i in 1:stages
            integrator.k[i] = kk[i]
        end
    end
    integrator.u = u
    return nothing
end

function initialize!(integrator, cache::ExplicitRKCache)
    # With a B_interp matrix, point integrator.k at the stage buffers so dense
    # output uses the already-computed stages instead of re-evaluating f in
    # addsteps! (same pattern as the hardcoded RK methods). Otherwise only the
    # two FSAL endpoints are needed for the Hermite fallback.
    if isnothing(cache.tab.B_interp)
        integrator.kshortsize = 2
        resize!(integrator.k, integrator.kshortsize)
        integrator.k[1] = integrator.fsalfirst
        integrator.k[2] = integrator.fsallast
    else
        integrator.kshortsize = cache.tab.stages
        resize!(integrator.k, integrator.kshortsize)
        @inbounds for i in 1:(integrator.kshortsize)
            integrator.k[i] = cache.kk[i]
        end
    end
    integrator.f(integrator.fsalfirst, integrator.uprev, integrator.p, integrator.t) # Pre-start fsal
    return OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
end

@generated function accumulate_explicit_stages!(
        out, A, uprev, kk, dt, ::Val{s},
        ::Val{r} = Val(s)
    ) where {s, r}
    if s == 1
        return :(@muladd @.. broadcast = false out = uprev + dt * kk[1])
    elseif s == 2
        # Note that `A` is transposed
        return :(@muladd @.. broadcast = false out = uprev + dt * (A[1, $r] * kk[1]))
    else
        expr = :(
            @muladd @.. broadcast = false out = uprev +
                dt * (A[1, $r] * kk[1] + A[2, $r] * kk[2])
        )
        acc = expr.args[end].args[end].args[end].args[end].args[end].args
        for i in 3:(s - 1)
            push!(acc, :(A[$i, $r] * kk[$i]))
        end
        return expr
    end
end

@generated function accumulate_EEst!(out, αEEst, kk, dt, ::Val{s}) where {s}
    if s == 1
        return :(@muladd @.. broadcast = false out = dt * (αEEst[1] * kk[1]))
    else
        expr = :(@muladd @.. broadcast = false out = dt * (αEEst[1] * kk[1] + αEEst[2] * kk[2]))
        acc = expr.args[end].args[end].args[end].args[end].args
        for i in 3:s
            push!(acc, :(αEEst[$i] * kk[$i]))
        end
        return expr
    end
end

function accumulate_EEst!(out, αEEst, utilde, kk, dt, stages)
    @.. broadcast = false utilde = αEEst[1] * kk[1]
    for i in 2:stages
        @.. broadcast = false utilde = utilde + αEEst[i] * kk[i]
    end
    return @.. broadcast = false out = dt * utilde
end

@muladd function compute_stages!(
        f::F, A, c, utilde, u, tmp, uprev, kk, p, t, dt,
        stages::Integer
    ) where {F}
    # Middle
    for i in 2:(stages - 1)
        @.. broadcast = false utilde = zero(eltype(kk[1]))
        for j in 1:(i - 1)
            @.. broadcast = false utilde = utilde + A[j, i] * kk[j]
        end
        @.. broadcast = false tmp = uprev + dt * utilde
        f(kk[i], tmp, p, t + c[i] * dt)
    end

    #Last
    @.. broadcast = false utilde = zero(eltype(kk[1]))
    for j in 1:(stages - 1)
        @.. broadcast = false utilde = utilde + A[j, end] * kk[j]
    end
    @.. broadcast = false u = uprev + dt * utilde
    f(kk[end], u, p, t + c[end] * dt) #fsallast is tmp even if not fsal
    return nothing
end

@generated function compute_stages!(
        f::F, A, c, u, tmp, uprev, kk, p, t, dt,
        ::Val{s}
    ) where {F, s}
    return quote
        Base.@nexprs $(s - 2) i′ -> begin
            i = i′ + 1
            accumulate_explicit_stages!(tmp, A, uprev, kk, dt, Val(i))
            f(kk[i], tmp, p, t + c[i] * dt)
        end
        accumulate_explicit_stages!(u, A, uprev, kk, dt, Val(s))
        f(kk[s], u, p, t + c[end] * dt)
    end
end

function runtime_split_stages!(
        f::F, A, c, utilde, u, tmp, uprev, kk, p, t, dt,
        stages::Integer
    ) where {F}
    return Base.@nif 17 (s -> (s == stages)) (
        s -> compute_stages!(
            f, A, c, u, tmp, uprev, kk, p, t,
            dt, Val(s)
        )
    ) (
        s -> compute_stages!(
            f,
            A,
            c,
            utilde,
            u,
            tmp,
            uprev,
            kk,
            p,
            t,
            dt,
            stages
        )
    )
end

function accumulate_fsal!(u, α, utilde, uprev, kk, dt, stages)
    @.. broadcast = false utilde = α[1] * kk[1]
    for i in 2:stages
        @.. broadcast = false utilde = utilde + α[i] * kk[i]
    end
    return @.. broadcast = false u = uprev + dt * utilde
end

function runtime_split_fsal!(out, A, utilde, uprev, kk, dt, stages)
    return Base.@nif 17 (s -> (s == stages)) (
        s -> accumulate_explicit_stages!(
            out, A, uprev, kk, dt,
            Val(s + 1), Val(1)
        )
    ) (
        s -> accumulate_fsal!(
            out,
            A,
            utilde,
            uprev,
            kk,
            dt,
            stages
        )
    )
end

function runtime_split_EEst!(tmp, αEEst, utilde, kk, dt, stages)
    return Base.@nif 17 (s -> (s == stages)) (s -> accumulate_EEst!(tmp, αEEst, kk, dt, Val(s))) (
        s -> accumulate_EEst!(
            tmp,
            αEEst,
            utilde,
            kk,
            dt,
            stages
        )
    )
end

@muladd function perform_step!(integrator, cache::ExplicitRKCache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    alg = unwrap_alg(integrator, false)
    # αEEst is `α - αEEst`
    (; A, c, α, αEEst, stages) = cache.tab
    (; kk, utilde, tmp, atmp) = cache

    runtime_split_stages!(f, A, c, utilde, u, tmp, uprev, kk, p, t, dt, stages)
    integrator.stats.nf += stages - 1

    #Accumulate
    if !isfsal(alg.tableau)
        runtime_split_fsal!(u, α, utilde, uprev, kk, dt, stages)
    end

    if integrator.alg isa CompositeAlgorithm
        # Hairer II, page 22 modified to use Inf norm
        @.. broadcast = false utilde = abs((kk[end] - kk[end - 1]) / (u - tmp))
        integrator.eigen_est = integrator.opts.internalnorm(norm(utilde, Inf), t)
    end

    has_limiter = integrator.opts.stage_limiter! !== trivial_limiter!
    if has_limiter
        integrator.opts.stage_limiter!(u, integrator, p, t + dt)
        f(integrator.fsallast, u, p, t + dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    elseif !isfsal(alg.tableau)
        f(integrator.fsallast, u, p, t + dt)
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    end

    if integrator.opts.adaptive
        runtime_split_EEst!(tmp, αEEst, utilde, kk, dt, stages)
        calculate_residuals!(
            atmp, tmp, uprev, u,
            integrator.opts.abstol, integrator.opts.reltol,
            integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end
end

# ============================================================================
# Generic RK interpolation utilities
# ============================================================================

@inline function falling_factorial(n::Integer, k::Integer)
    result = one(n)
    for j in 0:(k - 1)
        result *= (n - j)
    end
    return result
end

"""
    eval_poly_derivative(Θ, coeffs, order::Int)

Evaluate the k-th derivative of a polynomial at Θ using Horner's method.
coeffs[j] is the coefficient of Θ^(j-1).
"""
@inline function eval_poly_derivative(Θ, coeffs, order::Int)
    n = length(coeffs)
    if n <= order
        return zero(eltype(coeffs)) * zero(Θ)
    end

    if order == 0
        result = coeffs[n]
        for i in (n - 1):-1:1
            result = muladd(Θ, result, coeffs[i])
        end
        return result
    else
        result = coeffs[n] * falling_factorial(n - 1, order)
        for j in (n - 1):-1:(order + 1)
            multiplier = falling_factorial(j - 1, order)
            result = muladd(Θ, result, coeffs[j] * multiplier)
        end
        return result
    end
end

"""
    generic_rk_interpolant(Θ, dt, y₀, k, B_interp; idxs = nothing, order = 0)

Evaluate the dense-output polynomial for an explicit Runge-Kutta method.
`B_interp` contains one coefficient row per stage and `Θ` is the normalized
time within the step.

# Arguments

- `Θ`: Normalized position in the step.
- `dt`: Step size.
- `y₀`: State at the beginning of the step.
- `k`: Stage derivatives.
- `B_interp`: Dense-output coefficient matrix.

# Keywords

- `idxs`: Optional component or index selection applied to `y₀` and `k`.
- `order`: Derivative order to evaluate. `0` returns the interpolated state.

# Returns

The interpolated state, or the requested derivative, at `Θ`.

# Examples

```julia
using OrdinaryDiffEqExplicitRK

# Solver internals call this with a method tableau and stage derivatives.
generic_rk_interpolant(0.5, 0.1, y₀, k, B_interp)
```
"""
function generic_rk_interpolant(Θ, dt, y₀, k, B_interp; idxs = nothing, order = 0)
    if isnothing(B_interp)
        throw(DerivativeOrderNotPossibleError())
    end

    nstages = size(B_interp, 1)

    if isempty(k) || nstages == 0
        throw(DerivativeOrderNotPossibleError())
    end

    inv_dt_factor = order <= 1 ? one(dt) : inv(dt)^(order - 1)

    b1 = eval_poly_derivative(Θ, @view(B_interp[1, :]), order)
    return if isnothing(idxs)
        interp_sum = k[1] * b1
        for i in 2:nstages
            bval = eval_poly_derivative(Θ, @view(B_interp[i, :]), order)
            interp_sum = interp_sum + k[i] * bval
        end
        if order == 0
            y₀ + dt * interp_sum
        else
            interp_sum * inv_dt_factor
        end
    else
        interp_sum = k[1][idxs] * b1
        for i in 2:nstages
            bval = eval_poly_derivative(Θ, @view(B_interp[i, :]), order)
            interp_sum = interp_sum + k[i][idxs] * bval
        end
        if order == 0
            y₀[idxs] + dt * interp_sum
        else
            interp_sum * inv_dt_factor
        end
    end
end

# Single-pass in-place interpolant for a statically known stage count: the
# stage contributions are summed inside one fused broadcast instead of one
# broadcast per stage (which walked `out` `nstages` times).
@generated function fused_rk_interpolant!(
        out, Θ, dt, y₀, k, B_interp, inv_dt_factor, order, ::Val{ns}
    ) where {ns}
    bexprs = Any[
        :($(Symbol(:b_, i)) = eval_poly_derivative(Θ, @view(B_interp[$i, :]), order))
            for i in 1:ns
    ]
    kterms = Any[:(k[$i] * $(Symbol(:b_, i))) for i in 1:ns]
    ksum = length(kterms) == 1 ? kterms[1] : Expr(:call, :+, kterms...)
    return quote
        $(bexprs...)
        if order == 0
            @.. broadcast = false out = y₀ + dt * $ksum
        else
            @.. broadcast = false out = ($ksum) * inv_dt_factor
        end
        return out
    end
end

function fused_rk_interpolant_fallback!(out, Θ, dt, y₀, k, B_interp, inv_dt_factor, order, nstages)
    if order == 0
        @.. broadcast = false out = y₀
        for i in 1:nstages
            bi_i = eval_poly_derivative(Θ, @view(B_interp[i, :]), order)
            @.. broadcast = false out += dt * k[i] * bi_i
        end
    else
        @.. broadcast = false out = zero(eltype(out))
        for i in 1:nstages
            bi_i = eval_poly_derivative(Θ, @view(B_interp[i, :]), order)
            @.. broadcast = false out += k[i] * bi_i
        end
        @.. broadcast = false out *= inv_dt_factor
    end
    return out
end

@inline function fused_rk_interpolant_split!(out, Θ, dt, y₀, k, B_interp, inv_dt_factor, order, nstages)
    return Base.@nif 17 (s -> s == nstages) (
        s -> fused_rk_interpolant!(out, Θ, dt, y₀, k, B_interp, inv_dt_factor, order, Val(s))
    ) (
        s -> fused_rk_interpolant_fallback!(out, Θ, dt, y₀, k, B_interp, inv_dt_factor, order, nstages)
    )
end

# Scalar-indexed stage accumulation shared by the value (order0) and
# derivative forms; the derivative result is scaled by inv_dt_factor by the
# caller. `out[j]` accumulates component `idxs[j]`; all indexing is under
# @inbounds and must be validated by the caller.
@inline function indexed_rk_interpolant_stages!(
        out, Θ, dt, y₀, k, B_interp, idxs, order, nstages, ::Val{order0}
    ) where {order0}
    if order0
        @inbounds for (j, idx) in zip(eachindex(out), idxs)
            out[j] = y₀[idx]
        end
    else
        @inbounds for j in eachindex(out)
            out[j] = zero(eltype(out))
        end
    end
    for i in 1:nstages
        bval = eval_poly_derivative(Θ, @view(B_interp[i, :]), order)
        @inbounds for (j, idx) in zip(eachindex(out), idxs)
            out[j] += order0 ? dt * k[i][idx] * bval : k[i][idx] * bval
        end
    end
    return out
end

"""
    generic_rk_interpolant!(
        out, Θ, dt, y₀, k, B_interp;
        idxs = nothing, order = 0
    )

Evaluate the dense-output polynomial for an explicit Runge-Kutta method into
the preallocated `out` array.

# Arguments

- `out`: Destination array for the selected state components.
- `Θ`: Normalized position in the step.
- `dt`: Step size.
- `y₀`: State at the beginning of the step.
- `k`: Stage derivatives.
- `B_interp`: Dense-output coefficient matrix.

# Keywords

- `idxs`: Optional component or index selection applied to `y₀` and `k`.
- `order`: Derivative order to evaluate. `0` writes the interpolated state.

# Returns

The same `out` array after it has been populated.

# Examples

```julia
using OrdinaryDiffEqExplicitRK

# Solver internals pass the preallocated output and interpolation workspace.
generic_rk_interpolant!(out, 0.5, 0.1, y₀, k, B_interp)
```
"""
function generic_rk_interpolant!(out, Θ, dt, y₀, k, B_interp; idxs = nothing, order = 0)
    if isnothing(B_interp)
        throw(DerivativeOrderNotPossibleError())
    end

    nstages = size(B_interp, 1)

    if isempty(k) || nstages == 0
        throw(DerivativeOrderNotPossibleError())
    end

    inv_dt_factor = order <= 1 ? one(dt) : inv(dt)^(order - 1)

    if isnothing(idxs)
        fused_rk_interpolant_split!(out, Θ, dt, y₀, k, B_interp, inv_dt_factor, order, nstages)
    else
        # Weights are evaluated at the point of use so that Θ (and hence the
        # weights) may be non-Float64, e.g. a ForwardDiff.Dual when
        # differentiating through the interpolation point.
        if out isa Array && idxs isa AbstractVector{<:Integer} &&
                !(idxs isa AbstractVector{Bool})
            # `out` is indexed like `idxs` (out[j] corresponds to component
            # idxs[j]); scalar indexing avoids a SubArray view per stage.
            checkbounds(y₀, idxs)
            for ki in k
                axes(ki) == axes(y₀) ||
                    throw(DimensionMismatch("stage derivative axes $(axes(ki)) do not match state axes $(axes(y₀))"))
            end
            length(out) == length(idxs) ||
                throw(DimensionMismatch("output length $(length(out)) does not match the $(length(idxs)) requested components"))
            indexed_rk_interpolant_stages!(
                out, Θ, dt, y₀, k, B_interp, idxs, order, nstages, Val(order == 0)
            )
            if order != 0
                @.. broadcast = false out *= inv_dt_factor
            end
        else
            if order == 0
                @views @.. broadcast = false out = y₀[idxs]
                for i in 1:nstages
                    bval = eval_poly_derivative(Θ, @view(B_interp[i, :]), order)
                    @views @.. broadcast = false out += dt * k[i][idxs] * bval
                end
            else
                @.. broadcast = false out = zero(eltype(out))
                for i in 1:nstages
                    bval = eval_poly_derivative(Θ, @view(B_interp[i, :]), order)
                    @views @.. broadcast = false out += k[i][idxs] * bval
                end
                @.. broadcast = false out *= inv_dt_factor
            end
        end
    end
    return out
end
