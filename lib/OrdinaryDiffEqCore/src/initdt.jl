# =============================================================================
# Initial timestep estimation.
# Internal functions _ode_initdt_iip/_ode_initdt_oop implement the algorithm.
#
# When g !== nothing (stochastic), uses Hairer-Wanner with diffusion terms:
#   d₁ uses max(|f₀±3g₀|)/sk instead of f₀/sk
#   d₂ uses max(|Δf±ΔgMax|)/sk instead of Δf/sk
#
# When g === nothing (deterministic), uses CVODE CVHin algorithm
# (Hindmarsh et al., 2005) with order-dependent refinement:
#   Component-wise iterative with geometric mean of bounds,
#   step size formula h ~ (2/yddnrm)^(1/(p+1))
# =============================================================================

# Coerce `a == b` to a scalar `Bool`. Some array wrappers (notably PyCall
# `PyObject` of arrays — JuliaPy/PyCall.jl#900) return `Vector{Bool}` from `==`,
# which is not valid in a boolean context. See OrdinaryDiffEq.jl#1402.
@inline function _bool_equal(a, b)
    r = a == b
    return r isa Bool ? r : all(r)
end

# A first guess below machine epsilon falls back only if the refined step is tiny too, so a
# well-scaled Float32 problem keeps its refined step.
function _fallback_if_tiny(dt, tiny_first, tdir, smalldt, dtmin, integrator)
    _tType = typeof(dt)
    if tiny_first && (!isfinite(dt) || abs(dt) < 10eps(_tType) * oneunit(_tType))
        result_dt = tdir * max(smalldt, dtmin)
        @SciMLMessage(
            lazy"Initial timestep too small (near machine epsilon), using default: dt = $(result_dt)",
            integrator.opts.verbose, :dt_epsilon
        )
        return result_dt
    end
    return dt
end


# Same epsilon fallback as the Hairer-Wanner path: a near-floor step below
# machine precision is replaced by the default small step, still respecting
# `dtmax`.
function _cvhin_tiny_fallback(h0, smalldt, dtmin, dtmax_tdir, _fType, oneunit_tType)
    if typeof(one(_fType)) <: AbstractFloat &&
            abs(h0) < 10eps(_fType) * oneunit_tType
        return max(convert(_fType, dtmin), min(convert(_fType, smalldt), abs(dtmax_tdir)))
    end
    return h0
end

# Remaining span from the integrator (updated by `reinit!`), falling back to the
# problem's tspan for integrators that do not track it.
_initdt_tdist(prob, integrator) = abs(prob.tspan[2] - prob.tspan[1])
function _initdt_tdist(prob, integrator::ODEIntegrator)
    return abs(integrator.tspan_end - integrator.t)
end

# The span floor on the upper bound is only meaningful when the restrictive
# component's state is within its tolerance; otherwise it can overshoot the
# RHS domain.
function _tolerance_dominated(u0, sk)
    u0 isa Number && return abs(u0) <= abs(sk)
    return any(abs.(u0) .<= abs.(sk))
end

# Startup-estimate selector. Methods whose established startup policy must be
# preserved extend this with `false`, keeping the Hairer-Wanner estimate.
use_cvhin_initdt(integrator::SciMLBase.AbstractODEIntegrator) = use_cvhin_initdt(integrator.alg)
use_cvhin_initdt(alg) = true

@muladd function _ode_initdt_iip(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob, g, noise_prototype, order, integrator
    )
    _tType = eltype(t)
    f = prob.f
    p = integrator.p
    oneunit_tType = oneunit(t)
    dtmax_tdir = tdir * dtmax

    dtmin = nextfloat(max(integrator.opts.dtmin, convert(_tType, oneunit_tType * eps(SciMLBase.value(t)))))
    smalldt = max(dtmin, convert(_tType, oneunit_tType * 1 // 10^(6)))

    if integrator.isdae
        result_dt = tdir * max(smalldt, dtmin)
        @SciMLMessage(
            lazy"Using default small timestep for DAE: dt = $(result_dt)",
            integrator.opts.verbose, :shampine_dt
        )
        return result_dt
    end

    # With zero continuous states there is nothing to estimate from (and indexing
    # into the empty state would throw), so fall back to a finite default dt.
    if isempty(u0)
        result_dt = tdir * max(smalldt, dtmin)
        @SciMLMessage(
            lazy"Empty initial state, using default small timestep: dt = $(result_dt)",
            integrator.opts.verbose, :shampine_dt
        )
        return result_dt
    end

    if eltype(u0) <: Number && !(integrator.alg isa CompositeAlgorithm)
        cache = get_tmp_cache(integrator)
        sk = first(cache)
        if u0 isa Array && abstol isa Number && reltol isa Number
            @inbounds @simd ivdep for i in eachindex(u0)
                sk[i] = abstol + internalnorm(u0[i], t) * reltol
            end
        else
            @.. broadcast = false sk = abstol + internalnorm(u0, t) * reltol
        end
    else
        if u0 isa Array && abstol isa Number && reltol isa Number
            sk = similar(u0, typeof(internalnorm(first(u0), t) * reltol))
            @inbounds @simd ivdep for i in eachindex(u0)
                sk[i] = abstol + internalnorm(u0[i], t) * reltol
            end
        else
            sk = @.. broadcast = false abstol + internalnorm(u0, t) * reltol
        end
    end

    if get_current_isfsal(integrator.alg, integrator.cache) &&
            integrator isa ODEIntegrator
        # Right now DelayDiffEq has issues with fsallast not being initialized
        f₀ = integrator.fsallast
        f(f₀, u0, p, t)
    else
        # TODO: use more caches
        # When time is unitless, `f` writes `du` with `eltype(u0)` and the
        # FunctionWrapper signature emitted by `promote_f` reflects that. Dividing
        # by `oneunit_tType` is only meaningful for unit-aware time (e.g. Unitful);
        # for plain numeric `t` it would spuriously promote (e.g. Float32 / Float64
        # -> Float64) and produce a `du` whose eltype no longer matches the wrapper.
        if recursive_unitless_eltype(u0) === eltype(u0)
            f₀ = zero(u0)
        elseif u0 isa Array && eltype(u0) isa Number
            T = eltype(first(u0) / oneunit_tType)
            f₀ = similar(u0, T)
            fill!(f₀, zero(T))
        else
            f₀ = zero.(u0 ./ oneunit_tType)
        end
        f(f₀, u0, p, t)
    end

    # TODO: use more caches
    #tmp = cache[2]

    if u0 isa Array
        if length(u0) > 0
            T = typeof(u0[1] / sk[1])
        else
            T = promote_type(eltype(u0), eltype(sk))
        end
        tmp = similar(u0, T)
    else
        tmp = @.. broadcast = false u0 / sk
    end

    #=
    Try/catch around the linear solving. This will catch singular matrices defined
    by DAEs and thus we use the _tType(1//10^(6)) default from Hairer. Note that
    this will not always catch singular matrices, an example from Andreas:

    julia> A = fill(rand(), 2, 2)
    2×2 Array{Float64,2}:
     0.637947  0.637947
     0.637947  0.637947

    julia> inv(A)
    2×2 Array{Float64,2}:
      9.0072e15  -9.0072e15
     -9.0072e15   9.0072e15

    The only way to make this more correct is to check

    issingular(A) = rank(A) < min(size(A)...)

    but that would introduce another svdfact in rank (which may not be possible
    anyways if the mass_matrix is not actually an array). Instead we stick to the
    user-chosen factorization. Sometimes this will cause `ftmp` to be absurdly
    large like shown there, but that later gets caught in the quick estimates
    below which then makes it spit out the default

    dt₀ = _tType(1//10^(6))

    so that is a a cheaper way to get to the same place than an svdfact and
    still works for matrix-free definitions of the mass matrix.
    =#

    ftmp = nothing
    if !_is_identity_massmatrix(prob.f.mass_matrix) && (
            !(prob.f isa DynamicalODEFunction) ||
                any(!_is_identity_massmatrix, prob.f.mass_matrix)
        )
        ftmp = zero(f₀)
        try
            integrator.alg.linsolve(ftmp, copy(prob.f.mass_matrix), f₀, true)
            copyto!(f₀, ftmp)
        catch
            result_dt = tdir * max(smalldt, dtmin)
            @SciMLMessage(
                lazy"Mass matrix appears singular, using default small timestep: dt = $(result_dt)",
                integrator.opts.verbose, :near_singular
            )
            return result_dt
        end
    end

    if g !== nothing || !use_cvhin_initdt(integrator)
        # =================================================================
        # HAIRER-WANNER PATH: diffusion terms folded in when `g !== nothing`
        # =================================================================

        if u0 isa Array
            @inbounds @simd ivdep for i in eachindex(u0)
                tmp[i] = u0[i] / sk[i]
            end
        else
            @.. broadcast = false tmp = u0 / sk
        end
        d₀ = internalnorm(tmp, t)

        # d₁: fold in diffusion terms when present
        # Pre-initialize g₀ so JET doesn't flag it as potentially undefined
        g₀ = nothing
        if g !== nothing
            if noise_prototype !== nothing
                g₀ = zero(noise_prototype)
            else
                g₀ = zero(u0)
            end
            g(g₀, u0, p, t)
            g₀ .*= 3
            d₁ = internalnorm(
                max.(internalnorm.(f₀ .+ g₀, t), internalnorm.(f₀ .- g₀, t)) ./ sk, t
            )
        else
            if u0 isa Array
                @inbounds @simd ivdep for i in eachindex(u0)
                    tmp[i] = f₀[i] / sk[i] * oneunit_tType
                end
            else
                @.. broadcast = false tmp = f₀ / sk * oneunit_tType
            end
            d₁ = internalnorm(tmp, t)
        end

        # Better than checking any(x->any(isnan, x), f₀)
        # because it also checks if partials are NaN
        # https://discourse.julialang.org/t/incorporating-forcing-functions-in-the-ode-model/70133/26
        if isnan(d₁)
            @SciMLMessage(
                "First function call produced NaNs. Exiting. Double check that none of the initial conditions, parameters, or timespan values are NaN.",
                integrator.opts.verbose, :init_NaN
            )
            return tdir * dtmin
        end

        dt₀ = ifelse(
            (d₀ < 1 // 10^(5)) |
                (d₁ < 1 // 10^(5)), smalldt,
            convert(
                _tType,
                oneunit_tType * SciMLBase.value(
                    (d₀ / d₁) /
                        100
                )
            )
        )
        dt₀ = min(dt₀, dtmax_tdir)
        tiny_first = typeof(one(_tType)) <: AbstractFloat && dt₀ < 10eps(_tType) * oneunit(_tType)

        dt₀_tdir = tdir * dt₀

        u₁ = zero(u0) # required by DEDataArray

        if u0 isa Array
            @inbounds @simd ivdep for i in eachindex(u0)
                u₁[i] = u0[i] + dt₀_tdir * f₀[i]
            end
        else
            @.. broadcast = false u₁ = u0 + dt₀_tdir * f₀
        end
        f₁ = zero(f₀)
        f(f₁, u₁, p, t + dt₀_tdir)

        if !_is_identity_massmatrix(prob.f.mass_matrix) && (
                !(prob.f isa DynamicalODEFunction) ||
                    any(!_is_identity_massmatrix, prob.f.mass_matrix)
            )
            integrator.alg.linsolve(ftmp, prob.f.mass_matrix, f₁, false)
            copyto!(f₁, ftmp)
        end

        # Constant zone before callback
        # Just return first guess
        # Avoids AD issues
        length(u0) > 0 && _bool_equal(f₀, f₁) &&
            return _fallback_if_tiny(
            tdir * max(dtmin, 100dt₀), tiny_first, tdir, smalldt, dtmin, integrator
        )

        # d₂: fold in diffusion terms when present
        if g !== nothing
            if noise_prototype !== nothing
                g₁ = zero(noise_prototype)
            else
                g₁ = zero(u0)
            end
            g(g₁, u₁, p, t + dt₀_tdir)
            g₁ .*= 3
            ΔgMax = max.(internalnorm.(g₀ .- g₁, t), internalnorm.(g₀ .+ g₁, t))
            d₂ = internalnorm(
                max.(
                    internalnorm.(f₁ .- f₀ .+ ΔgMax, t),
                    internalnorm.(f₁ .- f₀ .- ΔgMax, t)
                ) ./ sk,
                t
            ) / dt₀
        else
            if u0 isa Array
                @inbounds @simd ivdep for i in eachindex(u0)
                    tmp[i] = (f₁[i] - f₀[i]) / sk[i] * oneunit_tType
                end
            else
                @.. broadcast = false tmp = (f₁ - f₀) / sk * oneunit_tType
            end
            d₂ = internalnorm(tmp, t) / dt₀ * oneunit_tType
        end
        # Hairer has d₂ = sqrt(sum(abs2,tmp))/dt₀, note the lack of norm correction

        max_d₁d₂ = max(d₁, d₂)
        if max_d₁d₂ <= 1 // Int64(10)^(15)
            dt₁ = max(convert(_tType, oneunit_tType * 1 // 10^(6)), dt₀ * 1 // 10^(3))
        else
            dt₁ = convert(
                _tType,
                oneunit_tType *
                    SciMLBase.value(
                    10.0^(-(2 + log10(max_d₁d₂)) / order)
                )
            )
        end
        return _fallback_if_tiny(
            tdir * max(dtmin, min(100dt₀, dt₁, dtmax_tdir)), tiny_first, tdir, smalldt, dtmin,
            integrator
        )
    else
        # =================================================================
        # DETERMINISTIC PATH: CVHin with order dependence
        # Based on SUNDIALS CVODE's CVHin algorithm (Hindmarsh et al., 2005)
        # Component-wise iterative estimation with geometric mean of bounds
        # and order-dependent refinement: h ~ (2/yddnrm)^(1/(p+1))
        # =================================================================

        # auto_dt_reset! adds 2 to stats.nf (for H-W's f₀+f₁), but CVHin
        # only shares f₀ with that assumption. Compensate by subtracting 1;
        # iteration f calls are tracked individually inside the loop.
        integrator.stats.nf -= 1

        # Zero-length vectors: no state to evolve, use default small dt
        if length(u0) == 0
            return tdir * max(smalldt, dtmin)
        end

        # Dimensionless float type for scalar constants (handles Unitful and
        # DynamicQuantities by stripping units; eps() is undefined for Quantity)
        _fType = typeof(DiffEqBase.stripunits(real(one(_tType))))

        # NaN check via d₁ = norm(f₀/sk)
        if u0 isa Array
            @inbounds @simd ivdep for i in eachindex(u0)
                tmp[i] = f₀[i] / sk[i] * oneunit_tType
            end
        else
            @.. broadcast = false tmp = f₀ / sk * oneunit_tType
        end
        d₁ = internalnorm(tmp, t)

        if isnan(d₁)
            @SciMLMessage(
                "First function call produced NaNs. Exiting. Double check that none of the initial conditions, parameters, or timespan values are NaN.",
                integrator.opts.verbose, :init_NaN
            )
            return tdir * dtmin
        end

        # CVHin Step 1: Compute lower and upper bounds on |h|
        # An unbounded horizon has no finite span to scale the trial step by.
        tdist = _initdt_tdist(prob, integrator)
        tdist = isfinite(tdist) ? tdist : oneunit_tType
        hlb = 100 * eps(_fType) * oneunit_tType

        # Upper bound: most restrictive component of |f₀| / (0.1*|u0| + tol)
        hub_inv = zero(_fType)
        if u0 isa Array
            @inbounds for i in eachindex(u0)
                denom_i = convert(_fType, 0.1) * abs(u0[i]) + abs(sk[i])
                numer_i = abs(f₀[i]) * oneunit_tType
                if internalnorm(denom_i, t) > 0
                    hub_inv = max(hub_inv, internalnorm(numer_i, t) / internalnorm(denom_i, t))
                end
            end
        else
            # GPU-compatible: use abs/max broadcasts instead of scalar indexing
            # abs.(sk) handles ComplexF64 caches (sk can be complex when u0 is complex)
            denoms = @.. broadcast = false convert(_fType, 0.1) * abs(u0) + abs(sk)
            nums = @.. broadcast = false abs(f₀) * oneunit_tType
            hub_inv = maximum(nums ./ max.(denoms, eps(_fType) .* oneunit.(denoms)))
        end
        # Strip ForwardDiff.Dual tracking — step size bounds don't need AD
        hub_inv = SciMLBase.value(hub_inv)

        hub = convert(_fType, 0.1) * tdist
        if hub * hub_inv > oneunit_tType
            hub = oneunit_tType / hub_inv
            if _tolerance_dominated(u0, sk)
                hub = max(hub, convert(_fType, 0.01) * tdist)
            end
        end
        hub = min(hub, abs(dtmax_tdir))

        if hub < hlb
            h0 = _cvhin_tiny_fallback(
                sqrt(hlb * hub), smalldt, dtmin, dtmax_tdir, _fType, oneunit_tType
            )
            return tdir * max(dtmin, min(h0, abs(dtmax_tdir)))
        end

        # CVHin Step 2: Iterative refinement
        hg = sqrt(hlb * hub)
        hs = hg
        hnew = hg
        p_order = order
        u₁ = zero(u0)
        f₁ = zero(f₀)

        for count1 in 1:4
            # Inner loop: try hg, shrink by 0.2 if f₁ has NaN/Inf
            hg_ok = false
            for count2 in 1:4
                hgs = hg * tdir
                if u0 isa Array
                    @inbounds @simd ivdep for i in eachindex(u0)
                        u₁[i] = u0[i] + hgs * f₀[i]
                    end
                else
                    @.. broadcast = false u₁ = u0 + hgs * f₀
                end
                f(f₁, u₁, p, t + convert(_tType, hgs))
                integrator.stats.nf += 1

                if !_is_identity_massmatrix(prob.f.mass_matrix) && ftmp !== nothing && (
                        !(prob.f isa DynamicalODEFunction) ||
                            any(!_is_identity_massmatrix, prob.f.mass_matrix)
                    )
                    integrator.alg.linsolve(ftmp, prob.f.mass_matrix, f₁, false)
                    copyto!(f₁, ftmp)
                end

                ydd_ok = true
                if u0 isa Array
                    @inbounds for i in eachindex(f₁)
                        if !isfinite(f₁[i])
                            ydd_ok = false
                            break
                        end
                    end
                else
                    ydd_ok = all(isfinite, f₁)
                end

                if ydd_ok
                    hg_ok = true
                    break
                end
                hg *= convert(_fType, 0.2)
            end

            if !hg_ok
                if count1 <= 2
                    return tdir * max(smalldt, dtmin)
                end
                hnew = hs
                break
            end
            hs = hg

            # Second derivative estimate: yddnrm = norm((f₁-f₀)/sk)/hg
            if u0 isa Array
                @inbounds @simd ivdep for i in eachindex(u0)
                    tmp[i] = (f₁[i] - f₀[i]) / sk[i] * oneunit_tType
                end
            else
                @.. broadcast = false tmp = (f₁ - f₀) / sk * oneunit_tType
            end
            yddnrm = internalnorm(tmp, t) / hg * oneunit_tType

            # Order-dependent step proposal: h ~ (2/yddnrm)^(1/(p+1))
            # `value ∘ stripunits` strips DynamicQuantities/Unitful first, then
            # any AD/Measurement wrappers, so the formula reduces to a plain
            # numeric scalar before the `_tType` convert (otherwise a
            # Quantity{Measurement} `yddnrm` propagates through and
            # convert(Quantity{Float64}, Quantity{Measurement}) errors).
            if SciMLBase.value(yddnrm) > 0
                hnew = convert(
                    _tType,
                    oneunit_tType * SciMLBase.value(
                        DiffEqBase.stripunits(
                            (2 / yddnrm)^(1 / (p_order + 1))
                        )
                    )
                )
                hnew = min(hnew, hub)
            else
                hnew = hub
            end

            count1 == 4 && break
            hrat = hnew / hg
            if hrat > convert(_fType, 0.5) && hrat < 2
                break
            end
            if count1 > 1 && hrat > 2
                hnew = hg
                break
            end
            hg = hnew
        end

        # CVHin Step 3: Apply 0.5 safety factor and bounds
        h0 = convert(_fType, 0.5) * hnew
        h0 = clamp(h0, hlb, hub)

        return tdir * max(dtmin, min(h0, abs(dtmax_tdir)))
    end
end

# ODE iip entry point
"""
    ode_determine_initdt(u0, t, tdir, dtmax, abstol, reltol, internalnorm, prob, integrator) -> dt

Choose a signed initial timestep for an ODE or DAE using the solver's startup
estimate, tolerances, and timestep bounds. The sign follows the integration
direction `tdir`.
"""
function ode_determine_initdt(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob::SciMLBase.AbstractODEProblem{uType, tType, true},
        integrator
    ) where {tType, uType}
    return _ode_initdt_iip(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob, nothing, nothing,
        get_current_alg_order(integrator.alg, integrator.cache), integrator
    )
end

const TYPE_NOT_CONSTANT_MESSAGE = """
Detected non-constant types in an out-of-place ODE solve, i.e. for
`du = f(u,p,t)` we see `typeof(du) !== typeof(u/t)`. This is not
supported by OrdinaryDiffEq.jl's solvers. Please either make `f`
type-constant (i.e. typeof(du) === typeof(u/t)) or use the mutating
in-place form `f(du,u,p,t)` (which is type-constant by construction).

Note that one common case for this is when computing with GPUs, using
`Float32` for `u0` and `Float64` for `tspan`. To correct this, ensure
that the element type of `tspan` matches the preferred compute type,
for example `ODEProblem(f,0f0,(0f0,1f0))` for `Float32`-based time.
"""

struct TypeNotConstantError <: Exception
    u0::Type
    f₀::Type
end

function Base.showerror(io::IO, e::TypeNotConstantError)
    println(io, TYPE_NOT_CONSTANT_MESSAGE)
    print(io, "typeof(u/t) = ")
    println(io, e.u0)
    print(io, "typeof(du) = ")
    return println(io, e.f₀)
end

# A rate whose (possibly nested) Dual primal type matches a Dual `u/t` (e.g. a constant
# rate once a Dual tstop promotes time) is lifted with zero partials; other mismatches
# still error. `SciMLBase.value(::Type)` strips one Dual layer, hence the recursion.
function _dual_primal_type(::Type{T}) where {T}
    SciMLBase.isdualtype(T) || return T
    V = SciMLBase.value(T)
    return V === T ? T : _dual_primal_type(V)
end
function _can_lift_dual(::Type{T}, ::Type{F}) where {T, F}
    isconcretetype(T) && isconcretetype(F) && SciMLBase.isdualtype(T) || return false
    _dual_primal_type(T) === _dual_primal_type(F) || return false
    return Base.promote_op(convert, Type{T}, F) === T
end
function _lift_primal_rate(::Type{T}, f₀::Number) where {T <: Number}
    return f₀ isa T || !_can_lift_dual(T, typeof(f₀)) ? f₀ : convert(T, f₀)
end
function _lift_primal_rate(::Type{T}, f₀::AbstractArray) where {T <: AbstractArray}
    f₀ isa T && return f₀
    if _can_lift_dual(eltype(T), eltype(f₀))
        lifted = eltype(T).(f₀)
        lifted isa T && return lifted
    end
    return f₀
end
_lift_primal_rate(::Type, f₀) = f₀

@muladd function _ode_initdt_oop(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob, g, order, integrator
    )
    _tType = eltype(t)
    f = prob.f
    p = prob.p
    oneunit_tType = oneunit(t)
    dtmax_tdir = tdir * dtmax

    dtmin = nextfloat(max(integrator.opts.dtmin, convert(_tType, oneunit_tType * eps(SciMLBase.value(t)))))
    smalldt = max(dtmin, convert(_tType, oneunit_tType * 1 // 10^(6)))

    if integrator.isdae
        return tdir * max(smalldt, dtmin)
    end

    # With zero continuous states there is nothing to estimate from, so fall back
    # to a finite default dt rather than indexing into the empty state.
    if isempty(u0)
        return tdir * max(smalldt, dtmin)
    end

    sk = @.. broadcast = false abstol + internalnorm(u0, t) * reltol

    inferredtype = Base.promote_op(/, typeof(u0), typeof(oneunit(t)))
    f₀ = _lift_primal_rate(inferredtype, f(u0, p, t))

    # Use the overloadable DiffEqBase.NAN_CHECK hook (same intent as the IIP
    # isnan(d₁) path) rather than nested any(isnan, ·), which custom array /
    # field types cannot sensibly overload (OrdinaryDiffEq #1404).
    if DiffEqBase.NAN_CHECK(f₀)
        @SciMLMessage(
            "First function call produced NaNs. Exiting. Double check that none of the initial conditions, parameters, or timespan values are NaN.",
            integrator.opts.verbose, :init_NaN
        )
        return tdir * dtmin
    end

    if !(f₀ isa inferredtype)
        throw(TypeNotConstantError(inferredtype, typeof(f₀)))
    end

    if g !== nothing || !use_cvhin_initdt(integrator)
        # =================================================================
        # HAIRER-WANNER PATH: diffusion terms folded in when `g !== nothing`
        # =================================================================

        d₀ = internalnorm(u0 ./ sk, t)

        # d₁: fold in diffusion terms when present
        # Pre-initialize g₀ so JET doesn't flag it as potentially undefined
        g₀ = nothing
        if g !== nothing
            g₀ = 3g(u0, p, t)
            if DiffEqBase.NAN_CHECK(g₀)
                @SciMLMessage(
                    "First function call for g produced NaNs. Exiting.",
                    integrator.opts.verbose, :init_NaN
                )
                return tdir * dtmin
            end
            d₁ = internalnorm(
                max.(internalnorm.(f₀ .+ g₀, t), internalnorm.(f₀ .- g₀, t)) ./ sk, t
            )
        else
            d₁ = internalnorm(f₀ ./ sk .* oneunit_tType, t)
        end

        # Also catch NaN AD partials that NAN_CHECK on values may miss (matches IIP).
        if isnan(d₁)
            @SciMLMessage(
                "First function call produced NaNs. Exiting. Double check that none of the initial conditions, parameters, or timespan values are NaN.",
                integrator.opts.verbose, :init_NaN
            )
            return tdir * dtmin
        end

        if d₀ < 1 // 10^(5) || d₁ < 1 // 10^(5)
            dt₀ = smalldt
        else
            dt₀ = convert(_tType, oneunit_tType * SciMLBase.value((d₀ / d₁) / 100))
        end
        dt₀ = min(dt₀, dtmax_tdir)
        dt₀_tdir = tdir * dt₀

        u₁ = @.. broadcast = false u0 + dt₀_tdir * f₀
        f₁ = _lift_primal_rate(inferredtype, f(u₁, p, t + dt₀_tdir))

        # Constant zone before callback
        # Just return first guess
        # Avoids AD issues
        _bool_equal(f₀, f₁) && return tdir * max(dtmin, 100dt₀)

        # d₂: fold in diffusion terms when present
        if g !== nothing
            g₁ = 3g(u₁, p, t + dt₀_tdir)
            ΔgMax = max.(internalnorm.(g₀ .- g₁, t), internalnorm.(g₀ .+ g₁, t))
            d₂ = internalnorm(
                max.(
                    internalnorm.(f₁ .- f₀ .+ ΔgMax, t),
                    internalnorm.(f₁ .- f₀ .- ΔgMax, t)
                ) ./ sk,
                t
            ) / dt₀
        else
            d₂ = internalnorm((f₁ .- f₀) ./ sk .* oneunit_tType, t) / dt₀ * oneunit_tType
        end

        max_d₁d₂ = max(d₁, d₂)
        if max_d₁d₂ <= 1 // Int64(10)^(15)
            dt₁ = max(smalldt, dt₀ * 1 // 10^(3))
        else
            dt₁ = _tType(
                oneunit_tType *
                    SciMLBase.value(
                    10^(-(2 + log10(max_d₁d₂)) / order)
                )
            )
        end
        return tdir * max(dtmin, min(100dt₀, dt₁, dtmax_tdir))
    else
        # =================================================================
        # DETERMINISTIC PATH: CVHin with order dependence
        # Based on SUNDIALS CVODE's CVHin algorithm (Hindmarsh et al., 2005)
        # =================================================================

        # auto_dt_reset! adds 2 to stats.nf (for H-W's f₀+f₁), but CVHin
        # only shares f₀ with that assumption. Compensate by subtracting 1;
        # iteration f calls are tracked individually inside the loop.
        integrator.stats.nf -= 1

        # Zero-length vectors: no state to evolve, use default small dt
        if length(u0) == 0
            return tdir * max(smalldt, dtmin)
        end

        # Dimensionless float type for scalar constants (handles Unitful and
        # DynamicQuantities by stripping units; eps() is undefined for Quantity)
        _fType = typeof(DiffEqBase.stripunits(real(one(_tType))))

        # NaN check via d₁ = norm(f₀/sk)
        d₁ = internalnorm(f₀ ./ sk .* oneunit_tType, t)
        if isnan(d₁)
            @SciMLMessage(
                "First function call produced NaNs. Exiting. Double check that none of the initial conditions, parameters, or timespan values are NaN.",
                integrator.opts.verbose, :init_NaN
            )
            return tdir * dtmin
        end

        # CVHin Step 1: Compute lower and upper bounds
        # An unbounded horizon has no finite span to scale the trial step by.
        tdist = _initdt_tdist(prob, integrator)
        tdist = isfinite(tdist) ? tdist : oneunit_tType
        hlb = 100 * eps(_fType) * oneunit_tType

        # Upper bound: most restrictive component of |f₀| / (0.1*|u0| + tol)
        # Unit-safe: divide by sk first, then use norm to strip any Unitful dimensions.
        # Reformulation: |f₀*Δt| / (0.1*|u| + |sk|) = |f₀*Δt/sk| / (0.1*|u/sk| + 1)
        # This avoids adding u0 and sk when they have incompatible units
        # (e.g., Unitful u0 with explicit dimensionless tolerances).
        d₁_cv = internalnorm(f₀ ./ sk .* oneunit_tType, t)
        d₀_cv = internalnorm(u0 ./ sk, t)
        hub_inv = SciMLBase.value(
            d₁_cv / max(convert(_fType, 0.1) * d₀_cv + one(_fType), eps(_fType))
        )

        hub = convert(_fType, 0.1) * tdist
        if hub * hub_inv > oneunit_tType
            hub = oneunit_tType / hub_inv
            if typeof(one(_fType)) <: AbstractFloat && _tolerance_dominated(u0, sk)
                hub = max(hub, convert(_fType, 0.01) * tdist)
            end
        end
        hub = min(hub, abs(dtmax_tdir))

        if hub < hlb
            h0 = _cvhin_tiny_fallback(
                sqrt(hlb * hub), smalldt, dtmin, dtmax_tdir, _fType, oneunit_tType
            )
            return tdir * max(dtmin, min(h0, abs(dtmax_tdir)))
        end

        # CVHin Step 2: Iterative refinement
        hg = sqrt(hlb * hub)
        hs = hg
        hnew = hg
        p_order = order

        for count1 in 1:4
            hg_ok = false
            f₁ = f₀  # will be overwritten if inner loop succeeds
            for count2 in 1:4
                hgs = hg * tdir
                u₁ = @.. broadcast = false u0 + hgs * f₀
                f₁ = _lift_primal_rate(inferredtype, f(u₁, p, t + convert(_tType, hgs)))
                integrator.stats.nf += 1

                if !any(x -> any(!isfinite, x), f₁)
                    hg_ok = true
                    break
                end
                hg *= convert(_fType, 0.2)
            end

            if !hg_ok
                if count1 <= 2
                    return tdir * max(smalldt, dtmin)
                end
                hnew = hs
                break
            end
            hs = hg

            # Second derivative estimate
            yddnrm = internalnorm(
                (f₁ .- f₀) ./ sk .* oneunit_tType, t
            ) / hg * oneunit_tType

            # Order-dependent step proposal: h ~ (2/yddnrm)^(1/(p+1))
            # `value ∘ stripunits` strips DynamicQuantities/Unitful first, then
            # any AD/Measurement wrappers, so the formula reduces to a plain
            # numeric scalar before the `_tType` convert (otherwise a
            # Quantity{Measurement} `yddnrm` propagates through and
            # convert(Quantity{Float64}, Quantity{Measurement}) errors).
            if SciMLBase.value(yddnrm) > 0
                hnew = convert(
                    _tType,
                    oneunit_tType * SciMLBase.value(
                        DiffEqBase.stripunits(
                            (2 / yddnrm)^(1 / (p_order + 1))
                        )
                    )
                )
                hnew = min(hnew, hub)
            else
                hnew = hub
            end

            count1 == 4 && break
            hrat = hnew / hg
            if hrat > convert(_fType, 0.5) && hrat < 2
                break
            end
            if count1 > 1 && hrat > 2
                hnew = hg
                break
            end
            hg = hnew
        end

        # CVHin Step 3: Apply 0.5 safety factor and bounds
        h0 = convert(_fType, 0.5) * hnew
        h0 = clamp(h0, hlb, hub)

        return tdir * max(dtmin, min(h0, abs(dtmax_tdir)))
    end
end

# ODE oop entry point
function ode_determine_initdt(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob::SciMLBase.AbstractODEProblem{uType, tType, false},
        integrator
    ) where {uType, tType}
    return _ode_initdt_oop(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob, nothing,
        get_current_alg_order(integrator.alg, integrator.cache), integrator
    )
end

@inline function ode_determine_initdt(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob::SciMLBase.AbstractDAEProblem{
            duType, uType,
            tType,
        },
        integrator
    ) where {duType, uType, tType}
    _tType = eltype(tType)
    tspan = prob.tspan
    init_dt = abs(tspan[2] - tspan[1])
    init_dt = isfinite(init_dt) ? init_dt : oneunit(_tType)
    return convert(_tType, tdir * init_dt * 1 // 10^(6))
end

# RODE/SDE iip entry: folds noise terms into the Hairer-Wanner estimate
function ode_determine_initdt(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob::SciMLBase.AbstractRODEProblem{uType, tType, true},
        order, integrator
    ) where {tType, uType}
    if _get_P(integrator) !== nothing
        return tdir * dtmax / 1.0e6
    end
    g = prob.f.g
    noise_proto = hasproperty(prob, :noise_rate_prototype) ? prob.noise_rate_prototype :
        nothing
    effective_order = g !== nothing ? order + 1 // 2 : order
    return _ode_initdt_iip(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob, g, noise_proto, effective_order, integrator
    )
end

# RODE/SDE oop entry: folds noise terms into the Hairer-Wanner estimate
function ode_determine_initdt(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob::SciMLBase.AbstractRODEProblem{uType, tType, false},
        order, integrator
    ) where {tType, uType}
    if _get_P(integrator) !== nothing
        return tdir * dtmax / 1.0e6
    end
    g = prob.f.g
    effective_order = g !== nothing ? order + 1 // 2 : order
    return _ode_initdt_oop(
        u0, t, tdir, dtmax, abstol, reltol, internalnorm,
        prob, g, effective_order, integrator
    )
end
