# Extract the first-order derivative from TaylorScalar results.
# For scalars, access .partials[1]; for arrays, map over elements.
@inline _extract_taylor2_deriv(x::TaylorScalar) = x.partials[1]
@inline _extract_taylor2_deriv(x::AbstractArray) = map(xi -> xi.partials[1], x)

# Extract the i-th coefficient from a TaylorScalar or array of TaylorScalars.
# For scalar problems, returns a scalar. For array problems, returns a vector.
@inline _taylor_get_coefficient(ts::TaylorScalar, i::Int) = TaylorDiff.get_coefficient(ts, i)
@inline function _taylor_get_coefficient(arr::AbstractArray{<:TaylorScalar}, i::Int)
    return map(ts -> TaylorDiff.get_coefficient(ts, i), arr)
end

# `TaylorArray` flattens named and offset arrays, so those states get arrays of
# `TaylorScalar`s that keep their structure. Sparse arrays keep `TaylorArray`
# because mapping drops entries whose constant coefficient is zero.
needs_mapped_taylor(x::AbstractArray) = !isempty(propertynames(x)) || axes(x) != axes(parent(x))
needs_mapped_taylor(::AbstractSparseArray) = false
needs_mapped_taylor(x) = false

@inline function make_taylor(all::Vararg{X, P}) where {P, X <: AbstractArray}
    x = first(all)
    if needs_mapped_taylor(x)
        return map(all...) do xs...
            TaylorScalar{P - 1}(xs...)
        end
    end
    return TaylorArray(x, Base.tail(all))
end
@inline make_taylor(all::Vararg{X, P}) where {P, X} = TaylorScalar(all)

function taylor_buffer(x, dx)
    needs_mapped_taylor(x) || return nothing
    buffer = similar(x, TaylorScalar{promote_type(eltype(x), eltype(dx)), 1}, axes(x))
    return fill_taylor!(buffer, x, dx)
end

@inline fill_taylor!(::Nothing, x, dx) = make_taylor(x, dx)
@inline function fill_taylor!(buffer, x, dx)
    for i in eachindex(buffer, x, dx)
        buffer[i] = TaylorScalar{1}(x[i], dx[i])
    end
    return buffer
end

function initialize!(integrator, cache::ExplicitTaylor2ConstantCache)
    integrator.kshortsize = 2
    integrator.k = typeof(integrator.k)(undef, integrator.kshortsize)
    return
end

@muladd function perform_step!(
        integrator, cache::ExplicitTaylor2ConstantCache, repeat_step = false
    )
    (; t, dt, uprev, u, p) = integrator
    # Unwrap FunctionWrappers since TaylorDiff types don't match wrapper signatures
    f = unwrapped_f(integrator.f)
    k1 = f(uprev, p, t)
    u1 = make_taylor(uprev, k1)
    t1 = TaylorScalar{1}(t, one(t))
    k2_raw = f(u1, p, t1)
    k2 = _extract_taylor2_deriv(k2_raw)
    u = @.. uprev + dt * k1 + dt^2 / 2 * k2
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 3)
    integrator.k[1] = k1
    integrator.k[2] = k2
    integrator.u = u
end

function initialize!(integrator, cache::ExplicitTaylor2Cache)
    integrator.kshortsize = 3
    resize!(integrator.k, integrator.kshortsize)
    # Setup k pointers
    integrator.k[1] = cache.k1
    integrator.k[2] = cache.k2
    integrator.k[3] = cache.k3
    return nothing
end

@muladd function perform_step!(integrator, cache::ExplicitTaylor2Cache, repeat_step = false)
    (; t, dt, uprev, u, p) = integrator
    (; k1, k2, k3, utilde, tmp, taylor_u, taylor_du) = cache
    # Unwrap FunctionWrappers since TaylorDiff types don't match wrapper signatures
    f = unwrapped_f(integrator.f)

    f(k1, uprev, p, t)
    u1 = fill_taylor!(taylor_u, uprev, k1)
    t1 = TaylorScalar{1}(t, one(t))
    out1 = fill_taylor!(taylor_du, k3, k2)
    f(out1, u1, p, t1)
    if !(out1 isa TaylorArray)
        for i in eachindex(out1, k3, k2)
            entry = out1[i]
            k3[i] = entry.value
            k2[i] = entry.partials[1]
        end
    end
    @.. u = uprev + dt * k1 + dt^2 / 2 * k2
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 3)
    return nothing
end

function initialize!(integrator, cache::ExplicitTaylorConstantCache{P}) where {P}
    integrator.kshortsize = P
    integrator.k = typeof(integrator.k)(undef, P)
    return
end

@muladd function perform_step!(
        integrator, cache::ExplicitTaylorConstantCache{P}, repeat_step = false
    ) where {P}
    (; t, dt, uprev, u, f, p) = integrator
    (; jet) = cache
    # jet now returns TaylorScalar with concrete numeric types
    utaylor = jet(uprev, t)
    u = eval_taylor_polynomial(utaylor, dt)
    if integrator.opts.adaptive
        utilde = TaylorDiff.get_coefficient(utaylor, P) * dt^(P + 1)
        atmp = calculate_residuals(
            utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, P + 1)
    # Save Taylor coefficients for dense output interpolation
    for i in 1:P
        integrator.k[i] = _taylor_get_coefficient(utaylor, i)
    end
    integrator.u = u
end

function initialize!(integrator, cache::ExplicitTaylorCache{P}) where {P}
    integrator.kshortsize = P
    resize!(integrator.k, P)
    # Setup k pointers
    for i in 1:P
        integrator.k[i] = TaylorDiff.get_coefficient(cache.utaylor, i)
    end
    return nothing
end

@muladd function perform_step!(
        integrator, cache::ExplicitTaylorCache{P}, repeat_step = false
    ) where {P}
    (; t, dt, uprev, u, f, p) = integrator
    (; jet, coeffs, utaylor, utilde, tmp, atmp, thread) = cache

    jet(utaylor, coeffs, uprev, t)
    for i in eachindex(utaylor)
        u[i] = @inline evaluate_polynomial(utaylor[i], dt)
    end
    if integrator.opts.adaptive
        @.. broadcast = false thread = thread utilde = TaylorDiff.get_coefficient(utaylor, P) *
            dt^(P + 1)
        calculate_residuals!(
            atmp, utilde, uprev, u, integrator.opts.abstol,
            integrator.opts.reltol, integrator.opts.internalnorm, t
        )
        OrdinaryDiffEqCore.set_EEst!(integrator, integrator.opts.internalnorm(atmp, t))
    end
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, P + 1)
    # Copy Taylor coefficients into k for dense output interpolation.
    # Use map! to avoid the intermediate allocation from get_coefficient.
    for i in 1:P
        map!(ts -> TaylorDiff.get_coefficient(ts, i), integrator.k[i], utaylor)
    end
    return nothing
end

function initialize!(integrator, cache::ExplicitTaylorAdaptiveOrderCache)
    max_order_value = get_value(cache.max_order)
    integrator.kshortsize = max_order_value
    resize!(integrator.k, max_order_value)
    # Setup k pointers
    for i in 1:max_order_value
        integrator.k[i] = TaylorDiff.get_coefficient(cache.utaylor, i)
    end
    return nothing
end

@muladd function perform_step!(
        integrator, cache::ExplicitTaylorAdaptiveOrderCache, repeat_step = false
    )
    (; t, dt, uprev, u, f, p) = integrator
    alg = unwrap_alg(integrator, false)
    (; jets, coeffs, current_order, min_order, max_order, utaylor, utilde, tmp, atmp, thread) = cache

    min_order_value = get_value(min_order)
    max_order_value = get_value(max_order)
    jet_index = current_order[] - min_order_value + 1
    # compute one additional order for adaptive order
    jet = jets[jet_index + 1]
    jet(utaylor, coeffs[jet_index + 1], uprev, t)
    for i in eachindex(utaylor)
        u[i] = @inline evaluate_polynomial(utaylor[i], dt)
    end
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, current_order[] + 1)
    # Copy Taylor coefficients into k for dense output interpolation.
    # Coefficients above the order of this step's jet are zero.
    for i in 1:max_order_value
        map!(ts -> TaylorDiff.get_coefficient(ts, i), integrator.k[i], utaylor)
    end
    if integrator.opts.adaptive
        min_work = Inf
        start_order = max(min_order_value, current_order[] - 1)
        end_order = min(max_order_value - 1, current_order[] + 1)
        dtn = dt^start_order
        for i in start_order:end_order
            A = i * i
            for ix in eachindex(utaylor)
                utilde[ix] = TaylorDiff.partials(utaylor[ix])[i] * dtn
            end
            calculate_residuals!(
                atmp, utilde, uprev, u, integrator.opts.abstol,
                integrator.opts.reltol, integrator.opts.internalnorm, t
            )
            EEst = integrator.opts.internalnorm(atmp, t)

            saved_EEst = OrdinaryDiffEqCore.get_EEst(integrator)
            snap = snapshot_controller(integrator.controller_cache)
            OrdinaryDiffEqCore.set_EEst!(integrator, EEst)
            dtpropose = step_accept_controller!(
                integrator, alg,
                stepsize_controller!(integrator, alg)
            )
            restore_controller!(integrator.controller_cache, snap)
            OrdinaryDiffEqCore.set_EEst!(integrator, saved_EEst)

            work = A / dtpropose
            if work < min_work
                cache.current_order[] = i
                min_work = work
                OrdinaryDiffEqCore.set_EEst!(integrator, EEst)
            end
            dtn *= dt
        end
    end
    return nothing
end

function initialize!(integrator, cache::ExplicitTaylorAdaptiveOrderConstantCache)
    max_order_value = get_value(cache.max_order)
    integrator.kshortsize = max_order_value
    integrator.k = typeof(integrator.k)(undef, max_order_value)
    return nothing
end

@muladd function perform_step!(
        integrator, cache::ExplicitTaylorAdaptiveOrderConstantCache, repeat_step = false
    )
    (; t, dt, uprev, u, f, p) = integrator
    alg = unwrap_alg(integrator, false)
    (; jets, current_order, min_order, max_order) = cache

    min_order_value = get_value(min_order)
    max_order_value = get_value(max_order)
    jet_index = current_order[] - min_order_value + 1
    # compute one additional order for adaptive order
    jet = jets[jet_index + 1]
    utaylor = jet(uprev, t)
    u = eval_taylor_polynomial(utaylor, dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, current_order[] + 1)
    # Save Taylor coefficients for dense output interpolation.
    # Coefficients above the order of this step's jet are zero.
    for i in 1:max_order_value
        integrator.k[i] = _taylor_get_coefficient(utaylor, i)
    end
    if integrator.opts.adaptive
        min_work = Inf
        start_order = max(min_order_value, current_order[] - 1)
        # one order above `current_order` is still jetted next step, so it has to stay
        # within `jets`
        end_order = min(max_order_value - 1, current_order[] + 1)
        for i in start_order:end_order
            A = i * i
            utilde = TaylorDiff.get_coefficient(utaylor, i) * dt^i
            atmp = calculate_residuals(
                utilde, uprev, u, integrator.opts.abstol,
                integrator.opts.reltol, integrator.opts.internalnorm, t
            )
            EEst = integrator.opts.internalnorm(atmp, t)

            saved_EEst = OrdinaryDiffEqCore.get_EEst(integrator)
            snap = snapshot_controller(integrator.controller_cache)
            OrdinaryDiffEqCore.set_EEst!(integrator, EEst)
            dtpropose = step_accept_controller!(
                integrator, alg,
                stepsize_controller!(integrator, alg)
            )
            restore_controller!(integrator.controller_cache, snap)
            OrdinaryDiffEqCore.set_EEst!(integrator, saved_EEst)

            work = A / dtpropose
            if work < min_work
                cache.current_order[] = i
                min_work = work
                OrdinaryDiffEqCore.set_EEst!(integrator, EEst)
            end
        end
    end
    integrator.u = u
    return nothing
end
