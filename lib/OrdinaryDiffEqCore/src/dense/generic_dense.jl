# RAT v4 helpers: DiffEqArray{Float64,3,...} has eltype Float64 but stores
# Vector{Matrix{Float64}} in .u — use per-timestep element type and indexing.
_vals_eltype(vals) = eltype(vals)
_vals_eltype(vals::RecursiveArrayTools.AbstractVectorOfArray) = eltype(vals.u)
@inline _get_val(vals, j) = vals[j]
@inline _get_val(vals::RecursiveArrayTools.AbstractVectorOfArray, j) = vals.u[j]
@inline _set_val!(vals, j, v) = (vals[j] = v; nothing)
@inline _set_val!(vals::RecursiveArrayTools.AbstractVectorOfArray, j, v) = (vals.u[j] = v; nothing)
@inline _vals_indices(vals) = eachindex(vals)
@inline _vals_indices(vals::RecursiveArrayTools.AbstractVectorOfArray) = eachindex(vals.u)

@noinline function _throw_interpolant_length_mismatch(len_out, expected)
    return throw(
        DimensionMismatch(
            "in-place interpolation `out` has length $len_out but expected length $expected"
        )
    )
end

@inline function _check_interpolant_idxs(u, idxs)
    if idxs isa Union{Integer, AbstractVector{<:Integer}, AbstractVector{Bool}} &&
            u isa AbstractArray
        checkbounds(u, idxs)
    end
    return nothing
end

@inline _interpolant_idxs_count(idxs::AbstractVector{<:Integer}) = length(idxs)
@inline _interpolant_idxs_count(idxs::AbstractVector{Bool}) = count(idxs)

@inline function _check_interpolant_out_length(out, idxs)
    if idxs isa Union{AbstractVector{<:Integer}, AbstractVector{Bool}}
        n = _interpolant_idxs_count(idxs)
        length(out) == n || _throw_interpolant_length_mismatch(length(out), n)
    end
    return nothing
end

@inline function _check_interpolant_idxs_out(u, out, idxs)
    _check_interpolant_idxs(u, idxs)
    if idxs === nothing
        if !(u isa Number) && !(out isa Number)
            length(out) == length(u) ||
                _throw_interpolant_length_mismatch(length(out), length(u))
        end
    else
        _check_interpolant_out_length(out, idxs)
    end
    return nothing
end

const DERIVATIVE_ORDER_NOT_POSSIBLE_MESSAGE = """
Derivative order too high for interpolation order. An interpolation derivative is
only accurate to a certain derivative. For example, a second order interpolation
is a quadratic polynomial, and thus third derivatives cannot be computed (will be
incorrectly zero). Thus use a solver with a higher order interpolation or compute
the higher order derivative through other means.

You can find the list of available ODE/DAE solvers with their documented interpolations at:

* https://docs.sciml.ai/DiffEqDocs/stable/solvers/ode_solve/
* https://docs.sciml.ai/DiffEqDocs/stable/solvers/dae_solve/
"""

using SciMLBase: SENSITIVITY_INTERP_MESSAGE

"""
    DerivativeOrderNotPossibleError <: Exception

Thrown when a dense-output interpolation is asked for a derivative order higher
than the interpolant supports (Hermite interpolation supports up to order 3).
"""
struct DerivativeOrderNotPossibleError <: Exception end

function Base.showerror(io::IO, e::DerivativeOrderNotPossibleError)
    return print(io, DERIVATIVE_ORDER_NOT_POSSIBLE_MESSAGE)
end

## Integrator Dispatches

# Can get rid of an allocation here with a function
# get_tmp_arr(integrator.cache) which gives a pointer to some
# cache array which can be modified.

# `searchsortedfirst` bounded below by `lo`, over `v` sorted ascending
# (`forward = true`) or descending (`forward = false`). Callers in the sorted
# vector-`tvals` loop pass the previous hit as `lo`, so the FindFirstFunctions
# bracketing gallop turns repeated nearby lookups into O(1) instead of a fresh
# O(log n) bisection; `max(lo, ...)` reproduces the lower bound exactly.
@inline function _searchsortedfirst(v::AbstractVector, x, lo::Integer, forward::Bool)
    order = forward ? Base.Order.Forward : Base.Order.Reverse
    return max(
        lo,
        searchsorted_first(KIND_BRACKET_GALLOP, v, x, clamp(lo, firstindex(v), lastindex(v)); order)
    )
end

@inline function _searchsortedlast(v::AbstractVector, x, lo::Integer, forward::Bool)
    order = forward ? Base.Order.Forward : Base.Order.Reverse
    return max(
        lo - oftype(lo, 1),
        searchsorted_last(KIND_BRACKET_GALLOP, v, x, clamp(lo, firstindex(v), lastindex(v)); order)
    )
end

# Hint-accelerated interval search for the scalar interpolation paths below.
# Scalar interpolation calls arrive with strongly correlated `tval`s (adjoint
# solves sweep time monotonically, delay-equation history lookups cluster) or
# hit near-uniform grids (`saveat` ranges, fixed-dt stepping); the hint holds
# a strategy enum selected for the grid plus the previous hit as the gallop
# guess. The `max` clamps reproduce the lower search bounds of the plain
# methods above.
@inline function _searchsortedfirst(
        hint::TsSearchHint, v::AbstractVector, x, lo::Integer, forward::Bool
    )
    maybe_reprobe_ts_hint!(hint)
    order = forward ? Base.Order.Forward : Base.Order.Reverse
    i = searchsorted_first(hint.kind, v, x, ts_hint_start(hint, v); order)
    hint.idx_prev = clamp(i, firstindex(v), lastindex(v))
    return max(lo, i)
end
@inline function _searchsortedlast(
        hint::TsSearchHint, v::AbstractVector, x, lo::Integer, forward::Bool
    )
    maybe_reprobe_ts_hint!(hint)
    order = forward ? Base.Order.Forward : Base.Order.Reverse
    i = searchsorted_last(hint.kind, v, x, ts_hint_start(hint, v); order)
    hint.idx_prev = clamp(i, firstindex(v), lastindex(v))
    return max(lo - oftype(lo, 1), i)
end
@inline function _searchsortedfirst(
        ::Nothing, v::AbstractVector, x, lo::Integer, forward::Bool
    )
    return _searchsortedfirst(v, x, lo, forward)
end
@inline function _searchsortedlast(
        ::Nothing, v::AbstractVector, x, lo::Integer, forward::Bool
    )
    return _searchsortedlast(v, x, lo, forward)
end

# Collapse :left zero-width duplicated knots at t to i₋ (pre-jump); skip when t ≠ knot (past-end).
@inline function _collapse_left_duplicate_knot(i₋::Integer, i₊::Integer, ts, t)
    if i₋ == i₊ || @inbounds(ts[i₋] != ts[i₊]) || t != @inbounds(ts[i₋])
        return (i₋, i₊)
    end
    return (i₋, i₋)
end

"""
    ode_addsteps!(k, integrator, ...)
    ode_addsteps!(k, t, uprev, u, dt, f, p, cache, always_calc_begin = false, allow_calc_end = true, force_calc_end = false)

Ensure the stage-derivative array `k` for the current step is fully populated so
the dense-output interpolant can be evaluated. Solver sublibraries add methods
that compute their method-specific extra `k` stages on demand.
"""
@inline function ode_addsteps!(
        integrator, f = integrator.f, always_calc_begin = false,
        allow_calc_end = true, force_calc_end = false
    )
    cache = integrator.cache
    t_end = integrator.t == integrator.tprev ?
        step_end_time(integrator, integrator.tprev + integrator.dt) : integrator.t
    if cache isa CompositeCache
        cache_current = cache.current
        if cache_current == 1
            _ode_addsteps_to!(
                t_end, integrator.k, integrator.tprev, integrator.uprev,
                integrator.u,
                integrator.dt, f, integrator.p,
                cache.caches[1],
                always_calc_begin, allow_calc_end, force_calc_end
            )
        elseif cache_current == 2
            _ode_addsteps_to!(
                t_end, integrator.k, integrator.tprev, integrator.uprev,
                integrator.u,
                integrator.dt, f, integrator.p,
                cache.caches[2],
                always_calc_begin, allow_calc_end, force_calc_end
            )
        else
            @assert length(integrator.cache.caches) >= cache_current
            _ode_addsteps_to!(
                t_end, integrator.k, integrator.tprev, integrator.uprev,
                integrator.u,
                integrator.dt, f, integrator.p,
                cache.caches[cache_current],
                always_calc_begin, allow_calc_end, force_calc_end
            )
        end
    elseif cache isa DefaultCache
        cache_current = cache.current
        if cache_current == 1
            _ode_addsteps_to!(
                t_end, integrator.k, integrator.tprev, integrator.uprev,
                integrator.u,
                integrator.dt, f, integrator.p,
                cache.cache1,
                always_calc_begin, allow_calc_end, force_calc_end
            )
        elseif cache_current == 2
            _ode_addsteps_to!(
                t_end, integrator.k, integrator.tprev, integrator.uprev,
                integrator.u,
                integrator.dt, f, integrator.p,
                cache.cache2,
                always_calc_begin, allow_calc_end, force_calc_end
            )
        elseif cache_current == 3
            _ode_addsteps_to!(
                t_end, integrator.k, integrator.tprev, integrator.uprev,
                integrator.u,
                integrator.dt, f, integrator.p,
                cache.cache3,
                always_calc_begin, allow_calc_end, force_calc_end
            )
        elseif cache_current == 4
            _ode_addsteps_to!(
                t_end, integrator.k, integrator.tprev, integrator.uprev,
                integrator.u,
                integrator.dt, f, integrator.p,
                cache.cache4,
                always_calc_begin, allow_calc_end, force_calc_end
            )
        elseif cache_current == 5
            _ode_addsteps_to!(
                t_end, integrator.k, integrator.tprev, integrator.uprev,
                integrator.u,
                integrator.dt, f, integrator.p,
                cache.cache5,
                always_calc_begin, allow_calc_end, force_calc_end
            )
        elseif cache_current == 6
            _ode_addsteps_to!(
                t_end, integrator.k, integrator.tprev, integrator.uprev,
                integrator.u,
                integrator.dt, f, integrator.p,
                cache.cache6,
                always_calc_begin, allow_calc_end, force_calc_end
            )
        end
    else
        _ode_addsteps_to!(
            t_end, integrator.k, integrator.tprev, integrator.uprev, integrator.u,
            integrator.dt, f, integrator.p, cache,
            always_calc_begin, allow_calc_end, force_calc_end
        )
    end
    return nothing
end
@inline function SciMLBase.addsteps!(integrator::ODEIntegrator, args...)
    return ode_addsteps!(integrator, args...)
end

@inline function ode_interpolant(
        Θ, integrator::SciMLBase.DEIntegrator, idxs, ::Type{deriv}
    ) where {deriv}
    SciMLBase.addsteps!(integrator)
    if integrator.cache isa CompositeCache
        val = composite_ode_interpolant(
            Θ, integrator, integrator.cache.caches,
            integrator.cache.current, idxs, deriv
        )
    elseif integrator.cache isa DefaultCache
        val = default_ode_interpolant(
            Θ, integrator, integrator.cache,
            integrator.cache.current, idxs, deriv
        )
    else
        val = ode_interpolant(
            Θ, integrator.dt, integrator.uprev, integrator.u,
            integrator.k, integrator.cache, idxs, deriv, integrator.differential_vars
        )
    end
    return val
end

function default_ode_interpolant(
        Θ, integrator, cache::DefaultCache, alg_choice, idxs, ::Type{deriv}
    ) where {deriv}
    if alg_choice == 1
        return ode_interpolant(
            Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache1, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 2
        return ode_interpolant(
            Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache2, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 3
        return ode_interpolant(
            Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache3, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 4
        return ode_interpolant(
            Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache4, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 5
        return ode_interpolant(
            Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache5, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 6
        return ode_interpolant(
            Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache6, idxs,
            deriv, integrator.differential_vars
        )
    else
        error("DefaultCache invalid alg_choice. File an issue.")
    end
end

@generated function composite_ode_interpolant(
        Θ, integrator, caches::T, current, idxs,
        ::Type{deriv}
    ) where {T <: Tuple, deriv}
    expr = Expr(:block)
    for i in 1:length(T.types)
        push!(
            expr.args,
            quote
                if $i == current
                    return ode_interpolant(
                        Θ, integrator.dt, integrator.uprev,
                        integrator.u, integrator.k, caches[$i], idxs,
                        deriv, integrator.differential_vars
                    )
                end
            end
        )
    end
    push!(
        expr.args,
        quote
            throw("Cache $current is not available. There are only $(length(caches)) caches.")
        end
    )
    return expr
end

@inline function ode_interpolant!(val, Θ, integrator::SciMLBase.DEIntegrator, idxs, deriv)
    SciMLBase.addsteps!(integrator)
    _check_interpolant_idxs_out(integrator.uprev, val, idxs)
    _check_interpolant_idxs_out(integrator.u, val, idxs)
    return if integrator.cache isa CompositeCache
        ode_interpolant!(
            val, Θ, integrator.dt, integrator.uprev, integrator.u,
            integrator.k, integrator.cache.caches[integrator.cache.current],
            idxs, deriv, integrator.differential_vars
        )
    elseif integrator.cache isa DefaultCache
        alg_choice = integrator.cache.current
        if alg_choice == 1
            ode_interpolant!(
                val, Θ, integrator.dt, integrator.uprev, integrator.u,
                integrator.k, integrator.cache.cache1,
                idxs, deriv, integrator.differential_vars
            )
        elseif alg_choice == 2
            ode_interpolant!(
                val, Θ, integrator.dt, integrator.uprev, integrator.u,
                integrator.k, integrator.cache.cache2,
                idxs, deriv, integrator.differential_vars
            )
        elseif alg_choice == 3
            ode_interpolant!(
                val, Θ, integrator.dt, integrator.uprev, integrator.u,
                integrator.k, integrator.cache.cache3,
                idxs, deriv, integrator.differential_vars
            )
        elseif alg_choice == 4
            ode_interpolant!(
                val, Θ, integrator.dt, integrator.uprev, integrator.u,
                integrator.k, integrator.cache.cache4,
                idxs, deriv, integrator.differential_vars
            )
        elseif alg_choice == 5
            ode_interpolant!(
                val, Θ, integrator.dt, integrator.uprev, integrator.u,
                integrator.k, integrator.cache.cache5,
                idxs, deriv, integrator.differential_vars
            )
        elseif alg_choice == 6
            ode_interpolant!(
                val, Θ, integrator.dt, integrator.uprev, integrator.u,
                integrator.k, integrator.cache.cache6,
                idxs, deriv, integrator.differential_vars
            )
        else
            error("DefaultCache invalid alg_choice. File an issue.")
        end
    else
        ode_interpolant!(
            val, Θ, integrator.dt, integrator.uprev, integrator.u,
            integrator.k, integrator.cache, idxs, deriv, integrator.differential_vars
        )
    end
end

function default_ode_interpolant!(
        val, Θ, integrator, cache::DefaultCache, alg_choice, idxs, deriv
    )
    if alg_choice == 1
        return ode_interpolant!(
            val, Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache1, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 2
        return ode_interpolant!(
            val, Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache2, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 3
        return ode_interpolant!(
            val, Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache3, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 4
        return ode_interpolant!(
            val, Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache4, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 5
        return ode_interpolant!(
            val, Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache5, idxs,
            deriv, integrator.differential_vars
        )
    elseif alg_choice == 6
        return ode_interpolant!(
            val, Θ, integrator.dt, integrator.uprev,
            integrator.u, integrator.k, cache.cache6, idxs,
            deriv, integrator.differential_vars
        )
    else
        error("DefaultCache invalid alg_choice. File an issue.")
    end
end

@generated function composite_ode_interpolant!(
        val, Θ, integrator, caches::T, current, idxs,
        deriv
    ) where {T <: Tuple}
    expr = Expr(:block)
    for i in 1:length(T.types)
        push!(
            expr.args,
            quote
                if $i == current
                    return ode_interpolant!(
                        val, Θ, integrator.dt, integrator.uprev,
                        integrator.u, integrator.k, caches[$i], idxs,
                        deriv
                    )
                end
            end
        )
    end
    push!(
        expr.args,
        quote
            throw("Cache $current is not available. There are only $(length(caches)) caches.")
        end
    )
    return expr
end

"""
    current_interpolant(t, integrator, idxs, deriv)

Evaluate the dense-output interpolant of the *current* step at absolute time(s)
`t` (mapping to `Θ = (t - tprev)/dt`), for components `idxs` and derivative order
`deriv`. Out-of-place.
"""
@inline function current_interpolant(
        t::Number, integrator::SciMLBase.DEIntegrator, idxs,
        deriv
    )
    Θ = (t - integrator.tprev) / integrator.dt
    return ode_interpolant(Θ, integrator, idxs, deriv)
end

@inline function current_interpolant(t, integrator::SciMLBase.DEIntegrator, idxs, deriv)
    Θ = (t .- integrator.tprev) ./ integrator.dt
    return [ode_interpolant(ϕ, integrator, idxs, deriv) for ϕ in Θ]
end

@inline function current_interpolant!(
        val, t::Number, integrator::SciMLBase.DEIntegrator,
        idxs, deriv
    )
    Θ = (t - integrator.tprev) / integrator.dt
    return ode_interpolant!(val, Θ, integrator, idxs, deriv)
end

@inline function current_interpolant!(
        val, t, integrator::SciMLBase.DEIntegrator, idxs,
        deriv
    )
    Θ = (t .- integrator.tprev) ./ integrator.dt
    return [ode_interpolant!(val, ϕ, integrator, idxs, deriv) for ϕ in Θ]
end

@inline function current_interpolant!(
        val, t::Array, integrator::SciMLBase.DEIntegrator,
        idxs, deriv
    )
    Θ = similar(t)
    @inbounds @simd ivdep for i in eachindex(t)
        Θ[i] = (t[i] - integrator.tprev) / integrator.dt
    end
    return [ode_interpolant!(val, ϕ, integrator, idxs, deriv) for ϕ in Θ]
end

"""
    current_extrapolant(t, integrator, idxs = nothing, deriv = Val{0})

Evaluate the extrapolant of the current step at absolute time(s) `t`, i.e. the
continuous extension used to extrapolate beyond an accepted step (maps to
`Θ = (t - tprev)/(t_cur - tprev)`). Out-of-place.
"""
@inline function current_extrapolant(
        t::Number, integrator::SciMLBase.DEIntegrator,
        idxs = nothing, deriv = Val{0}
    )
    Θ = (t - integrator.tprev) / (integrator.t - integrator.tprev)
    return ode_extrapolant(Θ, integrator, idxs, deriv)
end

"""
    current_extrapolant!(val, t, integrator, idxs = nothing, deriv = Val{0})

In-place version of [`current_extrapolant`](@ref): write the result into `val`.
"""
@inline function current_extrapolant!(
        val, t::Number, integrator::SciMLBase.DEIntegrator,
        idxs = nothing, deriv = Val{0}
    )
    Θ = (t - integrator.tprev) / (integrator.t - integrator.tprev)
    return ode_extrapolant!(val, Θ, integrator, idxs, deriv)
end

@inline function current_extrapolant(
        t::AbstractArray, integrator::SciMLBase.DEIntegrator,
        idxs = nothing, deriv = Val{0}
    )
    Θ = (t .- integrator.tprev) ./ (integrator.t - integrator.tprev)
    return [ode_extrapolant(ϕ, integrator, idxs, deriv) for ϕ in Θ]
end

@inline function current_extrapolant!(
        val, t, integrator::SciMLBase.DEIntegrator,
        idxs = nothing, deriv = Val{0}
    )
    Θ = (t .- integrator.tprev) ./ (integrator.t - integrator.tprev)
    return [ode_extrapolant!(val, ϕ, integrator, idxs, deriv) for ϕ in Θ]
end

@inline function ode_extrapolant!(val, Θ, integrator::SciMLBase.DEIntegrator, idxs, deriv)
    SciMLBase.addsteps!(integrator)
    _check_interpolant_idxs_out(integrator.uprev, val, idxs)
    _check_interpolant_idxs_out(integrator.u, val, idxs)
    return if integrator.cache isa CompositeCache
        composite_ode_extrapolant!(
            val, Θ, integrator, integrator.cache.caches,
            integrator.cache.current, idxs, deriv
        )
    elseif integrator.cache isa DefaultCache
        default_ode_extrapolant!(
            val, Θ, integrator, integrator.cache,
            integrator.cache.current, idxs, deriv
        )
    else
        ode_interpolant!(
            val, Θ, integrator.t - integrator.tprev, integrator.uprev2,
            integrator.uprev, integrator.k, integrator.cache, idxs, deriv, integrator.differential_vars
        )
    end
end

function default_ode_extrapolant!(
        val, Θ, integrator, cache::DefaultCache, alg_choice, idxs, deriv
    )
    return if alg_choice == 1
        ode_interpolant!(
            val, Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache1, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 2
        ode_interpolant!(
            val, Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache2, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 3
        ode_interpolant!(
            val, Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache3, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 4
        ode_interpolant!(
            val, Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache4, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 5
        ode_interpolant!(
            val, Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache5, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 6
        ode_interpolant!(
            val, Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache6, idxs, deriv, integrator.differential_vars
        )
    else
        error("DefaultCache invalid alg_choice. File an issue.")
    end
end

@generated function composite_ode_extrapolant!(
        val, Θ, integrator, caches::T, current, idxs,
        deriv
    ) where {T <: Tuple}
    expr = Expr(:block)
    for i in 1:length(T.types)
        push!(
            expr.args,
            quote
                if $i == current
                    return ode_interpolant!(
                        val, Θ, integrator.t - integrator.tprev,
                        integrator.uprev2, integrator.uprev,
                        integrator.k, caches[$i], idxs, deriv, integrator.differential_vars
                    )
                end
            end
        )
    end
    push!(
        expr.args,
        quote
            throw("Cache $current is not available. There are only $(length(caches)) caches.")
        end
    )
    return expr
end

@inline function ode_extrapolant(Θ, integrator::SciMLBase.DEIntegrator, idxs, deriv)
    SciMLBase.addsteps!(integrator)
    return if integrator.cache isa CompositeCache
        composite_ode_extrapolant(
            Θ, integrator, integrator.cache.caches,
            integrator.cache.current, idxs, deriv
        )
    elseif integrator.cache isa DefaultCache
        default_ode_extrapolant(
            Θ, integrator, integrator.cache,
            integrator.cache.current, idxs, deriv
        )
    else
        ode_interpolant(
            Θ, integrator.t - integrator.tprev, integrator.uprev2,
            integrator.uprev, integrator.k, integrator.cache, idxs, deriv, integrator.differential_vars
        )
    end
end

function default_ode_extrapolant(
        Θ, integrator, cache::DefaultCache, alg_choice, idxs, deriv
    )
    return if alg_choice == 1
        ode_interpolant(
            Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache1, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 2
        ode_interpolant(
            Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache2, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 3
        ode_interpolant(
            Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache3, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 4
        ode_interpolant(
            Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache4, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 5
        ode_interpolant(
            Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache5, idxs, deriv, integrator.differential_vars
        )
    elseif alg_choice == 6
        ode_interpolant(
            Θ, integrator.t - integrator.tprev,
            integrator.uprev2, integrator.uprev,
            integrator.k, cache.cache6, idxs, deriv, integrator.differential_vars
        )
    else
        error("DefaultCache invalid alg_choice. File an issue.")
    end
end

@generated function composite_ode_extrapolant(
        Θ, integrator, caches::T, current, idxs,
        deriv
    ) where {T <: Tuple}
    expr = Expr(:block)
    for i in 1:length(T.types)
        push!(
            expr.args,
            quote
                if $i == current
                    return ode_interpolant(
                        Θ, integrator.t - integrator.tprev,
                        integrator.uprev2, integrator.uprev,
                        integrator.k, caches[$i], idxs, deriv, integrator.differential_vars
                    )
                end
            end
        )
    end
    push!(
        expr.args,
        quote
            throw("Cache $current is not available. There are only $(length(caches)) caches.")
        end
    )
    return expr
end

function _evaluate_interpolant(
        f::F, Θ, dt, timeseries, i₋, i₊,
        cache, idxs,
        deriv, ks, ts, p, differential_vars
    ) where {F}
    # Linear fallback when the per-step k storage is empty (e.g. SDE/SDDE
    # solutions that reuse OrdinaryDiffEqCore.InterpolationData but never
    # populate ks). Without this, ks[i₊] throws a BoundsError before we
    # ever reach the linear-fallback inside _ode_interpolant.
    if isempty(ks)
        return linear_interpolant(
            Θ, dt, timeseries[i₋], timeseries[i₊], idxs, deriv
        )
    end
    _ode_addsteps_to!(
        ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
        cache
    ) # update the kcurrent
    return ode_interpolant(
        Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
        cache, idxs, deriv, differential_vars
    )
end
function evaluate_composite_cache(
        f::F, Θ, dt, timeseries, i₋, i₊,
        caches::Tuple{C1, C2, Vararg}, idxs,
        deriv, ks, ts, p, cacheid, differential_vars
    ) where {F, C1, C2}
    if (cacheid -= 1) != 0
        return evaluate_composite_cache(
            f, Θ, dt, timeseries, i₋, i₊, Base.tail(caches),
            idxs,
            deriv, ks, ts, p, cacheid, differential_vars
        )
    end
    return _evaluate_interpolant(
        f, Θ, dt, timeseries, i₋, i₊,
        first(caches), idxs,
        deriv, ks, ts, p, differential_vars
    )
end
function evaluate_composite_cache(
        f::F, Θ, dt, timeseries, i₋, i₊,
        caches::Tuple{C}, idxs,
        deriv, ks, ts, p, _, differential_vars
    ) where {F, C}
    return _evaluate_interpolant(
        f, Θ, dt, timeseries, i₋, i₊,
        only(caches), idxs,
        deriv, ks, ts, p, differential_vars
    )
end

function evaluate_default_cache(
        f::F, Θ, dt, timeseries, i₋, i₊,
        cache::DefaultCache, idxs, deriv, ks, ts, p, cacheid, differential_vars
    ) where {F}
    if cacheid == 1
        return _evaluate_interpolant(
            f, Θ, dt, timeseries, i₋, i₊,
            cache.cache1, idxs, deriv, ks, ts, p, differential_vars
        )
    elseif cacheid == 2
        return _evaluate_interpolant(
            f, Θ, dt, timeseries, i₋, i₊,
            cache.cache2, idxs, deriv, ks, ts, p, differential_vars
        )
    elseif cacheid == 3
        return _evaluate_interpolant(
            f, Θ, dt, timeseries, i₋, i₊,
            cache.cache3, idxs, deriv, ks, ts, p, differential_vars
        )
    elseif cacheid == 4
        return _evaluate_interpolant(
            f, Θ, dt, timeseries, i₋, i₊,
            cache.cache4, idxs, deriv, ks, ts, p, differential_vars
        )
    elseif cacheid == 5
        return _evaluate_interpolant(
            f, Θ, dt, timeseries, i₋, i₊,
            cache.cache5, idxs, deriv, ks, ts, p, differential_vars
        )
    elseif cacheid == 6
        return _evaluate_interpolant(
            f, Θ, dt, timeseries, i₋, i₊,
            cache.cache6, idxs, deriv, ks, ts, p, differential_vars
        )
    end
end

function evaluate_interpolant(
        f::F, Θ, dt, timeseries, i₋, i₊, cache, idxs,
        deriv, ks, ts, id, p, differential_vars
    ) where {F}
    if i₋ == i₊ && deriv === Val{0}
        return linear_interpolant(Θ, dt, timeseries[i₋], timeseries[i₊], idxs, deriv)
    elseif isdiscretecache(cache)
        return ode_interpolant(
            Θ, dt, timeseries[i₋], timeseries[i₊], 0, cache, idxs,
            deriv, differential_vars
        )
    elseif !id.dense || isempty(ks)
        # SDE/SDDE solutions reuse OrdinaryDiffEqCore.InterpolationData but
        # never populate ks; fall back to linear interpolation in that case
        # to avoid a BoundsError when accessing ks[i₊] below.
        return linear_interpolant(Θ, dt, timeseries[i₋], timeseries[i₊], idxs, deriv)
    elseif cache isa CompositeCache
        return evaluate_composite_cache(
            f, Θ, dt, timeseries, i₋, i₊, cache.caches, idxs,
            deriv, ks, ts, p, id.alg_choice[i₊], differential_vars
        )
    elseif cache isa DefaultCache
        return evaluate_default_cache(
            f, Θ, dt, timeseries, i₋, i₊, cache, idxs,
            deriv, ks, ts, p, id.alg_choice[i₊], differential_vars
        )
    else
        return _evaluate_interpolant(
            f, Θ, dt, timeseries, i₋, i₊,
            cache, idxs, deriv, ks, ts, p, differential_vars
        )
    end
end

"""
    ode_interpolation(tvals, ts, timeseries, ks)

Get the value at tvals where the solution is known at the
times ts (sorted), with values timeseries and derivatives ks
"""
function ode_interpolation(
        tvals, id::I, idxs, ::Type{deriv}, p,
        continuity::Symbol = :left
    ) where {I, deriv}
    (; ts, timeseries, ks, f, cache, differential_vars) = id
    @inbounds tdir = sign(ts[end] - ts[1])
    idx = sortperm(tvals, rev = tdir < 0)
    # start the search thinking it's ts[1]-ts[2]
    i₋₊ref = Ref((1, 2))
    vals = map(idx) do j
        t = tvals[j]
        (i₋, i₊) = i₋₊ref[]
        if continuity === :left
            # ts[i₋] < t ≤ ts[i₊] (in tdir order); i₋, i₊ = 1, 2 for t ≤ ts[1] and lastindex(ts)-1, lastindex(ts) past the end; a zero-width interval at t (duplicated knot) collapses to i₊ = i₋.
            i₊ = min(lastindex(ts), _searchsortedfirst(ts, t, i₊, tdir > 0))
            i₋ = i₊ > 1 ? i₊ - 1 : i₊
            (i₋, i₊) = _collapse_left_duplicate_knot(i₋, i₊, ts, t)
        else
            # we have i₋ = i₊ - 1 = 1 if t < ts[1], i₊ = i₋ = lastindex(ts) if t = ts[end],
            # and otherwise i₋ and i₊ satisfy ts[i₋] ≤ t < ts[i₊]
            i₋ = max(1, _searchsortedlast(ts, t, i₋, tdir > 0))
            i₊ = i₋ < lastindex(ts) ? i₋ + 1 : i₋
        end
        id.sensitivitymode && error(SENSITIVITY_INTERP_MESSAGE)
        i₋₊ref[] = (i₋, i₊)
        dt = ts[i₊] - ts[i₋]
        Θ = iszero(dt) ? oneunit(t) / oneunit(dt) : (t - ts[i₋]) / dt
        evaluate_interpolant(
            f, Θ, dt, timeseries, i₋, i₊, cache, idxs,
            deriv, ks, ts, id, p, differential_vars
        )
    end
    invpermute!(vals, idx)
    return DiffEqArray(vals, tvals)
end

"""
ode_interpolation(tvals,ts,timeseries,ks)

Get the value at tvals where the solution is known at the
times ts (sorted), with values timeseries and derivatives ks
"""
function ode_interpolation!(
        vals, tvals, id::I, idxs, ::Type{deriv}, p,
        continuity::Symbol = :left
    ) where {I, deriv}
    (; ts, timeseries, ks, f, cache, differential_vars) = id
    # `vals` slots are read only on the mutate-in-place path (array elements);
    # on the `_set_val!` path they may be uninitialized (`Any`/`BigFloat` undef).
    # Only the slots the main loop writes (`eachindex(tvals)`) are checked —
    # `vals` may be longer than `tvals`, with untouched extra slots.
    if idxs !== nothing && !isempty(vals) && _vals_eltype(vals) <: AbstractArray
        for i in eachindex(tvals)
            _check_interpolant_out_length(_get_val(vals, i), idxs)
        end
    end
    @inbounds tdir = sign(ts[end] - ts[1])
    idx = sortperm(tvals, rev = tdir < 0)

    # start the search thinking it's in ts[1]-ts[2]
    i₋ = 1
    i₊ = 2
    # if CompositeCache, have an inplace cache for lower allocations
    # (expecting the same algorithms for large portions of ts)
    current_alg = nothing
    cache_i₊ = nothing
    if cache isa CompositeCache
        current_alg = id.alg_choice[i₊]
        cache_i₊ = cache.caches[current_alg]
    elseif cache isa DefaultCache
        current_alg = id.alg_choice[i₊]
    else
        cache_i₊ = cache
    end
    last_idxs_axes = nothing
    @inbounds for j in idx
        t = tvals[j]

        if continuity === :left
            # ts[i₋] < t ≤ ts[i₊] (in tdir order); i₋, i₊ = 1, 2 for t ≤ ts[1] and lastindex(ts)-1, lastindex(ts) past the end; a zero-width interval at t (duplicated knot) collapses to i₊ = i₋.
            i₊ = min(lastindex(ts), _searchsortedfirst(ts, t, i₊, tdir > 0))
            i₋ = i₊ > 1 ? i₊ - 1 : i₊
            (i₋, i₊) = _collapse_left_duplicate_knot(i₋, i₊, ts, t)
        else
            # we have i₋ = i₊ - 1 = 1 if t < ts[1], i₊ = i₋ = lastindex(ts) if t = ts[end],
            # and otherwise i₋ and i₊ satisfy ts[i₋] ≤ t < ts[i₊]
            i₋ = max(1, _searchsortedlast(ts, t, i₋, tdir > 0))
            i₊ = i₋ < lastindex(ts) ? i₋ + 1 : i₋
        end
        id.sensitivitymode && error(SENSITIVITY_INTERP_MESSAGE)
        # Mutate-in-place path (`vals` elements are arrays): read each slot and
        # validate length. Replace-slot path (`_set_val!`): do not read the slot
        # (may be uninitialized `Any`/`BigFloat`), but still validate idxs vs state.
        ax = (axes(timeseries[i₋]), axes(timeseries[i₊]))
        if _vals_eltype(vals) <: AbstractArray
            out_j = _get_val(vals, j)
            # `idxs` / full-state `out` validity depends only on the states' axes;
            # skip the idxs rescan while consecutive intervals keep the axes already
            # validated. For `idxs === nothing`, still O(1)-check each time's `out`
            # length against those axes (not a rescan).
            if ax != last_idxs_axes
                _check_interpolant_idxs_out(timeseries[i₋], out_j, idxs)
                _check_interpolant_idxs_out(timeseries[i₊], out_j, idxs)
                last_idxs_axes = ax
            elseif idxs === nothing
                if !(timeseries[i₋] isa Number) && !(out_j isa Number)
                    length(out_j) == length(timeseries[i₋]) ||
                        _throw_interpolant_length_mismatch(
                        length(out_j), length(timeseries[i₋])
                    )
                end
                if !(timeseries[i₊] isa Number) && !(out_j isa Number)
                    length(out_j) == length(timeseries[i₊]) ||
                        _throw_interpolant_length_mismatch(
                        length(out_j), length(timeseries[i₊])
                    )
                end
            end
        elseif idxs !== nothing
            if ax != last_idxs_axes
                _check_interpolant_idxs(timeseries[i₋], idxs)
                _check_interpolant_idxs(timeseries[i₊], idxs)
                last_idxs_axes = ax
            end
        end

        dt = ts[i₊] - ts[i₋]
        Θ = iszero(dt) ? oneunit(t) / oneunit(dt) : (t - ts[i₋]) / dt

        if i₋ == i₊ && deriv === Val{0}
            if _vals_eltype(vals) <: AbstractArray
                linear_interpolant!(
                    _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], idxs, deriv
                )
            else
                _set_val!(
                    vals, j,
                    linear_interpolant(
                        Θ, dt, timeseries[i₋], timeseries[i₊], idxs, deriv
                    )
                )
            end
        elseif isdiscretecache(cache)
            if _vals_eltype(vals) <: AbstractArray
                ode_interpolant!(
                    _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], 0, cache,
                    idxs, deriv, differential_vars
                )
            else
                _set_val!(
                    vals, j, ode_interpolant(
                        Θ, dt, timeseries[i₋], timeseries[i₊], 0, cache,
                        idxs, deriv, differential_vars
                    )
                )
            end
        elseif !id.dense || isempty(ks)
            if _vals_eltype(vals) <: AbstractArray
                linear_interpolant!(
                    _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], idxs,
                    deriv
                )
            else
                _set_val!(
                    vals, j, linear_interpolant(
                        Θ, dt, timeseries[i₋], timeseries[i₊], idxs,
                        deriv
                    )
                )
            end
        elseif cache isa DefaultCache
            if current_alg != id.alg_choice[i₊] # switched algorithm
                current_alg = id.alg_choice[i₊]
                if current_alg == 1
                    _ode_addsteps_to!(
                        ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                        cache.cache1
                    ) # update the kcurrent
                    if _vals_eltype(vals) <: AbstractArray
                        ode_interpolant!(
                            _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                            cache.cache1, idxs, deriv, differential_vars
                        )
                    else
                        _set_val!(
                            vals, j, ode_interpolant(
                                Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                                cache.cache1, idxs, deriv, differential_vars
                            )
                        )
                    end
                elseif current_alg == 2
                    _ode_addsteps_to!(
                        ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                        cache.cache2
                    ) # update the kcurrent
                    if _vals_eltype(vals) <: AbstractArray
                        ode_interpolant!(
                            _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                            cache.cache2, idxs, deriv, differential_vars
                        )
                    else
                        _set_val!(
                            vals, j, ode_interpolant(
                                Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                                cache.cache2, idxs, deriv, differential_vars
                            )
                        )
                    end
                elseif current_alg == 3
                    _ode_addsteps_to!(
                        ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                        cache.cache3
                    ) # update the kcurrent
                    if _vals_eltype(vals) <: AbstractArray
                        ode_interpolant!(
                            _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                            cache.cache3, idxs, deriv, differential_vars
                        )
                    else
                        _set_val!(
                            vals, j, ode_interpolant(
                                Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                                cache.cache3, idxs, deriv, differential_vars
                            )
                        )
                    end
                elseif current_alg == 4
                    _ode_addsteps_to!(
                        ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                        cache.cache4
                    ) # update the kcurrent
                    if _vals_eltype(vals) <: AbstractArray
                        ode_interpolant!(
                            _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                            cache.cache4, idxs, deriv, differential_vars
                        )
                    else
                        _set_val!(
                            vals, j, ode_interpolant(
                                Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                                cache.cache4, idxs, deriv, differential_vars
                            )
                        )
                    end
                elseif current_alg == 5
                    _ode_addsteps_to!(
                        ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                        cache.cache5
                    ) # update the kcurrent
                    if _vals_eltype(vals) <: AbstractArray
                        ode_interpolant!(
                            _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                            cache.cache5, idxs, deriv, differential_vars
                        )
                    else
                        _set_val!(
                            vals, j, ode_interpolant(
                                Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                                cache.cache5, idxs, deriv, differential_vars
                            )
                        )
                    end
                elseif current_alg == 6
                    _ode_addsteps_to!(
                        ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                        cache.cache6
                    ) # update the kcurrent
                    if _vals_eltype(vals) <: AbstractArray
                        ode_interpolant!(
                            _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                            cache.cache6, idxs, deriv, differential_vars
                        )
                    else
                        _set_val!(
                            vals, j, ode_interpolant(
                                Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                                cache.cache6, idxs, deriv, differential_vars
                            )
                        )
                    end
                end
            end
        else
            if cache isa CompositeCache
                if current_alg != id.alg_choice[i₊] # switched algorithm
                    current_alg = id.alg_choice[i₊]
                    @inbounds cache_i₊ = cache.caches[current_alg] # this alloc is costly
                end
            end
            _ode_addsteps_to!(
                ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                cache_i₊
            ) # update the kcurrent
            if _vals_eltype(vals) <: AbstractArray
                ode_interpolant!(
                    _get_val(vals, j), Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache_i₊, idxs, deriv, differential_vars
                )
            else
                _set_val!(
                    vals, j, ode_interpolant(
                        Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                        cache_i₊, idxs, deriv, differential_vars
                    )
                )
            end
        end
    end

    return vals
end

"""
    ode_interpolation(tval::Number, ts, timeseries, ks)

Get the value at tval where the solution is known at the
times ts (sorted), with values timeseries and derivatives ks
"""
function ode_interpolation(
        tval::Number, id::I, idxs, ::Type{deriv}, p,
        continuity::Symbol = :left
    ) where {I, deriv}
    (; ts, timeseries, ks, f, cache, differential_vars) = id
    @inbounds tdir = sign(ts[end] - ts[1])

    if continuity === :left
        # ts[i₋] < tval ≤ ts[i₊] (in tdir order); i₋, i₊ = 1, 2 for tval ≤ ts[1] and lastindex(ts)-1, lastindex(ts) past the end; a zero-width interval at tval (duplicated knot) collapses to i₊ = i₋.
        i₊ = min(lastindex(ts), _searchsortedfirst(_ts_hint(id), ts, tval, 2, tdir > 0))
        i₋ = i₊ > 1 ? i₊ - 1 : i₊
        (i₋, i₊) = _collapse_left_duplicate_knot(i₋, i₊, ts, tval)
    else
        # we have i₋ = i₊ - 1 = 1 if tval < ts[1], i₊ = i₋ = lastindex(ts) if tval = ts[end],
        # and otherwise i₋ and i₊ satisfy ts[i₋] ≤ tval < ts[i₊]
        i₋ = max(1, _searchsortedlast(_ts_hint(id), ts, tval, 1, tdir > 0))
        i₊ = i₋ < lastindex(ts) ? i₋ + 1 : i₋
    end
    id.sensitivitymode && error(SENSITIVITY_INTERP_MESSAGE)

    @inbounds begin
        dt = ts[i₊] - ts[i₋]
        Θ = iszero(dt) ? oneunit(tval) / oneunit(dt) : (tval - ts[i₋]) / dt

        if i₋ == i₊ && deriv === Val{0}
            val = linear_interpolant(Θ, dt, timeseries[i₋], timeseries[i₊], idxs, deriv)
        elseif isdiscretecache(cache)
            val = ode_interpolant(
                Θ, dt, timeseries[i₋], timeseries[i₊], 0, cache, idxs,
                deriv, differential_vars
            )
        elseif !id.dense || isempty(ks)
            val = linear_interpolant(Θ, dt, timeseries[i₋], timeseries[i₊], idxs, deriv)
        elseif cache isa CompositeCache
            _ode_addsteps_to!(
                ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                cache.caches[id.alg_choice[i₊]]
            ) # update the kcurrent
            val = ode_interpolant(
                Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                cache.caches[id.alg_choice[i₊]], idxs, deriv, differential_vars
            )
        elseif cache isa DefaultCache
            alg_choice = id.alg_choice[i₊]
            if alg_choice == 1
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache1
                ) # update the kcurrent
                val = ode_interpolant(
                    Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache1, idxs, deriv, differential_vars
                )
            elseif alg_choice == 2
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache2
                ) # update the kcurrent
                val = ode_interpolant(
                    Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache2, idxs, deriv, differential_vars
                )
            elseif alg_choice == 3
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache3
                ) # update the kcurrent
                val = ode_interpolant(
                    Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache3, idxs, deriv, differential_vars
                )
            elseif alg_choice == 4
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache4
                ) # update the kcurrent
                val = ode_interpolant(
                    Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache4, idxs, deriv, differential_vars
                )
            elseif alg_choice == 5
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache5
                ) # update the kcurrent
                val = ode_interpolant(
                    Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache5, idxs, deriv, differential_vars
                )
            elseif alg_choice == 6
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache6
                ) # update the kcurrent
                val = ode_interpolant(
                    Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache6, idxs, deriv, differential_vars
                )
            else
                error("DefaultCache invalid alg_choice. File an issue.")
            end
        else
            _ode_addsteps_to!(
                ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                cache
            ) # update the kcurrent
            val = ode_interpolant(
                Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊], cache,
                idxs, deriv, differential_vars
            )
        end
    end

    return val
end

"""
    ode_interpolation!(out, tval::Number, ts, timeseries, ks)

Get the value at tval where the solution is known at the
times ts (sorted), with values timeseries and derivatives ks
"""
function ode_interpolation!(
        out, tval::Number, id::I, idxs, ::Type{deriv}, p,
        continuity::Symbol = :left
    ) where {I, deriv}
    (; ts, timeseries, ks, f, cache, differential_vars) = id
    _check_interpolant_out_length(out, idxs)
    @inbounds tdir = sign(ts[end] - ts[1])

    if continuity === :left
        # ts[i₋] < tval ≤ ts[i₊] (in tdir order); i₋, i₊ = 1, 2 for tval ≤ ts[1] and lastindex(ts)-1, lastindex(ts) past the end; a zero-width interval at tval (duplicated knot) collapses to i₊ = i₋.
        i₊ = min(lastindex(ts), _searchsortedfirst(_ts_hint(id), ts, tval, 2, tdir > 0))
        i₋ = i₊ > 1 ? i₊ - 1 : i₊
        (i₋, i₊) = _collapse_left_duplicate_knot(i₋, i₊, ts, tval)
    else
        # we have i₋ = i₊ - 1 = 1 if tval < ts[1], i₊ = i₋ = lastindex(ts) if tval = ts[end],
        # and otherwise i₋ and i₊ satisfy ts[i₋] ≤ tval < ts[i₊]
        i₋ = max(1, _searchsortedlast(_ts_hint(id), ts, tval, 1, tdir > 0))
        i₊ = i₋ < lastindex(ts) ? i₋ + 1 : i₋
    end
    id.sensitivitymode && error(SENSITIVITY_INTERP_MESSAGE)
    _check_interpolant_idxs_out(timeseries[i₋], out, idxs)
    _check_interpolant_idxs_out(timeseries[i₊], out, idxs)

    @inbounds begin
        dt = ts[i₊] - ts[i₋]
        Θ = iszero(dt) ? oneunit(tval) / oneunit(dt) : (tval - ts[i₋]) / dt

        if i₋ == i₊ && deriv === Val{0}
            linear_interpolant!(out, Θ, dt, timeseries[i₋], timeseries[i₊], idxs, deriv)
        elseif isdiscretecache(cache)
            ode_interpolant!(
                out, Θ, dt, timeseries[i₋], timeseries[i₊], 0, cache, idxs,
                deriv, differential_vars
            )
        elseif !id.dense || isempty(ks)
            linear_interpolant!(out, Θ, dt, timeseries[i₋], timeseries[i₊], idxs, deriv)
        elseif cache isa CompositeCache
            _ode_addsteps_to!(
                ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                cache.caches[id.alg_choice[i₊]]
            ) # update the kcurrent
            ode_interpolant!(
                out, Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                cache.caches[id.alg_choice[i₊]], idxs, deriv, differential_vars
            )
        elseif cache isa DefaultCache
            alg_choice = id.alg_choice[i₊]
            if alg_choice == 1
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache1
                ) # update the kcurrent
                ode_interpolant!(
                    out, Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache1, idxs, deriv, differential_vars
                )
            elseif alg_choice == 2
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache2
                ) # update the kcurrent
                ode_interpolant!(
                    out, Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache2, idxs, deriv, differential_vars
                )
            elseif alg_choice == 3
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache3
                ) # update the kcurrent
                ode_interpolant!(
                    out, Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache3, idxs, deriv, differential_vars
                )
            elseif alg_choice == 4
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache4
                ) # update the kcurrent
                ode_interpolant!(
                    out, Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache4, idxs, deriv, differential_vars
                )
            elseif alg_choice == 5
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache5
                ) # update the kcurrent
                ode_interpolant!(
                    out, Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache5, idxs, deriv, differential_vars
                )
            elseif alg_choice == 6
                _ode_addsteps_to!(
                    ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                    cache.cache6
                ) # update the kcurrent
                ode_interpolant!(
                    out, Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊],
                    cache.cache6, idxs, deriv, differential_vars
                )
            else
                error("DefaultCache invalid alg_choice. File an issue.")
            end
        else
            _ode_addsteps_to!(
                ts[i₊], ks[i₊], ts[i₋], timeseries[i₋], timeseries[i₊], dt, f, p,
                cache
            ) # update the kcurrent
            ode_interpolant!(
                out, Θ, dt, timeseries[i₋], timeseries[i₊], ks[i₊], cache,
                idxs, deriv, differential_vars
            )
        end
    end

    return out
end

# No-op: SDE uses linear interpolation, not Hermite, so no k values needed.
@inline function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::StochasticDiffEqCache,
        always_calc_begin = false, allow_calc_end = true, force_calc_end = false
    )
    return nothing
end

# By default, Hermite interpolant so update the derivative at the two ends
"""
    _ode_addsteps!(k, t, uprev, u, dt, f, p, cache, always_calc_begin = false, allow_calc_end = true, force_calc_end = false)

Generic fallback for [`ode_addsteps!`](@ref) that fills `k[1]`, `k[2]` with the
RHS at the step endpoints (`f(uprev, p, t)` and `f(u, p, t+dt)`), sufficient for
cubic-Hermite dense output.
"""
function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache, always_calc_begin = false,
        allow_calc_end = true, force_calc_end = false
    )
    return hermite_addsteps!(k, t, t + dt, uprev, u, f, p, cache, always_calc_begin)
end

@inline function _ode_addsteps_to!(
        t_end, k, t, uprev, u, dt, f, p, cache,
        always_calc_begin = false, allow_calc_end = true, force_calc_end = false
    )
    if t + dt === t_end
        return _ode_addsteps!(k, t, uprev, u, dt, f, p, cache, always_calc_begin, allow_calc_end, force_calc_end)
    end
    return _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache, always_calc_begin, allow_calc_end, force_calc_end, t_end
    )
end

# Cache implementations can opt in to an explicit right endpoint.
@inline function _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache,
        always_calc_begin, allow_calc_end, force_calc_end, t_end
    )
    return _ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache, always_calc_begin, allow_calc_end, force_calc_end
    )
end

"""
    hermite_addsteps!(k, t, t_end, uprev, u, f, p, cache, always_calc_begin)

Fill the first two entries of `k` with the RHS at the left and right endpoints
of the step for cubic Hermite interpolation. Evaluate the RHS when `k` has
fewer than two entries or `always_calc_begin` is true.
"""
function hermite_addsteps!(k, t, t_end, uprev, u, f, p, cache, always_calc_begin)
    if length(k) < 2 || always_calc_begin
        if cache isa OrdinaryDiffEqMutableCache
            rtmp = similar(u, eltype(eltype(k)))
            f(rtmp, uprev, p, t)
            copyat_or_push!(k, 1, rtmp)
            f(rtmp, u, p, t_end)
            copyat_or_push!(k, 2, rtmp)
        else
            copyat_or_push!(k, 1, f(uprev, p, t))
            copyat_or_push!(k, 2, f(u, p, t_end))
        end
    end
    return nothing
end

# ode_interpolant and ode_interpolant! dispatch
"""
    ode_interpolant(Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{deriv}}, differential_vars)

Evaluate the out-of-place dense-output interpolant at fraction `Θ ∈ [0, 1]` of a
step of length `dt` from `y₀` to `y₁`, using the stage-derivative history `k` and
the algorithm `cache`. `idxs` selects components (or `nothing` for all), `deriv`
is the derivative order, and `differential_vars` masks algebraic components for
DAEs. Solver sublibraries add methods for their cache types; the fallback is
Hermite (or linear when `k` is empty).
"""
function ode_interpolant(
        Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{TI}}, differential_vars
    ) where {TI}
    return _ode_interpolant(Θ, dt, y₀, y₁, k, cache, idxs, T, differential_vars)
end

function ode_interpolant(
        Θ, dt, y₀, y₁, k, cache::OrdinaryDiffEqMutableCache, idxs,
        T::Type{Val{TI}}, differential_vars
    ) where {TI}
    # Empty (zero-dimensional) continuous state: there is nothing to interpolate,
    # and the branches below would index into the empty state (`first(y₁)`). Bail
    # out with an empty result. https://github.com/SciML/OrdinaryDiffEq.jl/issues/3778
    if y₁ isa AbstractArray && isempty(y₁) && !(idxs isa Number)
        return idxs === nothing ? copy(y₁) : y₁[idxs]
    end
    return if idxs isa Number || !ArrayInterface.ismutable(y₀)
        # typeof(y₀) can be these if saveidxs gives a single value
        _ode_interpolant(Θ, dt, y₀, y₁, k, cache, idxs, T, differential_vars)
    elseif idxs isa Nothing
        if y₁ isa Array{<:Number}
            out = similar(y₁, eltype(first(y₁) * oneunit(Θ)))
            copyto!(out, y₁)
        else
            out = oneunit(Θ) .* y₁
        end
        _ode_interpolant!(out, Θ, dt, y₀, y₁, k, cache, idxs, T, differential_vars)
    else
        if y₁ isa Array{<:Number}
            out = similar(y₁, eltype(first(y₁) * oneunit(Θ)), axes(idxs))
            for i in eachindex(idxs)
                out[i] = y₁[idxs[i]]
            end
        else
            out = oneunit(Θ) .* y₁[idxs]
        end
        _ode_interpolant!(out, Θ, dt, y₀, y₁, k, cache, idxs, T, differential_vars)
    end
end

"""
    ode_interpolant!(out, Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{deriv}}, differential_vars)

In-place version of [`ode_interpolant`](@ref): write the interpolated value into
`out`.
"""
function ode_interpolant!(
        out, Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{TI}}, differential_vars
    ) where {TI}
    return _ode_interpolant!(out, Θ, dt, y₀, y₁, k, cache, idxs, T, differential_vars)
end

##################### Hermite Interpolants

# Helper for indexing differential_vars: scalar Bool broadcasts as-is,
# arrays are indexed normally. The compiler specializes away the branch.
@inline _dv(dv::Bool, _) = dv
@inline _dv(dv, i) = dv[i]

"""
    interpolation_differential_vars(differential_vars, y₀, idxs)

Resolve the per-component differential-vs-algebraic mask actually used by the
interpolant, given the problem's `differential_vars`, the value `y₀`, and the
selected `idxs`. Returns `true` when all selected components are differential,
`false` when the mask is undefined (forcing linear interpolation), or the
appropriate (sub)mask otherwise.
"""
function interpolation_differential_vars(differential_vars, y₀, idxs)
    if isnothing(differential_vars)
        if y₀ isa Number
            return true
        elseif idxs === nothing
            return true
        elseif idxs isa Number
            return true
        else
            return true
        end
    elseif differential_vars isa DifferentialVarsUndefined #for non diagonal mass matrices, use linear interpolation.
        if y₀ isa Number
            return false
        elseif idxs === nothing
            return false
        elseif idxs isa Number
            return false
        else
            return false
        end
    elseif idxs isa Number
        return return differential_vars[idxs]
    elseif idxs === nothing
        return differential_vars
    else
        return @view differential_vars[idxs]
    end
end

# If no dispatch found, assume Hermite (or linear when k is empty, e.g. SDE)
"""
    _ode_interpolant(Θ, dt, y₀, y₁, k, cache, idxs, T, differential_vars)

Low-level out-of-place interpolation kernel dispatched on the `cache` type. The
generic fallback performs cubic Hermite interpolation (linear when there are fewer
than two stage derivatives). Solver sublibraries specialize this for their own
dense-output formulas.
"""
function _ode_interpolant(
        Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{TI}}, differential_vars
    ) where {TI}
    TI > 3 && throw(DerivativeOrderNotPossibleError())

    # Linear fallback when no dense output vectors (e.g. SDE)
    # Hermite interpolation requires at least 2 stages (k[1] and k[2])
    if isempty(k) || length(k) < 2
        return linear_interpolant(Θ, dt, y₀, y₁, idxs, T)
    end

    differential_vars = interpolation_differential_vars(differential_vars, y₀, idxs)
    return hermite_interpolant(
        Θ, dt, y₀, y₁, k, Val{cache isa OrdinaryDiffEqMutableCache},
        idxs, T, differential_vars
    )
end

"""
    _ode_interpolant!(out, Θ, dt, y₀, y₁, k, cache, idxs, T, differential_vars)

In-place counterpart of [`_ode_interpolant`](@ref); writes into `out`.
"""
function _ode_interpolant!(
        out, Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{TI}}, differential_vars
    ) where {TI}
    TI > 3 && throw(DerivativeOrderNotPossibleError())

    # Hermite interpolation requires at least 2 stages (k[1] and k[2])
    if isempty(k) || length(k) < 2
        return linear_interpolant!(out, Θ, dt, y₀, y₁, idxs, T)
    end

    differential_vars = interpolation_differential_vars(differential_vars, y₀, idxs)
    return hermite_interpolant!(out, Θ, dt, y₀, y₁, k, idxs, T, differential_vars)
end

# Hairer Norsett Wanner Solving Ordinary Differential Euations I - Nonstiff Problems Page 190
# Hermite Interpolation, chosen if no other dispatch for ode_interpolant
"""
    hermite_interpolant(Θ, dt, y₀, y₁, k, ::Val{mutable}, idxs, T::Type{Val{deriv}}, differential_vars)

Evaluate the cubic-Hermite interpolant (or its `deriv`-th derivative) between `y₀`
and `y₁` from the endpoint derivatives `k[1]`, `k[2]`. Algebraic components
(`differential_vars` false) fall back to linear interpolation.
"""
@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, ::Type{Val{false}}, idxs::Nothing,
        T::Type{Val{0}}, differential_vars
    )
    #@.. broadcast=false (1-Θ)*y₀+Θ*y₁+Θ*(Θ-1)*((1-2Θ)*(y₁-y₀)+(Θ-1)*dt*k[1] + Θ*dt*k[2])
    if all(differential_vars)
        @inbounds (1 - Θ) * y₀ + Θ * y₁ +
            (
            Θ * (Θ - 1) *
                ((1 - 2Θ) * (y₁ - y₀) + (Θ - 1) * dt * k[1] + Θ * dt * k[2])
        )
    else
        @inbounds (1 - Θ) * y₀ + Θ * y₁ +
            differential_vars .* (
            Θ * (Θ - 1) *
                ((1 - 2Θ) * (y₁ - y₀) + (Θ - 1) * dt * k[1] + Θ * dt * k[2])
        )
    end
end

@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, ::Type{Val{true}}, idxs::Nothing,
        T::Type{Val{0}}, differential_vars
    )
    #@.. broadcast=false (1-Θ)*y₀+Θ*y₁+Θ*(Θ-1)*((1-2Θ)*(y₁-y₀)+(Θ-1)*dt*k[1] + Θ*dt*k[2])
    if all(differential_vars)
        @inbounds @.. broadcast = false (1 - Θ) * y₀ + Θ * y₁ +
            Θ * (Θ - 1) *
            ((1 - 2Θ) * (y₁ - y₀) + (Θ - 1) * dt * k[1] + Θ * dt * k[2])
    else
        @inbounds @.. broadcast = false (1 - Θ) * y₀ + Θ * y₁ +
            differential_vars * Θ * (Θ - 1) *
            ((1 - 2Θ) * (y₁ - y₀) + (Θ - 1) * dt * k[1] + Θ * dt * k[2])
    end
end

@muladd function hermite_interpolant(
        Θ, dt, y₀::Array, y₁, k, ::Type{Val{true}},
        idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    out = similar(y₀)
    @inbounds @simd ivdep for i in eachindex(y₀)
        out[i] = (1 - Θ) * y₀[i] + Θ * y₁[i] +
            _dv(differential_vars, i) * Θ * (Θ - 1) *
            ((1 - 2Θ) * (y₁[i] - y₀[i]) + (Θ - 1) * dt * k[1][i] + Θ * dt * k[2][i])
    end
end

@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{0}}, differential_vars
    )
    # return @.. broadcast=false (1-Θ)*y₀[idxs]+Θ*y₁[idxs]+Θ*(Θ-1)*((1-2Θ)*(y₁[idxs]-y₀[idxs])+(Θ-1)*dt*k[1][idxs] + Θ*dt*k[2][idxs])
    if all(differential_vars)
        return (1 - Θ) * y₀[idxs] + Θ * y₁[idxs] +
            (
            Θ * (Θ - 1) *
                (
                (1 - 2Θ) * (y₁[idxs] - y₀[idxs]) + (Θ - 1) * dt * k[1][idxs] +
                    Θ * dt * k[2][idxs]
            )
        )
    else
        return (1 - Θ) * y₀[idxs] + Θ * y₁[idxs] +
            differential_vars .* (
            Θ * (Θ - 1) *
                (
                (1 - 2Θ) * (y₁[idxs] - y₀[idxs]) + (Θ - 1) * dt * k[1][idxs] +
                    Θ * dt * k[2][idxs]
            )
        )
    end
end

"""
    hermite_interpolant!(out, Θ, dt, y₀, y₁, k, idxs, T::Type{Val{deriv}}, differential_vars)

In-place cubic-Hermite interpolation, writing into `out`. See
[`hermite_interpolant`](@ref).
"""
@muladd function hermite_interpolant!(
        out, Θ, dt, y₀, y₁, k, idxs::Nothing, T::Type{Val{0}}, differential_vars
    )
    if all(differential_vars)
        @inbounds @.. broadcast = false out = (1 - Θ) * y₀ + Θ * y₁ +
            Θ * (Θ - 1) *
            (
            (1 - 2Θ) * (y₁ - y₀) + (Θ - 1) * dt * k[1] +
                Θ * dt * k[2]
        )
    else
        @inbounds @.. broadcast = false out = (1 - Θ) * y₀ + Θ * y₁ +
            differential_vars * Θ * (Θ - 1) *
            (
            (1 - 2Θ) * (y₁ - y₀) + (Θ - 1) * dt * k[1] +
                Θ * dt * k[2]
        )
    end
    out
end

@muladd function hermite_interpolant!(
        out::Array, Θ, dt, y₀, y₁, k, idxs::Nothing,
        T::Type{Val{0}}, differential_vars
    )
    @inbounds @simd ivdep for i in eachindex(out)
        out[i] = (1 - Θ) * y₀[i] + Θ * y₁[i] +
            _dv(differential_vars, i) * Θ * (Θ - 1) *
            ((1 - 2Θ) * (y₁[i] - y₀[i]) + (Θ - 1) * dt * k[1][i] + Θ * dt * k[2][i])
    end
    out
end

@muladd function hermite_interpolant!(
        out, Θ, dt, y₀, y₁, k, idxs, T::Type{Val{0}}, differential_vars
    )
    if all(differential_vars)
        @views @.. broadcast = false out = (1 - Θ) * y₀[idxs] + Θ * y₁[idxs] +
            Θ * (Θ - 1) *
            (
            (1 - 2Θ) * (y₁[idxs] - y₀[idxs]) +
                (Θ - 1) * dt * k[1][idxs] + Θ * dt * k[2][idxs]
        )
    else
        @views @.. broadcast = false out = (1 - Θ) * y₀[idxs] + Θ * y₁[idxs] +
            differential_vars * Θ * (Θ - 1) *
            (
            (1 - 2Θ) * (y₁[idxs] - y₀[idxs]) +
                (Θ - 1) * dt * k[1][idxs] + Θ * dt * k[2][idxs]
        )
    end
    out
end

@muladd function hermite_interpolant!(
        out::Array, Θ, dt, y₀, y₁, k, idxs, T::Type{Val{0}}, differential_vars
    )
    @inbounds for (j, i) in enumerate(idxs)
        out[j] = (1 - Θ) * y₀[i] + Θ * y₁[i] +
            _dv(differential_vars, j) * Θ * (Θ - 1) *
            ((1 - 2Θ) * (y₁[i] - y₀[i]) + (Θ - 1) * dt * k[1][i] + Θ * dt * k[2][i])
    end
    out
end

"""
Herimte Interpolation, chosen if no other dispatch for ode_interpolant
"""
@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, ::Type{Val{false}}, idxs::Nothing,
        T::Type{Val{1}}, differential_vars
    )
    #@.. broadcast=false k[1] + Θ*(-4*dt*k[1] - 2*dt*k[2] - 6*y₀ + Θ*(3*dt*k[1] + 3*dt*k[2] + 6*y₀ - 6*y₁) + 6*y₁)/dt
    if all(differential_vars)
        @inbounds (
            k[1] +
                Θ * (
                -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                    Θ * (3 * dt * k[1] + 3 * dt * k[2] + 6 * y₀ - 6 * y₁) + 6 * y₁
            ) / dt
        )
    else
        @inbounds (.!differential_vars) .* (y₁ - y₀) / dt +
            differential_vars .* (
            k[1] +
                Θ * (
                -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                    Θ * (3 * dt * k[1] + 3 * dt * k[2] + 6 * y₀ - 6 * y₁) + 6 * y₁
            ) / dt
        )
    end
end

@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, ::Type{Val{true}}, idxs::Nothing,
        T::Type{Val{1}}, differential_vars
    )
    if all(differential_vars)
        @inbounds @.. broadcast = false !differential_vars *
            (
            (y₁ - y₀) /
                dt
        ) + (
            k[1] +
                Θ * (
                -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                    Θ *
                    (3 * dt * k[1] + 3 * dt * k[2] + 6 * y₀ - 6 * y₁) +
                    6 * y₁
            ) / dt
        )
    else
        @inbounds @.. broadcast = false !differential_vars *
            (
            (y₁ - y₀) /
                dt
        ) + differential_vars * (
            k[1] +
                Θ * (
                -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                    Θ *
                    (3 * dt * k[1] + 3 * dt * k[2] + 6 * y₀ - 6 * y₁) +
                    6 * y₁
            ) / dt
        )
    end
end

@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{1}}, differential_vars
    )
    if all(differential_vars)
        (
            k[1][idxs] +
                Θ * (
                -4 * dt * k[1][idxs] - 2 * dt * k[2][idxs] - 6 * y₀[idxs] +
                    Θ * (3 * dt * k[1][idxs] + 3 * dt * k[2][idxs] + 6 * y₀[idxs] - 6 * y₁[idxs]) +
                    6 * y₁[idxs]
            ) / dt
        )
    else
        (.!differential_vars) .* ((y₁[idxs] - y₀[idxs]) / dt) +
            differential_vars .* (
            k[1][idxs] +
                Θ * (
                -4 * dt * k[1][idxs] - 2 * dt * k[2][idxs] - 6 * y₀[idxs] +
                    Θ * (3 * dt * k[1][idxs] + 3 * dt * k[2][idxs] + 6 * y₀[idxs] - 6 * y₁[idxs]) +
                    6 * y₁[idxs]
            ) / dt
        )
    end
end

@muladd function hermite_interpolant!(
        out, Θ, dt, y₀, y₁, k, idxs::Nothing, T::Type{Val{1}}, differential_vars
    )
    if all(differential_vars)
        @inbounds @.. broadcast = false out = (
            k[1] +
                Θ * (
                -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                    Θ *
                    (3 * dt * k[1] + 3 * dt * k[2] + 6 * y₀ - 6 * y₁) +
                    6 * y₁
            ) / dt
        )
    else
        @inbounds @.. broadcast = false out = !differential_vars * ((y₁ - y₀) / dt) +
            differential_vars * (
            k[1] +
                Θ * (
                -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                    Θ *
                    (3 * dt * k[1] + 3 * dt * k[2] + 6 * y₀ - 6 * y₁) +
                    6 * y₁
            ) / dt
        )
    end
    out
end

@muladd function hermite_interpolant!(
        out::Array, Θ, dt, y₀, y₁, k, idxs::Nothing,
        T::Type{Val{1}}, differential_vars
    )
    @inbounds @simd ivdep for i in eachindex(out)
        out[i] = !_dv(differential_vars, i) * ((y₁[i] - y₀[i]) / dt) +
            _dv(differential_vars, i) * (
            k[1][i] +
                Θ * (
                -4 * dt * k[1][i] - 2 * dt * k[2][i] - 6 * y₀[i] +
                    Θ * (3 * dt * k[1][i] + 3 * dt * k[2][i] + 6 * y₀[i] - 6 * y₁[i]) +
                    6 * y₁[i]
            ) / dt
        )
    end
    out
end

@muladd function hermite_interpolant!(
        out, Θ, dt, y₀, y₁, k, idxs, T::Type{Val{1}}, differential_vars
    )
    if all(differential_vars)
        @views @.. broadcast = false out = (
            k[1][idxs] +
                Θ * (
                -4 * dt * k[1][idxs] - 2 * dt * k[2][idxs] -
                    6 * y₀[idxs] +
                    Θ * (
                    3 * dt * k[1][idxs] + 3 * dt * k[2][idxs] +
                        6 * y₀[idxs] - 6 * y₁[idxs]
                ) + 6 * y₁[idxs]
            ) / dt
        )
    else
        @views @.. broadcast = false out = !differential_vars * ((y₁ - y₀) / dt) +
            differential_vars * (
            k[1][idxs] +
                Θ * (
                -4 * dt * k[1][idxs] - 2 * dt * k[2][idxs] -
                    6 * y₀[idxs] +
                    Θ * (
                    3 * dt * k[1][idxs] + 3 * dt * k[2][idxs] +
                        6 * y₀[idxs] - 6 * y₁[idxs]
                ) + 6 * y₁[idxs]
            ) / dt
        )
    end
end

@muladd function hermite_interpolant!(
        out::Array, Θ, dt, y₀, y₁, k, idxs, T::Type{Val{1}}, differential_vars
    )
    @inbounds for (j, i) in enumerate(idxs)
        out[j] = !_dv(differential_vars, j) * ((y₁[i] - y₀[i]) / dt) +
            _dv(differential_vars, j) * (
            k[1][i] +
                Θ * (
                -4 * dt * k[1][i] - 2 * dt * k[2][i] - 6 * y₀[i] +
                    Θ * (3 * dt * k[1][i] + 3 * dt * k[2][i] + 6 * y₀[i] - 6 * y₁[i]) +
                    6 * y₁[i]
            ) / dt
        )
    end
    out
end

"""
Herimte Interpolation, chosen if no other dispatch for ode_interpolant
"""
@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, ::Type{Val{false}}, idxs::Nothing,
        T::Type{Val{2}}, differential_vars
    )
    if all(differential_vars)
        @inbounds (
            -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                Θ * (6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ - 12 * y₁) + 6 * y₁
        ) /
            (dt * dt)
    else
        @inbounds differential_vars .* (
            -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                Θ * (6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ - 12 * y₁) + 6 * y₁
        ) /
            (dt * dt)
    end
end

@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, ::Type{Val{true}}, idxs::Nothing,
        T::Type{Val{2}}, differential_vars
    )
    if all(differential_vars)
        @inbounds @.. broadcast = false (
            -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                Θ *
                (6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ - 12 * y₁) +
                6 * y₁
        ) / (dt * dt)
    else
        @inbounds @.. broadcast = false differential_vars *
            (
            -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                Θ *
                (6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ - 12 * y₁) +
                6 * y₁
        ) / (dt * dt)
    end
end

@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{2}}, differential_vars
    )
    if all(differential_vars)
        @views out = (
            -4 * dt * k[1][idxs] - 2 * dt * k[2][idxs] - 6 * y₀[idxs] +
                Θ * (
                6 * dt * k[1][idxs] + 6 * dt * k[2][idxs] + 12 * y₀[idxs] -
                    12 * y₁[idxs]
            ) + 6 * y₁[idxs]
        ) / (dt * dt)
    else
        @views out = differential_vars .* (-4 * dt * k[1][idxs] - 2 * dt * k[2][idxs] - 6 * y₀[idxs] + Θ * (6 * dt * k[1][idxs] + 6 * dt * k[2][idxs] + 12 * y₀[idxs] - 12 * y₁[idxs]) + 6 * y₁[idxs]) / (dt * dt)
    end
    out
end

@muladd function hermite_interpolant!(
        out, Θ, dt, y₀, y₁, k, idxs::Nothing, T::Type{Val{2}}, differential_vars
    )
    if all(differential_vars)
        @inbounds @.. broadcast = false out = (
            -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                Θ *
                (
                6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ -
                    12 * y₁
            ) +
                6 * y₁
        ) / (dt * dt)
    else
        @inbounds @.. broadcast = false out = differential_vars *
            (
            -4 * dt * k[1] - 2 * dt * k[2] - 6 * y₀ +
                Θ *
                (
                6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ -
                    12 * y₁
            ) +
                6 * y₁
        ) / (dt * dt)
    end
    out
end

@muladd function hermite_interpolant!(
        out::Array, Θ, dt, y₀, y₁, k, idxs::Nothing,
        T::Type{Val{2}}, differential_vars
    )
    @inbounds @simd ivdep for i in eachindex(out)
        out[i] = _dv(differential_vars, i) *
            (
            -4 * dt * k[1][i] - 2 * dt * k[2][i] - 6 * y₀[i] +
                Θ * (6 * dt * k[1][i] + 6 * dt * k[2][i] + 12 * y₀[i] - 12 * y₁[i]) +
                6 * y₁[i]
        ) / (dt * dt)
    end
    out
end

@muladd function hermite_interpolant!(
        out, Θ, dt, y₀, y₁, k, idxs, T::Type{Val{2}}, differential_vars
    )
    if all(differential_vars)
        @views @.. broadcast = false out = (
            -4 * dt * k[1][idxs] - 2 * dt * k[2][idxs] -
                6 * y₀[idxs] +
                Θ * (
                6 * dt * k[1][idxs] + 6 * dt * k[2][idxs] +
                    12 * y₀[idxs] - 12 * y₁[idxs]
            ) + 6 * y₁[idxs]
        ) /
            (dt * dt)
    else
        @views @.. broadcast = false out = differential_vars *
            (
            -4 * dt * k[1][idxs] - 2 * dt * k[2][idxs] -
                6 * y₀[idxs] +
                Θ * (
                6 * dt * k[1][idxs] + 6 * dt * k[2][idxs] +
                    12 * y₀[idxs] - 12 * y₁[idxs]
            ) + 6 * y₁[idxs]
        ) /
            (dt * dt)
    end
    out
end

@muladd function hermite_interpolant!(
        out::Array, Θ, dt, y₀, y₁, k, idxs, T::Type{Val{2}}, differential_vars
    )
    @inbounds for (j, i) in enumerate(idxs)
        out[j] = _dv(differential_vars, j) *
            (
            -4 * dt * k[1][i] - 2 * dt * k[2][i] - 6 * y₀[i] +
                Θ * (6 * dt * k[1][i] + 6 * dt * k[2][i] + 12 * y₀[i] - 12 * y₁[i]) +
                6 * y₁[i]
        ) / (dt * dt)
    end
    out
end

"""
Herimte Interpolation, chosen if no other dispatch for ode_interpolant
"""
@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, ::Type{Val{false}}, idxs::Nothing,
        T::Type{Val{3}}, differential_vars
    )
    #@.. broadcast=false (6*dt*k[1] + 6*dt*k[2] + 12*y₀ - 12*y₁)/(dt*dt*dt)
    if all(differential_vars)
        @inbounds (6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ - 12 * y₁) / (dt * dt * dt)
    else
        @inbounds differential_vars .* (6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ - 12 * y₁) /
            (dt * dt * dt)
    end
end

@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, ::Type{Val{true}}, idxs::Nothing,
        T::Type{Val{3}}, differential_vars
    )
    if all(differential_vars)
        @inbounds @.. broadcast = false (
            6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ -
                12 * y₁
        ) / (
            dt *
                dt *
                dt
        )
    else
        @inbounds @.. broadcast = false differential_vars *
            (
            6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ -
                12 * y₁
        ) / (
            dt *
                dt *
                dt
        )
    end
end

@muladd function hermite_interpolant(
        Θ, dt, y₀, y₁, k, cache, idxs, T::Type{Val{3}}, differential_vars
    )
    if all(differential_vars)
        @views out = (
            6 * dt * k[1][idxs] + 6 * dt * k[2][idxs] + 12 * y₀[idxs] -
                12 * y₁[idxs]
        ) /
            (dt * dt * dt)
    else
        @views out = differential_vars .* (6 * dt * k[1][idxs] + 6 * dt * k[2][idxs] + 12 * y₀[idxs] - 12 * y₁[idxs]) / (dt * dt * dt)
    end
    out
end

@muladd function hermite_interpolant!(
        out, Θ, dt, y₀, y₁, k, idxs::Nothing, T::Type{Val{3}}, differential_vars
    )
    if all(differential_vars)
        @inbounds @.. broadcast = false out = (
            6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ -
                12 * y₁
        ) /
            (dt * dt * dt)
    else
        @inbounds @.. broadcast = false out = differential_vars *
            (
            6 * dt * k[1] + 6 * dt * k[2] + 12 * y₀ -
                12 * y₁
        ) /
            (dt * dt * dt)
    end
    out
end

@muladd function hermite_interpolant!(
        out::Array, Θ, dt, y₀, y₁, k, idxs::Nothing,
        T::Type{Val{3}}, differential_vars
    )
    @inbounds @simd ivdep for i in eachindex(out)
        out[i] = _dv(differential_vars, i) *
            (6 * dt * k[1][i] + 6 * dt * k[2][i] + 12 * y₀[i] - 12 * y₁[i]) /
            (dt * dt * dt)
    end
    out
end

@muladd function hermite_interpolant!(
        out, Θ, dt, y₀, y₁, k, idxs, T::Type{Val{3}}, differential_vars
    )
    if all(differential_vars)
        @views @.. broadcast = false out = (
            6 * dt * k[1][idxs] + 6 * dt * k[2][idxs] +
                12 * y₀[idxs] - 12 * y₁[idxs]
        ) / (dt * dt * dt)
    else
        @views @.. broadcast = false out = differential_vars *
            (
            6 * dt * k[1][idxs] + 6 * dt * k[2][idxs] +
                12 * y₀[idxs] - 12 * y₁[idxs]
        ) / (dt * dt * dt)
    end
    out
end

@muladd function hermite_interpolant!(
        out::Array, Θ, dt, y₀, y₁, k, idxs, T::Type{Val{3}}, differential_vars
    )
    @inbounds for (j, i) in enumerate(idxs)
        out[j] = _dv(differential_vars, j) *
            (6 * dt * k[1][i] + 6 * dt * k[2][i] + 12 * y₀[i] - 12 * y₁[i]) /
            (dt * dt * dt)
    end
    out
end

######################## Linear Interpolants

@muladd @inline function linear_interpolant(Θ, dt, y₀, y₁, idxs::Nothing, T::Type{Val{0}})
    Θm1 = (1 - Θ)
    @.. broadcast = false Θm1 * y₀ + Θ * y₁
end

@muladd @inline function linear_interpolant(Θ, dt, y₀, y₁, idxs, T::Type{Val{0}})
    Θm1 = (1 - Θ)
    @.. broadcast = false Θm1 * y₀[idxs] + Θ * y₁[idxs]
end

@muladd @inline function linear_interpolant!(
        out, Θ, dt, y₀, y₁, idxs::Nothing,
        T::Type{Val{0}}
    )
    Θm1 = (1 - Θ)
    @.. broadcast = false out = Θm1 * y₀ + Θ * y₁
    out
end

@muladd @inline function linear_interpolant!(out, Θ, dt, y₀, y₁, idxs, T::Type{Val{0}})
    Θm1 = (1 - Θ)
    @views @.. broadcast = false out = Θm1 * y₀[idxs] + Θ * y₁[idxs]
    out
end

"""
Linear Interpolation
"""
@inline function linear_interpolant(Θ, dt, y₀, y₁, idxs::Nothing, T::Type{Val{1}})
    return (y₁ - y₀) / dt
end

@inline function linear_interpolant(Θ, dt, y₀, y₁, idxs, T::Type{Val{1}})
    return @.. broadcast = false (y₁[idxs] - y₀[idxs]) / dt
end

@inline function linear_interpolant!(out, Θ, dt, y₀, y₁, idxs::Nothing, T::Type{Val{1}})
    @.. broadcast = false out = (y₁ - y₀) / dt
    return out
end

@inline function linear_interpolant!(out, Θ, dt, y₀, y₁, idxs, T::Type{Val{1}})
    @views @.. broadcast = false out = (y₁[idxs] - y₀[idxs]) / dt
    return out
end
