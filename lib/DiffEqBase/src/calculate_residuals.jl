"""
    componentwise(f, x, xs...)

Apply `f` to the scalar components of the state `x` and of the corresponding elements of
`xs`.

For number types whose components are separate states, such as the value and the
partials of a `ForwardDiff.Dual`, `f` is applied to each component, and the results are
returned as an element of the same type. Error estimates and tolerance scalings computed
in this way are identical to the ones of the system of all components. For a complex
number of duals, the components are the complex numbers formed by the values and by the
partials of its real and imaginary parts, as in the sensitivity system of a complex state;
the result is a complex number of duals if `f` returns complex numbers and a dual
otherwise. Arguments in `xs` that are not of the type of `x`, such as tolerances, are
constants: they are passed unchanged with every component. For other numbers,
`componentwise(f, x, xs...) = f(x, xs...)`.

For an array `x`, `f` is broadcast over `x` and `xs`, componentwise if the elements of `x`
consist of several components. Whether this is the case is determined by the element type
of `x`, not by the elements that `f` is evaluated on: reverse-mode AD differentiates
broadcasts over tracked arrays by evaluating `f` on `ForwardDiff.Dual`s, which must not be
treated as states.
"""
@inline componentwise(f::F, x::Number, xs...) where {F} = _componentwise(f, x, xs...)
@inline componentwise(f::F, x, xs...) where {F} = @.. broadcast = false f(x, xs...)

# Apply `f` to the scalar components of numbers, see `componentwise`
@inline _componentwise(f::F, xs...) where {F} = f(xs...)

"""
    stepcontrol_value(x, t)

Return the state or state-like quantity `x` (a number or an array) as used in error
estimates and in the selection of step sizes at time `t`.

Step sizes are not differentiated with respect to the states of reverse-mode AD: norms of
tracked states are computed from their values (see `ODE_DEFAULT_NORM`), unless the time `t`
is tracked. The extensions for tracked types return the values of `x` for an untracked `t`,
so that all computations of error estimates and step sizes are based on values. For all
other types, including `ForwardDiff.Dual` states whose partials are separate states of the
sensitivity system, `stepcontrol_value(x, t) = x`.
"""
@inline stepcontrol_value(x, t) = x

# Tolerances and `δ` are constants of the integration, not states, so they must not carry
# partials: the integrators strip AD values from them before they reach the residuals.
_isdual(x) = false
@noinline function _throw_dual_constant()
    throw(
        ArgumentError(
            "the tolerances and `δ` of the residuals must not be `ForwardDiff.Dual` numbers"
        )
    )
end
@inline function _check_constants(xs...)
    any(_isdual, xs) && _throw_dual_constant()
    return nothing
end

# Residuals of scalar components, see `calculate_residuals`
@inline @muladd function _residuals(ũ, u₀, u₁, α, ρ, internalnorm::F, t) where {F}
    @fastmath ũ / (α + max(internalnorm(u₀, t), internalnorm(u₁, t)) * ρ)
end
@inline @muladd function _residuals(u₀, u₁, α, ρ, internalnorm::F, t) where {F}
    @fastmath (u₁ - u₀) / (α + max(internalnorm(u₀, t), internalnorm(u₁, t)) * ρ)
end
@inline @muladd function _residuals(E₁, E₂, u₀, u₁, α, ρ, δ, scalarnorm::F, t) where {F}
    @fastmath (δ * E₁ + E₂) / (α + max(scalarnorm(u₀, t), scalarnorm(u₁, t)) * ρ)
end

"""
    calculate_residuals(ũ, u₀, u₁, α, ρ, internalnorm, t)

Calculate element-wise residuals
```math
\\frac{ũ}{α+\\max{|u₀|,|u₁|}*ρ}
```
"""
@inline function calculate_residuals(ũ, u₀, u₁, α, ρ, internalnorm::F, t) where {F}
    _check_constants(α, ρ)
    ũ, u₀, u₁ = stepcontrol_value(ũ, t), stepcontrol_value(u₀, t), stepcontrol_value(u₁, t)
    return componentwise(ũ, u₀, u₁) do x, y, z
        _residuals(x, y, z, α, ρ, internalnorm, t)
    end
end

@inline function calculate_residuals(
        ũ::Array{T}, u₀::Array{T}, u₁::Array{T}, α::T2,
        ρ::Real, internalnorm,
        t
    ) where
    {T <: Number, T2 <: Number}
    out = similar(ũ)
    calculate_residuals!(out, ũ, u₀, u₁, α, ρ, internalnorm, t)
    return out
end

"""
    calculate_residuals(u₀, u₁, α, ρ, internalnorm, t)

Calculate element-wise residuals
```math
\\frac{u₁ - u₀}{α+\\max{|u₀|,|u₁|}*ρ}
```
"""
@inline function calculate_residuals(u₀, u₁, α, ρ, internalnorm::F, t) where {F}
    _check_constants(α, ρ)
    u₀, u₁ = stepcontrol_value(u₀, t), stepcontrol_value(u₁, t)
    return componentwise(u₀, u₁) do x, y
        _residuals(x, y, α, ρ, internalnorm, t)
    end
end

@inline function calculate_residuals(
        u₀::Array{T}, u₁::Array{T}, α::T2,
        ρ::Real, internalnorm,
        t
    ) where {T <: Number, T2 <: Number}
    out = similar(u₀)
    calculate_residuals!(out, u₀, u₁, α, ρ, internalnorm, t)
    return out
end

"""
    calculate_residuals(E₁, E₂, u₀, u₁, α, ρ, δ, scalarnorm, t)

Return element-wise residuals
```math
\\frac{δ E₁ + E₂}{α+\\max{scalarnorm(u₀),scalarnorm(u₁)}*ρ}.
```
"""
@inline function calculate_residuals(E₁, E₂, u₀, u₁, α, ρ, δ, scalarnorm::F, t) where {F}
    _check_constants(α, ρ, δ)
    E₁, E₂ = stepcontrol_value(E₁, t), stepcontrol_value(E₂, t)
    u₀, u₁ = stepcontrol_value(u₀, t), stepcontrol_value(u₁, t)
    return componentwise(E₁, E₂, u₀, u₁) do a, b, x, y
        _residuals(a, b, x, y, α, ρ, δ, scalarnorm, t)
    end
end

@inline function calculate_residuals(
        E₁::Array{<:Number}, E₂::Array{<:Number},
        u₀::Array{<:Number}, u₁::Array{<:Number}, α::Real,
        ρ::Real, δ::Number, scalarnorm, t
    )
    out = similar(u₀)
    calculate_residuals!(out, E₁, E₂, u₀, u₁, α, ρ, δ, scalarnorm, t)
    return out
end

# Inplace Versions

"""
    DiffEqBase.calculate_residuals!(out, ũ, u₀, u₁, α, ρ, thread = Serial())

Save element-wise residuals
```math
\\frac{ũ}{α+\\max{|u₀|,|u₁|}*ρ}
```
in `out`.

The argument `thread` determines whether internal broadcasting on
appropriate CPU arrays should be serial (`thread = Serial()`, default)
or use multiple threads (`thread = Threaded()`) when Julia is started
with multiple threads.
"""
@inline function calculate_residuals!(
        out, ũ, u₀, u₁, α, ρ, internalnorm, t,
        thread::Union{Serial, Threaded} = Serial()
    )
    @.. broadcast = false thread = thread out = calculate_residuals(
        ũ, u₀, u₁, α, ρ, internalnorm,
        t
    )
    return nothing
end

@inline function calculate_residuals!(
        out::Array, ũ::Array, u₀::Array, u₁::Array, α::Number,
        ρ::Number, internalnorm::F, t, ::Serial
    ) where {F}
    @inbounds @simd ivdep for i in eachindex(out, ũ, u₀, u₁)
        out[i] = calculate_residuals(ũ[i], u₀[i], u₁[i], α, ρ, internalnorm, t)
    end
    return nothing
end

@inline function calculate_residuals!(
        out::RecursiveArrayTools.ArrayPartition{<:Any, <:Tuple{Vararg{Array{<:AbstractFloat}}}},
        ũ::RecursiveArrayTools.ArrayPartition{<:Any, <:Tuple{Vararg{Array{<:AbstractFloat}}}},
        u₀::RecursiveArrayTools.ArrayPartition{<:Any, <:Tuple{Vararg{Array{<:AbstractFloat}}}},
        u₁::RecursiveArrayTools.ArrayPartition{<:Any, <:Tuple{Vararg{Array{<:AbstractFloat}}}},
        α::Number, ρ::Number, internalnorm, t, thread::Union{Serial, Threaded} = Serial()
    )
    map(out.x, ũ.x, u₀.x, u₁.x) do o, e, a, b
        calculate_residuals!(o, e, a, b, α, ρ, internalnorm, t, thread)
    end
    return nothing
end

"""
    calculate_residuals!(out, u₀, u₁, α, ρ, thread = Serial())

Save element-wise residuals
```math
\\frac{u₁ - u₀}{α+\\max{|u₀|,|u₁|}*ρ}
```
in `out`.

The argument `thread` determines whether internal broadcasting on
appropriate CPU arrays should be serial (`thread = Serial()`, default)
or use multiple threads (`thread = Threaded()`) when Julia is started
with multiple threads.
"""
@inline function calculate_residuals!(
        out, u₀, u₁, α, ρ, internalnorm, t,
        thread::Union{Serial, Threaded} = Serial()
    )
    @.. broadcast = false thread = thread out = calculate_residuals(u₀, u₁, α, ρ, internalnorm, t)
    return nothing
end

"""
    calculate_residuals!(out, E₁, E₂, u₀, u₁, α, ρ, δ, scalarnorm, thread = Serial())

Calculate element-wise residuals
```math
\\frac{δ E₁ + E₂}{α+\\max{scalarnorm(u₀),scalarnorm(u₁)}*ρ}.
```

The argument `thread` determines whether internal broadcasting on
appropriate CPU arrays should be serial (`thread = Serial()`, default)
or use multiple threads (`thread = Threaded()`) when Julia is started
with multiple threads.
"""
@inline function calculate_residuals!(
        out, E₁, E₂, u₀, u₁, α, ρ, δ, scalarnorm, t,
        thread::Union{Serial, Threaded} = Serial()
    )
    @.. broadcast = false thread = thread out = calculate_residuals(
        E₁, E₂, u₀, u₁, α, ρ, δ,
        scalarnorm, t
    )
    return nothing
end

@inline function calculate_residuals!(
        out::Array, E₁::Array, E₂::Array, u₀::Array, u₁::Array,
        α::Number, ρ::Number, δ::Number, scalarnorm::F, t, ::Serial
    ) where {F}
    @inbounds @simd ivdep for i in eachindex(out, E₁, E₂, u₀, u₁)
        out[i] = calculate_residuals(E₁[i], E₂[i], u₀[i], u₁[i], α, ρ, δ, scalarnorm, t)
    end
    return nothing
end
