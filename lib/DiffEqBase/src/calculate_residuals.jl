"""
    componentwise(f, xs...)

Apply `f` to the scalar components of the elements `xs`.

For number types whose components are separate states, such as the value and the
partials of a `ForwardDiff.Dual`, `f` is applied to each component, and the results are
returned as an element of the same type. Error estimates and tolerance scalings computed
in this way are identical to the ones of the system of all components. For a complex
number of duals, the components are the complex numbers formed by the values and by the
partials of its real and imaginary parts, as in the sensitivity system of a complex state;
the result is a complex number of duals if `f` returns complex numbers and a dual
otherwise. For other elements, `componentwise(f, xs...) = f(xs...)`.
"""
@inline componentwise(f::F, xs...) where {F} = f(xs...)

"""
    stepcontrol_value(x, t)

Return the state or state-like quantity `x` (a number or an array) as used in error
estimates and in the selection of step sizes at time `t`.

Step sizes are not differentiated with respect to the states of reverse-mode AD: the
extensions for tracked types (`ReverseDiff`, `Tracker`) return the values of `x`, also for
a tracked time `t`, so that all computations of error estimates and step sizes are based
on values. Otherwise, elementwise computations such as residuals and the scaling in the
initial step size would be recorded and differentiated by evaluating them on
derivative-carrying numbers, which do not represent states. For all other types,
including `ForwardDiff.Dual` states whose partials are separate states of the sensitivity
system, `stepcontrol_value(x, t) = x`.
"""
@inline stepcontrol_value(x, t) = x

"""
    StepControlNorm(internalnorm)

Wrap the norm `internalnorm` used for error estimates and step size control, such that it
is evaluated on the states of the sensitivity system for states with derivative
information.

`StepControlNorm(internalnorm)(x, t)` is `internalnorm(x, t)`, except for arguments that
carry derivatives that are separate states of the sensitivity system:

  - For a `ForwardDiff.Dual` `x`, or an array of them (also of complex numbers of duals),
    `internalnorm` is evaluated on all components of `x`: the values and the partials,
    which are the states of the corresponding sensitivity system (for complex numbers of
    duals, the complex numbers formed by the values and by the partials of their real and
    imaginary parts). They are a flat vector with all components of the first element of `x`,
    followed by the ones of the second element, etc. Real duals on the CPU or in dense arrays
    on other devices are reinterpreted without copies if their axes are `Base.OneTo`,
    components of static arrays are an `SVector`, the ones of numbers are an immutable vector,
    and other arrays are copied. The components of an `ArrayPartition` are an `ArrayPartition` of the
    flat vectors of its partitions. The ones of a `ComponentVector` are a `ComponentVector`
    with the same names, and each name refers to a vector of all components of its elements,
    also for numbers and matrices.
    Names of vectors of components are not supported and throw an `ArgumentError` if the
    indices of the elements have no constant step, or if there are no elements, which
    ComponentArrays cannot access.
  - A `ForwardDiff.Dual` time `t` is replaced by its value.

Thus step size control of a solve with `ForwardDiff.Dual` states is identical to step size
control of the corresponding sensitivity system, for any `internalnorm`, wherever the norm is
applied to arrays or, with [`componentwise`](@ref), to the components of their elements. The
dispatch is on the arguments of every call, so that it covers e.g. derivative-carrying
residuals of plain states or plain arguments.

A norm that is broadcast over an array of duals, `internalnorm.(x, t)`, returns one norm for
all components of each element instead of one for each component. The error estimates of the
first-order out-of-place BDF and implicit Euler methods and of the implicit SDE methods use it
in this way, so their steps can differ from the ones of the sensitivity system.

Integrators wrap the `internalnorm` they are given in `init`, before its first use.
`StepControlNorm(n::StepControlNorm)` returns `n`.
"""
struct StepControlNorm{F} <: Function
    norm::F
end
StepControlNorm(n::StepControlNorm) = n
@inline (n::StepControlNorm)(x, t) = n.norm(x, t)

# The data of the state `x`, and its flattened components `y` with the names of `x`, with `N`
# components per element of `x`. Extended for `ComponentArray`s.
@inline _without_names(x) = x
@inline _with_names(x, y, ::Val{N}) where {N} = y

"""
    calculate_residuals(ũ, u₀, u₁, α, ρ, internalnorm, t)

Calculate element-wise residuals
```math
\\frac{ũ}{α+\\max{|u₀|,|u₁|}*ρ}
```
"""
@inline @muladd function calculate_residuals(
        ũ::Number, u₀::Number, u₁::Number,
        α, ρ, internalnorm, t
    )
    ũ, u₀, u₁ = stepcontrol_value(ũ, t), stepcontrol_value(u₀, t), stepcontrol_value(u₁, t)
    @fastmath ũ / (α + max(internalnorm(u₀, t), internalnorm(u₁, t)) * ρ)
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

@inline function calculate_residuals(ũ, u₀, u₁, α, ρ, internalnorm, t)
    ũ, u₀, u₁ = stepcontrol_value(ũ, t), stepcontrol_value(u₀, t), stepcontrol_value(u₁, t)
    return @.. broadcast = false calculate_residuals(ũ, u₀, u₁, α, ρ, internalnorm, t)
end

"""
    calculate_residuals(u₀, u₁, α, ρ, internalnorm, t)

Calculate element-wise residuals
```math
\\frac{u₁ - u₀}{α+\\max{|u₀|,|u₁|}*ρ}
```
"""

@inline @muladd function calculate_residuals(
        u₀::Number, u₁::Number,
        α, ρ, internalnorm, t
    )
    u₀, u₁ = stepcontrol_value(u₀, t), stepcontrol_value(u₁, t)
    @fastmath (u₁ - u₀) / (α + max(internalnorm(u₀, t), internalnorm(u₁, t)) * ρ)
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

@inline function calculate_residuals(u₀, u₁, α, ρ, internalnorm, t)
    u₀, u₁ = stepcontrol_value(u₀, t), stepcontrol_value(u₁, t)
    return @.. broadcast = false calculate_residuals(u₀, u₁, α, ρ, internalnorm, t)
end

"""
    calculate_residuals(E₁, E₂, u₀, u₁, α, ρ, δ, scalarnorm, t)

Return element-wise residuals
```math
\\frac{δ E₁ + E₂}{α+\\max{scalarnorm(u₀),scalarnorm(u₁)}*ρ}.
```
"""
@inline @muladd function calculate_residuals(
        E₁::Number, E₂::Number, u₀::Number, u₁::Number,
        α::Real, ρ::Real, δ::Number, scalarnorm, t
    )
    E₁, E₂ = stepcontrol_value(E₁, t), stepcontrol_value(E₂, t)
    u₀, u₁ = stepcontrol_value(u₀, t), stepcontrol_value(u₁, t)
    @fastmath (δ * E₁ + E₂) / (α + max(scalarnorm(u₀, t), scalarnorm(u₁, t)) * ρ)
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

@inline function calculate_residuals(E₁, E₂, u₀, u₁, α, ρ, δ, scalarnorm, t)
    E₁, E₂ = stepcontrol_value(E₁, t), stepcontrol_value(E₂, t)
    u₀, u₁ = stepcontrol_value(u₀, t), stepcontrol_value(u₁, t)
    return @.. broadcast = false calculate_residuals(E₁, E₂, u₀, u₁, α, ρ, δ, scalarnorm, t)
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
