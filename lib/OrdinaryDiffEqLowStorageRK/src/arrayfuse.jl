"""
    ArrayFuse{AT, T, P}

GPU Friendly type to wrap around two arrays - `visible` and `hidden`, for which when we `setindex!` some value `v` at index `i`
we get

```
visible[i] = p[1] * visible[i] + p[2] * v
hidden[i] = hidden[i] + p[3] * visible[i]
```

where p is a parameter tuple of size 3.
Iteration reads from `visible`, like indexing.
"""
struct ArrayFuse{AT, T, P}
    visible::AT
    hidden::AT
    p::P
end

Base.ndims(::Type{<:ArrayFuse{AT}}) where {AT} = ndims(AT)

function ArrayFuse(visible::AT, hidden::AT, p) where {AT}
    return ArrayFuse{AT, eltype(visible), typeof(p)}(visible, hidden, p)
end

@inline function Base.copyto!(af::ArrayFuse, src::Broadcast.Broadcasted)
    @. af.visible = af.p[1] * af.visible + af.p[2] * src
    @. af.hidden = af.hidden + af.p[3] * af.visible
    return af.hidden
end

@inline function Base.materialize!(af::ArrayFuse, src::Broadcast.Broadcasted)
    return copyto!(af, src)
end

@inline Base.iterate(af::ArrayFuse, state...) = iterate(af.visible, state...)
Base.length(af::ArrayFuse) = length(af.visible)
Base.eltype(::Type{<:ArrayFuse{AT, T}}) where {AT, T} = T

# not recommended but good to have
@inline function Base.getindex(af::ArrayFuse, index::Int)
    return af.visible[index]
end

@inline function Base.setindex!(af::ArrayFuse, value, index::Int)
    af.visible[index] = af.p[1] * af.visible[index] + af.p[2] * value
    hidden_value = muladd(af.p[3], af.visible[index], af.hidden[index])
    af.hidden[index] = hidden_value
    return hidden_value
end

@inline Base.size(af::ArrayFuse) = length(af.visible)
@inline Base.axes(af::ArrayFuse) = axes(af.visible)

function Adapt.adapt_structure(to, af::ArrayFuse{AT, T, P}) where {AT, T, P}
    return ArrayFuse(adapt(to, af.visible), adapt(to, af.hidden), af.p)
end
