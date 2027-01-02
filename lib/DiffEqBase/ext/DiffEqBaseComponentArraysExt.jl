module DiffEqBaseComponentArraysExt

import DiffEqBase
using ComponentArrays: ComponentArray, ComponentVector, Axis, PartitionedAxis, ViewAxis,
    getaxes, getdata

DiffEqBase._without_names(x::ComponentArray) = getdata(x)

# The names of the state `x` for its flattened components `y`, with `N` components per element
# of `x`: each name refers to all components of its elements.
function DiffEqBase._with_names(
        x::ComponentVector{<:Any, <:Any, <:Tuple{Axis}}, y::AbstractVector, ::Val{N}
    ) where {N}
    return ComponentArray(y, _scale_axis(only(getaxes(x)), Val(N)))
end

# The names and indices are part of the type of the axis, so the scaled axis is a constant.
@generated _scale_axis(::A, ::Val{N}) where {A <: Axis, N} = _scaled_axis(A(), N)

function _scaled_axis(axis::Axis, n::Int)
    isempty(keys(axis)) && return axis
    # With the indices as data, each name refers to its own indices. The range has no upper
    # limit, since `lastindex(axis)` is the last index of the last name, not the largest index.
    indices = ComponentArray(1:typemax(Int), axis)
    names = keys(axis)
    return Axis(NamedTuple{names}(map(name -> _scale(getproperty(indices, name), n), names)))
end

# Numbers and arrays, whose shape is not preserved
_scale(i::Integer, n::Int) = _scale_range(i, i, n)
function _scale(i::AbstractArray{<:Integer}, n::Int)
    isempty(i) && return 1:0
    vec(i) == range(first(i); length = length(i)) && return _scale_range(first(i), last(i), n)
    # One block of components for each index, in the order of the indices
    return vec(view(LinearIndices((n, maximum(i))), :, vec(_constant(i))))
end
# Nested components
function _scale(i::ComponentVector{<:Integer}, n::Int)
    return ViewAxis(_scale(getdata(i), n), _scaled_axis(only(getaxes(i)), n))
end
# Arrays of components with the same names
function _scale(i::AbstractArray, n::Int)
    x = first(i)
    indices = _scale(reduce(vcat, map(getdata, i)), n)
    return ViewAxis(indices, PartitionedAxis(n * length(x), _scaled_axis(only(getaxes(x)), n)))
end

# The indices are part of the type of the scaled axis, which is not possible for an `Array`
_constant(i::AbstractArray) = i
function _constant(i::Array)
    r = range(i[1]; step = i[2] - i[1], length = length(i))
    i == r || throw(ArgumentError(lazy"vectors of components with the indices $i are not supported"))
    return r
end

_scale_range(first::Int, last::Int, n::Int) = (n * (first - 1) + 1):(n * last)

end
