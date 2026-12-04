module OrdinaryDiffEqCoreForwardDiffExt

using ForwardDiff: ForwardDiff, Dual
using OrdinaryDiffEqCore: OrdinaryDiffEqCore, _eigen_est_quotient, _value

const DualNumber = Union{Dual, Complex{<:Dual}}

# Use the lowest order (number of partials taken) with values that are not all identical, see
# the docstring of `eigen_est_from_stages`
function OrdinaryDiffEqCore._eigen_est_from_stages(::Type{T}, k, kprev, g, gprev) where {T <: DualNumber}
    init = _identical(oneunit(T), oneunit(T))
    for order in 0:_maxorder(T)
        bc = Broadcast.instantiate(
            Broadcast.broadcasted((x...) -> _quotient(T, order, x...), k, kprev, g, gprev)
        )
        est = maximum(bc; init)
        est < zero(est) || return est
    end
    return zero(init)
end

# Maximum quotient of the components of the given order of numbers of type `T`, or a negative
# value if all their values are identical. Numbers that are no dual numbers only have a
# component of order 0.
function _quotient(::Type, order, k, kprev, g, gprev)
    return order == 0 ? _leaf_quotient(k, kprev, g, gprev) : _identical(k, g)
end
function _quotient(
        ::Type{T}, order, k, kprev, g, gprev
    ) where {Tag, V, N, T <: Union{Dual{Tag, V, N}, Complex{Dual{Tag, V, N}}}}
    if order == 0
        return _leaf_quotient(k, kprev, g, gprev)
    else
        S = T <: Complex ? Complex{V} : V
        value(x) = _layer(y -> ForwardDiff.value(Tag, y), x)
        est = _quotient(S, order, value(k), value(kprev), value(g), value(gprev))
        for j in 1:N
            partial(x) = _layer(y -> ForwardDiff.partials(Tag, y, j), x)
            est = max(est, _quotient(S, order - 1, partial(k), partial(kprev), partial(g), partial(gprev)))
        end
        return est
    end
end

function _leaf_quotient(k, kprev, g, gprev)
    if _value(k) == _value(kprev) && _value(g) == _value(gprev)
        return _identical(k, g)
    else
        return _eigen_est_quotient(k, kprev, g, gprev)
    end
end

_identical(k, g) = -oneunit(_eigen_est_quotient(k, k, g, g))

_layer(f, x) = f(x)
_layer(f, x::Complex) = complex(f(real(x)), f(imag(x)))

_maxorder(::Type) = 0
_maxorder(::Type{Complex{T}}) where {T} = _maxorder(T)
_maxorder(::Type{<:Dual{<:Any, V}}) where {V} = 1 + _maxorder(V)

end
