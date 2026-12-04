module OrdinaryDiffEqCoreForwardDiffExt

using ForwardDiff: ForwardDiff, Dual
using OrdinaryDiffEqCore: OrdinaryDiffEqCore, _eigen_est_quotient, _value

const DualNumber = Union{Dual, Complex{<:Dual}}

# See the docstring of `eigen_est_from_stages`
function OrdinaryDiffEqCore._eigen_est_from_stages(::Type{T}, k, kprev, g, gprev) where {T <: DualNumber}
    bc = Broadcast.instantiate(
        Broadcast.broadcasted((x...) -> _component_quotient(T, x...), k, kprev, g, gprev)
    )
    init = zero(_identical(oneunit(T), oneunit(T)))
    return maximum(bc; init)
end

function _component_quotient(::Type{T}, k, kprev, g, gprev) where {T}
    a, b, c, d = _value(k), _value(kprev), _value(g), _value(gprev)
    # Primal values, as for numbers that are no dual numbers
    (a != b || c != d) && return _eigen_est_quotient(abs(a - b), abs(c - d))
    # Partials
    return max(zero(_identical(k, g)), _quotient(T, k, kprev, g, gprev))
end

# Quotient of the values of the layer with tag `Tag` (the numbers without its partials) if they
# are not all identical, otherwise the maximum quotient of its partials, or a negative value if
# all of them are identical. The tag-based accessors extract the layer regardless of how the
# dual numbers are nested.
_quotient(::Type, k, kprev, g, gprev) = _leaf_quotient(k, kprev, g, gprev)
function _quotient(
        ::Type{T}, k, kprev, g, gprev
    ) where {Tag, V, N, T <: Union{Dual{Tag, V, N}, Complex{Dual{Tag, V, N}}}}
    S = T <: Complex ? Complex{V} : V
    value(x) = _layer(y -> ForwardDiff.value(Tag, y), x)
    est = _quotient(S, value(k), value(kprev), value(g), value(gprev))
    est < zero(est) || return est
    for j in 1:N
        partial(x) = _layer(y -> ForwardDiff.partials(Tag, y, j), x)
        est = max(est, _quotient(S, partial(k), partial(kprev), partial(g), partial(gprev)))
    end
    return est
end

# Quotient of partials (the primal values are identical if `_quotient` is called)
function _leaf_quotient(k, kprev, g, gprev)
    a, b, c, d = _value(k), _value(kprev), _value(g), _value(gprev)
    a == b && c == d && return _identical(k, g)
    Δk = abs(a - b)
    # Terms of the partials that do not depend on the differences (e.g. `∂f/∂p`) are identical
    # in both stages but enter the rounding errors of the partials, a few ulps per evaluation
    # of `f`, which then dominate small differences
    if Δk <= 16 * eps(float(max(abs(a), abs(b))))
        Δk = zero(Δk)
    end
    return _eigen_est_quotient(Δk, abs(c - d))
end

_identical(k, g) = -oneunit(_eigen_est_quotient(k, k, g, g))

_layer(f, x) = f(x)
_layer(f, x::Complex) = complex(f(real(x)), f(imag(x)))

end
