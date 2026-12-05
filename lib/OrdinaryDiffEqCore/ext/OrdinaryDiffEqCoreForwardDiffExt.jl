module OrdinaryDiffEqCoreForwardDiffExt

using ForwardDiff: ForwardDiff, Dual
using OrdinaryDiffEqCore: OrdinaryDiffEqCore, _eigen_est_quotient

const DualNumber = Union{Dual, Complex{<:Dual}}

# See the docstring of `eigen_est_from_stages`
function OrdinaryDiffEqCore._eigen_est_from_stages(::Type{T}, k, kprev, g, gprev) where {T <: DualNumber}
    bc = Broadcast.instantiate(
        Broadcast.broadcasted((x...) -> _quotient(T, x...), k, kprev, g, gprev)
    )
    init = zero(_eigen_est_quotient(oneunit(T), oneunit(T), oneunit(T), oneunit(T)))
    return maximum(bc; init)
end

# Maximum quotient of the values of the layer with tag `Tag` (the numbers without its partials)
# and of each of its partials, as for separate components of the sensitivity system. The
# tag-based accessors extract the layer regardless of how the dual numbers are nested.
_quotient(::Type, k, kprev, g, gprev) = _eigen_est_quotient(k, kprev, g, gprev)
function _quotient(
        ::Type{T}, k, kprev, g, gprev
    ) where {Tag, V, N, T <: Union{Dual{Tag, V, N}, Complex{Dual{Tag, V, N}}}}
    S = T <: Complex ? Complex{V} : V
    value(x) = _layer(y -> ForwardDiff.value(Tag, y), x)
    est = _quotient(S, value(k), value(kprev), value(g), value(gprev))
    for j in 1:N
        partial(x) = _layer(y -> ForwardDiff.partials(Tag, y, j), x)
        est = max(est, _quotient(S, partial(k), partial(kprev), partial(g), partial(gprev)))
    end
    return est
end

_layer(f, x) = f(x)
_layer(f, x::Complex) = complex(f(real(x)), f(imag(x)))

end
