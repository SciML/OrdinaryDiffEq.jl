module OrdinaryDiffEqCoreForwardDiffExt

using ForwardDiff: ForwardDiff, Dual
using OrdinaryDiffEqCore: OrdinaryDiffEqCore, _component_quotient, _layer

# See the docstring of `eigen_est_from_stages`. Maximum quotient of the values of the layer
# with tag `Tag` (the numbers without its partials) and of each of its partials, as for
# separate components of the sensitivity system. Promotion of dual numbers with different tags
# nests the inner tag inside the outer one, so `T` is the outermost layer of the components
# and the tag-based accessors peel off exactly this layer; inner layers are handled by the
# recursive calls.
function OrdinaryDiffEqCore._component_quotient(
        ::Type{T}, k, kprev, g, gprev
    ) where {Tag, V, N, T <: Union{Dual{Tag, V, N}, Complex{Dual{Tag, V, N}}}}
    S = T <: Complex ? Complex{V} : V
    value(x) = _layer(y -> ForwardDiff.value(Tag, y), x)
    est = _component_quotient(S, value(k), value(kprev), value(g), value(gprev))
    for j in 1:N
        partial(x) = _layer(y -> ForwardDiff.partials(Tag, y, j), x)
        est = max(est, _component_quotient(S, partial(k), partial(kprev), partial(g), partial(gprev)))
    end
    return est
end

end
