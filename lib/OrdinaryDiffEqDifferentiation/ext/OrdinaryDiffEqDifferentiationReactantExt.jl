module OrdinaryDiffEqDifferentiationReactantExt

import OrdinaryDiffEqDifferentiation: reactant_jacobian!, reactant_tgrad!
import Enzyme
import Reactant

function reactant_jacobian!(J::AbstractArray, f, x::AbstractArray)
    Jt = only(Enzyme.jacobian(Enzyme.Forward, u -> (du = similar(u); f(du, u); du), x))
    J .= reshape(Jt, size(J))
    return nothing
end

function reactant_tgrad!(y, dT::AbstractArray, f, t)
    fill!(dT, zero(eltype(dT)))
    Enzyme.autodiff(
        Enzyme.Forward, Enzyme.Const(f), Enzyme.Const,
        Enzyme.Duplicated(y, dT), Enzyme.Duplicated(t, one(t))
    )
    return nothing
end

end
