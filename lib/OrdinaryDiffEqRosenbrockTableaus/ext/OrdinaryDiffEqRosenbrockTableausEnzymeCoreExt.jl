module OrdinaryDiffEqRosenbrockTableausEnzymeCoreExt

import EnzymeCore
using OrdinaryDiffEqRosenbrockTableaus: RodasTableau

EnzymeCore.EnzymeRules.inactive_type(::Type{<:RodasTableau}) = true

end
