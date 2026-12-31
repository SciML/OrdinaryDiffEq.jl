module OrdinaryDiffEqRosenbrockEnzymeCoreExt

import EnzymeCore
using OrdinaryDiffEqRosenbrock: Rosenbrock23Tableau, Rosenbrock32Tableau, Tsit5DATableau

EnzymeCore.EnzymeRules.inactive_type(::Type{<:Rosenbrock23Tableau}) = true
EnzymeCore.EnzymeRules.inactive_type(::Type{<:Rosenbrock32Tableau}) = true
EnzymeCore.EnzymeRules.inactive_type(::Type{<:Tsit5DATableau}) = true

end
