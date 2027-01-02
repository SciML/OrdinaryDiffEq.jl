using OrdinaryDiffEq
using SciMLBase
import ADTypes
using Test

@test SciMLBase.undefined_exports(OrdinaryDiffEq) == []
@test :NoAutoDiff in names(OrdinaryDiffEq)
@test NoAutoDiff === ADTypes.NoAutoDiff
