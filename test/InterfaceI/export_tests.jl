using OrdinaryDiffEq
import ADTypes, SciMLBase
using Test

@test SciMLBase.undefined_exports(OrdinaryDiffEq) == []

@testset "NoAutoDiff export" begin
    @test :NoAutoDiff in names(OrdinaryDiffEq)
    @test NoAutoDiff === ADTypes.NoAutoDiff
end
