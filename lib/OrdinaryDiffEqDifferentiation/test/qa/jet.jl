import OrdinaryDiffEqDifferentiation
using OrdinaryDiffEqDifferentiation: set_linear_reltol!
using AllocCheck, JET, LinearSolve, Test

@testset "Krylov tolerance update" begin
    cache = init(LinearProblem([2.0 1.0; 1.0 2.0], ones(2)), KrylovJL_GMRES())
    @test_opt target_modules = (OrdinaryDiffEqDifferentiation,) set_linear_reltol!(cache, 1.0e-5)
    @test isempty(check_allocs(set_linear_reltol!, (typeof(cache), Float64)))
end

@testset "JET Tests" begin
    test_package(
        OrdinaryDiffEqDifferentiation, target_modules = (OrdinaryDiffEqDifferentiation,), mode = :typo
    )
end
