using AllocCheck: check_allocs
using OrdinaryDiffEqCore: ODE_DEFAULT_NORM, eigen_est_from_stages
using Test

# Core infrastructure function tests (loopheader!, _loopfooter!, apply_step!, etc.)
# require an ODEIntegrator, which requires a concrete solver subpackage.
# All solver subpackages depend on OrdinaryDiffEqCore, creating a circular test
# dependency that Julia's Pkg sandbox cannot resolve.
# These tests live in each solver's own allocation_tests.jl instead.

@testset "OrdinaryDiffEqCore AllocCheck" begin
    types = Tuple{
        Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{Float64},
        Vector{Float64}, Vector{Float64}, Float64, Float64, typeof(ODE_DEFAULT_NORM), Float64,
    }
    @test isempty(check_allocs(eigen_est_from_stages, types))
end
