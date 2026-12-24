using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqCore, LinearAlgebra, StaticArrays, Test

# `_ode_addsteps!` recomputes the stages of the last step from scratch, so its dense-output
# coefficients have to match the ones stored by `perform_step!`.
rhs(u, p, t) = cos(t) .- p .* u .^ 2 .+ reverse(u)
rhs(u::Number, p, t) = cos(t) - p * u^2

# Rodas6P has the most stages, and ROS34PW3 has no `H` matrix and uses Hermite interpolation.
algs = (Rosenbrock23(), Rosenbrock32(), Rodas4(), Rodas5P(), Rodas6P(), ROS34PW3())

# `StaticWOperator` stores an inverse for up to 7 states and an LU factorization above that.
states = (
    1.5,
    [1.0 + 0.1i for i in 1:3],
    SVector(ntuple(i -> 1.0 + 0.1i, 3)),
    SVector(ntuple(i -> 1.0 + 0.1i, 10)),
)
mass_matrices(::Number) = (I,)
mass_matrices(u::Vector) = (I, Diagonal(1.0 .+ eachindex(u)))
mass_matrices(u::SVector) = (I, SMatrix{length(u), length(u)}(Diagonal(1.0 .+ eachindex(u))))

@testset "Out-of-place addsteps" begin
    @testset "$(nameof(typeof(alg))), $(typeof(u0)), $(nameof(typeof(mass_matrix)))" for
        alg in algs,
            u0 in states, mass_matrix in mass_matrices(u0)

        prob = ODEProblem(ODEFunction{false}(rhs; mass_matrix), u0, (0.0, 1.0), 2.0)
        integrator = init(prob, alg; dt = 0.1, adaptive = false)
        step!(integrator)
        (; k, tprev, uprev, u, t, f, p, cache) = integrator

        k_addsteps = empty(k)
        OrdinaryDiffEqCore._ode_addsteps!(k_addsteps, tprev, uprev, u, t - tprev, f, p, cache, true)
        @test length(k_addsteps) == length(k)
        # Compare the norms over all coefficients: the higher-order ones nearly cancel.
        @test k_addsteps ≈ k rtol = 1.0e-10
    end
end

@testset "Static number of stages" begin
    (; RodasTableauAlgorithms, num_stages, check_num_stages, tabtype) = OrdinaryDiffEqRosenbrock
    @testset "$(nameof(Alg))" for Alg in Base.uniontypes(RodasTableauAlgorithms)
        tab = tabtype(Alg())(Float64, Float64)
        @test num_stages(Alg()) === Val(size(tab.A, 1))
    end
    tab = tabtype(Rodas5())(Float64, Float64)
    @test_throws DimensionMismatch check_num_stages(tab, Val(7))
end
