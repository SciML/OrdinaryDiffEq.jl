using OrdinaryDiffEqTaylorSeriesImplicit, ODEProblemLibrary, DiffEqDevTools
using OrdinaryDiffEqRosenbrock
using Test, Random
import SciMLBase

testTol = 0.2

@testset "Implicit Solver Convergence Tests" begin
    prob_stiff = ODEProblemLibrary.prob_ode_hires
    dts = 2.0 .^ (-8:-5)
    ref_setup = Dict(:alg => Rodas5P(), :reltol => 1.0e-16, :abstol => 1.0e-16)

    # Taylor-Gauss
    sim1v1 = analyticless_test_convergence(dts, prob_stiff, ImplicitTaylor(order = Val(1), order_q = Val(1)), ref_setup)
    @test sim1v1.𝒪est[:final] ≈ 2 atol = testTol

    # At dt = 2^-8 the Gauss endpoint error is about 1.1e-14. Roundoff in a
    # Float64 reference solve can change the measured order over this grid.
    # Integrating the HIRES power series in binary128 with (degree, dt) =
    # (48, 1/64) and (36, 1/128) gave the same endpoint rounded to Float64.
    # Both runs used the original Float64 parameters, initial state and tspan.
    hires_final = [
        0.00073713125733255416, 0.00014424857263161596,
        5.8887297409673387e-5, 0.0011756513432831254,
        0.0023863561988309492, 0.0062389682527415995,
        0.0028499983951855009, 0.0028500016048144993,
    ]
    tf = last(prob_stiff.tspan)
    reference = TestSolution([tf], [hires_final])
    gauss = ImplicitTaylor(order = Val(2), order_q = Val(2))
    solutions = map(dts) do dt
        sol = solve(prob_stiff, gauss; dt, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == tf
        appxtrue(sol, reference)
    end
    sim2v2 = ConvergenceSimulation(solutions, dts)
    @test sim2v2.𝒪est[:final] ≈ 4 atol = testTol

    # Taylor-Radau
    sim1v2 = analyticless_test_convergence(dts, prob_stiff, ImplicitTaylor(order = Val(1), order_q = Val(2)), ref_setup)
    @test sim1v2.𝒪est[:final] ≈ 3 atol = testTol

    # Taylor-Lobatto
    sim1v3 = analyticless_test_convergence(dts, prob_stiff, ImplicitTaylor(order = Val(1), order_q = Val(3)), ref_setup)
    @test sim1v3.𝒪est[:final] ≈ 4 atol = testTol
end

include("nonlinear_convergence_tests.jl")
include("polynomial_reuse_tests.jl")
include("jacobian_reuse_tests.jl")
include("newton_recovery_tests.jl")
include("stage_accuracy_tests.jl")
include("factored_newton_tests.jl")
include("stage_formulation_tests.jl")
include("direct_lu_tests.jl")
include("banded_lu_tests.jl")
include("packed_jacobian_tests.jl")
include("acceptance_tests.jl")
include("parameter_events_tests.jl")
include("deferred_stage_tests.jl")
