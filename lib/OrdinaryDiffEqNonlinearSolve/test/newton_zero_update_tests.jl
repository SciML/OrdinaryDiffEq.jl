using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqCore
using SciMLBase
using LinearSolve: KrylovJL_GMRES
using Test

# Issue #5692 case (c): at the first in-place FBDF step the Newton matrix is
# exactly singular. LinearSolve's least-squares fallback returns a zero correction
# with Success, and the first-update convergence test must not mistake that for a
# solved stage.
function line!(du, u, p, t)
    du[1] = 3 - 2 * u[1] / t
    return nothing
end

@testset "zero Newton update from a singular W is not convergence" begin
    prob = ODEProblem(line!, [-1.0], (-1.0, -0.5))
    integ = init(prob, FBDF(); dt = 1.0, abstol = 1.0e-6, reltol = 1.0e-6)
    step!(integ)

    # The first attempt must be rejected rather than accepted at the initial
    # state with a zero error estimate. The retried integration reaches the
    # independently known exact solution y(t) = t.
    @test !(
        integ.accept_step && integ.u[1] == -1.0 &&
            OrdinaryDiffEqCore.get_EEst(integ) == 0.0
    )
    @test integ.stats.nreject > 0
    sol = solve(prob, FBDF(); dt = 1.0, abstol = 1.0e-6, reltol = 1.0e-6)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end][1] ≈ -0.5 rtol = 1.0e-5 atol = 1.0e-8
    @test sol.stats.nreject > 0
end

function scaled_linear_mass!(du, u, p, t)
    c = p
    du[1] = 2c * u[1] + c
    return nothing
end

@testset "mass-matrix rescaling does not hide an unsolved zero update" begin
    # Multiplying a mass-matrix ODE by c multiplies both W and the stage residual
    # by c. At dt = 1/2 this linear stage has W = 2c - c/dt = 0, so the zero
    # least-squares correction is invalid at every nonzero c, whether W is
    # concrete or matrix-free.
    for c in (1.0e-12, 1.0, 1.0e12),
            alg in (ImplicitEuler(), ImplicitEuler(linsolve = KrylovJL_GMRES()))
        f = ODEFunction(scaled_linear_mass!; mass_matrix = fill(c, 1, 1))
        prob = ODEProblem(f, [1.0], (0.0, 1.0), c)
        integ = init(prob, alg; dt = 0.5, adaptive = false)
        step!(integ)
        @test !integ.accept_step
    end
end

@testset "a genuinely converged zero Newton update is accepted" begin
    stationary!(du, u, p, t) = (du[1] = 0.0; nothing)
    prob = ODEProblem(stationary!, [2.0], (0.0, 1.0))
    sol = solve(prob, ImplicitEuler(); dt = 0.5, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end][1] == 2.0
    @test sol.stats.nnonlinconvfail == 0
end

@testset "a genuinely converged zero DAE Newton update is accepted" begin
    function stationary_dae!(out, du, u, p, t)
        out[1] = du[1]
        return nothing
    end
    prob = DAEProblem(stationary_dae!, [0.0], [2.0], (0.0, 1.0); differential_vars = [true])
    sol = solve(prob, DImplicitEuler(); dt = 0.5, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end][1] == 2.0
    @test sol.stats.nnonlinconvfail == 0
end
