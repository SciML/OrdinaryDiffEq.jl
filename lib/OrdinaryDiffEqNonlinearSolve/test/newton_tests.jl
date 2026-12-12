using OrdinaryDiffEqNonlinearSolve: NLNewton
using OrdinaryDiffEqCore
using OrdinaryDiffEqBDF: DImplicitEuler
using OrdinaryDiffEqSDIRK
using DiffEqDevTools
using DiffEqBase
using LineSearches
using Test

using ODEProblemLibrary: prob_ode_lorenz, prob_ode_orego

for prob in (prob_ode_lorenz, prob_ode_orego)
    sol1 = solve(prob, Trapezoid(), reltol = 1.0e-12, abstol = 1.0e-12)
    @test sol1.retcode == SciMLBase.ReturnCode.Success
    sol2 = solve(
        prob, Trapezoid(nlsolve = NLNewton(relax = BackTracking())),
        reltol = 1.0e-12, abstol = 1.0e-12
    )
    @test sol2.retcode == SciMLBase.ReturnCode.Success
    @test sol2.stats.nf <= sol1.stats.nf + 20
end

@testset "Out-of-place Newton line search" begin
    dt = 0.1
    tspan = (0.0, dt)
    nlsolve = NLNewton(relax = BackTracking())

    @testset "ImplicitEuler ODE" begin
        prob = ODEProblem((u, p, t) -> -u, 1.0, tspan)
        sol = solve(prob, ImplicitEuler(; nlsolve); dt, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == dt
        @test sol.u[end] ≈ 1 / (1 + dt)
    end

    @testset "DImplicitEuler DAE" begin
        prob = SciMLBase.DAEProblem((du, u, p, t) -> -u - du, [-1.0], [1.0], tspan)
        sol = solve(prob, DImplicitEuler(; nlsolve); dt, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == dt
        @test only(sol.u[end]) ≈ 1 / (1 + dt)
    end
end


@testset "fixed-step ImplicitEuler respects solve-level adaptivity (#4905)" begin
    rhs(u, p, t) = -8u
    prob = ODEProblem(rhs, 1.0, (0.0, 1.5))
    dt = 1 / 8
    integ = init(
        prob, ImplicitEuler(); adaptive = false, dt = dt,
        abstol = 1.0e-3, reltol = 1.0e-3
    )

    # Backward Euler gives u[n+1] = u[n] / (1 + 8dt) = u[n] / 2.
    expected = 1.0
    for n in 1:12
        previous_t = integ.t
        previous_iterations = integ.stats.nnonliniter
        step!(integ)

        # Stop after the first rejected step so a failed solve cannot leave the
        # test repeating at the same time.
        if !integ.accept_step
            @test integ.accept_step
            break
        end

        @test integ.t > previous_t
        @test integ.t ≈ n * dt

        iterations = integ.stats.nnonliniter - previous_iterations
        @test iterations >= 2

        expected /= 2
        @test integ.u ≈ expected atol = 1.0e-12
    end
    @test integ.stats.nreject == 0
end
