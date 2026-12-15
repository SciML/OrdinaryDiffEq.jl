using OrdinaryDiffEqNonlinearSolve: NLNewton
using OrdinaryDiffEqCore
using OrdinaryDiffEqSDIRK
using DiffEqDevTools
using DiffEqBase
using LineSearches
using Test

using ODEProblemLibrary: prob_ode_lorenz, prob_ode_orego

@testset "line search at a flat merit slope (#5202)" begin
    stationary!(du, u, p, t) = (du .= 0; nothing)
    prob = ODEProblem(stationary!, [1.0], (0.0, 0.1))
    alg = ImplicitEuler(nlsolve = NLNewton(relax = HagerZhang()))
    sol = solve(prob, alg; dt = 0.1, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 0.1
    @test sol.u[end] == [1.0]

    # u' = 2u with dt = 1/2 has a constant nonzero stage residual, so with reltol = 0 the
    # merit is flat while the zero Jacobian still yields a nonzero Newton step.
    f = ODEFunction(
        (du, u, p, t) -> (du .= 2 .* u; nothing);
        jac = (J, u, p, t) -> (J .= 0; nothing)
    )
    prob = ODEProblem(f, [1.0], (0.0, 0.5))
    searched = Tuple{Float64, Float64}[]
    function full_step(ϕ, dϕ, ϕdϕ, α0, ϕ0, dϕ0)
        push!(searched, (ϕ0, dϕ0))
        return α0, ϕ(α0)
    end
    alg = ImplicitEuler(nlsolve = NLNewton(relax = full_step))
    sol = solve(prob, alg; dt = 0.5, adaptive = false, reltol = 0.0)
    @test !isempty(searched)
    @test all(((ϕ0, dϕ0),) -> ϕ0 > 0 && dϕ0 == 0, searched)
    @test sol.retcode == SciMLBase.ReturnCode.ConvergenceFailure
end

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
