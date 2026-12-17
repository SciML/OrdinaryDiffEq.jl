using OrdinaryDiffEqNonlinearSolve: NLNewton
using OrdinaryDiffEqCore
using OrdinaryDiffEqSDIRK
using OrdinaryDiffEqBDF: DFBDF
using DiffEqDevTools
using DiffEqBase
using LineSearches
using Test

using ODEProblemLibrary: prob_ode_lorenz, prob_ode_orego, prob_ode_vanderpol_stiff

@testset "a rebuilt W keeps the convergence rate by default" begin
    # u' = -u^2 with u(0) = 1, so u(1) = 1/2
    decay!(res, du, u, p, t) = (res[1] = du[1] + u[1]^2; nothing)
    prob = DAEProblem(decay!, [-1.0], [1.0], (0.0, 1.0); differential_vars = [true])
    integ = init(prob, DFBDF(); abstol = 1.0e-6, reltol = 1.0e-6)
    kept = 0
    for _ in 1:200
        integ.t < 1 || break
        nw, iters = integ.stats.nw, integ.stats.nnonliniter
        step!(integ)
        # Past the first steps, a solve with a new W can still stop after one iteration.
        kept += integ.iter > 10 && integ.stats.nw > nw &&
            integ.stats.nnonliniter == iters + 1
    end
    @test integ.t == 1
    @test integ.u[1] ≈ 0.5 atol = 1.0e-6
    @test kept > 0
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

@testset "line search on stiff problems" begin
    for prob in (prob_ode_orego, prob_ode_vanderpol_stiff), alg in (Trapezoid, TRBDF2, KenCarp4)
        tols = (; reltol = 1.0e-8, abstol = 1.0e-10)
        reference = solve(prob, alg(); tols...)
        sol = solve(prob, alg(nlsolve = NLNewton(relax = BackTracking())); tols...)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-2
        @test sol.stats.naccept <= 1.05 * reference.stats.naccept
    end
end

@testset "line search slope and search direction" begin
    rhs!(du, u, p, t) = (du[1] = -50 * (u[1] - cos(t)); nothing)
    slopes = Tuple{Float64, Float64}[]
    function recording_search(ϕ, dϕ, ϕdϕ, α0, ϕ0, dϕ0)
        push!(slopes, (ϕ0, dϕ0))
        return BackTracking()(ϕ, dϕ, ϕdϕ, α0, ϕ0, dϕ0)
    end
    function solve_with(linesearch, jacobian)
        jac!(J, u, p, t) = (J[1, 1] = jacobian; nothing)
        prob = ODEProblem(ODEFunction(rhs!; jac = jac!), [1.5], (0.0, 1.0))
        return solve(
            prob, ImplicitEuler(nlsolve = NLNewton(relax = linesearch));
            dt = 0.1, adaptive = false, reltol = 1.0e-5, abstol = 1.0e-5
        )
    end

    reference = solve_with(nothing, -50.0)
    for linesearch in (recording_search, HagerZhang())
        sol = solve_with(linesearch, -50.0)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-5
    end
    @test !isempty(slopes)
    @test all(((ϕ0, dϕ0),) -> dϕ0 == -ϕ0 < 0, slopes)

    # The residual grows along this direction, so the search shrinks the step to nothing.
    @test solve_with(BackTracking(), 50.0).retcode == SciMLBase.ReturnCode.ConvergenceFailure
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
