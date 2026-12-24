# Two inner steps of the same length: an overshoot that came back to the solution is not a
# failed stage, and an iteration that bounces between two points is one.
using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using NonlinearSolve: DFSane, NewtonRaphson
using SciMLBase: SciMLBase, DAEProblem, ODEProblem, ReturnCode, solve
using StaticArrays
using Test

@testset "a stage reached by an overshoot, $name" for (name, iip, u0) in (
        ("in place", true, [1.0, 2.0]), ("out of place", false, [1.0, 2.0]),
        ("static", false, SVector(1.0, 2.0)),
    )

    decay(du, u, p, t) = du .+ u
    decay(out, du, u, p, t) = (out .= du .+ u; nothing)
    prob = DAEProblem{iip}(decay, -u0, u0, (0.0, 1.0); differential_vars = [true, true])
    sol = solve(
        prob, DFBDF(nlsolve = NonlinearSolveAlg(DFSane()));
        reltol = 1.0e-2, abstol = 1.0e-5, maxiters = 500
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ exp(-1) .* u0 rtol = 1.0e-2
end

# The implicit Euler stage `u = 0.05 + 0.1f(u)` has no solution: Newton goes from 0.05 to -0.15,
# to 0.15 and back to -0.15. The third step is as long as the second, and the residual too.
@testset "a stage that bounces between two points, $name" for (name, iip, u0) in (
        ("in place", true, [0.05]), ("out of place", false, [0.05]),
        ("static", false, SVector(0.05)),
    )

    rate(u) = u > 0 ? -2.0 : 1.0
    bounce(u, p, t) = rate.(u)
    bounce(du, u, p, t) = (du .= rate.(u); nothing)
    sol = solve(
        ODEProblem{iip}(bounce, u0, (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
        dt = 0.1, adaptive = false
    )
    @test sol.retcode == ReturnCode.ConvergenceFailure
    @test sol.stats.nnonliniter == 3
end
