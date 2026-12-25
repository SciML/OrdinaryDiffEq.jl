# Two inner steps of the same length: an iteration that reaches the solution that way is not a
# failed stage, and one that bounces between two points is.
using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using NonlinearSolve: DFSane, NewtonRaphson
using SciMLBase: SciMLBase, DAEProblem, ODEProblem, ReturnCode, solve
using StaticArrays
using Test

function euler_step(rate, u0, iip)
    f(u, p, t) = rate.(u)
    f(du, u, p, t) = (du .= rate.(u); nothing)
    return solve(
        ODEProblem{iip}(f, u0, (0.0, 0.1)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson())); dt = 0.1, adaptive = false
    )
end

@testset "two equal Newton steps, $name" for (name, iip, state) in (
        ("in place", true, x -> [x]), ("out of place", false, x -> [x]),
        ("static", false, x -> SVector(x)),
    )

    # Newton goes from -1 to -0.9 and to the solution -0.8.
    sol = euler_step(u -> u < -0.95 ? 1.0 : 2.0, state(-1.0), iip)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ state(-0.8)
    @test sol.stats.nnonliniter == 3

    # `u = 0.05 + 0.1f(u)` has no solution: Newton goes from 0.05 to -0.15, to 0.15 and back to
    # -0.15. The third step is as long as the second, and the residual too.
    sol = euler_step(u -> u > 0 ? -2.0 : 1.0, state(0.05), iip)
    @test sol.retcode == ReturnCode.ConvergenceFailure
    @test sol.stats.nnonliniter == 3
end

@testset "`DFSane` overshoots the stage and comes back" begin
    u0 = [1.0, 2.0]
    decay(out, du, u, p, t) = (out .= du .+ u; nothing)
    sol = solve(
        DAEProblem(decay, -u0, u0, (0.0, 1.0); differential_vars = [true, true]),
        DFBDF(nlsolve = NonlinearSolveAlg(DFSane())); reltol = 1.0e-2, abstol = 1.0e-5, maxiters = 500
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ exp(-1) .* u0 rtol = 1.0e-2
end
