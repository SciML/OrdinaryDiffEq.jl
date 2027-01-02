using OrdinaryDiffEqBDF
using OrdinaryDiffEqNonlinearSolve: newton_tolerance_exponent
using SciMLBase
using Test

# SciML/OrdinaryDiffEq.jl#5450: u' = -i|u|²u, u(0) = 1, whose solution is exp(-it). A kept `J`
# ages while the solution turns, so the two-point rate estimate of the Newton convergence test
# is optimistic and a `κ` left at its default stops the solve early. The accuracy lost at
# isolated tolerances is invisible to the step's error estimate.
f!(du, u, p, t) = (r = u[1]^2 + u[2]^2; du[1] = r * u[2]; du[2] = -r * u[1]; nothing)
const T_END = 2π * 20.6
prob = ODEProblem(f!, [1.0, 0.0], (0.0, T_END))

const TOLS = 10.0 .^ range(-5, -10; length = 31)
const JUMP_THRESHOLD = 5

# The issue's metric: the error at a tolerance against the best error already reached at a
# looser one.
function worst_jump(alg)
    best, worst = Inf, 1.0
    for tol in TOLS
        sol = solve(
            prob, alg; reltol = tol, abstol = 1.0e-3tol, maxiters = 2_000_000,
            save_everystep = false
        )
        @test sol.retcode == ReturnCode.Success
        err = hypot(sol.u[end][1] - cos(T_END), sol.u[end][2] + sin(T_END))
        worst = max(worst, err / best)
        best = min(best, err)
    end
    return worst
end

@testset "Newton tolerance follows the integrator tolerance" begin
    @testset "$name" for (name, alg) in (("ABDF2", ABDF2()), ("QNDF2", QNDF2()))
        @test worst_jump(alg) <= JUMP_THRESHOLD
    end
end

@testset "Opted-in BDF methods tie the tolerance" begin
    for alg in (ABDF2(), QNDF1(), QNDF2(), QNDF())
        @test newton_tolerance_exponent(alg) == 1 // 2
    end
    # Deliberately left out pending their own measurement.
    for alg in (FBDF(), NordsieckBDF())
        @test newton_tolerance_exponent(alg) === nothing
    end
end

@testset "A Float32 tolerance does not loosen the threshold" begin
    osc32 = ODEProblem(f!, Float32[1, 0], (0.0f0, Float32(2π * 20.6)))
    sol = solve(osc32, QNDF(); reltol = 1.0f-6, abstol = 1.0f-9, save_everystep = false)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] ≈ Float32(2π * 20.6)
end

@testset "A fixed-step solve keeps the configured κ" begin
    decay = ODEProblem((u, p, t) -> -p * u^3, 1.0, (0.0, 0.1), 2.75)
    sol = solve(decay, ABDF2(); adaptive = false, dt = 0.1, reltol = 1.0f-7, abstol = 1.0f-10)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 0.1
    # Backward Euler at this step: u + 0.275u^3 = 1.
    @test abs(sol.u[end] + 0.275 * sol.u[end]^3 - 1) <= 1.0e-9
end
