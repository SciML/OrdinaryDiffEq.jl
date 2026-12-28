using OrdinaryDiffEqSDIRK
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
    @testset "$name" for (name, alg) in (
            ("TRBDF2", TRBDF2(; smooth_est = false)),
            ("KenCarp3", KenCarp3(; smooth_est = false)),
            # Kvaerno3 is left out: tying `κ` moves its worst jump 1319 -> 1225, still over
            # the threshold. SciML/OrdinaryDiffEq.jl#5461 clears it by the first-iterate
            # route, and the two together clear the whole scan.
            ("Kvaerno4", Kvaerno4(; smooth_est = false)),
            ("ESDIRK325L2SA", ESDIRK325L2SA(; smooth_est = false)),
        )
        @test worst_jump(alg) <= JUMP_THRESHOLD
    end
end

@testset "SDIRK-family algorithms tie the tolerance" begin
    for alg in (
            ImplicitEuler(), ImplicitMidpoint(), Trapezoid(), TRBDF2(), SDIRK2(), SDIRK22(),
            SSPSDIRK2(), Kvaerno3(), KenCarp3(), CFNLIRK3(), Cash4(), Hairer4(), Kvaerno4(),
            Kvaerno5(), KenCarp4(), KenCarp47(), KenCarp5(), KenCarp58(), ESDIRK54I8L2SA(),
            ESDIRK436L2SA2(), ESDIRK325L2SA(), ESDIRK437L2SA(), ESDIRK547L2SA2(),
            ESDIRK659L2SA(), ARS343(), SFSDIRK4(),
        )
        @test newton_tolerance_exponent(alg) == 1 // 2
    end
end