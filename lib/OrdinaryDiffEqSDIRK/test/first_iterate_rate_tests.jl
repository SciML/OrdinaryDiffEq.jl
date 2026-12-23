using OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: reset_rate_on_first_iterate
using SciMLBase
using Test

# SciML/OrdinaryDiffEq.jl#5450: u' = -i|u|²u, u(0) = 1, whose solution is exp(-it). A kept `J`
# ages while the solution turns, and a Newton solve that accepted its first iterate on the rate
# remembered from an earlier step lost 10 to 10³ times the accuracy at isolated tolerances.
f!(du, u, p, t) = (r = u[1]^2 + u[2]^2; du[1] = r * u[2]; du[2] = -r * u[1]; nothing)
const T_END = 2π * 20.6
prob = ODEProblem(f!, [1.0, 0.0], (0.0, T_END))

# The tolerances of the issue's scan, from the loosest down to the first one at which the
# unfixed code jumps, with the issue's threshold of 5 on the error against the best error
# already reached at a looser tolerance.
const TOLS = 10.0 .^ range(-5, -10; length = 31)
const JUMP_THRESHOLD = 5

function worst_jump(alg, ntol)
    best, worst = Inf, 1.0
    for tol in TOLS[1:ntol]
        sol = solve(
            prob, alg; reltol = tol, abstol = 1.0e-3tol, maxiters = 600_000,
            save_everystep = false
        )
        @test sol.retcode == ReturnCode.Success
        err = hypot(sol.u[end][1] - cos(T_END), sol.u[end][2] + sin(T_END))
        worst = max(worst, err / best)
        best = min(best, err)
    end
    return worst
end

@testset "First Newton iterate does not trust a remembered rate" begin
    @testset "$name" for (name, alg, ntol) in (
            ("TRBDF2", TRBDF2(; smooth_est = false), 26),
            ("KenCarp3", KenCarp3(; smooth_est = false), 14),
            ("Kvaerno3", Kvaerno3(; smooth_est = false), 19),
            ("Kvaerno4", Kvaerno4(; smooth_est = false), 18),
        )
        @test worst_jump(alg, ntol) <= JUMP_THRESHOLD
    end
end

@testset "SDIRK-family algorithms reset the rate on the first iterate" begin
    for alg in (
            ImplicitEuler(), ImplicitMidpoint(), Trapezoid(), TRBDF2(), SDIRK2(), SDIRK22(),
            SSPSDIRK2(), Kvaerno3(), KenCarp3(), CFNLIRK3(), Cash4(), Hairer4(), Kvaerno4(),
            Kvaerno5(), KenCarp4(), KenCarp47(), KenCarp5(), KenCarp58(), ESDIRK54I8L2SA(),
            ESDIRK436L2SA2(), ESDIRK325L2SA(), ESDIRK437L2SA(), ESDIRK547L2SA2(),
            ESDIRK659L2SA(), ARS343(), SFSDIRK4(),
        )
        @test reset_rate_on_first_iterate(alg)
    end
end
