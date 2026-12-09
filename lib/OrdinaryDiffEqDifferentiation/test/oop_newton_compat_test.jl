using OrdinaryDiffEqSDIRK, Test

prob = ODEProblem((u, p, t) -> -u, [1.0], (0.0, 1.0))
sol = solve(prob, TRBDF2(); abstol = 1.0e-9, reltol = 1.0e-7)
@test sol.retcode == ReturnCode.Success
@test sol.t[end] == 1.0
@test abs(only(sol.u[end]) - exp(-1)) < 1.0e-4
