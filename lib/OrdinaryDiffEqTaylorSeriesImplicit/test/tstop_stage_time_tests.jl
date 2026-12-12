using OrdinaryDiffEqTaylorSeriesImplicit, SciMLBase, Test

# `t0 + (td - t0)` need not equal `td`. A step that lands on the tstop `td` has to expand
# about `td` itself, otherwise `f` is taken from the wrong side of a jump there. The stages
# run generated code, so this checks the solution of `u' = h(t)` instead of the times:
# Pade(1, 1) is the trapezoidal rule and the first order μ = 1 method is backward Euler.
# The first two cases round below `td`, the last one above it.
tstop_cases = [(0.2, -1.0, 1.0, >=), (0.2, 1.0, -1.0, >=), (0.1, -1.0, 1.0, >)]

@testset "Jump at a tstop: td = $td, t0 = $t0, iip = $iip" for (td, t0, tf, after) in tstop_cases,
        iip in (false, true)
    h(t) = ifelse(after(t, td), 1.0, 0.0)
    f(u, p, t) = [h(t)]
    f!(du, u, p, t) = (du[1] = h(t); nothing)
    prob = ODEProblem{iip}(iip ? f! : f, [0.0], (t0, tf))
    @test t0 + (td - t0) != td
    for (alg, expected) in (
            (ImplicitTaylor(order = Val(1), order_q = Val(1)), (td - t0) / 2 * (h(t0) + h(td))),
            (ImplicitTaylor(order = Val(1), μ = 1.0), (td - t0) * h(td)),
        )
        sol = solve(prob, alg; dt = abs(td - t0), tstops = [td], adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[findfirst(==(td), sol.t)][1] ≈ expected atol = 1.0e-12
    end
end
