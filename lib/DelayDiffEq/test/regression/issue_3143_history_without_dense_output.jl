using Test, DelayDiffEq, OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqHighOrderRK,
    OrdinaryDiffEqRosenbrock
using SciMLBase: successful_retcode

# Regression test for SciML/OrdinaryDiffEq.jl#3143.
#
# Several methods, e.g. DP5, DP8 and the Rosenbrock methods, only compute the
# coefficients of their dense output when `integrator.opts.calck` is true. `calck` used to default to `dense`,
# which is false with `saveat` or `save_everystep = false`, so the history function
# interpolated stale coefficients and the solution lost several orders of accuracy.
# The history needs the interpolation data regardless of what is saved: saving less
# must not change the steps or the solution values.

# With history exp(t), exp(p) * exp(t - p) = exp(t), so u(t) = exp(t).
f_3143!(du, u, h, p, t) = (du[1] = exp(p) * h(p, t - p)[1]; nothing)
f_3143(u, h, p, t) = [exp(p) * h(p, t - p)[1]]
h_3143(p, t) = [exp(t)]

@testset "issue #3143: history without dense output ($(nameof(typeof(alg))), iip = $iip)" for alg in (
            DP5(), DP8(), Rodas4(),
        ),
        iip in (true, false)

    prob = DDEProblem(
        iip ? f_3143! : f_3143, [1.0], h_3143, (0.0, 8.0), 1.0; constant_lags = [1.0]
    )
    ddealg = MethodOfSteps(alg)
    ts = 0.0:0.5:last(prob.tspan)
    reltol = 1.0e-10
    tolerances = (; abstol = reltol, reltol)
    sol_dense = solve(prob, ddealg; tolerances...)

    sol_saveat = solve(prob, ddealg; saveat = ts, tolerances...)
    @test successful_retcode(sol_saveat)
    @test sol_saveat.stats.naccept == sol_dense.stats.naccept
    @test sol_saveat.t == collect(ts)
    @test all(isapprox(sol_saveat.u[i], sol_dense(t); atol = 1.0e-10) for (i, t) in enumerate(ts))
    @test all(isapprox(only(sol_saveat.u[i]), exp(t); rtol = 20 * reltol) for (i, t) in enumerate(ts))

    sol_last = solve(prob, ddealg; save_everystep = false, tolerances...)
    @test successful_retcode(sol_last)
    @test sol_last.t[end] == last(prob.tspan)
    @test sol_last.stats.naccept == sol_dense.stats.naccept
    @test isapprox(sol_last.u[end], sol_dense.u[end]; atol = 1.0e-10)
    @test isapprox(only(sol_last.u[end]), exp(last(prob.tspan)); rtol = 20 * reltol)
end
