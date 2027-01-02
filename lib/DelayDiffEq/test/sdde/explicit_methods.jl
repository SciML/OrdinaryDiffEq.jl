using DelayDiffEq
using StochasticDiffEqLowOrder
using StochasticDiffEqHighOrder
using StochasticDiffEqROCK
using Test

# Regression test for #4876: the DelayDiffEq fixed-point iteration calls
# `perform_step!(integrator, cache, repeat_step)`, so every SDE cache needs the
# three-argument method. The state-dependent lag is shorter than the step size, which
# forces the fixed-point iteration.
lag(u, p, t) = 0.02 + 0.01 * abs(u[1])

f_oop(u, h, p, t) = -h(p, t - lag(u, p, t))
g_oop(u, h, p, t) = 0.1
h_oop(p, t) = 1.0

function f_iip!(du, u, h, p, t)
    du[1] = -h(p, t - lag(u, p, t))[1]
    return nothing
end
function g_iip!(du, u, h, p, t)
    du[1] = 0.1
    return nothing
end
h_iip(p, t) = [1.0]

tspan = (0.0, 1.0)
prob_oop = SDDEProblem(f_oop, g_oop, 1.0, h_oop, tspan; dependent_lags = (lag,))
prob_iip = SDDEProblem(f_iip!, g_iip!, [1.0], h_iip, tspan; dependent_lags = (lag,))

function check_solve(prob, alg)
    sol = solve(prob, MethodOfSteps(alg); dt = 0.1, adaptive = false, seed = 1)
    return SciMLBase.successful_retcode(sol) && sol.t[end] == tspan[2] &&
        all(isfinite, sol.u[end])
end

@testset "SDDE with explicit SDE methods (issue #4876)" begin
    # `LambaEM` and `LambaEulerHeun` only reach the fixed-point iteration when adaptive.
    @testset "reported case, adaptive $(nameof(typeof(alg)))" for alg in
        (LambaEM(), LambaEulerHeun())

        issue_lag(u, p, t) = 1 + 0.1 * abs(u)
        issue_f(u, h, p, t) = -h(p, t - issue_lag(u, p, t))
        prob = SDDEProblem(
            issue_f, g_oop, 1.0, h_oop, (0.0, 5.0); dependent_lags = (issue_lag,)
        )
        sol = solve(prob, MethodOfSteps(alg); seed = 1)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 5.0
    end

    algs = (
        EM(), LambaEM(), EulerHeun(), LambaEulerHeun(), SimplifiedEM(), RKMil(),
        SRIW1(), SRIW2(), SOSRI(), SOSRI2(), SRA1(), SRA2(), SRA3(), SOSRA(), SOSRA2(),
        SROCK1(), SROCK2(), SROCKEM(), SKSROCK(),
    )
    @testset "$(nameof(typeof(alg))) $form" for alg in algs,
            (form, prob) in (("out-of-place", prob_oop), ("in-place", prob_iip))

        @test check_solve(prob, alg)
    end

    @testset "PCEuler $form" for (form, prob, ggprime) in (
            ("out-of-place", prob_oop, (u, p, t) -> 0.0),
            ("in-place", prob_iip, (du, u, p, t) -> (du .= 0.0)),
        )

        @test check_solve(prob, PCEuler(ggprime))
    end
end
