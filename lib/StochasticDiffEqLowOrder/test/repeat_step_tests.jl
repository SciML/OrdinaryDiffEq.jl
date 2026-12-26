using StochasticDiffEqLowOrder
using Test

# DelayDiffEq's fixed-point iteration calls `perform_step!(integrator, cache, repeat_step)`
# (#4876). The explicit methods ignore the flag, so the 2- and 3-argument forms must agree.
f_oop(u, p, t) = -0.5 .* u
g_oop(u, p, t) = 0.1 .* u
f_iip!(du, u, p, t) = (du .= -0.5 .* u; nothing)
g_iip!(du, u, p, t) = (du .= 0.1 .* u; nothing)

algs = (
    EM(), EulerHeun(), LambaEM(), LambaEulerHeun(), SimplifiedEM(), RKMil(),
    RKMilCommute(),
)

@testset "explicit perform_step! accepts repeat_step: $(nameof(typeof(alg))) $form" for
    alg in algs, (form, prob) in (
            ("out-of-place", SDEProblem{false}(f_oop, g_oop, [1.0, 2.0], (0.0, 1.0))),
            ("in-place", SDEProblem{true}(f_iip!, g_iip!, [1.0, 2.0], (0.0, 1.0))),
        )

    integ_default = init(prob, alg; dt = 1 / 64, adaptive = false, seed = 1)
    integ_retry = init(prob, alg; dt = 1 / 64, adaptive = false, seed = 1)
    StochasticDiffEqLowOrder.perform_step!(integ_default, integ_default.cache)
    StochasticDiffEqLowOrder.perform_step!(integ_retry, integ_retry.cache, false)
    u_false = copy(integ_retry.u)
    @test u_false == integ_default.u
    integ_retry2 = init(prob, alg; dt = 1 / 64, adaptive = false, seed = 1)
    StochasticDiffEqLowOrder.perform_step!(integ_retry2, integ_retry2.cache, true)
    @test integ_retry2.u == u_false
    @test u_false != prob.u0
end
