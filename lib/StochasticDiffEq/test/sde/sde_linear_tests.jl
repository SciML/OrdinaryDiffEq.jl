using StochasticDiffEq, DiffEqDevTools, Test, StableRNGs
using SDEProblemLibrary: prob_sde_linear
stable_trajectory_rng(ctx) = StableRNG(ctx.sim_seed)
rng = StableRNG(100)
prob = prob_sde_linear

## Solve and plot
println("Solve and Plot")
sol = solve(prob, EM(), dt = 1 // 2^(4), rng = rng)
sol = solve(prob, RKMil(), dt = 1 // 2^(4), rng = rng)
sol = solve(prob, RKMilCommute(), dt = 1 // 2^(4), rng = rng)
sol = solve(prob, RKMilGeneral(), dt = 1 // 2^(4), rng = rng)
sol = solve(prob, SRI(), dt = 1 // 2^(4), rng = rng)
sol = solve(prob, SRIW1(), dt = 1 // 2^(4), rng = rng)
trajectories = 100
## Convergence Testing
println("Convergence Test on Linear")
dts = (1 // 2) .^ (9:-1:4) #14->7 good plot with higher num Monte

sim = test_convergence(dts, prob, EM(); trajectories, rng = rng, rng_func = stable_trajectory_rng)

sim2 = test_convergence(dts, prob, RKMil(); trajectories, rng = rng, rng_func = stable_trajectory_rng)

sim21 = test_convergence(dts, prob, RKMilGeneral(); trajectories, rng = rng, rng_func = stable_trajectory_rng)

sim22 = test_convergence(dts, prob, RKMilCommute(); trajectories, rng = rng, rng_func = stable_trajectory_rng)

sim3 = test_convergence(dts, prob, SRI(); trajectories, rng = rng, rng_func = stable_trajectory_rng)

#TEST_PLOT && plot(plot(sim),plot(sim2),plot(sim3),layout=@layout([a b c]),size=(1200,600))

@test abs(sim.𝒪est[:l2] - 0.5) + abs(sim2.𝒪est[:l∞] - 1) + abs(sim3.𝒪est[:final] - 1.5) < 0.441  #High tolerance since low dts for testing!

@test abs(sim.𝒪est[:l2] - 0.5) + abs(sim21.𝒪est[:l∞] - 1) + abs(sim3.𝒪est[:final] - 1.5) < 0.441  #High tolerance since low dts for testing!

@test abs(sim22.𝒪est[:l∞] - 1) < 0.3

# test reinit
integrator = init(prob, EM(), dt = 1 // 2^(4), rng = rng)
solve!(integrator)
reinit!(integrator)
solve!(integrator)

# test reinit
prob2 = SDEProblem((u, p, t) -> prob.f(u, p, t), prob.g, prob.u0, prob.tspan)
integrator = init(prob2, EM(), dt = 1 // 2^(4), tstops = [1 // 2], saveat = [1 // 3], rng = rng)
solve!(integrator)
reinit!(integrator)
solve!(integrator)
