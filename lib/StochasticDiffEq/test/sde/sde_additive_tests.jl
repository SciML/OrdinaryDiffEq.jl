using StochasticDiffEq, DiffEqDevTools, Test, StableRNGs
using SDEProblemLibrary: prob_sde_additive, prob_sde_additivesystem
stable_trajectory_rng(ctx) = StableRNG(ctx.sim_seed)
rng = StableRNG(100)

println("Bunch of additive solves")

f_bm(u, p, t) = 0.0
f_analytic_bm(u0, p, t, W) = W
g_bm(u, p, t) = 1.0
prob = SDEProblem(SDEFunction(f_bm, g_bm, analytic = f_analytic_bm), 0.0, (0.0, 1.0))
sol1 = solve(prob, SRA1(), dt = 1 / 2^(3), adaptive = false, rng = rng)
sol2 = solve(prob, SOSRA(), dt = 1 / 2^(3), adaptive = false, rng = rng)
sol3 = solve(prob, SKenCarp(), dt = 1 / 2^(3), adaptive = false, rng = rng)
@test sol1.errors[:l2] ≈ 0.0 atol = 1.0e-14
@test sol2.errors[:l2] ≈ 0.0 atol = 1.0e-14
@test sol3.errors[:l2] ≈ 0.0 atol = 1.0e-14

prob = prob_sde_additive

# Test error in stepping and seeding simultaneously
sol = solve(prob, SRA(StochasticDiffEq.constructSOSRA()), dt = 1 / 2^(3), rng = StableRNG(1))
sol2 = solve(prob, SOSRA(), dt = 1 / 2^(3), rng = StableRNG(1))
@test sol.t ≈ sol2.t

sol = solve(prob, SRA1(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SRA2(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SRA3(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SOSRA(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SOSRA2(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SKenCarp(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SKenCarp(nlsolve = StochasticDiffEq.NLNewton()), dt = 1 / 2^(3), rng = rng)

prob = prob_sde_additivesystem

sol1 = solve(prob, SKenCarp(); rng = rng)
sol2 = solve(prob, SKenCarp(ode_error_est = false); rng = rng)
@test length(sol1.t) < 50
@test length(sol2.t) < 100

sol = solve(prob, SRA(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SRA1(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SRA2(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SRA3(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SOSRA(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SOSRA2(), dt = 1 / 2^(3), rng = rng)
sol = solve(prob, SKenCarp(), dt = 1 / 2^(3), rng = rng)

## Convergence Testing
println("Convergence Test on MultiDimAdditive")
dts = (1 / 2) .^ (7:-1:4) #14->7 good plot

sim = test_convergence(dts, prob, SRA(), trajectories = 100, rng = rng, rng_func = stable_trajectory_rng)
@test abs(sim.𝒪est[:l2] - 2) < 0.1
sim2 = test_convergence(dts, prob, SRA1(), trajectories = 100, rng = rng, rng_func = stable_trajectory_rng)
@test abs(sim2.𝒪est[:l∞] - 2) < 0.1 #High tolerance since low dts for testing!
sim2 = test_convergence(dts, prob, SRA2(), trajectories = 100, rng = rng, rng_func = stable_trajectory_rng)
@test abs(sim2.𝒪est[:l∞] - 2) < 0.1 #High tolerance since low dts for testing!
sim2 = test_convergence(dts, prob, SRA3(), trajectories = 100, rng = rng, rng_func = stable_trajectory_rng)
@test abs(sim2.𝒪est[:l∞] - 2) < 0.1 #High tolerance since low dts for testing!
sim2 = test_convergence(dts, prob, SOSRA(), trajectories = 100, rng = rng, rng_func = stable_trajectory_rng)
@test abs(sim2.𝒪est[:l∞] - 2) < 0.1 #High tolerance since low dts for testing!
sim2 = test_convergence(dts, prob, SOSRA2(), trajectories = 100, rng = rng, rng_func = stable_trajectory_rng)
@test abs(sim2.𝒪est[:l∞] - 2) < 0.1 #High tolerance since low dts for testing!
dts = (1 / 2) .^ (14:-1:11) #14->7 good plot
rng = StableRNG(100)
sim2 = test_convergence(dts, prob, SKenCarp(), trajectories = 100, rng = rng, rng_func = stable_trajectory_rng)
@test abs(sim2.𝒪est[:l∞] - 2) < 0.1 #High tolerance since low dts for testing!
sim2 = test_convergence(dts, prob, SKenCarp(nlsolve = StochasticDiffEq.NLFunctional()), trajectories = 100, rng = rng, rng_func = stable_trajectory_rng)
@test abs(sim2.𝒪est[:l∞] - 2) < 0.1 #High tolerance since low dts for testing!
