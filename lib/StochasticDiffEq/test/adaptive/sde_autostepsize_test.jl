using StochasticDiffEq, StableRNGs
using SDEProblemLibrary: prob_sde_2Dlinear
rng = StableRNG(100)

#Let the solver determine the initial stepsize for you!
sol = solve(prob_sde_2Dlinear, SRI(); rng = rng)

# using Plots
# plot(sol,plot_analytic=true)
# gui()

#Make sure it does a good job
sol.t[2] > 1.0e-7

sol = solve(prob_sde_2Dlinear, DRI1(); rng = rng)
#Make sure it does a good job
sol.t[2] > 1.0e-7
