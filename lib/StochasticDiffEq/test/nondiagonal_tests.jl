using StochasticDiffEq, DiffEqDevTools, Test, LinearAlgebra, StableRNGs

stable_trajectory_rng(ctx) = StableRNG(ctx.sim_seed)
rng = StableRNG(100)
const σ_const = 0.87
const μ = 1.01

u0 = [0.4, 0.7]
A = [-2.0 1.0; 1.0 -2.0]
B = Diagonal([σ_const for i in 1:2])

function f_nondiag(u, p, t)
    return A * u + 1.01 * u
end

function f_nondiag_iip(du, u, p, t)
    mul!(du, A, u)
    du .+= 1.01u
    return
end

function f_analytic_nondiag(u0, p, t, W)
    tmp = (A + 1.01I - (B^2)) * t + B * sum(W)
    return exp(tmp) * u0
end

function g_nondiag(u, p, t)
    du = zeros(2, 2)
    du[1, 1] = σ_const * u[1]
    du[1, 2] = σ_const * u[1]
    du[2, 1] = σ_const * u[2]
    du[2, 2] = σ_const * u[2]
    return du
end

function g_nondiag_iip(du, u, p, t)
    du[1, 1] = σ_const * u[1]
    du[1, 2] = σ_const * u[1]
    du[2, 1] = σ_const * u[2]
    du[2, 2] = σ_const * u[2]
    return
end

coeff = 2 * σ_const^2 #To not compute the same coefficient in the sde.
function ggprime(u, p, t)
    return coeff * u
end

function ggprime(du, u, p, t)
    du .= coeff * u
    return
end

prob = SDEProblem(
    SDEFunction(f_nondiag, g_nondiag, analytic = f_analytic_nondiag),
    u0, (0.0, 1.0), noise_rate_prototype = zeros(2, 2)
)
probiip = SDEProblem(
    SDEFunction(f_nondiag_iip, g_nondiag_iip, analytic = f_analytic_nondiag),
    u0, (0.0, 1.0), noise_rate_prototype = zeros(2, 2)
)

## Just solve to test compatibility
IEM = solve(probiip, ImplicitEM(); rng = rng)
IEM = solve(probiip, ImplicitEulerHeun(); rng = rng)
IEM = solve(probiip, ISSEM(); rng = rng)
IEM = solve(probiip, ISSEulerHeun(); rng = rng)

## use BenchmarkTools to benchmark speed here if desired.
dt = 0.002
seed = 1
# solEMiip = solve(probiip, EM(); dt, seed)
# solRKMil = solve(probiip, RKMilCommute(); dt, seed)
solPCEuler = solve(prob, PCEuler(ggprime); dt, rng = StableRNG(seed))
solPCEuleriip = solve(probiip, PCEuler(ggprime); dt, rng = StableRNG(seed))

@test solPCEuler.u ≈ solPCEuleriip.u atol = 1.0e-10

## plot to see performance of PCEuler
# first_elem(x) = x[1]
# using PyPlot
# figure()
# plot(solEMiip.t, first_elem.(solEMiip.u_analytic), label="True", "--")
# plot(solEMiip.t, first_elem.(solEMiip.u), label="EM")
# plot(solRKMil.t, first_elem.(solRKMil.u), label="RKMil")
# plot(solPCEuleriip.t, first_elem.(solPCEuleriip.u), label="PC")
# legend()

##
dts = (1 / 2) .^ (10:-1:5) #14->7 good plot
trajectories = 50
simEM = test_convergence(dts, probiip, EM(); trajectories, rng = rng, rng_func = stable_trajectory_rng)
simPCEuler = test_convergence(dts, probiip, PCEuler(ggprime); trajectories, rng = rng, rng_func = stable_trajectory_rng)
#simRKMil = test_convergence(dts, probiip, RKMilCommute(), trajectories)
@test all(simPCEuler.errors[:l2] .< simEM.errors[:l2])

## Plotting script to see the order 1 scaling of PCEuler
# figure()
# loglog(dts, simEM.errors[:l2], label="EM")
# loglog(dts, simRKMil.errors[:l2], label="RKMil")
# loglog(dts, simPCEuler.errors[:l2], label="PC")
# ylabel("l2 error")
# xlabel("dt")
# legend()

f_morenoise = (du, u, p, t) -> du .= 1.01u
g_morenoise = function (du, u, p, t)
    du[1, 1] = 0.3u[1]
    du[1, 2] = 0.6u[1]
    du[1, 3] = 0.9u[1]
    du[1, 4] = 0.12u[2]
    du[2, 1] = 1.2u[1]
    du[2, 2] = 0.2u[2]
    du[2, 3] = 0.3u[2]
    du[2, 4] = 1.8u[2]
    return
end
prob = SDEProblem(
    f_morenoise, g_morenoise, ones(2), (0.0, 1.0),
    noise_rate_prototype = zeros(2, 4)
)

sol = solve(prob, dt = 1 / 2^(3), EM(), rng = rng)
sol = solve(prob, dt = 1 / 2^(3), SRA(), rng = rng)
sol = solve(prob, dt = 1 / 2^(3), ISSEM(), rng = rng)
sol = solve(prob, dt = 1 / 2^(3), ImplicitEM(), rng = rng)
sol = solve(prob, dt = 1 / 2^(3), EulerHeun(), rng = rng)
sol = solve(prob, dt = 1 / 2^(3), ImplicitEulerHeun(), rng = rng)
sol = solve(prob, dt = 1 / 2^(3), ISSEulerHeun(), rng = rng)

f(du, u, p, t) = du .= u
function g(du, u, p, t)
    du .= [-0.8 -0.3; -0.8 0.3]
    return
end

u0 = ones(2)
dt = 1 // 2^(4)
tspan = (0.0, 1.0)

prototype = zeros(2, 2)

iip_prob = SDEProblem{true}(f, g, u0, tspan, noise_rate_prototype = prototype)
@test !(solve(iip_prob, EM(), dt = 0.1, rng = rng).u[end] ≈ ones(2))
@test !(solve(iip_prob, SOSRA(); rng = rng).u[end] ≈ ones(2))
@test !(solve(iip_prob, SRA3(); rng = rng).u[end] ≈ ones(2))

# Out of place regression tests

f(u, p, t) = u
function g(u, p, t)
    return [-0.8 -0.3; -0.8 0.3]
end

u0 = ones(2)
dt = 1 // 2^(4)
tspan = (0.0, 1.0)

prototype = zeros(2, 2)

oop_prob = SDEProblem{false}(f, g, u0, tspan, noise_rate_prototype = prototype)
oop_sol = solve(oop_prob, EM(); dt, rng = rng)
oop_sol = solve(oop_prob, SOSRA(); rng = rng)
sol = solve(oop_prob, dt = 1 / 2^(3), EM(), rng = rng)
sol = solve(oop_prob, dt = 1 / 2^(3), ISSEM(), rng = rng)
@test_broken sol = solve(oop_prob, dt = 1 / 2^(3), ImplicitEM(), rng = rng)
sol = solve(oop_prob, dt = 1 / 2^(3), EulerHeun(), rng = rng)
@test_broken sol = solve(oop_prob, dt = 1 / 2^(3), ImplicitEulerHeun(), rng = rng)
sol = solve(oop_prob, dt = 1 / 2^(3), ISSEulerHeun(), rng = rng)
