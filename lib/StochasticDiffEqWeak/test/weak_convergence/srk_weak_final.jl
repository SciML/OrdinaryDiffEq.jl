"""
 Tests for https://arxiv.org/abs/1303.5103 with test problems as in the paper.
 DRI1, RI1, RI3, RI5, RI6, RDI1WM, RDI2WM, RDI3WM, RDI4WM
"""

import Statistics # for mean values of trajectories
import LinearAlgebra # for the normn
using StochasticDiffEqWeak
using Test
using StableRNGs: StableRNG
using DiffEqDevTools
#using DiffEqGPU
rng_func = ctx -> StableRNG(103473 + ctx.sim_id)

"""
 Test Scalar SDEs (oop)
"""

@info "Scalar oop noise"

numtraj = Int(1.0e7) # in the paper they use 1e9
u₀ = 0.0
f(u, p, t) = 1 // 2 * u + sqrt(u^2 + 1)
g(u, p, t) = sqrt(u^2 + 1)
dts = 1 .// 2 .^ (4:-1:1)
tspan = (0.0, 2.0) # 2.0 in paper

h1(z) = z^3 - 6 * z^2 + 8 * z
#analytical_sol(t) = E(f(X(t))) = E(h1(arsinh(X(t))) = t^3-3*t^2+2*t
#analytical_sol(2) = 0 and analytical_sol(1)=0

function ri1_control_variate(sol, ctx)
    # Couple asinh(X) = t + W with RI1's three-point increments. The expectation
    # of h1 is still zero at t = 2: these increments match the first three moments.
    noise = sol.W
    increment = sum(2:length(noise.t)) do i
        dt = noise.t[i] - noise.t[i - 1]
        dw = noise.W[i][1] - noise.W[i - 1][1]
        # The outer sixth of the standard normal distribution maps to each nonzero atom.
        return abs(dw) > 0.9674215661017014 * sqrt(dt) ? copysign(sqrt(3 * dt), dw) : 0.0
    end
    return h1(asinh(sol.u[end][1])) - h1(last(noise.t) + increment), false
end

prob = SDEProblem(f, g, u₀, tspan)
ensemble_prob = EnsembleProblem(
    prob;
    output_func = (sol, ctx) -> (h1(asinh(sol.u[end])), false),
)

sim = test_convergence(
    dts, ensemble_prob, DRI1();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("DRI1:", sim.𝒪est[:weak_final])

sim = test_convergence(
    dts, EnsembleProblem(prob; output_func = ri1_control_variate), RI1();
    save_everystep = false, trajectories = 200_000, save_start = false, adaptive = false,
    save_noise = true,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RI1:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e7)

sim = test_convergence(
    dts, ensemble_prob, RI3();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RI3:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e7)

sim = test_convergence(
    dts, ensemble_prob, RI5();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RI5:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e7)

sim = test_convergence(
    dts, ensemble_prob, RI6();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RI6:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e6)

sim = test_convergence(
    dts, ensemble_prob, RDI1WM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 1) < 0.3
println("RDI1WM:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e7)

sim = test_convergence(
    dts, ensemble_prob, RDI2WM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RDI2WM:", sim.𝒪est[:weak_final])

sim = test_convergence(
    dts, ensemble_prob, RDI3WM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RDI3WM:", sim.𝒪est[:weak_final])

sim = test_convergence(
    dts, ensemble_prob, RDI4WM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.5 # order is 2.568 with 3e5 trajectories
println("RDI4WM:", sim.𝒪est[:weak_final])

"""
 Test Scalar SDEs (iip)
"""

@info "Scalar iip noise"

u₀ = [0.0]
f1!(du, u, p, t) = @.(du = 1 // 2 * u + sqrt(u^2 + 1))
g1!(du, u, p, t) = @.(du = sqrt(u^2 + 1))
dts = 1 .// 2 .^ (4:-1:1)
tspan = (0.0, 2.0)

h1(z) = z^3 - 6 * z^2 + 8 * z

prob = SDEProblem(f1!, g1!, u₀, tspan)
ensemble_prob = EnsembleProblem(
    prob;
    output_func = (sol, ctx) -> (h1(asinh(sol.u[end][1])), false),
)

numtraj = Int(6.0e6)

sim = test_convergence(
    dts, ensemble_prob, DRI1();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("DRI1:", sim.𝒪est[:weak_final])

numtraj = Int(8.0e6)

sim = test_convergence(
    dts, ensemble_prob, DRI1NM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("DRI1NM:", sim.𝒪est[:weak_final])

sim = test_convergence(
    dts, EnsembleProblem(prob; output_func = ri1_control_variate), RI1();
    save_everystep = false, trajectories = 200_000, save_start = false, adaptive = false,
    save_noise = true,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.4
println("RI1:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e7)

sim = test_convergence(
    dts, ensemble_prob, RI3();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RI3:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e7)

sim = test_convergence(
    dts, ensemble_prob, RI5();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RI5:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e7)

sim = test_convergence(
    dts, ensemble_prob, RI6();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RI6:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e6)

sim = test_convergence(
    dts, ensemble_prob, RDI1WM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 1) < 0.3
println("RDI1WM:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e7)

sim = test_convergence(
    dts, ensemble_prob, RDI2WM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.35
println("RDI2WM:", sim.𝒪est[:weak_final])

sim = test_convergence(
    dts, ensemble_prob, RDI3WM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RDI3WM:", sim.𝒪est[:weak_final])

sim = test_convergence(
    dts, ensemble_prob, RDI4WM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 0.0
)
@test -(sim.𝒪est[:weak_final] - 2) < 0.3
println("RDI4WM:", sim.𝒪est[:weak_final])
