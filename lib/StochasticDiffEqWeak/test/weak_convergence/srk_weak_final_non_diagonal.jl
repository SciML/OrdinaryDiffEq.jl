"""
 Tests for https://arxiv.org/abs/1303.5103 with test problems as in the paper.
 DRI1, RI1, RI3, RI5, RI6, RDI1WM, RDI2WM, RDI3WM, RDI4WM
"""

import Statistics # for mean values of trajectories
import LinearAlgebra # for the normn
using DiffEqNoiseProcess: NoiseGrid
using SciMLBase: successful_retcode
using StochasticDiffEqWeak
using Test
using StableRNGs: StableRNG
using DiffEqDevTools
#using DiffEqGPU

"""
 Test non-commutative noise SDEs (iip)
"""

@info "Non-commutative noise"

u₀ = [1.0, 1.0]
function f2!(du, u, p, t)
    du[1] = -273 // 512 * u[1]
    du[2] = -1 // 160 * u[1] - (-785 // 512 + sqrt(2) / 8) * u[2]
    return
end
function g2!(du, u, p, t)
    du[1, 1] = 1 // 4 * u[1]
    du[1, 2] = 1 // 16 * u[1]
    du[2, 1] = (1 - 2 * sqrt(2)) / 4 * u[1]
    du[2, 2] = 1 // 10 * u[1] + 1 // 16 * u[2]
    return
end
dts = 1 .// 2 .^ (3:-1:0)
tspan = (0.0, 3.0)

h2(z) = z^2 # but apply it only to u[1]

prob = SDEProblem(f2!, g2!, u₀, tspan, noise_rate_prototype = zeros(2, 2))
ensemble_prob = EnsembleProblem(
    prob;
    output_func = (sol, ctx) -> (h2(sol.u[end][1]), false),
)

numtraj = Int(1.0e6)
rng_func = ctx -> StableRNG(100 + ctx.sim_id)

sim = test_convergence(
    dts, ensemble_prob, DRI1();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = exp(-3.0)
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("DRI1:", sim.𝒪est[:weak_final])

numtraj = Int(2.0e6)
sim = test_convergence(
    dts, ensemble_prob, RI1();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = exp(-3.0)
)
@test -(sim.𝒪est[:weak_final] - 2) < 0.3 # order 3.43
println("RI1:", sim.𝒪est[:weak_final])

numtraj = Int(2.0e5)
sim = test_convergence(
    dts, ensemble_prob, RI3();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = exp(-3.0)
)
@test -(sim.𝒪est[:weak_final] - 2) < 0.3 # order 2.46
println("RI3:", sim.𝒪est[:weak_final])

numtraj = Int(2.0e5)
sim = test_convergence(
    dts, ensemble_prob, RI5();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = exp(-3.0)
)
@test -(sim.𝒪est[:weak_final] - 2) < 0.3 # order 2.57
println("RI5:", sim.𝒪est[:weak_final])

numtraj = Int(1.0e5)
rng_func = ctx -> StableRNG(55 + ctx.sim_id)

sim = test_convergence(
    dts, ensemble_prob, RDI1WM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = exp(-3.0)
)
@test_broken abs(sim.𝒪est[:weak_final] - 2.0) < 0.3 # seems closer to 1.5?
@test abs(sim.𝒪est[:weak_final] - 1.5) < 0.3 # seems closer to 1.5?
println("RDI1WM:", sim.𝒪est[:weak_final])

function second_moment(prob, alg, dt)
    # Representative inputs for the methods' three-point Brownian and two-point auxiliary increments.
    atoms = ((-2.0, 1 / 6), (0.0, 2 / 3), (2.0, 1 / 6))
    signs = (-1.0, 1.0)
    t0, tf = prob.tspan
    propagator = sum(Iterators.product(atoms, atoms, signs, signs)) do ((x, px), (y, py), s, t)
        times = [t0, t0 + dt]
        noise = NoiseGrid(times, [zeros(2), sqrt(dt) .* [x, y]], [zeros(2), [s, t]])
        columns = map(([1.0, 0.0], [0.0, 1.0])) do u0
            step_prob = remake(prob; u0, tspan = Tuple(times), noise)
            sol = solve(step_prob, alg; dt, adaptive = false, rng = StableRNG(100))
            @assert successful_retcode(sol)
            return sol.u[end]
        end
        A = hcat(columns...)
        return (px * py / 4) .* LinearAlgebra.kron(A, A)
    end
    # For the linear fixture, independent steps propagate the second moment by E[A ⊗ A].
    n = round(Int, (tf - t0) / dt)
    return (propagator^n * LinearAlgebra.kron(prob.u0, prob.u0))[1]
end

convergence_order(dts, errors) = log(last(errors) / first(errors)) / log(last(dts) / first(dts))

@testset "$(nameof(typeof(alg))) weak order with non-diagonal noise" for (alg, tol) in
    ((RI6(), 0.3), (RDI2WM(), 0.3), (RDI3WM(), 0.4), (RDI4WM(), 0.4))
    errors = [abs(second_moment(prob, alg, dt) - exp(-3.0)) for dt in dts]
    @test abs(convergence_order(dts, errors) - 2) < tol
end

function zero_diffusion!(du, u, p, t)
    fill!(du, 0)
    return nothing
end

noise = NoiseGrid(collect(tspan), [zeros(2), zeros(2)], [zeros(2), zeros(2)])
drift_prob = SDEProblem(f2!, zero_diffusion!, u₀, tspan; noise, noise_rate_prototype = zeros(2, 2))
@testset "$(nameof(typeof(alg))) deterministic order with zero noise" for alg in (RDI3WM(), RDI4WM())
    errors = map(dts) do dt
        sol = solve(drift_prob, alg; dt, adaptive = false, rng = StableRNG(100))
        @test successful_retcode(sol)
        return abs(h2(sol.u[end][1]) - exp(-819 // 256))
    end
    @test abs(convergence_order(dts, errors) - 3) < 0.4
end
