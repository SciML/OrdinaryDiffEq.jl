"""
 Tests for  https://link.springer.com/article/10.1007/s10543-007-0130-3 with test problems as in the paper.
 RS1, RS2
 and for https://www.sciencedirect.com/science/article/pii/S0377042706003906
 NON, COM, NON2
"""

using StochasticDiffEqWeak
using Test
using StableRNGs: StableRNG
using DiffEqDevTools
using DiffEqNoiseProcess: NoiseGrid
using SciMLBase: successful_retcode
using LinearAlgebra: kron

const NORMAL_NODES = sqrt.((5 - sqrt(10), 5 + sqrt(10)))
const NORMAL_WEIGHTS = ((7 + 2sqrt(10)) / 60, (7 - 2sqrt(10)) / 60)

function linear_weak_order(prob, alg, expected, dts, power)
    scalar = prob.u0 isa Number
    initial = scalar ? [prob.u0] : prob.u0
    w0 = zero(prob.u0)
    channels = length(prob.u0)
    a, b = NORMAL_NODES
    wa, wb = NORMAL_WEIGHTS
    # COM's linear step is degree four in Gaussian noise, so five-point quadrature
    # integrates its first two moments exactly. The other methods use discrete noise.
    atoms = alg isa COM ?
        ((-b, wb), (-a, wa), (0.0, 8 / 15), (a, wa), (b, wb)) :
        ((-2.0, 1 / 6), (0.0, 2 / 3), (2.0, 1 / 6))
    increments = Iterators.product(ntuple(_ -> atoms, channels)...)
    signs = alg isa COM ? (0.0,) : (-1.0, 1.0)
    auxiliary = Iterators.product(ntuple(_ -> signs, channels)...)
    t0, tf = prob.tspan
    errors = map(dts) do dt
        times = [t0, t0 + dt]
        propagator = sum(Iterators.product(increments, auxiliary)) do (xs, zs)
            dw = scalar ? first(xs)[1] : collect(first.(xs))
            dz = scalar ? first(zs) : collect(zs)
            W = [w0, sqrt(dt) * dw]
            noise = alg isa COM ? NoiseGrid(times, W) : NoiseGrid(times, W, [w0, dz])
            columns = map(1:channels) do j
                u0 = scalar ? 1.0 : [Float64(i == j) for i in 1:channels]
                step_prob = remake(prob; u0, noise, tspan = Tuple(times))
                sol = solve(step_prob, alg; dt, adaptive = false, rng = StableRNG(100))
                @assert successful_retcode(sol)
                return sol.u[end]
            end
            A = hcat(columns...)
            return (prod(last.(xs)) / length(auxiliary)) .* (power == 1 ? A : kron(A, A))
        end
        # For this linear fixture, independent steps propagate moments by E[A] or E[A ⊗ A].
        n = round(Int, (tf - t0) / dt)
        state = power == 1 ? initial : kron(initial, initial)
        return abs((propagator^n * state)[1] - expected)
    end
    return log(last(errors) / first(errors)) / log(last(dts) / first(dts))
end


"""
 Test Scalar SDEs (oop)
"""

@info "Scalar oop noise"

numtraj = Int(8.0e6) # in the paper they use 1e9
u₀ = 0.1
p = [1.5, 0.1]
f(u, p, t) = p[1] * u
g(u, p, t) = p[2] * u
dts = 1 .// 2 .^ (5:-1:0)
refined_dts = 1 .// 2 .^ (8:-1:5)
tspan = (0.0, 1.0)

h1(z) = z

rng_func = ctx -> StableRNG(250 + ctx.sim_id)

prob = SDEProblem(f, g, u₀, tspan, p)
ensemble_prob = EnsembleProblem(
    prob;
    output_func = (sol, ctx) -> (h1(sol.u[end]), false),
)

sim = test_convergence(
    dts, ensemble_prob, RS1();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2))
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.35
println("RS1:", sim.𝒪est[:weak_final])

sim = test_convergence(
    dts, ensemble_prob, RS2();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2))
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.39 #order is 2.36
println("RS2:", sim.𝒪est[:weak_final])

sim = test_convergence(
    dts, ensemble_prob, NON();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2))
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.5
println("NON:", sim.𝒪est[:weak_final])

order = linear_weak_order(prob, NON2(), u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2)), refined_dts, 1)
@test abs(order - 2) < 0.3
println("NON2:", order)

order = linear_weak_order(prob, COM(), u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2)), refined_dts, 1)
@test abs(order - 2) < 0.35
println("COM:", order)

"""
 Test Scalar SDEs (iip)
"""

@info "Scalar iip noise"

f!(du, u, p, t) = du[1] = p[1] * u[1]
g!(du, u, p, t) = du[1] = p[2] * u[1]

numtraj = Int(5.0e6)
rng_func = ctx -> StableRNG(100 + ctx.sim_id)
dts = 1 .// 2 .^ (5:-1:0)

prob = SDEProblem(f!, g!, [u₀], tspan, p)
ensemble_prob = EnsembleProblem(
    prob;
    output_func = (sol, ctx) -> (h1(sol.u[end][1]), false),
)

sim = test_convergence(
    dts, ensemble_prob, RS1();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2))
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.4
println("RS1:", sim.𝒪est[:weak_final])

order = linear_weak_order(prob, RS2(), u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2)), refined_dts, 1)
@test abs(order - 2) < 0.45
println("RS2:", order)

order = linear_weak_order(prob, NON(), u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2)), refined_dts, 1)
@test abs(order - 2) < 0.3
println("NON:", order)

order = linear_weak_order(prob, NON2(), u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2)), refined_dts, 1)
@test abs(order - 2) < 0.3
println("NON2:", order)

order = linear_weak_order(prob, COM(), u₀ * exp(1.0 * (p[1] + 0.5 * p[2]^2)), refined_dts, 1)
@test abs(order - 2) < 0.35
println("COM:", order)

"""
 Test Diagonal noise SDEs (iip)
"""

@info "Diagonal noise"

u₀ = [0.1, 0.1]
function f3!(du, u, p, t)
    du[1] = 299 // 200 * u[1]
    du[2] = 299 // 200 * u[2]
    return
end
function g3!(du, u, p, t)
    du[1] = 1 // 10 * u[1]
    du[2] = 1 // 10 * u[2]
    return
end
dts = 1 .// 2 .^ (4:-1:0)
tspan = (0.0, 1.0)

h3(z) = z^2 # == 1//10**exp(3//2*t) if h3(z) = z and  == 1//100**exp(301//100*t) if h3(z) = z^2 )

prob = SDEProblem(f3!, g3!, u₀, tspan)
ensemble_prob = EnsembleProblem(
    prob;
    output_func = (sol, ctx) -> (h3(sol.u[end][1]), false),
)

order = linear_weak_order(prob, RS1(), 1 // 100 * exp(301 // 100), dts, 2)
@test abs(order - 2) < 0.4
println("RS1:", order)

numtraj = Int(1.0e5)
rng_func = ctx -> StableRNG(100 + ctx.sim_id)

sim = test_convergence(
    dts, ensemble_prob, RS2();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 1 // 100 * exp(301 // 100)
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("RS2:", sim.𝒪est[:weak_final])

order = linear_weak_order(prob, NON(), 1 // 100 * exp(301 // 100), refined_dts, 2)
@test abs(order - 2) < 0.35
println("NON:", order)

order = linear_weak_order(prob, NON2(), 1 // 100 * exp(301 // 100), refined_dts, 2)
@test abs(order - 2) < 0.35
println("NON2:", order)

numtraj = Int(1.0e6)

sim = test_convergence(
    dts, ensemble_prob, COM();
    save_everystep = false, trajectories = numtraj, save_start = false, adaptive = false,
    rng_func,
    weak_timeseries_errors = false, weak_dense_errors = false,
    expected_value = 1 // 100 * exp(301 // 100)
)
@test abs(sim.𝒪est[:weak_final] - 2) < 0.3
println("COM:", sim.𝒪est[:weak_final])
