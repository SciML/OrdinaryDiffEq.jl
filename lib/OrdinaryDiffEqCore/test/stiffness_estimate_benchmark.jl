# Run with the repository root as the active project.
using OrdinaryDiffEq: AutoTsit5, ODEProblem, Rosenbrock23, Tsit5, init, step!
using LinearAlgebra: BLAS
using Statistics: median

BLAS.set_num_threads(1)

function decay!(du, u, p, t)
    @. du = -u
    return nothing
end

function advance!(integrator, steps)
    for _ in 1:steps
        step!(integrator)
    end
    return nothing
end

function measure_steps(alg, n)
    prob = ODEProblem(decay!, ones(n), (0.0, 1.0))
    samples = map(1:9) do _
        integrator = init(prob, alg; dt = 1.0e-4, adaptive = false, save_everystep = false, dense = false)
        advance!(integrator, 20)
        return @timed advance!(integrator, 200)
    end
    return median(sample.time for sample in samples) / 200, median(sample.bytes for sample in samples)
end

for n in (1000, 10000), alg in (Tsit5(), AutoTsit5(Rosenbrock23()))
    seconds_per_step, bytes_per_200_steps = measure_steps(alg, n)
    @show n nameof(typeof(alg)) seconds_per_step bytes_per_200_steps
end
