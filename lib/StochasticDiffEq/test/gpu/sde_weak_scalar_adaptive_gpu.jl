using DiffEqGPU, StochasticDiffEq, Test, DiffEqNoiseProcess
using CUDA
using StableRNGs

function f!(du, u, p, t)
    @inbounds begin
        du[1] = p[1] * u[1]
        du[2] = -p[1] * u[2]
    end
    return nothing
end

function scalar_noise!(du, u, p, t)
    @inbounds begin
        du[1] = p[2]
        du[2] = -p[2]
    end
    return nothing
end

function prob_func(prob, ctx)
    i = ctx.sim_id; repeat = ctx.repeat
    W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(seeds[i]), reseed = false)
    return remake(prob, noise = W)
end

# fix seeds
numtraj = 100
seeds = UInt(100):UInt(99 + numtraj)
W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(first(seeds)), reseed = false)

CUDA.allowscalar(false)
u0 = [-0.1f0, 0.0f0]
tspan = (0.0f0, 100.0f0)
p = [1.9f0, 0.1f0]

prob = SDEProblem(f!, scalar_noise!, u0, tspan, p, noise = W)
ensembleprob = EnsembleProblem(prob; prob_func)

@info "scalar SDE"

#Performance check with nvvp
# CUDAnative.CUDAdrv.@profile
# check either on CPU with EnsembleCPUArray() or on GPU with EnsembleGPUArray()
#@test_nowarn sol = @time solve(ensembleprob,DRI1(),EnsembleCPUArray(),trajectories=numtraj)
sol = @time solve(ensembleprob, DRI1NM(), EnsembleGPUArray(CUDA.CUDABackend()), trajectories = numtraj)
