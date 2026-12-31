using JumpProcesses, StochasticDiffEq, Test, StableRNGs
using SciMLBase: RODEAliasSpecifier

# Requires threads to be effective
# https://github.com/SciML/DifferentialEquations.jl/issues/854
using Base.Threads
@test Threads.nthreads() > 1

function testdrift!(du, u, p, t)
    du[1] = u[1]
    return
end

function testdiffusion!(du, u, p, t)
    du[1] = u[1]
    return
end

function testrate(u, p, t)
    return 0.32
end

function testaffect!(integrator)
    integrator.u[1] += integrator.u[1] * 0.5
    return
end

testjump = ConstantRateJump(testrate, testaffect!)

test_sdeprob = SDEProblem(
    testdrift!,
    testdiffusion!,
    [1.0],
    (0.0, 1.0)
)

test_jumpprob = JumpProblem(
    test_sdeprob,
    Direct(),
    testjump;
    rng = StableRNG(100)
)

test_ensemprob = EnsembleProblem(
    test_jumpprob;
    prob_func = (prob, ctx) -> remake(
        prob;
        prob = remake(test_sdeprob; noise = WienerProcess!(0.0, zeros(1); rng = ctx.rng, reseed = false))
    ),
    safetycopy = false
)

test_ensemsim = solve(
    test_ensemprob,
    EM(),
    dt = 0.01,
    EnsembleThreads();
    trajectories = 1_000_000,
    alias = RODEAliasSpecifier(alias_jumps = false),
    rng = StableRNG(100), rng_func = ctx -> StableRNG(ctx.sim_seed)
)
