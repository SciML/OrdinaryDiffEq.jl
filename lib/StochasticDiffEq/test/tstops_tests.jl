using StochasticDiffEq, Test, Random
using DiffEqNoiseProcess: WienerProcess, RSWM, VirtualBrownianTree
using SDEProblemLibrary: prob_sde_linear
Random.seed!(100)
prob = prob_sde_linear

integrator = init(prob, EM(), dt = 1 // 2^(4), tstops = [0.33])

# SciMLBase v3: `tuples(integrator)` removed; iterate integrator directly.
for integ in integrator
    @show integ.u, integ.t
end

sol = solve(prob, EM(), dt = 1 // 2^(4), tstops = [0.33])

@test 0.33 ∈ sol.t

sol = solve(prob, EM(), tstops = [0.33, 0.8, 1.0])

@test sol.t == [0.0, 0.33, 0.8, 1.0]

sol = solve(prob, SRIW1(), tstops = [0.33])

@test 0.33 ∈ sol.t

# check reverse time and negative start times
for (i, tdir) in enumerate([-1.0; 1.0])
    @info i
    prob2 = remake(prob_sde_linear, tspan = (tdir * 1.0, 0.0))
    integrator = init(prob2, SRIW1())
    tstops = tdir .* [0, 0.33, 0.8, 1]
    for tstop in tstops
        add_tstop!(integrator, tstop)
    end
    solve!(integrator)
    for tstop in tstops
        @test tstop ∈ integrator.sol.t
    end
end

# SciML/OrdinaryDiffEq.jl#3175 / StochasticDiffEq.jl#413:
# late add_tstop! after init must shorten the first EM step to the tstop.
f3175(u, p, t) = 1.0
g3175(u, p, t) = 0.1
prob3175 = SDEProblem(f3175, g3175, [1.0], (0.0, 1.0))

i_em = init(prob3175, EM(); dt = 0.02)
add_tstop!(i_em, 0.01)
step!(i_em)
@test i_em.t == 0.01

i_lamba = init(prob3175, LambaEM(); dt = 0.02)
add_tstop!(i_lamba, 0.01)
step!(i_lamba)
@test i_lamba.t == 0.01

# Past-time add_tstop! is rejected for both fixed-step and adaptive EM.
i_past = init(prob3175, EM(); dt = 0.02)
step!(i_past)
@test_throws ErrorException add_tstop!(i_past, 0.01)

# The noise has to follow the solver onto the shortened step. Without bridging,
# W keeps stepping on the original dt grid and drifts away from sol.t for the
# rest of the integration.
for alg in (EM(), LambaEM())
    i = init(prob3175, alg; dt = 0.02, save_noise = true)
    add_tstop!(i, 0.01)
    solve!(i)
    @test i.W.t == i.sol.t
    @test i.W.curt == i.t
end

# ... and bridging is what it must do: committing the pending increment instead
# would make the noise take a step the solver never took.
for alg in (EM(), LambaEM())
    i = init(prob3175, alg; dt = 0.02)
    add_tstop!(i, 0.01)
    solve!(i)
    @test i.W.iter == i.iter
end

# For du = dW the Euler step is exact, so the endpoints must agree with the
# Brownian path the solution was built from.
fexact(u, p, t) = 0.0
gexact(u, p, t) = 1.0
probexact = SDEProblem(fexact, gexact, [0.0], (0.0, 1.0))

for alg in (EM(), LambaEM())
    i = init(probexact, alg; dt = 0.02, save_noise = true)
    add_tstop!(i, 0.01)
    solve!(i)
    @test i.sol.u[end][1] ≈ only(i.W.curW) atol = 1.0e-12
end

# Popping the last stop in `initialize` defers the choice of the first step size to the
# first step, and a stop added afterwards is reached.
drift_ts = Float64[]
probscalar = SDEProblem(
    (u, p, t) -> (push!(drift_ts, t); f3175(u, p, t)), g3175, 1.0, (0.0, 1.0)
)
pop_last_stop = DiscreteCallback(
    (u, t, integrator) -> false, integrator -> nothing;
    initialize = (c, u, t, integrator) -> SciMLBase.pop_tstop!(integrator),
)
i_pop = init(probscalar, SRIW1(); callback = pop_last_stop, seed = 123)
@test all(iszero, drift_ts)
@test iszero(i_pop.dt)
@test iszero(i_pop.W.dt)
SciMLBase.add_tstop!(i_pop, 0.1)
solve!(i_pop)
@test i_pop.sol.retcode == ReturnCode.Success
@test i_pop.sol.t[end] == 0.1

# The noise is prepared for the deferred first step also if its size is set explicitly.
@testset "deferred first step, dt: $name" for (name, set_dt!) in (
        "default" => identity,
        "auto_dt_reset!" => SciMLBase.auto_dt_reset!,
        "integrator.dt" => i -> (i.dt = 1.0e-3),
    )
    prob = SDEProblem((u, p, t) -> -u, (u, p, t) -> 0.1, 1.0, (0.0, 1.0))
    deferred = init(prob, SRIW1(); callback = pop_last_stop, rng = Xoshiro(42))
    SciMLBase.add_tstop!(deferred, 1.0)
    set_dt!(deferred)
    dt = iszero(deferred.dt) ? (;) : (; deferred.dt)
    fresh = init(prob, SRIW1(); rng = Xoshiro(42), dt...)
    step!(deferred)
    step!(fresh)
    @test isfinite(deferred.u)
    @test deferred.t ≈ fresh.t
    @test deferred.u ≈ fresh.u
end

# When `reinit!` chooses a first step size, or defers it since the stop queue is empty, the
# noise is prepared for that step as in a fresh `init`: the first step matches a fresh
# integrator with the same random number generator and step size.
f_sde(u, p, t) = -10u
g_sde(u, p, t) = 0.1u^2
@testset "noise after reinit!, empty queue = $empty_queue, tdir = $tdir" for tdir in (1, -1),
        empty_queue in (false, true)

    t0 = tdir == 1 ? 0.0 : 1.0
    tf = t0 + tdir * 0.5
    armed = Ref(false)
    clear_queue = DiscreteCallback(
        (u, t, integrator) -> false, integrator -> nothing;
        initialize = (c, u, t, integrator) -> if armed[]
            while SciMLBase.has_tstop(integrator)
                SciMLBase.pop_tstop!(integrator)
            end
        end,
    )
    # The first solve takes a much smaller step than the solve after `reinit!`.
    prob_short = SDEProblem(f_sde, g_sde, 1.0, (t0, t0 + tdir * 1.0e-5))
    integrator = init(prob_short, SRIW1(); callback = clear_queue, seed = 123, dtmax = 1.0)
    solve!(integrator)
    armed[] = empty_queue
    reinit!(integrator; tf, rng = Xoshiro(7))
    empty_queue && SciMLBase.add_tstop!(integrator, tf)
    naccept = integrator.stats.naccept
    step!(integrator)
    @test integrator.sol.retcode == ReturnCode.Success
    @test integrator.stats.naccept == naccept + 1
    dt = integrator.t - t0
    @test abs(dt) > 1.0e-4

    prob_long = SDEProblem(f_sde, g_sde, 1.0, (t0, tf))
    fresh = init(prob_long, SRIW1(); dt, rng = Xoshiro(7), dtmax = 1.0)
    step!(fresh)
    @test fresh.t ≈ integrator.t rtol = 1.0e-14
    @test fresh.u ≈ integrator.u rtol = 1.0e-12
end

# `reinit!` of a `VirtualBrownianTree`, which prepares the next increments by default
@testset "reinit! with VirtualBrownianTree" begin
    W = VirtualBrownianTree(0.0, 0.0; tree_depth = 3, search_depth = 10, rng = Xoshiro(42))
    prob = SDEProblem(f_sde, g_sde, 1.0, (0.0, 1.0); noise = W)
    integrator = init(prob, LambaEM())
    foreach(_ -> step!(integrator), 1:3)
    t, u = copy(integrator.sol.t), copy(integrator.sol.u)
    reinit!(integrator)
    foreach(_ -> step!(integrator), 1:3)
    @test integrator.sol.t ≈ t
    @test integrator.sol.u ≈ u
end

# RSwM1 hands a stack chunk back through W.dt, so the tstop shortening has to
# bridge that chunk rather than relabel it.
for adaptivealg in (:RSwM1, :RSwM2, :RSwM3)
    W1 = WienerProcess(0.0, 0.0; rswm = RSWM(; adaptivealg))
    prob1 = SDEProblem(fexact, gexact, 0.0, (0.0, 1.0), noise = W1)
    i = init(prob1, LambaEM(); dt = 0.02, tstops = [0.331], save_noise = true)
    add_tstop!(i, 0.01)
    solve!(i)
    @test 0.01 ∈ i.sol.t
    @test 0.331 ∈ i.sol.t
    @test i.sol.u[end] ≈ i.W.curW atol = 1.0e-12
end
