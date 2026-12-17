using StochasticDiffEq, Test, Random
using DiffEqNoiseProcess: NoiseApproximation, NoiseGrid, WienerProcess, RSWM
using SDEProblemLibrary: prob_sde_linear
using SciMLBase: first_tstop, pop_tstop!, set_proposed_dt!
Random.seed!(100)
prob = prob_sde_linear

integrator = init(prob, EM(), dt = 1 // 2^(4), tstops = [0.33])

# SciMLBase v3: `tuples(integrator)` removed; iterate integrator directly.
for integ in integrator
    @show integ.u, integ.t
end

@testset "Fixed-step NoiseGrid reinit prepares shortened increment" begin
    for advance in (step!, solve!)
        W = NoiseGrid([0.0, 0.01, 0.02, 0.1], [0.0, 0.2, 0.15, 0.3])
        level = Ref(0.0092)
        cb = ContinuousCallback((u, t, integrator) -> t - level[], terminate!)
        prob = SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.0, 0.1); noise = W)
        integrator = init(prob, EM(); dt = 0.01, tstops = [0.003], callback = cb)
        solve!(integrator)

        level[] = 2.0
        reinit!(integrator; tf = 0.003)
        @test integrator.dt == integrator.W.dt == 0.003
        @test integrator.W.dW == 0.06

        advance(integrator)
        @test integrator.t == 0.003
        @test integrator.u ≈ 0.06
    end
end

@testset "Fixed-step NoiseGrid reinit after callback initialization" begin
    W = NoiseGrid([0.0, 0.01, 0.02, 0.1], [0.0, 0.2, 0.15, 0.3])
    prob = SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.0, 0.02); noise = W)

    @testset "Remove the first tstop" begin
        cb = DiscreteCallback(
            (u, t, integrator) -> false, identity;
            initialize = (_, u, t, integrator) -> begin
                first_tstop(integrator) == 0.003 && pop_tstop!(integrator)
                return nothing
            end
        )
        for (advance!, expected_t, expected_u) in ((step!, 0.01, 0.2), (solve!, 0.02, 0.15))
            integrator = init(prob, EM(); dt = 0.01, callback = cb)
            reinit!(integrator; tstops = [0.003])
            @test integrator.W.dt == 0.01

            advance!(integrator)
            @test integrator.t == expected_t
            @test integrator.u ≈ expected_u
            if advance! === step!
                @test integrator.W.dt == 0.01
            else
                @test integrator.W.curt == expected_t
            end
        end
    end

    @testset "Restore the proposed step" begin
        cb = DiscreteCallback(
            (u, t, integrator) -> false, identity;
            initialize = (_, u, t, integrator) -> set_proposed_dt!(integrator, 0.01)
        )
        integrator = init(prob, EM(); dt = 0.01, callback = cb)
        set_proposed_dt!(integrator, 0.003)
        reinit!(integrator)
        @test integrator.W.dt == 0.01

        step!(integrator)
        @test integrator.t == 0.01
        @test integrator.W.dt == 0.01
        @test integrator.u ≈ 0.2
    end
end

@testset "Fixed-step NoiseGrid reinit with a larger proposal" begin
    W = NoiseGrid([0.0, 0.01, 0.02, 0.1], [0.0, 0.2, 0.15, 0.3])
    prob = SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.0, 0.02); noise = W)
    for advance! in (step!, solve!)
        i = init(prob, EM(); dt = 0.01)
        set_proposed_dt!(i, 0.003)
        reinit!(i)
        set_proposed_dt!(i, 0.01)
        advance!(i)
        if advance! === step!
            @test i.t == 0.01
            @test i.u ≈ 0.2
            @test i.W.dt == 0.01
        else
            @test i.sol.retcode == ReturnCode.Success
            @test i.t == 0.02
            @test i.u ≈ 0.15
            @test i.W.curt == 0.02
        end
    end
end

@testset "Fixed-step NoiseGrid reinit terminated by initializer" begin
    stop = Ref(false)
    cb = DiscreteCallback(
        (u, t, i) -> false, identity;
        initialize = (_, u, t, i) -> begin
            stop[] && terminate!(i)
            nothing
        end
    )
    W = NoiseGrid([0.0, 0.003], [0.0, 0.06])
    prob = SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.0, 0.003); noise = W)
    i = init(prob, EM(); dt = 0.01, callback = cb)
    stop[] = true
    @test reinit!(i) === nothing
    solve!(i)
    @test i.sol.retcode == ReturnCode.Terminated
    @test i.t == i.u == i.W.curt == 0.0
end

@testset "Fixed-step NoiseGrid reinit from an interior knot" begin
    for grow in (false, true)
        W = NoiseGrid([0.0, 0.01, 0.02, 0.03], [0.0, 0.2, 0.15, 0.3])
        prob = SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.01, 0.02); noise = W)
        i = init(prob, EM(); dt = 0.01)
        solve!(i)
        grow && set_proposed_dt!(i, 0.003)
        reinit!(i)
        @test i.W.curt == 0.01
        grow && set_proposed_dt!(i, 0.01)
        solve!(i)
        @test i.sol.retcode == ReturnCode.Success
        @test i.t == i.W.curt == 0.02
        @test isapprox(i.u, -0.05; atol = 1.0e-14)
    end
end

@testset "Fixed-step NoiseApproximation reinit keeps the source initialization" begin
    for (proposal, expected_t) in ((nothing, 0.01), (0.003, 0.003), (0.01, 0.01))
        cb = DiscreteCallback(
            (u, t, i) -> false, identity;
            initialize = (_, u, t, i) -> (i.p[] += 1; nothing)
        )
        src = init(
            SDEProblem(
                (u, p, t) -> Float64(p[]), (u, p, t) -> 0.0, 0.0, (0.0, 0.1), Ref(0)
            ),
            EM(); dt = 0.01, callback = cb
        )
        W = NoiseApproximation(src)
        prob = SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.0, 0.02); noise = W)
        i = init(prob, EM(); dt = 0.01)
        @test i.W.source1.p[] == 1
        isnothing(proposal) || set_proposed_dt!(i, 0.003)
        reinit!(i)
        @test i.W.source1.p[] == 2
        isnothing(proposal) || set_proposed_dt!(i, proposal)
        step!(i)
        @test i.W.source1.p[] == 2
        @test i.t == expected_t
        @test isapprox(i.u, 2 * expected_t; atol = 1.0e-14)
    end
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

@testset "Fixed-step reinit after callback termination" begin
    f(u, p, t) = [0.0, 1.0]
    g(u, p, t) = [0.1, 0.0]
    prob = SDEProblem(f, g, [1.0, 0.0], (0.0, 1.0))
    level = Ref(0.0)
    cb = ContinuousCallback((u, t, integrator) -> u[2] - level[], terminate!)
    for alg in (EM(), RKMilCommute())
        integrator = init(prob, alg; dt = 0.01, adaptive = false, callback = cb, seed = 1)

        for stop in (0.4908, 0.0092, 0.0632)
            level[] = stop
            reinit!(integrator)
            @test integrator.dt == 0.01
            @test integrator.W.dt == 0.01
            @test integrator.sqdt ≈ sqrt(abs(integrator.dt))

            solve!(integrator)
            @test integrator.sol.retcode == ReturnCode.Terminated
            @test integrator.W.curt == integrator.t
            @test all(isfinite, integrator.u)
        end
    end
end

@testset "Fixed-step noise reinit direction and tstops" begin
    f(u, p, t) = [0.0, 1.0]
    g(u, p, t) = [0.1, 0.0]
    for alg in (EM(), RKMilCommute()), tspan in ((0.0, 1.0), (1.0, 0.0)),
            shorten in (false, true)
        tdir = sign(tspan[2] - tspan[1])
        tstops = shorten ? [tspan[1] + tdir * 0.003] : Float64[]
        expected_dt = shorten ? only(tstops) - tspan[1] : tdir * 0.01
        prob = SDEProblem(f, g, [1.0, tspan[1]], tspan)
        integrator = init(prob, alg; dt = 0.01, adaptive = false, tstops, seed = 1)
        reinit!(integrator)
        @test integrator.dt == expected_dt
        @test integrator.dtpropose == tdir * 0.01
        @test integrator.W.dt == expected_dt
        @test integrator.sqdt ≈ tdir * sqrt(abs(integrator.dt))

        solve!(integrator)
        @test integrator.sol.retcode == ReturnCode.Success
        @test integrator.W.curt == integrator.t == tspan[2]
        @test all(isfinite, integrator.u)
    end
end

@testset "Fixed-step Wiener reinit preserves increment variance" begin
    n = 10_000
    for tdir in (-1.0, 1.0)
        h = 0.003
        prob = SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 1.0, 0.0, (0.0, tdir * 0.1))
        before = 0.0
        after = 0.0
        for seed in 1:n
            integrator = init(prob, EM(); dt = 0.01, tstops = [tdir * h], seed)
            before += abs2(integrator.W.dW)
            reinit!(integrator)
            step!(integrator)
            after += abs2(integrator.u)
        end
        # For a Wiener increment, E[dW²] = h and Var(dW²) = 2h².
        bound = 6h * sqrt(2 / n)
        @test abs(before / n - h) < bound
        @test abs(after / n - h) < bound
    end
end
