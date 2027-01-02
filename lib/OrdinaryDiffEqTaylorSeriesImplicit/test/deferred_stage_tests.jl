@testset "Automatic derivative factors are per-integrator and created on demand" begin
    ODTI = OrdinaryDiffEqTaylorSeriesImplicit
    decay!(du, u, p, t) = (@. du = -p[1] * u; nothing)
    for n in (3, ODTI.DIRECT_LU_MAX + 1)
        prob = ODEProblem(decay!, ones(n), (0.0, 0.1), [1.0])
        alg = TaylorRadauLA5(stages = :auto)
        reduced = init(prob, TaylorRadauLA5(stages = :reduced); dt = 0.01)
        @test ODTI.newton_state(reduced.cache).stage_factors === nothing
        it = init(prob, alg; dt = 0.01, dtmax = 0.01)
        c = ODTI.newton_state(it.cache)
        slot = c.stage_factors
        @test slot isa ODTI.DeferredStageFactors
        @test slot.value === nothing && ODTI.nfactorizations(slot) == 0
        @test !c.stage_initialized && isempty(c.V) && isempty(c.Fst) && isempty(c.Jst) && isempty(c.Jprev)
        @test SciMLBase.successful_retcode(solve!(it))
        @test slot.value === nothing && !c.stage_initialized && isempty(c.V)
        @test it.u ≈ fill(exp(-0.1), n)

        # Start a derivative step with the current state and parameters.
        # The eager path is an independent reference for both linear backends.
        for rate in (1.0, 2.0)
            it.p[1] = rate
            SciMLBase.reinit!(it)
            @test c.stage_factors === slot && !c.lu_stages_valid && !c.use_stages
            previous = slot.value
            if previous !== nothing && !c.direct_lu
                @test all(F -> F.lower == -1, previous.bandr)
                @test all(F -> F.lower == -1, previous.bandc)
            end
            c.use_stages = true
            ref = init(remake(prob; p = [rate]), TaylorRadauLA5(stages = :derivative); dt = 0.01, dtmax = 0.01)
            @test ODTI.newton_state(ref.cache).stage_factors isa ODTI.StageFactors
            nw, ns = it.stats.nw, it.stats.nsolve
            for i in (it, ref)
                @test ODTI.implicit_taylor_step!(i, i.cache, 0.0, 0.01, i.uprev, i.u)
            end
            @test it.u == ref.u
            @test it.stats.nw - nw == ref.stats.nw
            @test it.stats.nsolve - ns == ref.stats.nsolve
            @test c.stage_initialized && size(c.V) == (n, 3) && size(c.Jprev) == (n, n, 1)
            @test slot.value isa ODTI.StageFactors && ODTI.nfactorizations(slot) == 2
            @test slot.value.direct == (n <= ODTI.DIRECT_LU_MAX)
            @test isempty(slot.value.pivr) == !c.direct_lu
            @test isempty(slot.value.pivc) == !c.direct_lu
            @test previous === nothing || previous === slot.value
        end
        other = init(prob, alg; dt = 0.01)
        @test ODTI.newton_state(other.cache).stage_factors.value === nothing
        @test !ODTI.newton_state(other.cache).stage_initialized
        # Parameter changes while staying in reduced mode keep stage workspace deferred.
        other.p[1] = 3.0
        SciMLBase.reinit!(other)
        @test SciMLBase.successful_retcode(solve!(other))
        @test !ODTI.newton_state(other.cache).stage_initialized
        @test ODTI.newton_state(other.cache).stage_factors.value === nothing
    end
end
