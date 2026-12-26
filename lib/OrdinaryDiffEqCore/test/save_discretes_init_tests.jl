using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, OrdinaryDiffEqTsit5, SciMLBase, Test
using Random: Xoshiro
using SymbolicIndexingInterface
using SymbolicIndexingInterface:
    ParameterTimeseriesCollection, ParameterTimeseriesIndex, SymbolCache

const DiffEqArray = OrdinaryDiffEqCore.DiffEqArray

# Minimal index provider with one discrete-parameter partition so initialization
# can save through `saved_clock_partitions` without ModelingToolkit.
struct SaveDiscretesSys{F, C}
    sc::SymbolCache
    clock::F
    collection::C
end
SaveDiscretesSys(sc, clock) = SaveDiscretesSys(sc, clock, tuple)
SymbolicIndexingInterface.symbolic_container(s::SaveDiscretesSys) = s.sc

function SciMLBase.create_parameter_timeseries_collection(sys::SaveDiscretesSys, ps, tspan)
    times = sys.clock === nothing ? Float64[] : sys.clock(ps, tspan)
    times === nothing && return nothing
    dea = DiffEqArray(Vector{Float64}[], times)
    return ParameterTimeseriesCollection(sys.collection(dea), deepcopy(ps))
end
function SciMLBase.get_saveable_values(::SaveDiscretesSys, p::Vector{Float64}, tsidx)
    return copy(p)
end

function save_discretes_test_prob(;
        clock = nothing, tspan = (0.0, 0.2), initialization_data = nothing,
        collection = tuple, partition = 1
    )
    sc = SymbolCache(
        [:x], Dict(:h => 1), :t;
        timeseries_parameters = Dict(:h => ParameterTimeseriesIndex(partition, 1))
    )
    sys = SaveDiscretesSys(sc, clock, collection)
    f!(du, u, p, t) = (du[1] = -u[1] + p[1]; nothing)
    return ODEProblem(ODEFunction(f!; sys, initialization_data), [1.0], tspan, [0.0])
end

@testset "save_discretes=false skips initialization discrete save" begin
    prob = save_discretes_test_prob()
    # Never-firing callback: only the initialize_callbacks! discrete save can populate storage.
    cb = DiscreteCallback(
        (u, t, integ) -> false,
        integ -> nothing;
        save_positions = (false, true),
        saved_clock_partitions = (1,),
    )

    sol_true = solve(deepcopy(prob), Tsit5(); callback = cb, save_discretes = true)
    @test sol_true.discretes.collection[1].t == [0.0]
    @test sol_true.discretes.collection[1].u == [[0.0]]

    sol_false = solve(deepcopy(prob), Tsit5(); callback = cb, save_discretes = false)
    @test isempty(sol_false.discretes.collection[1].t)
    @test isempty(sol_false.discretes.collection[1].u)
end

@testset "save_discretes=false skips finalize discrete save" begin
    prob = save_discretes_test_prob()
    # Non-default finalize + save_positions[2]: only finalize_endpoint! can populate storage
    # when initialize_save_discretes is false and the condition never fires.
    # save_everystep=false forces the endpoint save path that calls finalize_endpoint!.
    cb = DiscreteCallback(
        (u, t, integ) -> false,
        integ -> nothing;
        finalize = (c, u, t, integ) -> nothing,
        save_positions = (false, true),
        initialize_save_discretes = false,
        saved_clock_partitions = (1,),
    )
    kw = (; callback = cb, save_everystep = false, save_start = true, save_end = true)

    sol_true = solve(deepcopy(prob), Tsit5(); kw...)
    @test !isempty(sol_true.discretes.collection[1].t)
    @test sol_true.discretes.collection[1].t[end] == 0.2

    sol_false = solve(deepcopy(prob), Tsit5(); kw..., save_discretes = false)
    @test isempty(sol_false.discretes.collection[1].t)
    @test isempty(sol_false.discretes.collection[1].u)
end

@testset "reinit! and discrete parameter history" begin
    initializations = Ref(0)
    cb = DiscreteCallback(
        (u, t, integ) -> false,
        integ -> nothing;
        initialize = (c, u, t, integ) -> begin
            initializations[] += 1
            SciMLBase.derivative_discontinuity!(integ, false)
        end,
        finalize = (c, u, t, integ) -> (integ.p[1] = 4.0; nothing),
        save_positions = (false, true),
        saved_clock_partitions = (1,),
    )
    kw = (; callback = cb, save_everystep = false, save_end = true)
    for reinit_callbacks in (true, false)
        integ = init(save_discretes_test_prob(), Tsit5(); kw...)
        sol = solve!(integ)
        @test sol[:h] == [0.0, 4.0]

        integ.p[1] = 2.0
        n = initializations[]
        reinit!(integ; t0 = 0.1, tf = 0.5, saveat = [0.2], erase_sol = true, reinit_callbacks)
        @test initializations[] == n + reinit_callbacks
        @test integ.sol[:h] == [2.0]
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t == [0.1, 0.2, 0.5]
        @test current_time(get_parameter_timeseries_collection(sol)[1]) == [0.1, 0.5]
        @test sol[:h] == [2.0, 4.0]

        reinit!(integ; t0 = 0.5, tf = 1.0, erase_sol = false, reinit_callbacks)
        sol = solve!(integ)
        @test current_time(get_parameter_timeseries_collection(sol)[1]) == [0.1, 0.5, 1.0]
        @test sol[:h] == [2.0, 4.0, 4.0]

        reinit!(integ; initialize_save = false, reinit_callbacks)
        @test isempty(current_time(get_parameter_timeseries_collection(integ.sol)[1]))
    end

    integ = init(save_discretes_test_prob(), Tsit5(); kw..., save_discretes = false)
    solve!(integ)
    reinit!(integ; reinit_callbacks = false)
    sol = solve!(integ)
    @test isempty(current_time(get_parameter_timeseries_collection(sol)[1]))

    sc = SymbolCache(
        [:x, :y], Dict(:h => 1, :k => 2), :t;
        timeseries_parameters = Dict(
            :h => ParameterTimeseriesIndex(1, 1), :k => ParameterTimeseriesIndex(1, 2)
        )
    )
    f = ODEFunction((du, u, p, t) -> (du .= p; nothing); sys = SaveDiscretesSys(sc, nothing))
    prob = ODEProblem(f, [1.0, 1.0], (0.0, 0.2), [0.0, 1.0])
    integ = init(prob, Tsit5(); kw..., save_idxs = [:x, :h])
    solve!(integ)
    integ.p[1] = 2.0
    reinit!(integ)
    sol = solve!(integ)
    @test sol[:h] == [2.0, 4.0]
    @test !is_timeseries_parameter(sol, :k)
end

@testset "reinit! clears a previously failed singular step" begin
    integrator = init(save_discretes_test_prob(), Tsit5())
    OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
    @test integrator.singular_stepfail
    reinit!(integrator)
    @test !integrator.singular_stepfail
    @test SciMLBase.successful_retcode(solve!(integrator))
end

@testset "Clock partition aliases survive a restart" for (collection, partition) in (
        (x -> (; clock = x), 1), (x -> (; clock = x), :clock),
        (x -> [x], CartesianIndex(1)),
    )
    prob = save_discretes_test_prob(; collection, partition)
    cb = DiscreteCallback(
        (u, t, i) -> t == 0.1, i -> (i.p[1] += 1; nothing);
        saved_clock_partitions = (partition,)
    )
    prob.p[1] = 2.0
    integ = init(prob, Tsit5(); callback = cb, tstops = [0.1])
    for value in (2.0, 4.0)
        if value == 4.0
            integ.p[1] = value
            reinit!(integ; tstops = [0.1])
        end
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        clock = get_parameter_timeseries_collection(sol)[partition]
        @test current_time(clock) == [0.0, 0.1]
        @test state_values(clock) == [[value], [value + 1]]
    end
end

@testset "reinit! with fixed clocks" begin
    @testset "An unscheduled rounded first tick" for (times, tspan) in (
            (0.8:0.1:0.8, (0.7 + 0.1, 1.0)), (0.8:-0.1:0.8, (nextfloat(0.8), 0.5)),
        )
        prob = save_discretes_test_prob(; clock = (p, span) -> times, tspan)
        cb = DiscreteCallback(
            (u, t, i) -> false, identity; saved_clock_partitions = (1,)
        )
        prob.p[1] = 2.0
        sol = solve(prob, Tsit5(); callback = cb)
        @test SciMLBase.successful_retcode(sol)
        @test sol[:h] == [2.0]
        integ = init(prob, Tsit5(); callback = cb, initialize_save = false)
        @test isempty(integ.sol[:h])
        integ.p[1] = 4.0
        reinit!(integ; reinit_callbacks = false)
        @test solve!(integ)[:h] == [4.0]
    end

    @testset "An explicit save must agree with the active schedule" begin
        prob = save_discretes_test_prob(; clock = (p, span) -> 0.1:0.1:0.2)
        cb = DiscreteCallback(
            (u, t, i) -> t == 0.05, i -> (i.p[1] = 4.0; nothing);
            initialize_save_discretes = false, saved_clock_partitions = (1,)
        )
        mismatch = "Tried to save periodic discrete value"
        @test_throws mismatch solve(
            prob, Tsit5(); callback = cb, adaptive = false, dt = 0.05, tstops = [0.05]
        )

        vector = VectorContinuousCallback(
            (out, u, t, i) -> (out[1] = t - 0.05; nothing), (i, idx) -> nothing, 1;
            initialize_save_discretes = false, saved_clock_partitions = ((1,),)
        )
        integ = init(prob, Tsit5(); initialize_save = false)
        reinit!(integ; t0 = 0.05, initialize_save = false)
        @test_throws mismatch SciMLBase.save_discretes!(integ, cb; skip_duplicates = true)
        @test_throws mismatch SciMLBase.save_discretes!(integ, vector, 1; skip_duplicates = true)
        @test isempty(integ.sol[:h])
    end

    @testset "A rounded event time preserves the next clock slot" for (times, events, span) in (
            (0.8:0.1:0.9, [0.7 + 0.1, 0.9], (0.0, 1.0)),
            (0.8:-0.1:0.7, [nextfloat(0.8), 0.7], (1.0, 0.0)),
        )
        clock = (p, span) -> times
        prob = save_discretes_test_prob(; clock, tspan = span)
        fired = Float64[]
        function record!(i)
            push!(fired, i.t)
            i.p[1] = 6.0 + length(fired)
            return nothing
        end
        cb = DiscreteCallback(
            (u, t, i) -> t in events, record!;
            initialize_save_discretes = false, saved_clock_partitions = (1,)
        )
        sol = solve(prob, Tsit5(); callback = cb, adaptive = false, dt = 0.1, tstops = events)
        @test SciMLBase.successful_retcode(sol)
        @test fired == events
        @test sol[:h] == [7.0, 8.0]

        # Explicit saves can also request duplicate suppression. This does
        # not make them automatic initialization or finalization saves.
        vector = VectorContinuousCallback(
            (out, u, t, i) -> (out[1] = t - first(times); nothing), (i, idx) -> nothing, 1;
            saved_clock_partitions = ((1,),)
        )
        for callback in (cb, vector)
            integ = init(prob, Tsit5(); callback, initialize_save = false)
            reinit!(integ; t0 = first(events), initialize_save = false)
            integ.p[1] = 7.0
            SciMLBase.save_discretes!(integ, callback; skip_duplicates = true)
            @test integ.sol[:h] == [7.0]
        end
    end

    @testset "Automatic vector saves leave the next tick pending" for enabled in (false, true)
        clock = (p, span) -> 0.8:0.1:0.9
        prob = save_discretes_test_prob(; clock, tspan = (prevfloat(0.8), 0.8))
        cb = VectorContinuousCallback(
            (out, u, t, i) -> (out[1] = 1.0; nothing), (i, idx) -> nothing, 1;
            saved_clock_partitions = ((1,),), save_positions = (false, enabled),
            finalize = (c, u, t, i) -> (i.p[1] = 7.0; nothing)
        )
        integ = init(
            prob, Tsit5(); callback = cb, adaptive = false, dt = 0.1,
            save_everystep = false, save_end = true
        )
        @test isempty(integ.sol[:h])
        @test solve!(integ)[:h] == (enabled ? [7.0] : Float64[])
        reinit!(integ; t0 = 0.0, tf = prevfloat(0.8))
        @test isempty(solve!(integ)[:h])
    end

    @testset "A finalizer cannot create a tick" for epoch in (0.0, 1.0e9)
        clock = (p, span) -> first(span):0.5:last(span)
        prob = save_discretes_test_prob(; clock, tspan = (epoch, epoch + 0.5))
        finalizer = DiscreteCallback(
            (u, t, i) -> false, identity; saved_clock_partitions = (1,),
            finalize = (c, u, t, i) -> nothing
        )
        stop = DiscreteCallback(
            (u, t, i) -> t == epoch + 0.375, terminate!; save_positions = (false, false)
        )
        integ = init(
            prob, Tsit5(); callback = CallbackSet(stop, finalizer), adaptive = false, dt = 0.25,
            save_everystep = false, save_end = true
        )
        @test SciMLBase.successful_retcode(solve!(integ))
        @test integ.sol[:h] == [0.0, 0.0]
        reinit!(integ; t0 = epoch + 0.25, tf = epoch + 0.5, reinit_callbacks = false)
        @test SciMLBase.successful_retcode(solve!(integ))
        @test integ.sol[:h] == [0.0]
        reinit!(integ; t0 = epoch + 0.25, tf = epoch + 0.75, tstops = [epoch + 0.375])
        @test SciMLBase.successful_retcode(solve!(integ))
        @test last(integ.sol.t) == epoch + 0.375
        @test length(state_values(integ.sol.discretes[1])) == 1
    end

    @testset "Between ticks" for reinit_callbacks in (false, true), epoch in (0.0, 1.0e9)
        clock = (p, span) -> (ceil(4 * first(span)) / 4):0.25:last(span)
        tf = epoch + 0.5
        ticks = [epoch + 0.25, tf]
        prob = save_discretes_test_prob(; clock, tspan = (epoch, tf))
        tick = DiscreteCallback(
            (u, t, i) -> t in ticks, i -> (i.p[1] += 1; nothing);
            save_positions = (false, true), saved_clock_partitions = (1,)
        )
        stop = DiscreteCallback(
            (u, t, i) -> t == epoch + 0.125, terminate!; save_positions = (false, false)
        )
        shared = DiscreteCallback((u, t, i) -> false, i -> nothing; saved_clock_partitions = (1,))
        integ = init(
            prob, Tsit5(); callback = CallbackSet(tick, stop, shared), tstops = [epoch + 0.125; ticks]
        )
        @test solve!(integ)[:h] == [0.0]
        @test integ.t == epoch + 0.125
        reinit!(integ; t0 = integ.t, tf, tstops = ticks, reinit_callbacks)
        @test isempty(integ.sol[:h])
        sol = solve!(integ)
        @test current_time(get_parameter_timeseries_collection(sol)[1]) == ticks
        @test sol[:h] == [1.0, 2.0]
        reinit!(integ; t0 = epoch + 0.1875, tf, reinit_callbacks)
        @test isempty(integ.sol[:h])
        reinit!(integ; t0 = first(ticks), tf, reinit_callbacks)
        @test integ.sol[:h] == [2.0]
        @test solve!(integ)[:h] == [2.0, 3.0]

        # A requested stop one representable time after the restart is still pending.
        prob = save_discretes_test_prob(; clock, tspan = (prevfloat(first(ticks)), tf))
        integ = init(
            prob, Tsit5(); callback = CallbackSet(tick, shared), tstops = ticks,
            dt = 0.25, adaptive = false, initialize_save = false
        )
        reinit!(integ; reinit_callbacks)
        @test isempty(integ.sol[:h])
        step!(integ)
        @test integ.t == first(ticks)
        @test integ.sol[:h] == [1.0]
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        @test current_time(get_parameter_timeseries_collection(sol)[1]) == ticks
        @test sol[:h] == [1.0, 2.0]
    end

    @testset "Clock rounding" for times in (
                (3 // 10):(1 // 4):(11 // 20), 0.3:0.25:0.55, (11 // 20):(-1 // 4):(3 // 10), 0.55:-0.25:0.3,
            ), offset in (-2, -1, 0, 1, 8)
        ticks = collect(Float64, times)
        direction = sign(last(ticks) - first(ticks))
        start = nextfloat(first(ticks), Int(direction) * offset)
        clock = (p, span) -> times
        prob = save_discretes_test_prob(; clock, tspan = (start, last(ticks)))
        tick = DiscreteCallback(
            (u, t, i) -> t in ticks, i -> (i.p[1] += 1; nothing);
            save_positions = (false, true), saved_clock_partitions = (1,)
        )
        integ = init(
            prob, Tsit5(); callback = tick, tstops = ticks, dt = direction * 0.25,
            adaptive = false, initialize_save = false
        )
        reinit!(integ)
        @test integ.sol[:h] == (offset < 0 ? Float64[] : [0.0])
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        @test sol[:h] == (offset < 0 ? [1.0, 2.0] : [0.0, 1.0])
        @test current_time(get_parameter_timeseries_collection(sol)[1]) == times
    end

    @testset "Half a tick at the precision limit" begin
        epoch = 2.0^49
        clock = (p, span) -> (ceil(4 * first(span)) / 4):0.25:last(span)
        prob = save_discretes_test_prob(; clock, tspan = (epoch, epoch + 0.5))
        cb = DiscreteCallback((u, t, i) -> false, i -> nothing; saved_clock_partitions = (1,))
        integ = init(prob, Tsit5(); callback = cb, dt = 0.25)
        reinit!(integ; t0 = epoch + 0.125)
        @test isempty(integ.sol[:h])
    end

    @testset "Incompatible storage" for (before, after) in (
            (0.0:0.25:0.25, Float64[]), (0.0:0.25:0.25, nothing), (nothing, 1.0:0.5:1.5),
        )
        clock = (p, span) -> last(span) - first(span) <= 0.25 ? before : after
        prob = save_discretes_test_prob(; clock, tspan = (0.0, 0.25))
        integ = init(prob, Tsit5())
        sol = solve!(integ)
        times = copy(sol.t)
        state = copy(integ.u)
        @test_throws ArgumentError reinit!(integ; t0 = 1.0, tf = 1.5)
        @test integ.t == 0.25
        @test integ.u == state
        @test integ.sol.t == times
        @test SciMLBase.successful_retcode(integ.sol)
    end

    @testset "Disabled saving" for (before, after) in (
            (0.0:0.25:0.5, Float64[]), (Float64[], nothing), (nothing, 0.0:0.25:1.0),
        )
        builds = Ref(0)
        clock = (p, span) -> begin
            builds[] += 1
            return last(span) <= 0.5 ? before : after
        end
        prob = save_discretes_test_prob(; clock, tspan = (0.0, 0.5))
        integ = init(prob, Tsit5(); save_discretes = false)
        if before !== nothing
            SciMLBase.save_discretes!(integ, 1)
            @test integ.sol[:h] == [0.0]
        end
        builds[] = 0
        reinit!(integ; tf = 1.0)
        @test builds[] == 0
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        @test last(sol.t) == 1.0
        if before !== nothing
            part = get_parameter_timeseries_collection(sol)[1]
            @test isempty(state_values(part))
            @test current_time(part) isa AbstractRange || isempty(current_time(part))
        end
    end
end

late_bound_clock(p, span) = Float64[]
function SciMLBase.late_binding_update_u0_p(
        prob, ::SaveDiscretesSys{typeof(late_bound_clock)}, u0, p, t0, newu0, newp::Vector{Float64}
    )
    return newu0, [1.0]
end

@testset "reinit! uses late-bound parameters for the discrete cache" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, nothing)
    prob = save_discretes_test_prob(; clock = late_bound_clock, initialization_data)
    integ = init(prob, Tsit5())
    integ.p[1] = 4.0
    reinit!(integ)
    @test integ.p == [1.0]
    @test parameter_values(get_parameter_timeseries_collection(integ.sol)) == [1.0]
end

context_clock(p, span) = Float64[]
function SciMLBase.get_saveable_values(
        ::SaveDiscretesSys{typeof(context_clock)}, p::Vector{Float64}, tsidx
    )
    return [p[1]]
end
function SymbolicIndexingInterface.with_updated_parameter_timeseries_values(
        ::SaveDiscretesSys{typeof(context_clock)}, p, updates::Pair...
    )
    return [last(only(updates))[1], p[2]]
end

@testset "reinit! keeps initialized parameter context" for pmap in (
        (vp, nlsol) -> [7.0, 9.0], (vp, nlsol) -> (parameter_values(vp) .= (7.0, 9.0)),
    )
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    sc = SymbolCache(
        [:x], Dict(:h => 1, :q => 2), :t;
        timeseries_parameters = Dict(:h => ParameterTimeseriesIndex(1, 1))
    )
    sys = SaveDiscretesSys(sc, context_clock)
    f = ODEFunction((du, u, p, t) -> (du[1] = p[2]; nothing); sys, initialization_data)
    prob = ODEProblem(f, [0.0], (0.0, 0.5), [0.0, 0.0])
    cb = DiscreteCallback((u, t, i) -> false, i -> nothing; saved_clock_partitions = (1,))
    integ = init(prob, Tsit5(); callback = cb)
    integ.p[2] = 4.0
    reinit!(integ)
    sol = solve!(integ)
    @test integ.p == [7.0, 9.0]
    @test sol[:h] == [7.0]
    context = parameter_values(get_parameter_timeseries_collection(sol))
    @test context == [7.0, 9.0]
    # SII 0.3.43 supports mixed clocks through time interpolation and individual saved indices.
    @test first(sol[:x]) + first(sol[:h]) + context[2] == 16.0
    @test sol(first(sol.t); idxs = :(x + h + q)) == 16.0
end

# A live resource that the right-hand side refers to and that cannot be copied.
mutable struct UncopyableResource end
Base.deepcopy_internal(::UncopyableResource, ::IdDict) = error("a live resource was copied")

@testset "A composite algorithm restarts without copying its algorithm caches" begin
    resource = UncopyableResource()
    f! = (du, u, p, t) -> (du[1] = resource isa UncopyableResource ? -u[1] : 0.0; nothing)
    clock = (p, span) -> first(span) == 0 ? Float64[] : nothing
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, (vp, sol) -> vp.p)
    sys = SaveDiscretesSys(SymbolCache([:x], [:h], :t), clock)
    f = ODEFunction(f!; sys, initialization_data)
    prob = ODEProblem(f, [1.0], (0.0, 0.5), [0.0])
    cb = DiscreteCallback((u, t, i) -> false, i -> nothing; saved_clock_partitions = (1,))
    alg = OrdinaryDiffEqCore.CompositeAlgorithm((Tsit5(), FBDF()), integrator -> 1)
    integ = init(prob, alg; callback = cb)
    solve!(integ)
    tsit = first(integ.controller_cache.caches)
    state = (tsit.q11, tsit.errold)
    @test_throws ArgumentError reinit!(integ; t0 = 1.0, tf = 1.5)
    @test (tsit.q11, tsit.errold) == state

    reinit!(integ)
    @test (tsit.q11, tsit.errold) != state
    @test integ.t == 0.0
    @test SciMLBase.successful_retcode(solve!(integ))
end

@testset "Rejected storage after initialization preserves the trajectory" begin
    clock = (p, span) -> first(span) == 0 ? Float64[] : nothing
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    calls = Ref(0)
    pmap = (vp, sol) -> (calls[] += 1; [7.0])
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, sol -> [3.0], pmap)
    prob = save_discretes_test_prob(; clock, initialization_data)
    cb = DiscreteCallback((u, t, i) -> false, i -> nothing; saved_clock_partitions = (1,))
    integ = init(prob, Tsit5(); callback = cb)
    initialized = copy(only(integ.sol.u))
    @test initialized == [3.0]
    sol = solve!(integ)
    times, states, ks = copy(sol.t), deepcopy(sol.u), deepcopy(sol.k)
    state, prev, p = copy(integ.u), copy(integ.uprev), integ.p
    calls[] = 0
    @test_throws ArgumentError reinit!(integ, [2.0]; t0 = 1.0, tf = 1.5)
    @test calls[] == 1
    @test sol.t == times
    @test sol.u == states
    @test isequal(sol.k, ks)
    @test sol[:h] == [7.0]
    @test integ.t == last(times)
    @test integ.u == state
    @test integ.uprev == prev
    @test integ.p === p
    @test SciMLBase.successful_retcode(integ.sol)

    for (n, u0) in enumerate(([2.0], integ.uprev, view(integ.u, :)))
        reinit!(integ, u0)
        @test calls[] == n + 1
        @test integ.sol.u == [initialized]
        @test first(integ.sol.u) !== integ.u
        @test integ.sol[:h] == [7.0]
        @test integ.u == [3.0]
        @test SciMLBase.successful_retcode(solve!(integ))
        @test first(integ.sol.u) == initialized
    end
end

@testset "Clock construction uses initialized parameters" for save_discretes in (false, true)
    builds = Float64[]
    clock = (p, span) -> begin
        push!(builds, p[1])
        if p[1] < 0
            save_discretes || error("Uninitialized clock parameters")
            return nothing
        end
        return Float64[]
    end
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, (vp, sol) -> [7.0])
    prob = save_discretes_test_prob(; clock, initialization_data)
    cb = DiscreteCallback((u, t, i) -> false, i -> nothing; saved_clock_partitions = (1,))
    integ = init(prob, Tsit5(); callback = cb, save_discretes)
    empty!(builds)
    integ.p[1] = -1.0
    reinit!(integ)
    @test integ.p == [7.0]
    @test builds == (save_discretes ? [7.0] : Float64[])
    @test integ.sol[:h] == (save_discretes ? [7.0] : Float64[])
    @test SciMLBase.successful_retcode(solve!(integ))
end

@testset "Initialization sees the restart schedule" for save_discretes in (false, true)
    armed = Ref(false)
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    update! = function (ip, integ)
        armed[] && SciMLBase.add_tstop!(integ, 0.125)
        return nothing
    end
    initialization_data = SciMLBase.OverrideInitData(iprob, update!, nothing, (vp, sol) -> [7.0])
    prob = save_discretes_test_prob(; initialization_data, tspan = (0.0, 0.5))
    cb = DiscreteCallback(
        (u, t, i) -> t == 0.125, i -> (i.p[1] += 1; nothing);
        saved_clock_partitions = (1,), save_positions = (false, true)
    )
    integ = init(prob, Tsit5(); callback = cb, dt = 0.25, adaptive = false, save_discretes)
    armed[] = true
    integ.p[1] = 4.0
    seen = Float64[]
    stops = (p, span) -> (push!(seen, p[1]); [0.375])
    reinit!(integ; tstops = stops)
    @test seen == [4.0]
    @test SciMLBase.first_tstop(integ) == 0.125
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test 0.375 in sol.t
    @test integ.p == [8.0]
end

@testset "Rejected storage preserves in-place parameters" begin
    armed = Ref(false)
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    pmap = (vp, sol) -> (armed[] && (vp.p[1] = 7.0); vp.p)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    clock = (p, span) -> p[1] == 7.0 ? nothing : Float64[]
    integ = init(save_discretes_test_prob(; clock, initialization_data), Tsit5())
    sol = solve!(integ)
    p = integ.p
    armed[] = true
    @test_throws ArgumentError reinit!(integ; t0 = 1.0, tf = 1.5)
    @test integ.p === p
    @test p == [0.0]
    @test sol.prob.p == [0.0]
    @test integ.sol.prob.p == [0.0]
end

@testset "Symbolic initialization without clock storage" for (sys, conditional) in (
            (SymbolCache(), false), (SaveDiscretesSys(SymbolCache(), (p, span) -> nothing), false),
            (SaveDiscretesSys(SymbolCache(), (p, span) -> p[1] > 0 ? Float64[] : nothing), true),
        ), pmap in (nothing, (vp, sol) -> vp.p)
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    f = ODEFunction((du, u, p, t) -> (fill!(du, 0.0); nothing); sys, initialization_data)
    prob = ODEProblem(f, ones(100_000), (0.0, 1.0), zeros(100_000))
    integ = init(prob, Tsit5(); dt = 0.25, adaptive = false, save_everystep = false, dense = false)
    @test integ.sol.discretes === nothing
    @test isconcretetype(fieldtype(typeof(integ), :restart_buffers))
    reinit!(integ)
    if !conditional
        @test integ.restart_buffers === nothing
    end
    # A clock-free restart must not allocate a single full-size state backup.
    @test (@allocated reinit!(integ)) < sizeof(integ.u)
    reinit!(integ; t0 = 1.0, tf = 1.5)
    @test (@allocated reinit!(integ; t0 = 1.0, tf = 1.5)) < sizeof(integ.u)
end

@testset "Restarting with a saved subset allocates it once" for initializealg in (
        SciMLBase.NoInit(), SciMLBase.OverrideInit(),
    )
    u0 = collect(1.0:100_000.0)
    mapped = reverse(u0)
    iprob = SciMLBase.NonlinearProblem{false}((u, p) -> nothing, nothing)
    mapping = initializealg isa SciMLBase.NoInit ? nothing : (sol -> mapped)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, mapping, nothing)
    f = ODEFunction(
        (du, u, p, t) -> fill!(du, 0.0); sys = SymbolCache(), initialization_data
    )
    prob = ODEProblem(f, u0, (0.0, 1.0))
    save_idxs = collect(1:2:length(u0))
    integ = init(
        prob, Tsit5(); dt = 0.25, adaptive = false, save_everystep = false,
        dense = false, save_idxs, initializealg
    )
    reinit!(integ, u0)
    # One selection uses half the state. Allocating a second one reaches this bound.
    @test (@allocated reinit!(integ, u0)) < sizeof(integ.u)
    expected = initializealg isa SciMLBase.NoInit ? u0 : mapped
    @test integ.u == expected
    @test only(integ.sol.u) == expected[save_idxs]
    @test !Base.mightalias(only(integ.sol.u), integ.u)

    if initializealg isa SciMLBase.NoInit
        # The input view changes as the new state is copied into the live buffer.
        reinit!(integ, view(integ.u, length(u0):-1:1))
        @test integ.u == mapped
        @test only(integ.sol.u) == mapped[save_idxs]
    end
end

@testset "Restarting with a flattened matrix allocates it once" for initializealg in (
        SciMLBase.NoInit(), SciMLBase.OverrideInit(),
    )
    u0 = reshape(collect(1.0:100_000.0), 250, 400)
    mapped = reshape(collect(100_000.0:-1.0:1.0), 250, 400)
    iprob = SciMLBase.NonlinearProblem{false}((u, p) -> nothing, nothing)
    mapping = initializealg isa SciMLBase.NoInit ? nothing : (sol -> mapped)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, mapping, nothing)
    f = ODEFunction(
        (du, u, p, t) -> fill!(du, 0.0); initialization_data
    )
    prob = ODEProblem(f, u0, (0.0, 1.0))
    integ = init(
        prob, Tsit5(); dt = 0.25, adaptive = false, save_everystep = false,
        dense = false, save_idxs = :, initializealg
    )
    reinit!(integ, u0)
    @test (@allocated reinit!(integ, u0)) < sizeof(integ.u) + 32_768
    expected = initializealg isa SciMLBase.NoInit ? u0 : mapped
    @test integ.u == expected
    @test only(integ.sol.u) == vec(expected)
    @test only(integ.sol.u) isa Vector{Float64}
    @test !Base.mightalias(only(integ.sol.u), integ.u)

    if initializealg isa SciMLBase.OverrideInit
        integ.sol.u[1] = vec(integ.u)
        OrdinaryDiffEqCore.copy_solution_start!(integ; refresh = true)
        @test only(integ.sol.u) == vec(expected)
        @test !Base.mightalias(only(integ.sol.u), integ.u)

        integ.sol.u[1] = Float64[]
        OrdinaryDiffEqCore.copy_solution_start!(integ; refresh = true)
        @test only(integ.sol.u) == vec(expected)
        @test !Base.mightalias(only(integ.sol.u), integ.u)
    end
end

@testset "Reuse restart buffers for wrapped parameters and rejected spans" for active in (false, true)
    clock = (p, span) -> p.buf[1] > 0 && iszero(first(span)) ? Float64[] : nothing
    sys = SaveDiscretesSys(SymbolCache(), clock)
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, (vp, sol) -> vp.p)
    f = ODEFunction((du, u, p, t) -> (fill!(du, 0.0); nothing); sys, initialization_data)
    prob = ODEProblem(f, ones(100_000), (0.0, 0.5), (; buf = zeros(100_000)))
    prob.p.buf[1] = active
    integ = init(prob, Tsit5(); dt = 0.25, adaptive = false, save_everystep = false, dense = false)
    reinit!(integ)
    function rejected(integ)
        try
            reinit!(integ; t0 = 1.0, tf = 1.5)
        catch err
            err isa ArgumentError || rethrow()
            return true
        end
        return false
    end
    # Measure attempts where the provider itself allocates no new collection.
    if active
        @test rejected(integ)
        @test (@allocated rejected(integ)) < sizeof(integ.u)
        @test rejected(integ)
    else
        @test (@allocated reinit!(integ)) < sizeof(integ.u)
    end
end

@testset "A parameter map can activate the first clock on the same span" begin
    sys = SaveDiscretesSys(SymbolCache(), (p, span) -> iszero(p[1]) ? nothing : Float64[])
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    pmap = (vp, sol) -> [state_values(vp)[1] == 2 ? 1.0 : 0.0]
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    f = ODEFunction((du, u, p, t) -> (fill!(du, 0.0); nothing); sys, initialization_data)
    integ = init(ODEProblem(f, [1.0], (0.0, 0.5), [0.0]), Tsit5(); adaptive = false, dt = 0.25)
    sol = solve!(integ)
    times, states = copy(sol.t), deepcopy(sol.u)
    @test_throws ArgumentError reinit!(integ, [2.0])
    @test sol.t == times
    @test sol.u == states
    @test integ.t == last(times)
    @test integ.p == [0.0]
end

@testset "An unassigned parameter slot stays unassigned after rejection" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    pmap = function (vp, sol)
        if vp isa SciMLBase.DEIntegrator && vp.t == 1.0
            vp.p.derived[1] = 123.0
        end
        return vp.p
    end
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    sys = SaveDiscretesSys(SymbolCache(), (p, span) -> iszero(first(span)) ? Float64[] : nothing)
    rate!(du, u, p, t) = (du[1] = isassigned(p.derived, 1) ? p.derived[1] : 0.0; nothing)
    f = ODEFunction(rate!; sys, initialization_data)
    prob = ODEProblem(f, [1.0], (0.0, 0.5), (; derived = Vector{Any}(undef, 1)))
    integ = init(prob, Tsit5(); adaptive = false, dt = 0.25)
    @test SciMLBase.successful_retcode(solve!(integ))
    @test_throws ArgumentError reinit!(integ; t0 = 1.0, tf = 1.5)
    @test !isassigned(integ.p.derived, 1)
    reinit!(integ)
    @test last(solve!(integ).u) == [1.0]
end

@testset "Rejected storage restores mutable parameters" for params in (Dict(:h => 0.0), Ref(0.0))
    value(p) = p isa Ref ? p[] : p[:h]
    clock = (p, span) -> value(p) == 7.0 ? nothing : Float64[]
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    pmap = function (vp, sol)
        if vp isa SciMLBase.DEIntegrator && vp.t == 1.0
            if vp.p isa Ref
                vp.p[] = 7.0
            else
                vp.p[:h] = 7.0
                vp.p[:extra] = 8.0
            end
        end
        return vp.p
    end
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    sys = SaveDiscretesSys(SymbolCache(), clock)
    f = ODEFunction((du, u, p, t) -> (du[1] = 0.0; nothing); sys, initialization_data)
    prob = ODEProblem(f, [1.0], (0.0, 0.5), params)
    integ = init(prob, Tsit5())
    sol = solve!(integ)
    initial = integ.p
    @test_throws ArgumentError reinit!(integ, [2.0]; t0 = 1.0, tf = 1.5)
    @test integ.p === initial
    @test value(integ.p) == value(sol.prob.p) == 0.0
    @test params isa Ref || params == Dict(:h => 0.0)
end

variable_partitions(p, span) = first(span):0.25:last(span)
function SciMLBase.create_parameter_timeseries_collection(
        ::SaveDiscretesSys{typeof(variable_partitions)}, p, span
    )
    times = variable_partitions(p, span)
    buffers = [DiffEqArray(Vector{Float64}[], times) for _ in 1:Int(p[1])]
    return ParameterTimeseriesCollection(buffers, copy(p))
end
function SciMLBase.get_saveable_values(
        ::SaveDiscretesSys{typeof(variable_partitions)}, p::Vector{Float64}, idx
    )
    return idx <= p[1] ? copy(p) : nothing
end

@testset "A provider can omit an inactive fixed clock" for reinit_callbacks in (false, true)
    prob = save_discretes_test_prob(; clock = variable_partitions)
    prob.p[1] = 2.0
    cb = DiscreteCallback((u, t, i) -> false, identity; saved_clock_partitions = (1, 2))
    integ = init(prob, Tsit5(); callback = cb)
    @test length(get_parameter_timeseries_collection(integ.sol)) == 2
    integ.p[1] = 1.0
    reinit!(integ; reinit_callbacks)
    @test length(get_parameter_timeseries_collection(integ.sol)) == 1
    @test integ.sol[:h] == [1.0]
end

@testset "An empty fixed clock has no endpoint sample" for reinit_callbacks in (false, true)
    clock = (p, span) -> iszero(first(span)) ? (0.0:0.5:0.5) : (1.0:0.5:0.5)
    prob = save_discretes_test_prob(; clock, tspan = (0.0, 0.5))
    cb = DiscreteCallback(
        (u, t, i) -> false, identity;
        finalize = (c, u, t, i) -> nothing, saved_clock_partitions = (1,)
    )
    integ = init(
        prob, Tsit5(); callback = cb, dt = 0.25, adaptive = false,
        save_everystep = false, save_end = true
    )
    @test SciMLBase.successful_retcode(solve!(integ))
    reinit!(integ; t0 = 0.25, tf = 0.5, reinit_callbacks)
    @test SciMLBase.successful_retcode(solve!(integ))
    @test isempty(integ.sol[:h])
end

span_partitions(p, span) = iszero(first(span)) ? 2 : 1
function SciMLBase.create_parameter_timeseries_collection(
        ::SaveDiscretesSys{typeof(span_partitions)}, p, span
    )
    buffers = [DiffEqArray(Vector{Float64}[], Float64[]) for _ in 1:span_partitions(p, span)]
    return ParameterTimeseriesCollection(buffers, copy(p))
end

@testset "An omitted clock stays inactive through events and finalization" for event in (false, true),
        save_idxs in (nothing, [:x, :b])
    sc = SymbolCache(
        [:x, :y], Dict(:a => 1, :b => 2), :t;
        timeseries_parameters = Dict(
            :a => ParameterTimeseriesIndex(1, 1), :b => ParameterTimeseriesIndex(2, 1)
        )
    )
    sys = SaveDiscretesSys(sc, span_partitions)
    f = ODEFunction((du, u, p, t) -> (fill!(du, 0.0); nothing); sys)
    prob = ODEProblem(f, ones(2), (0.0, 0.5), [1.0, 2.0])
    opts = event ? (;) : (; finalize = (c, u, t, i) -> nothing)
    cb = DiscreteCallback(
        (u, t, i) -> event && (t == 0.25 || t == 1.25), identity;
        save_positions = (false, true), saved_clock_partitions = (2,), opts...
    )
    integ = init(
        prob, Tsit5(); callback = cb, save_idxs, save_everystep = false,
        save_end = true, adaptive = false, dt = 0.25
    )
    @test SciMLBase.successful_retcode(solve!(integ))
    reinit!(integ; t0 = 1.0, tf = 1.5)
    @test length(get_parameter_timeseries_collection(integ.sol)) == 1
    @test SciMLBase.successful_retcode(solve!(integ))
    @test last(integ.sol.t) == 1.5
end

struct NamedClock{T}
    key::Symbol
    data::T
end
Base.eachindex(c::NamedClock) = (c.key,)
Base.length(::NamedClock) = 1
Base.iterate(c::NamedClock) = (c.data, nothing)
Base.iterate(::NamedClock, ::Nothing) = nothing
Base.getindex(c::NamedClock, i::Symbol) = i === c.key ? c.data : throw(KeyError(i))
named_clock(p, span) = iszero(first(span)) ? :before : :after
function SciMLBase.create_parameter_timeseries_collection(
        ::SaveDiscretesSys{typeof(named_clock)}, p, span
    )
    clocks = NamedClock(named_clock(p, span), DiffEqArray(Vector{Float64}[], Float64[]))
    return ParameterTimeseriesCollection(clocks, copy(p))
end

@testset "An inactive named clock is skipped at every callback save" for phase in (:init, :event, :finalize)
    sys = SaveDiscretesSys(SymbolCache(), named_clock)
    f = ODEFunction((du, u, p, t) -> (fill!(du, 0.0); nothing); sys)
    prob = ODEProblem(f, [1.0], (0.0, 0.5), [1.0])
    opts = phase === :finalize ? (; finalize = (c, u, t, i) -> nothing) : (;)
    cb = DiscreteCallback(
        (u, t, i) -> phase === :event && t in (0.25, 1.25), identity;
        saved_clock_partitions = (:before,), initialize_save_discretes = phase === :init,
        save_positions = (false, true), opts...
    )
    integ = init(
        prob, Tsit5(); callback = cb, adaptive = false, dt = 0.25,
        save_everystep = false, save_end = true
    )
    @test SciMLBase.successful_retcode(solve!(integ))
    @test !isempty(current_time(integ.sol.discretes[:before]))
    reinit!(integ; t0 = 1.0, tf = 1.5)
    @test SciMLBase.successful_retcode(solve!(integ))
    @test isempty(current_time(integ.sol.discretes[:after]))
end

subset_clock(p, span) = first(span):0.25:last(span)
function SciMLBase.create_parameter_timeseries_collection(
        ::SaveDiscretesSys{typeof(subset_clock)}, p, span
    )
    buffers = [DiffEqArray(Vector{Float64}[], subset_clock(p, span)) for _ in 1:Int(p[5])]
    return ParameterTimeseriesCollection(buffers, copy(p))
end
function SciMLBase.get_saveable_values(
        ::SaveDiscretesSys{typeof(subset_clock)}, p::Vector{Float64}, idx
    )
    return idx <= p[5] ? p[(2idx - 1):(2idx)] : nothing
end

@testset "A partial save excludes an inactive partition" for reinit_callbacks in (false, true)
    sc = SymbolCache(
        [:x, :y], Dict(:a => 1, :b => 2, :h => 3, :k => 4, :n => 5), :t;
        timeseries_parameters = Dict(
            :a => ParameterTimeseriesIndex(1, 1), :b => ParameterTimeseriesIndex(1, 2),
            :h => ParameterTimeseriesIndex(2, 1), :k => ParameterTimeseriesIndex(2, 2)
        )
    )
    f = ODEFunction((du, u, p, t) -> (fill!(du, 0.0); nothing); sys = SaveDiscretesSys(sc, subset_clock))
    prob = ODEProblem(f, zeros(2), (0.0, 0.5), [3.0, 0.0, 5.0, 9.0, 2.0])
    cb = DiscreteCallback((u, t, i) -> false, identity; saved_clock_partitions = (1, 2))
    integ = init(prob, Tsit5(); callback = cb, save_idxs = [:x, :a, :h])
    @test integ.sol[:h] == [5.0]
    integ.p[5] = 1.0
    reinit!(integ; t0 = 1.0, tf = 1.5, reinit_callbacks)
    @test length(get_parameter_timeseries_collection(integ.sol)) == 1
    @test integ.sol[:a] == [3.0]
end

struct ClockParameters
    values::Vector{Float64}
end

struct RecursiveClockParameters
    data::Vector{AbstractVector}
end

# Like a component held in an MTK parameter buffer, this is a live resource.
# Its internal input must never be treated as an array of solver parameters.
mutable struct ComponentInput <: AbstractVector{Real} end
mutable struct LiveComponent
    input::ComponentInput
end
@testset "A parameter buffer can hold opaque resources" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, (vp, sol) -> vp.p)
    sys = SaveDiscretesSys(SymbolCache(), nothing)
    f = ODEFunction((du, u, p, t) -> (du[1] = 0.0; nothing); sys, initialization_data)
    prob = ODEProblem(f, [1.0], (0.0, 0.5), (; handles = [LiveComponent(ComponentInput())]))
    integ = init(prob, Tsit5(); dt = 0.25, adaptive = false)
    handle = only(integ.p.handles)
    @test SciMLBase.successful_retcode(solve!(integ))
    reinit!(integ; tf = 0.25)
    @test only(integ.p.handles) === handle
    @test SciMLBase.successful_retcode(solve!(integ))
    @test last(integ.sol.t) == 0.25
end

struct ReadOnlyClockParameters <: AbstractDict{Symbol, Float64}
    value::Pair{Symbol, Float64}
end
Base.length(::ReadOnlyClockParameters) = 1
Base.iterate(d::ReadOnlyClockParameters) = (d.value, nothing)
Base.iterate(::ReadOnlyClockParameters, ::Nothing) = nothing
Base.getindex(d::ReadOnlyClockParameters, k::Symbol) = k == first(d.value) ? last(d.value) : throw(KeyError(k))
Base.copy(d::ReadOnlyClockParameters) = d

@testset "Restart leaves read-only parameter maps intact" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, (vp, sol) -> vp.p)
    sys = SaveDiscretesSys(SymbolCache(), (p, span) -> first(span) == 1.0 ? nothing : Float64[])
    f = ODEFunction((du, u, p, t) -> (du[1] = 0.0; nothing); sys, initialization_data)
    params = (; dict = ReadOnlyClockParameters(:h => 0.0))
    prob = ODEProblem(f, [1.0], (0.0, 0.5), params)
    integ = init(prob, Tsit5(); dt = 0.25, adaptive = false)
    @test SciMLBase.successful_retcode(solve!(integ))
    @test_throws ArgumentError reinit!(integ, [2.0]; t0 = 1.0, tf = 1.5)
    @test integ.t == 0.5
    @test integ.u == [1.0]
    @test integ.p.dict[:h] == 0.0
    reinit!(integ)
    @test SciMLBase.successful_retcode(solve!(integ))
end

@testset "Restart snapshots preserve shared and cyclic parameter buffers" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    data = SciMLBase.OverrideInitData(iprob, nothing, nothing, (vp, sol) -> vp.p)
    function clock_problem(p, clock)
        sys = SaveDiscretesSys(SymbolCache(), clock)
        f = ODEFunction((du, u, p, t) -> (du[1] = 0.0; nothing); sys, initialization_data = data)
        return ODEProblem(f, [1.0], (0.0, 0.5), p)
    end
    a = [3.0]
    prob = clock_problem((; direct = a, indirect = Ref(a)), (p, span) -> iszero(first(span)) ? Float64[] : nothing)
    integ = init(prob, Tsit5())
    @test SciMLBase.successful_retcode(solve!(integ))
    @test integ.p.direct === integ.p.indirect[]
    @test_throws ArgumentError reinit!(integ; t0 = 1.0, tf = 1.5)
    @test integ.p.direct === integ.p.indirect[]

    values = AbstractVector[]
    push!(values, values)
    cyclic = init(clock_problem(RecursiveClockParameters(values), nothing), Tsit5())
    @test SciMLBase.successful_retcode(solve!(cyclic))
    reinit!(cyclic)
    @test cyclic.p.data === only(cyclic.p.data)
    @test SciMLBase.successful_retcode(solve!(cyclic))
end
mutable struct MutableClockParameters
    value::Float64
end
@testset "A rejected restart restores a mutable parameter field" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    pmap = function (vp, sol)
        vp isa SciMLBase.DEIntegrator && vp.t == 1.0 && (vp.p.value = 7.0)
        return vp.p
    end
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    sys = SaveDiscretesSys(SymbolCache(), (p, span) -> p.value == 7.0 ? nothing : Float64[])
    f = ODEFunction((du, u, p, t) -> (du[1] = 0.0; nothing); sys, initialization_data)
    prob = ODEProblem(f, [1.0], (0.0, 0.5), MutableClockParameters(0.0))
    integ = init(prob, Tsit5())
    sol = solve!(integ)
    p = integ.p
    @test_throws ArgumentError reinit!(integ; t0 = 1.0, tf = 1.5)
    @test integ.p === p
    @test p.value == sol.prob.p.value == 0.0
end
clock_values(p::ClockParameters) = p.values
clock_values(p::SciMLBase.DespecializedParameters) = SciMLBase.unwrap_parameters(p)

@testset "Rejected storage restores wrapped parameters and the random stream" for params in (
        ClockParameters([0.0]), SciMLBase.DespecializedParameters([0.0]),
    )
    clock = (p, span) -> first(clock_values(p)) == 7.0 ? nothing : Float64[]
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    pmap = function (vp, sol)
        p = parameter_values(vp)
        if vp isa SciMLBase.DEIntegrator && vp.t == 1.0
            rand(SciMLBase.get_rng(vp))
            clock_values(p)[1] = 7.0
        end
        return p
    end
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    sys = SaveDiscretesSys(SymbolCache(), clock)
    f = ODEFunction((du, u, p, t) -> (du[1] = 0.0; nothing); sys, initialization_data)
    prob = ODEProblem(f, [1.0], (0.0, 0.5), params)
    integ = init(prob, Tsit5(); rng = Xoshiro(123))
    sol = solve!(integ)
    rng = SciMLBase.get_rng(integ)
    reference = copy(rng)
    @test_throws ArgumentError reinit!(integ; t0 = 1.0, tf = 1.5)
    @test clock_values(integ.p) == clock_values(sol.prob.p) == [0.0]
    @test SciMLBase.get_rng(integ) === rng
    @test rand(rng) == rand(reference)
end

@testset "A failed state reset preserves manually saved parameters" begin
    integ = init(save_discretes_test_prob(), Tsit5(); save_discretes = false)
    sol = solve!(integ)
    SciMLBase.save_discretes!(integ, 1)
    @test sol[:h] == [0.0]
    @test_throws BoundsError reinit!(integ, [2.0, 3.0]; t0 = 1.0, tf = 1.5)
    @test sol[:h] == [0.0]
end

@testset "Initialization sees the restart controller" for reinit_controller in (false, true)
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    pmap = (vp, sol) -> vp isa SciMLBase.DEIntegrator ? [OrdinaryDiffEqCore.get_EEst(vp)] : [1.0]
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    integ = init(save_discretes_test_prob(; initialization_data), Tsit5())
    solve!(integ)
    OrdinaryDiffEqCore.set_EEst!(integ, 0.125)
    reinit!(integ; t0 = 1.0, tf = 1.5, reinit_controller)
    @test integ.p == [reinit_controller ? 1.0 : 0.125]
    @test parameter_values(get_parameter_timeseries_collection(integ.sol)) == integ.p
end

clock_for_negative(p, span) = p[1] < 0 ? Float64[] : nothing
clock_at_zero(p, span) = iszero(first(span)) ? Float64[] : nothing

function SciMLBase.late_binding_update_u0_p(
        prob, ::SaveDiscretesSys{typeof(clock_for_negative)}, u0,
        p::AbstractVector{<:Pair}, t0, newu0, newp::Vector{Float64}
    )
    return newu0, [-1.0]
end

function SciMLBase.late_binding_update_u0_p(
        prob, ::SaveDiscretesSys{typeof(clock_at_zero)}, u0,
        p::AbstractVector{<:Pair}, t0, newu0, newp::Vector{Float64}
    )
    newp[1] = -3.0
    return newu0, newp
end

@testset "Clock validation follows initialization and late binding" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, (vp, sol) -> [7.0])
    prob = save_discretes_test_prob(; clock = clock_for_negative, initialization_data)
    integ = init(prob, Tsit5())
    solve!(integ)
    reinit!(integ)
    @test integ.p == [7.0]
    @test integ.sol.discretes === nothing
end

@testset "A clock initializer uses the requested random stream" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    pmap = (vp, sol) -> vp isa SciMLBase.DEIntegrator ? [rand(SciMLBase.get_rng(vp))] : [0.0]
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    integ = init(save_discretes_test_prob(; initialization_data), Tsit5(); rng = Xoshiro(1))
    solve!(integ)
    reinit!(integ; rng = Xoshiro(2))
    reference = Xoshiro(2)
    @test integ.p == [rand(reference)]
    @test rand(SciMLBase.get_rng(integ)) == rand(reference)
end

@testset "An initializer sees the new solution start" for save_start in (false, true)
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    starts = Vector{Float64}[]
    pmap = function (vp, sol)
        vp isa SciMLBase.DEIntegrator && push!(starts, copy(vp.sol.t))
        return [7.0]
    end
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    integ = init(save_discretes_test_prob(; initialization_data), Tsit5(); save_start)
    solve!(integ)
    empty!(starts)
    reinit!(integ; t0 = 1.0, tf = 1.5)
    @test only(starts) == (save_start ? [1.0] : Float64[])
end

@testset "Restart initialization interpolates the new start" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    counters = NTuple{3, Int}[]
    pmap = function (vp, sol)
        vp isa SciMLBase.DEIntegrator && vp.t == 1 || return [1.0]
        push!(counters, (vp.iter, vp.saveiter, length(vp.sol.k)))
        return [vp.sol(vp.t; idxs = 1)]
    end
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    prob = save_discretes_test_prob(; initialization_data, tspan = (0.0, 0.5))
    cb = DiscreteCallback((u, t, i) -> false, i -> nothing; saved_clock_partitions = (1,))
    integ = init(prob, Tsit5(); callback = cb, dt = 0.25, adaptive = false)
    solve!(integ)
    reinit!(integ, [2.0]; t0 = 1.0, tf = 1.5)
    @test only(counters) == (0, 1, 1)
    @test integ.p == [2.0]
    @test integ.sol[:h] == [2.0]
    @test integ.sol(1.0; idxs = 1) == 2.0
    @test SciMLBase.successful_retcode(solve!(integ))
end

@testset "Rejecting new clock storage preserves a clock-free trajectory" begin
    clock = (p, span) -> iszero(first(span)) ? nothing : Float64[]
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, (vp, sol) -> [1.0])
    prob = save_discretes_test_prob(; clock, initialization_data, tspan = (0.0, 0.5))
    integ = init(prob, Tsit5(); dt = 0.25, adaptive = false)
    sol = solve!(integ)
    times, states, ks = copy(sol.t), deepcopy(sol.u), deepcopy(sol.k)
    counters = (integ.iter, integ.saveiter, integ.saveiter_dense)
    @test sol.discretes === nothing
    @test_throws ArgumentError reinit!(integ, [2.0]; t0 = 1.0, tf = 1.5)
    @test sol.t == times
    @test sol.u == states
    @test isequal(sol.k, ks)
    @test integ.t == last(times)
    @test integ.u == last(states)
    @test (integ.iter, integ.saveiter, integ.saveiter_dense) == counters
    @test SciMLBase.successful_retcode(integ.sol)
end

@testset "Storage rejection preserves arrays modified during setup" for nested in (false, true)
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    pmap = if nested
        (vp, sol) -> (vp.p.buf[1] = 7.0; vp.p)
    else
        (vp, sol) -> [7.0]
    end
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, nothing, pmap)
    sys = SaveDiscretesSys(SymbolCache(), clock_at_zero)
    f = ODEFunction((du, u, p, t) -> (du[1] = 0.0; nothing); sys, initialization_data)
    prob = ODEProblem(f, [1.0], (0.0, 0.5), nested ? (; buf = [0.0]) : [0.0])
    integ = init(prob, Tsit5())
    sol = solve!(integ)
    nested && (integ.p.buf[1] = 0.0)
    initial = deepcopy(integ.p)
    @test_throws ArgumentError reinit!(integ; t0 = 1.0, tf = 1.5)
    @test integ.p == initial
    @test sol.prob.p == initial
end

struct RecordedClock
    slots::Vector{Tuple{Union{Nothing, Int}, Float64, Float64, Bool}}
    starts::Vector{Tuple{Float64, Float64}}
end
RecordedClock(slots) = RecordedClock(slots, Tuple{Float64, Float64}[])
(clock::RecordedClock)(p, span) = Float64[]

function OrdinaryDiffEqCore.save_discrete_start!(sys::SaveDiscretesSys{RecordedClock}, integ)
    push!(sys.clock.starts, (integ.sol.t[1], integ.p[1]))
    return nothing
end

function OrdinaryDiffEqCore.save_discrete_state!(
        sys::SaveDiscretesSys{RecordedClock}, integ, i, finalizing
    )
    t = i === nothing ? integ.t : integ.sol.t[i]
    push!(sys.clock.slots, (i, t, integ.p[1], finalizing))
    return nothing
end

@testset "Discrete metadata follows each saved state" for save_discretes in (false, true)
    clock = RecordedClock(Tuple{Union{Nothing, Int}, Float64, Float64, Bool}[])
    prob = save_discretes_test_prob(; clock, tspan = (0.0, 0.5))
    integ = init(
        prob, Tsit5(); dt = 0.25, adaptive = false, saveat = [0.125, 0.25],
        save_start = true, save_end = true, save_discretes
    )
    @test isempty(clock.slots)
    @test clock.starts == (save_discretes ? [(0.0, 0.0)] : [])
    step!(integ)
    integ.p[1] = 4.0
    SciMLBase.savevalues!(integ, true)
    integ.p[1] = 7.0
    SciMLBase.savevalues!(integ, true)
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t == [0.0, 0.125, 0.25, 0.25, 0.25, 0.5]
    expected = [
        (2, 0.125, 0.0, false), (3, 0.25, 0.0, false), (4, 0.25, 4.0, false),
        (5, 0.25, 7.0, false), (6, 0.5, 7.0, true),
    ]
    @test clock.slots == (save_discretes ? expected : [])
    empty!(clock.slots)
    reinit!(integ; t0 = 0.5, tf = 1.0, erase_sol = false, saveat = [0.75])
    SciMLBase.savevalues!(integ, true)
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test clock.slots == (save_discretes ? [(nothing, 0.5, 7.0, false), (7, 0.5, 7.0, false), (8, 0.75, 7.0, false), (9, 1.0, 7.0, true)] : [])
    empty!(clock.slots)
    for t0 in (1.0, 1.125)
        reinit!(integ; t0, tf = 1.5, erase_sol = false, reinit_callbacks = false)
    end
    @test clock.slots == (save_discretes ? [(nothing, 1.0, 7.0, false), (nothing, 1.125, 7.0, false)] : [])
    @test clock.starts == (save_discretes ? [(0.0, 0.0)] : [])
end

@testset "Restart metadata uses the mapped state" for save_idxs in (nothing, [:y, :h])
    clock = RecordedClock(Tuple{Union{Nothing, Int}, Float64, Float64, Bool}[])
    sc = SymbolCache(
        [:x, :y], Dict(:h => 1), :t;
        timeseries_parameters = Dict(:h => ParameterTimeseriesIndex(1, 1))
    )
    iprob = SciMLBase.NonlinearProblem{false}((u, p) -> nothing, nothing)
    pmap = (vp, sol) -> [7.0]
    initialization_data = SciMLBase.OverrideInitData(iprob, nothing, sol -> [2.0, 3.0], pmap)
    f = ODEFunction((du, u, p, t) -> (fill!(du, 0.0); nothing); sys = SaveDiscretesSys(sc, clock), initialization_data)
    prob = ODEProblem(f, [1.0, 1.0], (0.0, 0.2), [0.0])
    integ = init(
        prob, Tsit5(); initializealg = SciMLBase.OverrideInit(), save_start = true,
        save_idxs, save_end = false, save_everystep = false, initialize_save = false
    )
    saved = save_idxs === nothing ? [2.0, 3.0] : [3.0]
    @test integ.sol.u[1] == saved
    reinit!(integ, [1.0, 1.0]; reinit_callbacks = false, initialize_save = false)
    @test integ.u == [2.0, 3.0]
    @test integ.p == [7.0]
    @test integ.sol.u[1] == saved
    @test clock.starts == [(0.0, 7.0), (0.0, 7.0)]

    cb_clock = RecordedClock(Tuple{Union{Nothing, Int}, Float64, Float64, Bool}[])
    cb_f = ODEFunction((du, u, p, t) -> (fill!(du, 0.0); nothing); sys = SaveDiscretesSys(sc, cb_clock), initialization_data)
    cb_prob = ODEProblem(cb_f, [1.0, 1.0], (0.0, 0.2), [0.0])
    cb = DiscreteCallback(
        (u, t, i) -> false, i -> nothing;
        initialize = (c, u, t, i) -> (i.u .= (4.0, 5.0); i.p[1] = 11.0; SciMLBase.u_modified!(i, true)),
        save_positions = (false, true)
    )
    cb_integ = init(
        cb_prob, Tsit5(); callback = cb, initializealg = SciMLBase.OverrideInit(),
        save_start = true, save_idxs, save_end = false, save_everystep = false,
        initialize_save = true
    )
    cb_saved = save_idxs === nothing ? [4.0, 5.0] : [5.0]
    @test cb_integ.sol.t == [0.0, 0.0]
    @test cb_integ.sol.u == [saved, cb_saved]
    @test cb_clock.starts == [(0.0, 7.0)]
    @test cb_clock.slots == [(2, 0.0, 11.0, false)]

    empty!(cb_clock.starts)
    empty!(cb_clock.slots)
    reinit!(cb_integ, [1.0, 1.0]; reinit_callbacks = true, initialize_save = true)
    @test cb_integ.u == [4.0, 5.0]
    @test cb_integ.p == [11.0]
    @test cb_integ.sol.t == [0.0, 0.0]
    @test cb_integ.sol.u == [saved, cb_saved]
    @test cb_clock.starts == [(0.0, 7.0)]
    @test cb_clock.slots == [(2, 0.0, 11.0, false)]
end

@testset "Initial state metadata without callbacks" for save_start in (false, true),
        save_discretes in (false, true)
    clock = RecordedClock(Tuple{Union{Nothing, Int}, Float64, Float64, Bool}[])
    prob = save_discretes_test_prob(; clock)
    integ = init(
        prob, Tsit5(); save_start, save_end = false, save_everystep = false,
        save_discretes, initialize_save = false
    )
    @test clock.starts == (save_discretes && save_start ? [(0.0, 0.0)] : [])
    empty!(clock.starts)
    integ.p[1] = 7.0
    reinit!(integ; t0 = 0.125, reinit_callbacks = false, initialize_save = false)
    expected = save_discretes && save_start ? [(0.125, 7.0)] : []
    @test clock.starts == expected
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t == (save_start ? [0.125] : Float64[])
    @test clock.starts == expected
    @test isempty(clock.slots)
end

@testset "Rejected restart preserves failed-step state" begin
    iprob = NonlinearProblem((u, p) -> 0.0, nothing)
    data = SciMLBase.OverrideInitData(iprob, nothing, nothing, (vp, sol) -> [1.0])
    for initialization_data in (nothing, data)
        clock = (p, span) -> iszero(first(span)) ? Float64[] : nothing
        prob = save_discretes_test_prob(; clock, initialization_data)
        integ = init(prob, Tsit5())
        solve!(integ)
        integ.force_stepfail = true
        integ.last_stepfail = true
        @test_throws ArgumentError reinit!(integ, [2.0]; t0 = 1.0, tf = 1.5)
        @test (integ.force_stepfail, integ.last_stepfail) == (true, true)
    end
end
