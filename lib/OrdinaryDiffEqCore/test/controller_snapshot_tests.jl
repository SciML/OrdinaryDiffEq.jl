using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, OrdinaryDiffEqTsit5, Test
using OrdinaryDiffEqCore: AbstractControllerCache, IController, PIController,
    PIDController, PredictiveController, restore_controller!, snapshot_controller,
    sync_controllers!

scratch_fields(cache) = filter(n -> n ∉ (:controller, :EEst), fieldnames(typeof(cache)))

scratch(cache) = map(scratch_fields(cache)) do n
    v = getfield(cache, n)
    v isa AbstractArray ? copy(v) : v
end

function perturb!(cache)
    for n in scratch_fields(cache)
        v = getfield(cache, n)
        v isa AbstractArray ? (v .= 2 .* v .+ 1) : setfield!(cache, n, 2 .* v .+ 1)
    end
    return cache
end

roundtrip_allocs(cache) = @allocated restore_controller!(cache, snapshot_controller(cache))

f!(du, u, p, t) = (du .= -u; nothing)
prob = ODEProblem(f!, [1.0, 2.0], (0.0, 1.0))

@testset "built-in $(nameof(typeof(controller))) cache" for controller in (
        IController(), PIController(7 // 50, 2 // 25), PIDController(0.7, -0.4),
        PredictiveController(),
    )
    cache = init(prob, Tsit5(); controller).controller_cache
    before = scratch(perturb!(cache))
    snap = snapshot_controller(cache)
    @test snap isa NamedTuple
    @test !hasproperty(snap, :EEst)
    cache.EEst = 0.75
    perturb!(cache)
    @test scratch(cache) != before
    @test restore_controller!(cache, snap) === nothing
    @test scratch(cache) == before
    @test cache.EEst == 0.75

    # The snapshot must cover everything `sync_controllers!` transfers.
    other = perturb!(deepcopy(cache))
    sync_controllers!(other, cache)
    @test scratch(other) == scratch(cache)

    roundtrip_allocs(cache)
    @test roundtrip_allocs(cache) == 0
end

@testset "PID snapshot retains ordered error estimates" begin
    cache = init(prob, Tsit5(); controller = PIDController(0.7, -0.4)).controller_cache
    cache.err = (2.0, 3.0, 5.0)
    snap = snapshot_controller(cache)
    cache.err = reverse(cache.err)
    restore_controller!(cache, snap)
    @test cache.err == (2.0, 3.0, 5.0)
end

@testset "composite cache recurses into its branches" begin
    alg = OrdinaryDiffEqCore.CompositeAlgorithm((Tsit5(), FBDF()), integrator -> 1)
    cache = init(prob, alg).controller_cache
    tsit, bdf = cache.caches
    before = scratch(perturb!(tsit))
    snap = snapshot_controller(cache)
    # The BDF branch keeps its state in the algorithm cache, which is not copied.
    @test last(snap) === nothing
    cache.EEst = 0.75
    perturb!(tsit)
    @test scratch(tsit) != before
    bdf_cache = bdf.cache
    @test restore_controller!(cache, snap) === nothing
    @test scratch(tsit) == before
    @test bdf.cache === bdf_cache
    @test cache.EEst == 0.75
end

mutable struct HistoryControllerCache{E} <: AbstractControllerCache
    EEst::E
    history::Vector{Float64}
end

function OrdinaryDiffEqCore.sync_controllers!(
        dst::HistoryControllerCache, src::HistoryControllerCache
    )
    copyto!(dst.history, src.history)
    return nothing
end

@testset "custom cache falls back to deepcopy + sync_controllers!" begin
    cache = HistoryControllerCache(1.0, [1.0, 2.0, 3.0, 4.0])
    snap = snapshot_controller(cache)
    @test snap isa HistoryControllerCache
    @test snap.history !== cache.history
    cache.history .= 0
    @test restore_controller!(cache, snap) === nothing
    @test cache.history == [1.0, 2.0, 3.0, 4.0]
end

mutable struct EstimateControllerCache <: AbstractControllerCache
    EEst::Float64
end

function OrdinaryDiffEqCore.sync_controllers!(
        dst::EstimateControllerCache, src::EstimateControllerCache
    )
    dst.EEst = src.EEst
    return nothing
end

@testset "custom cache restores estimate through sync" begin
    cache = EstimateControllerCache(0.25)
    snap = snapshot_controller(cache)
    cache.EEst = 0.75
    @test restore_controller!(cache, snap) === nothing
    @test cache.EEst == 0.25
end
