using OrdinaryDiffEqCore, OrdinaryDiffEqTsit5, OrdinaryDiffEqFIRK, Test
using OrdinaryDiffEqFIRK: AdaptiveRadau, RadauIIA9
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
        v isa AbstractArray ? (v .= 2 .* v .+ 1) : setfield!(cache, n, 2 * v + 1)
    end
    return cache
end

roundtrip_allocs(cache) = @allocated restore_controller!(cache, snapshot_controller(cache))

f!(du, u, p, t) = (du .= -u; nothing)
prob = ODEProblem(f!, [1.0, 2.0], (0.0, 1.0))

@testset "built-in $(nameof(typeof(controller))) cache" for controller in (
        IController(), PIController(7 // 10, -2 // 5), PIDController(0.7, -0.4),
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

@testset "PredictiveController keeps a zero-error growth step" begin
    growth_prob = ODEProblem(f!, [1.0, 2.0], (0.0, 1.0))
    # RadauIIA9's qmax is 8. A previous accepted step of 1 and a current step
    # of 1e-8 must still be allowed to grow, including when EEst^2 underflows.
    growth = 8 * 1.0e-8

    function proposed(alg, EEst; num_stages = nothing)
        integ = init(growth_prob, alg; abstol = 1.0e-8, reltol = 1.0e-8)
        num_stages === nothing || (integ.cache.num_stages = num_stages)
        integ.dt = 1.0e-8
        integ.success_iter = 1
        integ.controller_cache.dtacc = 1.0
        integ.controller_cache.erracc = 1.0e-2
        OrdinaryDiffEqCore.set_EEst!(integ, EEst)
        OrdinaryDiffEqCore.stepsize_controller!(integ, alg)
        return OrdinaryDiffEqCore.step_accept_controller!(integ, alg)
    end

    @test proposed(RadauIIA9(), 0.0) == growth
    @test proposed(RadauIIA9(), 1.0e-200) == growth
    @test proposed(AdaptiveRadau(), 0.0) == growth
    @test proposed(AdaptiveRadau(), 1.0e-200) == growth
    # Match RadauIIA9's adaptive order so both Gustafsson copies see the same exponent.
    @test proposed(AdaptiveRadau(), 0.0; num_stages = 5) == growth
    @test proposed(AdaptiveRadau(), 1.0e-200; num_stages = 5) == growth
end

@testset "legacy PI beta2 keeps the default beta1 exponent" begin
    alg = Tsit5()
    k = OrdinaryDiffEqCore.controller_order(alg)
    legacy = PIController(Float64, alg; beta2 = 2 // 25)
    @test legacy.beta1 / k ≈ 7 // 50
    @test -legacy.beta2 / k ≈ 2 // 25
    # A supplied legacy beta1 is converted; an omitted one already uses the default.
    both = PIController(Float64, alg; beta1 = 7 // 50, beta2 = 2 // 25)
    @test both.beta1 == legacy.beta1
    @test both.beta2 == legacy.beta2
end

@testset "PID default gains keep the historical PI34 values" begin
    alg = Tsit5()
    pid = PIDController(Float64, alg)
    @test pid.beta[1] ≈ 7 // 50
    @test pid.beta[2] ≈ 2 // 25
    @test iszero(pid.beta[3])
end
