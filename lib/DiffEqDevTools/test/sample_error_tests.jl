using StochasticDiffEq, DiffEqDevTools, Test
using Random: RandomDevice
using StableRNGs: StableRNG

# dX = μ dt + s dW has X(T) ~ Normal(X0 + μT, s²T), so the 95% half-width of a
# sample mean over N paths is 1.96 s √T / √N.
s, T = [0.5, 2.0], 1.0
brownian = SDEFunction(
    (u, p, t) -> fill!(similar(u), 1.0), (u, p, t) -> s;
    analytic = (u0, p, t, W) -> u0 .+ t .+ s .* W
)
Ns = [10, 100, 500]
setup = Dict(:alg => EM(), :dts => [T / 4], :adaptive => false)

scalar_prob = SDEProblem(
    SDEFunction(
        (u, p, t) -> 1.0, (u, p, t) -> s[1];
        analytic = (u0, p, t, W) -> u0 + t + s[1] * W
    ), 0.0, (0.0, T)
)
halfwidth = 1.96 * s[1] * sqrt(T) ./ sqrt.(Ns)
se = get_sample_errors(scalar_prob, setup, numruns = Ns, solution_runs = 200, rng = StableRNG(100))
@test all(0.8 .< se ./ halfwidth .< 1.2)
se100 = get_sample_errors(scalar_prob, setup, numruns = 100, solution_runs = 200, rng = StableRNG(101))
@test 0.8 < se100 / halfwidth[2] < 1.2

@testset "Sample errors with RandomDevice" begin
    @test isfinite(
        get_sample_errors(
            scalar_prob, setup; numruns = 4, solution_runs = 4,
            parallel_type = :threads, rng = RandomDevice()
        )
    )
end

vector_prob = SDEProblem(brownian, zeros(2), (0.0, T))
halfwidth_vec = 1.96 * sqrt(sum(abs2, s) * T) ./ sqrt.(Ns)
se_vec = get_sample_errors(vector_prob, setup, numruns = Ns, solution_runs = 200, rng = StableRNG(102))
@test all(0.8 .< se_vec ./ halfwidth_vec .< 1.2)

@testset "Sample errors with $(RNG)" for RNG in (ObservedRNG, GaussianOnlyRNG)
    prob, rng_setup = additive_em_fixture()
    serial, threaded = map((:none, :threads)) do parallel_type
        get_sample_errors(
            prob, rng_setup; numruns = 4, solution_runs = 4,
            parallel_type, rng = RNG(Random.Xoshiro(100))
        )
    end
    @test isfinite(serial) && serial > 0
    @test serial == threaded
    @test isempty(DiffEqDevTools._sample_rngs(RNG(Random.Xoshiro(100)), 0))
end

@testset "Sample errors with representation-changing RNG copies" begin
    prob, rng_setup = additive_em_fixture()
    serial, threaded = map((:none, :threads)) do parallel_type
        get_sample_errors(
            prob, rng_setup; numruns = 4, solution_runs = 4,
            parallel_type, rng = LazyXoshiro(UInt64(100), nothing)
        )
    end
    @test isfinite(serial) && serial > 0
    @test serial == threaded
end

@testset "Homogeneous sample RNG streams" begin
    streams = DiffEqDevTools._sample_rngs(ObservedRNG(Random.Xoshiro(100)), 4)
    @test streams isa Vector{Xoshiro}
    @test length(streams) == 4

    lazy_streams = DiffEqDevTools._sample_rngs(LazyXoshiro(UInt64(100), nothing), 4)
    @test LazyXoshiro <: eltype(lazy_streams)
    @test Xoshiro <: eltype(lazy_streams)
    @test length(lazy_streams) == 4
end

@testset "Sample count containers" begin
    counts = [2, 4]
    expected = get_sample_errors(scalar_prob, setup; numruns = counts, solution_runs = 8, rng = StableRNG(101))
    for numruns in (counts, Tuple(counts), reshape(counts, 1, 2)), parallel_type in (:none, :threads)
        errors = get_sample_errors(scalar_prob, setup; numruns, solution_runs = 8, parallel_type, rng = StableRNG(101))
        @test errors isa Vector
        @test errors == expected
    end
end

@testset "Empty endpoints" begin
    zero_rhs(u, p, t) = zero(u)
    @testset "u0 = $u0" for (u0, save_kwargs) in (
            (Float64[], (;)), (zeros(2), (; save_idxs = Int[])),
        )
        prob = SDEProblem(zero_rhs, zero_rhs, u0, (0.0, T))
        @test get_sample_errors(
            prob, setup, T / 4; appxsol_setup = Dict(:alg => EM()), dt = T / 4,
            numruns = 2, solution_runs = 4, rng = StableRNG(100), save_kwargs...
        ) == 0.0
    end
end
