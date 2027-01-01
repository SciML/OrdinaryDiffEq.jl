using Random: Random, AbstractRNG, Xoshiro
using StochasticDiffEq: EM, SDEFunction, SDEProblem

struct ObservedRNG <: AbstractRNG
    rng::Xoshiro
end

Base.copy(rng::ObservedRNG) = copy(rng.rng)
Random.rand(rng::ObservedRNG, ::Type{UInt64}) = rand(rng.rng, UInt64)
Random.randn(rng::ObservedRNG, ::Type{Float64}) = randn(rng.rng, Float64)

struct GaussianOnlyRNG <: AbstractRNG
    rng::Xoshiro
end

Base.copy(rng::GaussianOnlyRNG) = GaussianOnlyRNG(copy(rng.rng))
Random.randn(rng::GaussianOnlyRNG, ::Type{Float64}) = randn(rng.rng, Float64)

function additive_em_fixture()
    f = SDEFunction(
        (u, p, t) -> 1.0, (u, p, t) -> 0.5;
        analytic = (u0, p, t, W) -> u0 + t + 0.5W
    )
    return SDEProblem(f, 0.0, (0.0, 1.0)), Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
end
