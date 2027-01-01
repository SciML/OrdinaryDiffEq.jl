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

mutable struct LazyXoshiro <: AbstractRNG
    seed::UInt64
    engine::Union{Nothing, Xoshiro}
end

function lazy_engine!(rng::LazyXoshiro)
    if rng.engine === nothing
        rng.engine = Xoshiro(rng.seed)
    end
    return rng.engine
end

Base.copy(rng::LazyXoshiro) =
    rng.engine === nothing ? LazyXoshiro(rng.seed, nothing) : copy(rng.engine)
Random.rand(rng::LazyXoshiro, ::Type{UInt64}) = rand(lazy_engine!(rng), UInt64)
Random.randn(rng::LazyXoshiro, ::Type{Float64}) = randn(lazy_engine!(rng), Float64)

function Random.seed!(rng::LazyXoshiro, seed::UInt64)
    rng.seed = seed
    rng.engine = nothing
    return rng
end

benchmark_rng(::Type{RNG}) where {RNG} = RNG(Xoshiro(100))
benchmark_rng(::Type{LazyXoshiro}) = LazyXoshiro(UInt64(100), nothing)

function additive_em_fixture()
    f = SDEFunction(
        (u, p, t) -> 1.0, (u, p, t) -> 0.5;
        analytic = (u0, p, t, W) -> u0 + t + 0.5W
    )
    return SDEProblem(f, 0.0, (0.0, 1.0)), Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
end
