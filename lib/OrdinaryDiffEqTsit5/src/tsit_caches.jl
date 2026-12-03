@cache mutable struct Tsit5Cache{uType, rateType, uNoUnitsType, StageLimiter, StepLimiter, Thread} <: OrdinaryDiffEqMutableCache
    u::uType
    uprev::uType
    k1::rateType
    k2::rateType
    k3::rateType
    k4::rateType
    k5::rateType
    k6::rateType
    k7::rateType
    utilde::uType
    tmp::uType
    atmp::uNoUnitsType
    stage_limiter!::StageLimiter
    step_limiter!::StepLimiter
    thread::Thread
end

# `@cache struct` expands to the struct plus a `full_cache` method, which a docstring
# on the macrocall cannot wrap, so the docstring attaches to the type binding here.
"""
    Tsit5Cache <: OrdinaryDiffEqMutableCache

In-place solver cache for the Tsitouras 5(4) method (`Tsit5`), holding its stage
buffers `k1`…`k7`, temporaries, embedded-error buffer, and the stage/step limiters
and threading option. Declared public so other sublibraries can reuse the `Tsit5`
step.
"""
Tsit5Cache

@truncate_stacktrace Tsit5Cache 1

function alg_cache(
        alg::Tsit5, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    k1 = zero(rate_prototype)
    k2 = zero(rate_prototype)
    k3 = zero(rate_prototype)
    k4 = zero(rate_prototype)
    k5 = zero(rate_prototype)
    k6 = zero(rate_prototype)
    k7 = zero(rate_prototype)
    utilde = zero(u)
    atmp = similar(u, uEltypeNoUnits)
    recursivefill!(atmp, false)
    tmp = zero(u)
    return Tsit5Cache(
        u, uprev, k1, k2, k3, k4, k5, k6, k7, utilde, tmp, atmp,
        alg.stage_limiter!, alg.step_limiter!, alg.thread
    )
end

get_fsalfirstlast(cache::Tsit5Cache, u) = (cache.k1, cache.k7)

OrdinaryDiffEqCore.batched_fsal(cache::Tsit5Cache) = get_fsalfirstlast(cache, cache.u)

function OrdinaryDiffEqCore.batched_cache(integrator::OrdinaryDiffEqCore.BatchedODEIntegrator, alg::Tsit5, linsolve)
    (; u, uprev, t, dt, f, p, opts) = integrator
    alg.stage_limiter! === trivial_limiter! && alg.step_limiter! === trivial_limiter! ||
        throw(ArgumentError("Batched Tsit5 steps require the default stage and step limiters."))
    T = eltype(u)
    return alg_cache(
        alg, u, u, T, T, eltype(t.values), uprev, uprev, f, t, dt,
        opts.reltol, p, false, Val(true), nothing
    )
end

function alg_cache(
        alg::Tsit5, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    return Tsit5ConstantCache()
end
