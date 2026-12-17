@cache struct ExplicitTaylor2Cache{
        uType, rateType, uNoUnitsType, taylorUType, taylorRateType, StageLimiter,
        StepLimiter, Thread,
    } <: OrdinaryDiffEqMutableCache
    u::uType
    uprev::uType
    k1::rateType
    k2::rateType
    k3::rateType
    utilde::uType
    tmp::uType
    atmp::uNoUnitsType
    taylor_u::taylorUType
    taylor_du::taylorRateType
    stage_limiter!::StageLimiter
    step_limiter!::StepLimiter
    thread::Thread
end

function alg_cache(
        alg::ExplicitTaylor2, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    k1 = zero(rate_prototype)
    k2 = zero(rate_prototype)
    k3 = zero(rate_prototype)
    utilde = zero(u)
    atmp = similar(u, uEltypeNoUnits)
    recursivefill!(atmp, false)
    tmp = zero(u)
    taylor_u = taylor_buffer(u, k1)
    taylor_du = taylor_buffer(k3, k2)
    return ExplicitTaylor2Cache(
        u, uprev, k1, k2, k3, utilde, tmp, atmp, taylor_u, taylor_du,
        alg.stage_limiter!, alg.step_limiter!, alg.thread
    )
end
# `@cache` only puts fields typed `uType`/`rateType`/... into `full_cache`, so the
# structured Taylor work arrays are resized through the non-user cache hook.
function resize_non_user_cache!(integrator::ODEIntegrator, cache::ExplicitTaylor2Cache, i::Int)
    cache.taylor_u === nothing || resize!(cache.taylor_u, i)
    cache.taylor_du === nothing || resize!(cache.taylor_du, i)
    return nothing
end

struct ExplicitTaylor2ConstantCache <: OrdinaryDiffEqConstantCache end
function alg_cache(
        alg::ExplicitTaylor2, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    return ExplicitTaylor2ConstantCache()
end
# FSAL currently not used, providing dummy implementation to satisfy the interface
get_fsalfirstlast(cache::ExplicitTaylor2Cache, u) = (cache.k1, cache.k1)

@cache struct ExplicitTaylorCache{
        P, jetType, uType, taylorType, coeffType, uNoUnitsType, StageLimiter,
        StepLimiter, Thread,
    } <: OrdinaryDiffEqMutableCache
    order::Val{P}
    jet::jetType
    coeffs::coeffType
    u::uType
    uprev::uType
    utaylor::taylorType
    utilde::uType
    tmp::uType
    atmp::uNoUnitsType
    stage_limiter!::StageLimiter
    step_limiter!::StepLimiter
    thread::Thread
end

function alg_cache(
        alg::ExplicitTaylor{P}, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {P, uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    _, jet_iip = build_jet(f, p, alg.order, u)
    utaylor = TaylorDiff.make_seed(u, zero(u), alg.order)
    coeffs = Vector{eltype(u)}(undef, length(u) * (P + 1))
    utilde = zero(u)
    atmp = similar(u, uEltypeNoUnits)
    recursivefill!(atmp, false)
    tmp = zero(u)
    return ExplicitTaylorCache(
        alg.order, jet_iip, coeffs, u, uprev, utaylor, utilde, tmp, atmp,
        alg.stage_limiter!, alg.step_limiter!, alg.thread
    )
end

get_fsalfirstlast(cache::ExplicitTaylorCache, u) = (nothing, nothing)

struct ExplicitTaylorConstantCache{P, taylorType, uType, tType} <:
    OrdinaryDiffEqConstantCache
    order::Val{P}
    jet::FunctionWrapper{taylorType, Tuple{uType, tType}}
end
function alg_cache(
        alg::ExplicitTaylor{P}, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {P, uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    if u isa AbstractArray
        jet, _ = build_jet(f, p, alg.order, u)
    else
        jet = build_jet(f, p, alg.order)
    end
    utaylor = TaylorDiff.make_seed(u, zero(u), alg.order)
    jet_wrapped = FunctionWrapper{typeof(utaylor), Tuple{typeof(u), typeof(t)}}(jet)
    return ExplicitTaylorConstantCache(alg.order, jet_wrapped)
end

@cache struct ExplicitTaylorAdaptiveOrderCache{
        P, Q,
        tType, uType, taylorType, coeffType, uNoUnitsType, StageLimiter, StepLimiter,
        Thread,
    } <: OrdinaryDiffEqMutableCache
    min_order::Val{P}
    max_order::Val{Q}
    current_order::Base.RefValue{Int}
    jets::Vector{FunctionWrapper{Nothing, Tuple{taylorType, coeffType, uType, tType}}}
    coeffs::Vector{coeffType}
    u::uType
    uprev::uType
    utaylor::taylorType
    utilde::uType
    tmp::uType
    atmp::uNoUnitsType
    stage_limiter!::StageLimiter
    step_limiter!::StepLimiter
    thread::Thread
end
function alg_cache(
        alg::ExplicitTaylorAdaptiveOrder, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    min_order_value, max_order_value = order_window(alg)
    utaylor = TaylorDiff.make_seed(u, zero(u), alg.max_order)
    coeffType = Vector{eltype(u)}
    jets = FunctionWrapper{
        Nothing, Tuple{typeof(utaylor), coeffType, typeof(u), typeof(t)},
    }[]
    coeffs = coeffType[]
    # every order shares the single `max_order` buffer, so the jets have to fill it
    for order in min_order_value:max_order_value
        jet_iip = build_jet(f, p, Val(order), u, alg.max_order)[2]
        push!(jets, jet_iip)
        push!(coeffs, coeffType(undef, length(u) * (order + 1)))
    end
    utilde = zero(u)
    atmp = similar(u, uEltypeNoUnits)
    recursivefill!(atmp, false)
    tmp = zero(u)
    current_order = Ref(max_order_value - 1)
    return ExplicitTaylorAdaptiveOrderCache(
        alg.min_order, alg.max_order, current_order,
        jets, coeffs, u, uprev, utaylor, utilde, tmp, atmp,
        alg.stage_limiter!, alg.step_limiter!, alg.thread
    )
end

get_fsalfirstlast(cache::ExplicitTaylorAdaptiveOrderCache, u) = (nothing, nothing)

struct ExplicitTaylorAdaptiveOrderConstantCache{
        P, Q, taylorType, uType, tType,
    } <: OrdinaryDiffEqConstantCache
    min_order::Val{P}
    max_order::Val{Q}
    current_order::Base.RefValue{Int}
    jets::Vector{FunctionWrapper{taylorType, Tuple{uType, tType}}}
end
function alg_cache(
        alg::ExplicitTaylorAdaptiveOrder, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    min_order_value, max_order_value = order_window(alg)
    utaylor = TaylorDiff.make_seed(u, zero(u), alg.max_order) # not used, but needed for type
    jets = FunctionWrapper{typeof(utaylor), Tuple{typeof(u), typeof(t)}}[]
    # the wrapper's return type is pinned at `max_order`, so the jets have to match it
    for order in min_order_value:max_order_value
        if u isa AbstractArray
            jet, _ = build_jet(f, p, Val(order), u, alg.max_order)
        else
            jet = build_jet(f, p, Val(order), nothing, alg.max_order)
        end
        push!(jets, jet)
    end
    current_order = Ref(max_order_value - 1)
    return ExplicitTaylorAdaptiveOrderConstantCache(
        alg.min_order, alg.max_order, current_order, jets
    )
end
