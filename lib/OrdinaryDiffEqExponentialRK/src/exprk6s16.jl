const _EXPRK6S16_C = (
    1 // 2,
    1 // 2,
    1 // 3,
    1 // 2,
    1 // 5,
    1 // 4,
    1 // 2,
    1 // 5,
    1 // 4,
    1 // 3,
    1 // 2,
    1 // 5,
    1 // 4,
    1 // 3,
    1 // 1,
)

_exprk6s16_phi(z, k) = phi(z, k)
function _exprk6s16_phi(z::Number, k)
    iszero(z) || return phi(z, k)
    return [one(z) / factorial(q) for q in 0:k]
end

function expRK_operators(::ExpRK6s16, dt, A)
    nodes = (1 // 2, 1 // 3, 1 // 5, 1 // 4, 1 // 1)
    # All internal stages use at most phi_5; only the endpoint needs phi_6.
    bundles = ntuple(i -> _exprk6s16_phi(nodes[i] * dt * A, i == 5 ? 6 : 5), 5)
    return ntuple(16) do i
        c = i == 16 ? 1 // 1 : _EXPRK6S16_C[i]
        bundles[findfirst(==(c), nodes)]
    end
end

function _exprk6s16_check_split(f)
    isa(f, SplitFunction) ||
        throw(ArgumentError("Caching can only be used with SplitFunction"))
    return nothing
end

function _exprk6s16_check_operator(f)
    if f isa SplitFunction && !isconstant(f.f1.f)
        throw(ArgumentError("ExpRK6s16 requires a constant split linear operator"))
    end
    return nothing
end

mutable struct ExpRK6s16ConstantCache{OpType, FType, tType} <: ExpRKConstantCache
    ops::OpType
    uf::FType
    dtcache::tType
end

function alg_cache(
        alg::ExpRK6s16,
        u,
        rate_prototype,
        ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits},
        uprev,
        uprev2,
        f,
        t,
        dt,
        reltol,
        p,
        calck,
        ::Val{false},
        verbose,
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    _exprk6s16_check_operator(f)
    ops =
        alg.krylov ? nothing :
        begin
            _exprk6s16_check_split(f)
            expRK_operators(alg, dt, _expRK_linear_operator(f))
        end
    uf =
        isa(f, SplitFunction) || SciMLBase.has_jac(f) ? nothing :
        UDerivativeWrapper(f, t, p)
    return ExpRK6s16ConstantCache(ops, uf, dt)
end

@cache mutable struct ExpRK6s16Cache{uType, rateType, JCType, FType, JType, OpType, KsType, tType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    g1::rateType
    Au::rateType
    du1::rateType
    Ds::Vector{rateType}
    jac_config::JCType
    uf::FType
    J::JType
    ops::OpType
    KsCache::KsType
    dtcache::tType
end

function alg_cache(
        alg::ExpRK6s16,
        u,
        rate_prototype,
        ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits},
        uprev,
        uprev2,
        f,
        t,
        dt,
        reltol,
        p,
        calck,
        ::Val{true},
        verbose,
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    _exprk6s16_check_operator(f)
    alg.krylov || _exprk6s16_check_split(f)
    tmp, dz = (zero(u) for _ in 1:2)
    rtmp, g1, Au, du1 = (zero(rate_prototype) for _ in 1:4)
    Ds = [zero(rate_prototype) for _ in 1:15]
    uf, jac_config, J, ops, KsCache =
        alg_cache_expRK(alg, u, uEltypeNoUnits, uprev, f, t, dt, p, du1, tmp, dz, (6,))
    return ExpRK6s16Cache(
        u,
        uprev,
        tmp,
        dz,
        rtmp,
        g1,
        Au,
        du1,
        Ds,
        jac_config,
        uf,
        J,
        ops,
        KsCache,
        dt,
    )
end

function initialize!(integrator, cache::ExpRK6s16ConstantCache)
    invoke(initialize!, Tuple{Any, ExpRKConstantCache}, integrator, cache)
    if integrator.f isa SplitFunction
        integrator.stats.nf2 += 1
    end
    return nothing
end

function initialize!(integrator, cache::ExpRK6s16Cache)
    invoke(initialize!, Tuple{Any, ExpRKCache}, integrator, cache)
    if integrator.f isa SplitFunction
        integrator.stats.nf2 += 1
    end
    return nothing
end

@inline function _exprk6s16_coefficients(c, others, order; scaled = one(c))
    denominator = c * prod(c - other for other in others)
    numerator = if order == 4
        (prod(others), -2sum(others), 6)
    elseif order == 5
        (
            -prod(others),
            2sum(
                others[i] * others[j] for i in eachindex(others) for
                    j in (i + 1):length(others)
            ),
            -6sum(others),
            24,
        )
    else
        (
            prod(others),
            -2sum(
                others[i] * others[j] * others[k] for i in eachindex(others) for
                    j in (i + 1):length(others) for k in (j + 1):length(others)
            ),
            6sum(
                others[i] * others[j] for i in eachindex(others) for
                    j in (i + 1):length(others)
            ),
            -24sum(others),
            120,
        )
    end
    return [scaled^q * numerator[q - 1] / denominator for q in 2:order]
end

_exprk6s16_node(stage, dt) = stage == 16 ? one(dt) : _EXPRK6S16_C[stage]

function _exprk6s16_stage(stage_state, uprev, F1, stage, terms, phi_action, dt)
    c = _exprk6s16_node(stage, dt)
    u = uprev + dt * c * phi_action(F1, stage, 1)
    for (D, coefficients) in terms
        for (index, coefficient) in enumerate(coefficients)
            u += dt * coefficient * phi_action(D, stage, index + 1)
        end
    end
    return stage_state(u)
end

function _exprk6s16_terms(Ds, stage)
    c = _EXPRK6S16_C
    if stage == 1
        return ()
    elseif stage in 2:3
        return [(Ds[1], [c[stage]^2 / c[1]])]
    elseif stage in 4:6
        sources = (2, 3)
        return [
            (
                Ds[j],
                [
                    -c[stage]^2 * c[k] / (c[j] * (c[j] - c[k])),
                    2c[stage]^3 / (c[j] * (c[j] - c[k])),
                ],
            ) for j in sources for k in sources if j != k
        ]
    elseif stage in 7:10
        sources = 4:6
        return [
            (
                Ds[j],
                _exprk6s16_coefficients(
                    c[j],
                    [c[k] for k in sources if k != j],
                    4;
                    scaled = c[stage],
                ),
            ) for j in sources
        ]
    elseif stage in 11:15
        sources = 7:10
        return [
            (
                Ds[j],
                _exprk6s16_coefficients(
                    c[j],
                    [c[k] for k in sources if k != j],
                    5;
                    scaled = c[stage],
                ),
            ) for j in sources
        ]
    end
    return [
        (Ds[j], _exprk6s16_coefficients(c[j], [c[k] for k in 11:15 if k != j], 6)) for
            j in 11:15
    ]
end

function _exprk6s16_step(stage_state, uprev, F1, nonlinear, A, alg, integrator, dt, t, Ds, g1, ops)
    phi_action = if alg.krylov && size(A) == ()
        a = convert(Number, A)
        (v, stage, q) -> _exprk6s16_phi(_exprk6s16_node(stage, dt) * dt * a, q)[q + 1] * v
    elseif alg.krylov
        kwargs = (
            m = min(alg.m, size(A, 1)),
            opnorm = integrator.opts.internalopnorm,
            iop = alg.iop,
        )
        (v, stage, q) -> iszero(v) ? zero(v) : @view(
                phiv(_exprk6s16_node(stage, dt) * dt, A, v, q; kwargs...)[
                    :,
                    q + 1,
                ]
            )
    else
        (v, stage, q) -> ops[stage][q + 1] * v
    end
    for stage in 1:15
        U = _exprk6s16_stage(
            stage_state,
            uprev,
            F1,
            stage,
            _exprk6s16_terms(Ds, stage),
            phi_action,
            dt,
        )
        Ds[stage] = nonlinear(U, t + _EXPRK6S16_C[stage] * dt) - g1
    end
    return _exprk6s16_stage(stage_state, uprev, F1, 16, _exprk6s16_terms(Ds, 16), phi_action, dt)
end

function perform_step!(integrator, cache::ExpRK6s16ConstantCache, repeat_step = false)
    (; t, dt, uprev, f, p) = integrator
    A = isa(f, SplitFunction) ? f.f1.f : calc_J(integrator, cache)
    alg = unwrap_alg(integrator, true)
    update_expRK_operators!(cache, alg, f, dt)
    F1 = integrator.fsalfirst
    nonlinear = (u, time) -> _compute_nl(f, u, p, time, A)
    g1 = nonlinear(uprev, t)
    Ds = Vector{typeof(g1)}(undef, 15)
    stage_state = result -> oftype(uprev, result)
    u = _exprk6s16_step(stage_state, uprev, F1, nonlinear, A, alg, integrator, dt, t, Ds, g1, cache.ops)
    if isa(f, SplitFunction)
        # Base nonlinear term, 15 stages, and the endpoint split evaluation.
        integrator.stats.nf2 += 17
    else
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 16)
    end
    integrator.fsallast = f(u, p, t + dt)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    return integrator.u = u
end

function perform_step!(integrator, cache::ExpRK6s16Cache, repeat_step = false)
    (; t, dt, uprev, u, f, p) = integrator
    (; g1, Au, J, Ds, tmp) = cache
    A = isa(f, SplitFunction) ? f.f1.f : (calc_J!(J, integrator, cache); J)
    alg = unwrap_alg(integrator, true)
    update_expRK_operators!(cache, alg, f, dt)
    F1 = integrator.fsalfirst
    _compute_nl!(g1, f, uprev, p, t, A, Au)
    nonlinear = function (state, time)
        G = zero(g1)
        _compute_nl!(G, f, state, p, time, A, Au)
        return G
    end
    stage_state = result -> (tmp .= result)
    result = _exprk6s16_step(stage_state, uprev, F1, nonlinear, A, alg, integrator, dt, t, Ds, g1, cache.ops)
    u .= result
    if isa(f, SplitFunction)
        integrator.stats.nf2 += 17
    else
        OrdinaryDiffEqCore.increment_nf!(integrator.stats, 16)
    end
    f(integrator.fsallast, u, p, t + dt)
    return OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
end
