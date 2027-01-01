#################################################
# Classical ExpRK method caches
abstract type ExpRKCache <: OrdinaryDiffEqMutableCache end
abstract type ExpRKConstantCache <: OrdinaryDiffEqConstantCache end
get_fsalfirstlast(cache::ExpRKCache, u) = (zero(cache.rtmp), zero(cache.rtmp))

# Precomputation of exponential-like operators
"""
    expRK_operators(alg, dt, A) -> ops

Compute operator(s) for an ExpRK algorithm. `dt` is the time step and `A` is
the matrix form of the linear operator (from either a linear problem or a
SplitODEProblem). All ExpRK methods that use caching operators should implement
this method.
"""
function expRK_operators(alg::ExponentialAlgorithm, dt, A)
    error("$alg does not support caching operators at the moment.")
end
expRK_operators(::LawsonEuler, dt, A) = exp(dt * A)
expRK_operators(::NorsettEuler, dt, A) = phi(dt * A, 1)[2]
function expRK_operators(::ETDRK2, dt, A)
    P = phi(dt * A, 2)
    return P[2], P[3] # ϕ1(hA), ϕ2(hA)
end
function expRK_operators(::ETDRK3, dt, A)
    Phalf = phi(dt / 2 * A, 1)
    A21 = 0.5Phalf[2]
    P = phi(dt * A, 3)
    phi1, phi2, phi3 = P[2], P[3], P[4]
    A3 = phi1
    B1 = 4phi3 - 3phi2 + phi1
    B2 = -8phi3 + 4phi2
    B3 = 4phi3 - phi2
    return A21, A3, B1, B2, B3
end
function expRK_operators(::ETDRK4, dt, A)
    P = phi(dt * A, 3)
    Phalf = phi(dt / 2 * A, 1)
    A21 = 0.5Phalf[2] # A32 = A21
    A41 = (dt / 4 * A) * Phalf[2]^2
    A43 = Phalf[2]
    B1 = P[2] - 3P[3] + 4P[4]
    B2 = 2P[3] - 4P[4] # B3 = B2
    B4 = -P[3] + 4P[4]
    return A21, A41, A43, B1, B2, B4
end
function expRK_operators(::HochOst4, dt, A)
    P = phi(dt * A, 3)
    Phalf = phi(dt / 2 * A, 3)
    A21 = 0.5Phalf[2]
    A31 = A21 - Phalf[3]
    A32 = Phalf[3]
    A41 = P[2] - 2P[3]
    A42 = P[3]
    A52 = 0.5Phalf[3] - P[4] + 0.25P[3] - 0.5Phalf[4]
    A54 = 0.25Phalf[3] - A52
    A51 = 0.5Phalf[2] - 2A52 - A54
    B1 = P[2] - 3P[3] + 4P[4]
    B4 = -P[3] + 4P[4]
    B5 = 4P[3] - 8P[4]
    return A21, A31, A32, A41, A42, A51, A52, A54, B1, B4, B5
end
function expRK_operators(::ERK32ZB, dt, A)
    P = phi(dt * A, 3)
    Ph = phi(dt * A / 2, 3)
    Pq = phi(3 * dt * A / 4, 2)
    A21 = (1 // 2) * Ph[2]
    A31 = -(3 // 8) * Ph[3] + (3 // 4) * Pq[2] - (9 // 8) * Pq[3]
    A32 = (3 // 8) * Ph[3] + (9 // 8) * Pq[3]
    B1 = P[2] - (19 // 12) * P[3] + (1 // 12) * P[4]
    B2 = (3 // 4) * P[3] - (1 // 4) * P[4]
    B3 = (5 // 6) * P[3] + (1 // 6) * P[4]
    # weights of the high minus the low order estimate, so the error estimate is
    # formed without building the second solution
    E1 = -(11 // 18) * P[2] - (7 // 3) * P[3] + (1353 // 70) * P[4] -
        (9 // 14) * Ph[2] - (1 // 12) * Ph[3] - (11 // 30) * Ph[4] -
        (7 // 6) * Pq[2] - (2 // 7) * Pq[3]
    E2 = (1 // 9) * P[2] + (5 // 4) * P[3] - (5 // 12) * P[4] +
        (1 // 3) * Ph[3] - (1 // 6) * Ph[4] + (1 // 6) * Pq[2] + (1 // 7) * Pq[3]
    E3 = -(2 // 3) * P[2] + (1 // 2) * P[3] + (1 // 6) * P[4] +
        (1 // 7) * Ph[2] + (1 // 5) * Ph[4] + (1 // 2) * Pq[2] + (1 // 7) * Pq[3]
    E4 = (7 // 6) * P[2] + (7 // 12) * P[3] - (2671 // 140) * P[4] +
        (1 // 2) * Ph[2] - (1 // 4) * Ph[3] + (1 // 3) * Ph[4] + (1 // 2) * Pq[2]
    return A21, A31, A32, B1, B2, B3, E1, E2, E3, E4
end
function expRK_operators(::ERK43ZB, dt, A)
    P = phi(dt * A, 3)
    Ph = phi(dt * A / 2, 3)
    Ps = phi(dt * A / 6, 2)
    A21 = (1 // 6) * Ps[2]
    A31 = (1 // 2) * Ph[2] - (3 // 2) * Ph[3] - (1 // 2) * Ps[3]
    A32 = (3 // 2) * Ph[3] + (1 // 2) * Ps[3]
    A41 = -(19 // 90) * P[2] + (1 // 6) * Ph[2] - (11 // 6) * Ph[3] -
        (2 // 5) * Ph[4] - (1 // 3) * Ps[2] - (41 // 18) * Ps[3]
    A42 = (19 // 60) * P[2] + (1 // 2) * Ph[2] + 2 * Ph[3] + (3 // 5) * Ph[4] +
        (1 // 2) * Ps[2] + (13 // 6) * Ps[3]
    A43 = -(19 // 180) * P[2] - (1 // 6) * Ph[2] - (1 // 6) * Ph[3] -
        (1 // 5) * Ph[4] - (1 // 6) * Ps[2] + (1 // 9) * Ps[3]
    A51 = (71 // 90) * P[2] - 8 * P[3] + 24 * P[4] - (1 // 3) * Ph[2] -
        (7 // 3) * Ph[3] + (58 // 5) * Ph[4] - (1 // 3) * Ps[2] + (2 // 9) * Ps[3]
    A52 = (19 // 60) * P[2] + 9 * P[3] - 36 * P[4] + (1 // 2) * Ph[2] +
        (7 // 2) * Ph[3] - (87 // 5) * Ph[4] + (1 // 2) * Ps[2] - (1 // 3) * Ps[3]
    A53 = -(19 // 180) * P[2] - 2 * P[3] + 18 * P[4] - (1 // 6) * Ph[2] -
        (13 // 6) * Ph[3] + (44 // 5) * Ph[4] - (1 // 6) * Ps[2] + (1 // 9) * Ps[3]
    A54 = P[3] - 6 * P[4] + Ph[3] - 3 * Ph[4]
    B1 = P[2] - (67 // 9) * P[3] + (52 // 3) * P[4]
    B2 = 8 * P[3] - 24 * P[4]
    B3 = -(11 // 9) * P[3] + (26 // 3) * P[4]
    B4 = (7 // 9) * P[3] - (10 // 3) * P[4]
    B5 = -(1 // 9) * P[3] + (4 // 3) * P[4]
    # weights of the high minus the low order estimate
    E1 = (19 // 90) * P[2] + (5 // 9) * P[3] - (20 // 3) * P[4] +
        (1 // 3) * Ph[2] + (7 // 3) * Ph[3] - (58 // 5) * Ph[4] +
        (1 // 3) * Ps[2] - (2 // 9) * Ps[3]
    E2 = -(19 // 60) * P[2] - P[3] + 12 * P[4] - (1 // 2) * Ph[2] -
        (7 // 2) * Ph[3] + (87 // 5) * Ph[4] - (1 // 2) * Ps[2] + (1 // 3) * Ps[3]
    E3 = (19 // 180) * P[2] + (7 // 9) * P[3] - (28 // 3) * P[4] +
        (1 // 6) * Ph[2] + (13 // 6) * Ph[3] - (44 // 5) * Ph[4] +
        (1 // 6) * Ps[2] - (1 // 9) * Ps[3]
    E4 = -(2 // 9) * P[3] + (8 // 3) * P[4] - Ph[3] + 3 * Ph[4]
    E5 = B5
    return A21, A31, A32, A41, A42, A43, A51, A52, A53, A54,
        B1, B2, B3, B4, B5, E1, E2, E3, E4, E5
end
function expRK_operators(::Friedli, dt, A)
    P = phi(dt * A, 3)
    Phalf = phi(dt / 2 * A, 2)
    A21 = 0.5 * Phalf[2]
    A31 = A21 - 0.5 * Phalf[3]
    A32 = 0.5 * Phalf[3]
    A41 = P[2] - 2 * P[3]
    A42 = (-26 // 25) * P[2] + (2 // 25) * P[3]
    A43 = (26 // 25) * P[2] + (48 // 25) * P[3]
    B1 = P[2] - 3 * P[3] + 4 * P[4]
    B3 = 4 * P[3] - 8 * P[4]
    B4 = -P[3] + 4 * P[4]
    return A21, A31, A32, A41, A42, A43, B1, B3, B4
end
function expRK_operators(::Krogstad, dt, A)
    P = phi(dt * A, 3)
    Phalf = phi(dt / 2 * A, 2)
    A21 = 0.5 * Phalf[2]
    A31 = A21 - Phalf[3]
    A32 = Phalf[3]
    A41 = P[2] - 2 * P[3]
    A43 = 2 * P[3]
    B1 = P[2] - 3 * P[3] + 4 * P[4]
    B2 = 2 * P[3] - 4 * P[4] # B3 = B2
    B4 = -P[3] + 4 * P[4]
    return A21, A31, A32, A41, A43, B1, B2, B4
end

# Unified constructor for constant caches
for (Alg, Cache) in [
        (:LawsonEuler, :LawsonEulerConstantCache),
        (:NorsettEuler, :NorsettEulerConstantCache),
        (:ETDRK2, :ETDRK2ConstantCache),
        (:ETDRK3, :ETDRK3ConstantCache),
        (:ETDRK4, :ETDRK4ConstantCache),
        (:HochOst4, :HochOst4ConstantCache),
        (:Friedli, :FriedliConstantCache),
        (:Krogstad, :KrogstadConstantCache),
    ]
    @eval struct $Cache{opType, FType} <: ExpRKConstantCache
        ops::opType # precomputed operators
        uf::FType   # derivative wrapper
    end

    @eval function alg_cache(
            alg::$Alg, u, rate_prototype, ::Type{uEltypeNoUnits},
            ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev,
            uprev2, f, t, dt, reltol, p, calck,
            ::Val{false}, verbose
        ) where {
            uEltypeNoUnits, uBottomEltypeNoUnits,
            tTypeNoUnits,
        }
        if alg.krylov
            ops = nothing # no caching
        else
            isa(f, SplitFunction) ||
                throw(ArgumentError("Caching can only be used with SplitFunction"))
            A = size(f.f1.f) == () ? convert(Number, f.f1.f) :
                convert(AbstractMatrix, f.f1.f)
            ops = expRK_operators(alg, dt, A)
        end
        if isa(f, SplitFunction) || SciMLBase.has_jac(f)
            uf = nothing
        else
            uf = UDerivativeWrapper(f, t, p)
        end
        return $Cache(ops, uf)
    end
end

"""
    _cached_ishermitian(f) -> Union{Bool, Nothing}

Symmetry of the ExpRK linear operator, or `nothing` when it cannot safely be cached.

`arnoldi!` takes `ishermitian` as a keyword argument whose default is
`LinearAlgebra.ishermitian(A)`, so the property is re-derived on *every* call -- five times per
`ETDRK4` step. For a sparse symmetric operator that check is a full `O(nnz)` scan (it can only
exit early on finding an asymmetry), costing roughly 10% of a Krylov build at `m = 15`.

Caching a *value* -- "are these entries symmetric?" -- is only accurate while the entries cannot
change, and what licenses that is `isconstant(A)`, only that. Being split does not: a
`SplitFunction`'s linear part is an operator like any other, free to depend on `u`, `p` and `t`,
and evaluating the split right-hand side runs `update_coefficients!` on it, so its entries can
change from one step to the next -- symmetric at `t = 0` and not afterwards, say. The
`SplitFunction` test only picks out *which* object `A` is: `f.f1.f`, as against a Jacobian that
`calc_J!` overwrites every step and that could never be cached at all.

The gate is conservative because the error is asymmetric. A stale `false` merely costs
performance -- `arnoldi!` runs full Arnoldi. A stale `true` sends it to `lanczos!`, whose
three-term recurrence is valid only for symmetric operators, and the result is *silently wrong*.
So anything not `isconstant` returns `nothing`, and `arnoldi!` derives the flag itself on every
call, exactly as before.

Not covered: mutating the underlying array in place through a reference held outside the solver
without going through `update_coefficients!`. That is outside the SciMLOperators contract and is
already unsupported here -- the `krylov = false` path precomputes `expRK_operators(alg, dt, A)`
once at cache construction and would ignore such a change entirely.
"""
function _cached_ishermitian(f)
    # Not a fixedness test: it says `A` is `f.f1.f` rather than a per-step Jacobian.
    isa(f, SplitFunction) || return nothing
    A = f.f1.f
    isconstant(A) || return nothing
    # `A` is usually a `MatrixOperator` rather than a bare `AbstractMatrix`, so do not require
    # the latter -- just ask whether `ishermitian` is defined for it, as `arnoldi!` would.
    applicable(ishermitian, A) || return nothing
    return ishermitian(A)
end

"""
    _arnoldi_kwargs(alg, A, integrator, herm)

Keyword bundle shared by the `arnoldi!` calls within one `perform_step!`.

`herm` is the flag cached by [`_cached_ishermitian`](@ref), or `nothing` when it could not be
cached, in which case it is derived here exactly as `arnoldi!` would have. The returned
`NamedTuple` always has the same shape, so the call sites stay type-stable.
"""
@inline function _arnoldi_kwargs(alg, A, integrator, herm)
    ish = herm === nothing ? ishermitian(A) : herm
    return (
        m = min(alg.m, size(A, 1)),
        opnorm = integrator.opts.internalopnorm,
        iop = alg.iop,
        ishermitian = ish,
    )
end

"""
    alg_cache_expRK(alg, u, uEltypeNoUnits, uprev, f, t, dt, p, du1, tmp, dz, plist)

Construct the non-standard caches (not uType or rateType) for ExpRK integrators.

`plist` is a list of integers each corresponding to the order of a `phiv(!)`
call in `perform_step!`.
"""
function alg_cache_expRK(
        alg::ExponentialAlgorithm, u, ::Type{uEltypeNoUnits},
        uprev, f, t, dt, p, du1, tmp, dz, plist
    ) where {uEltypeNoUnits}
    n = length(u)
    T = eltype(u)
    # Allocate cache for ForwardDiff
    if isa(f, SplitFunction) || SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    # Allocate cache for the Jacobian
    if isa(f, SplitFunction)
        J = nothing
    elseif SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), n, n)
    end
    if alg.krylov
        ops = nothing # no caching
        # Build up caches used by Krylov phiv
        m = min(alg.m, n)
        Ks = KrylovSubspace{T}(n, m)
        phiv_cache = PhivCache(u, m, maximum(plist))
        ws = [Matrix{T}(undef, n, plist[i] + 1) for i in 1:length(plist)]
        KsCache = (Ks, phiv_cache, ws, _cached_ishermitian(f))
    else
        KsCache = nothing
        # Precompute the operators
        A = size(f.f1.f) == () ? convert(Number, f.f1.f) : convert(AbstractMatrix, f.f1.f)
        ops = expRK_operators(alg, dt, A)
    end
    return uf, jac_config, J, ops, KsCache
end

@cache struct LawsonEulerCache{uType, rateType, JCType, FType, JType, expType, KsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    G::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    exphA::expType
    KsCache::KsType
end

function alg_cache(
        alg::LawsonEuler, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                            # uType caches
    rtmp, G, du1 = (zero(rate_prototype) for i in 1:3)             # rateType caches
    # other caches
    # This is different from other ExpRK integrators because LawsonEuler only
    # needs expv.
    n = length(u)
    T = eltype(u)
    # Allocate caches for ForwardDiff
    if isa(f, SplitFunction) || SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    # Allocate cache for the Jacobian
    if isa(f, SplitFunction)
        J = nothing
    elseif SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), n, n)
    end
    if alg.krylov
        exphA = nothing # no caching
        m = min(alg.m, n)
        Ks = KrylovSubspace{T}(n, m)
        expv_cache = ExpvCache{T}(m)
        KsCache = (Ks, expv_cache)
    else
        KsCache = nothing
        A = size(f.f1.f) == () ? convert(Number, f.f1.f) : convert(AbstractMatrix, f.f1.f)
        exphA = expRK_operators(alg, dt, A)
    end
    return LawsonEulerCache(u, uprev, tmp, dz, rtmp, G, du1, jac_config, uf, J, exphA, KsCache)
end

@cache struct NorsettEulerCache{uType, rateType, JCType, FType, JType, expType, KsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    G::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    phihA::expType
    KsCache::KsType
end

function alg_cache(
        alg::NorsettEuler, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                # uType caches
    rtmp, G, du1 = (zero(rate_prototype) for i in 1:3) # rateType caches
    plist = (1,)
    uf, jac_config,
        J,
        phihA,
        KsCache = alg_cache_expRK(
        alg, u, uEltypeNoUnits, uprev, f, t,
        dt, p, du1, tmp, dz, plist
    ) # other caches
    return NorsettEulerCache(u, uprev, tmp, dz, rtmp, G, du1, jac_config, uf, J, phihA, KsCache)
end

@cache struct ETDRK2Cache{uType, rateType, JCType, FType, JType, opType, KsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    F2::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    ops::opType
    KsCache::KsType
end

function alg_cache(
        alg::ETDRK2, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                 # uType caches
    rtmp, F2, du1 = (zero(rate_prototype) for i in 1:3) # rateType caches
    plist = (2, 2)
    uf, jac_config,
        J,
        ops,
        KsCache = alg_cache_expRK(
        alg, u, uEltypeNoUnits, uprev, f, t,
        dt, p, du1, tmp, dz, plist
    ) # other caches
    return ETDRK2Cache(u, uprev, tmp, dz, rtmp, F2, du1, jac_config, uf, J, ops, KsCache)
end

@cache struct ETDRK3Cache{uType, rateType, JCType, FType, JType, opType, KsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    Au::rateType
    F2::rateType
    F3::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    ops::opType
    KsCache::KsType
end

function alg_cache(
        alg::ETDRK3, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                         # uType caches
    rtmp, Au, F2, F3, du1 = (zero(rate_prototype) for i in 1:5) # rateType caches
    plist = (1, 3, 3, 3)
    uf, jac_config,
        J,
        ops,
        KsCache = alg_cache_expRK(
        alg, u, uEltypeNoUnits, uprev, f, t,
        dt, p, du1, tmp, dz, plist
    ) # other caches
    return ETDRK3Cache(u, uprev, tmp, dz, rtmp, Au, F2, F3, du1, jac_config, uf, J, ops, KsCache)
end

@cache struct ETDRK4Cache{uType, rateType, JCType, FType, JType, opType, KsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    Au::rateType
    F2::rateType
    F3::rateType
    F4::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    ops::opType
    KsCache::KsType
end

function alg_cache(
        alg::ETDRK4, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                             # uType caches
    rtmp, Au, F2, F3, F4, du1 = (zero(rate_prototype) for i in 1:6) # rateType caches
    plist = (1, 1, 3, 3, 3, 3)
    uf, jac_config,
        J,
        ops,
        KsCache = alg_cache_expRK(
        alg, u, uEltypeNoUnits, uprev, f, t,
        dt, p, du1, tmp, dz, plist
    ) # other caches
    return ETDRK4Cache(
        u, uprev, tmp, dz, rtmp, Au, F2, F3, F4, du1, jac_config, uf, J, ops,
        KsCache
    )
end

@cache struct HochOst4Cache{uType, rateType, JCType, FType, JType, opType, KsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    Au::rateType
    F2::rateType
    F3::rateType
    F4::rateType
    F5::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    ops::opType
    KsCache::KsType
end

function alg_cache(
        alg::HochOst4, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                                        # uType caches
    rtmp, rtmp2, Au, F2, F3, F4, F5, du1 = (zero(rate_prototype) for i in 1:8) # rateType caches
    plist = (3, 3, 3, 3, 3, 3, 3, 3, 3)
    uf, jac_config,
        J,
        ops,
        KsCache = alg_cache_expRK(
        alg, u, uEltypeNoUnits, uprev, f, t,
        dt, p, du1, tmp, dz, plist
    ) # other caches
    return HochOst4Cache(
        u, uprev, tmp, dz, rtmp, rtmp2, Au, F2, F3, F4, F5, du1, jac_config, uf,
        J, ops, KsCache
    )
end

@cache struct FriedliCache{uType, rateType, JCType, FType, JType, opType, KsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    Au::rateType
    F2::rateType
    F3::rateType
    F4::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    ops::opType
    KsCache::KsType
end

function alg_cache(
        alg::Friedli, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                                        # uType caches
    rtmp, rtmp2, Au, F2, F3, F4, du1 = (zero(rate_prototype) for i in 1:7) # rateType caches
    plist = (2, 2, 3, 2, 3, 3)
    uf, jac_config,
        J,
        ops,
        KsCache = alg_cache_expRK(
        alg, u, uEltypeNoUnits, uprev, f, t,
        dt, p, du1, tmp, dz, plist
    ) # other caches
    return FriedliCache(
        u, uprev, tmp, dz, rtmp, rtmp2, Au, F2, F3, F4, du1, jac_config, uf,
        J, ops, KsCache
    )
end

@cache struct KrogstadCache{uType, rateType, JCType, FType, JType, opType, KsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    Au::rateType
    F2::rateType
    F3::rateType
    F4::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    ops::opType
    KsCache::KsType
end

function alg_cache(
        alg::Krogstad, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                                       # uType caches
    rtmp, rtmp2, Au, F2, F3, F4, du1 = (zero(rate_prototype) for i in 1:7) # rateType caches
    plist = (2, 2, 3, 3, 3, 3)
    uf, jac_config,
        J,
        ops,
        KsCache = alg_cache_expRK(
        alg, u, uEltypeNoUnits, uprev, f, t,
        dt, p, du1, tmp, dz, plist
    ) # other caches
    return KrogstadCache(
        u, uprev, tmp, dz, rtmp, rtmp2, Au, F2, F3, F4, du1, jac_config, uf,
        J, ops, KsCache
    )
end

####################################
# Embedded ExpRK pair caches
#
# Rebuild cached operators when the step size changes. For scalars that need
# a checked tableau, the current coefficient also determines reuse.

struct ExpRKScalarTableau{T, A, Context, Ops <: Tuple}
    dt::T
    a::A
    context::Context
    ops::Ops
end

const ExpRKScalarCache = Ref{Union{Nothing, ExpRKScalarTableau}}
const ExpRKBigScalar = Union{BigFloat, Complex{BigFloat}}
const ExpRKFixedExactReal = let
    I = Union{Bool, Int8, UInt8, Int16, UInt16, Int32, UInt32, Int64, UInt64, Int128, UInt128}
    Union{I, Rational{<:I}}
end
const ExpRKFixedExactScalar = Union{ExpRKFixedExactReal, Complex{<:ExpRKFixedExactReal}}
const ExpRKStandardScalar = let
    R = Union{ExpRKFixedExactReal, Float16, Float32, Float64, Irrational}
    Union{R, Complex{<:R}}
end

_expRK_big_precision(x) = nothing
_expRK_big_precision(x::BigFloat) = precision(x)
_expRK_big_precision(x::Complex{BigFloat}) = (precision(real(x)), precision(imag(x)))

_expRK_scalar_split(f, u) = u isa Number && f isa SplitFunction &&
    f.f1.f isa SciMLOperators.AbstractSciMLScalarOperator

@inline function _expRK_updated_coefficient(A, u, p, t)
    updated = @static if isdefined(SciMLBase, :invoke_with_despecialized_parameters)
        SciMLBase.invoke_with_despecialized_parameters(
            SciMLOperators.update_coefficients, (A, u, p, t)
        )
    else
        SciMLOperators.update_coefficients(A, u, p, t)
    end
    return convert(Number, updated)
end

for (Alg, Cache) in [
        (:ERK32ZB, :ERK32ZBConstantCache),
        (:ERK43ZB, :ERK43ZBConstantCache),
    ]
    @eval mutable struct $Cache{opType, FType, tType} <: ExpRKConstantCache
        ops::opType # operators for the step size in `dtcache`
        uf::FType   # derivative wrapper
        dtcache::tType
    end

    @eval function alg_cache(
            alg::$Alg, u, rate_prototype, ::Type{uEltypeNoUnits},
            ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev,
            uprev2, f, t, dt, reltol, p, calck,
            ::Val{false}, verbose
        ) where {
            uEltypeNoUnits, uBottomEltypeNoUnits,
            tTypeNoUnits,
        }
        scalar_split = _expRK_scalar_split(f, u)
        if scalar_split
            A = f.f1.f
            if isconstant(A)
                a = convert(Number, A)
                ops = isbits(a) && isbits(dt) ? expRK_operators(alg, dt, a) : ExpRKScalarCache(nothing)
            else
                # The first coefficient is available only after callback initialization.
                ops = ExpRKScalarCache(nothing)
            end
        elseif alg.krylov
            ops = nothing # no caching
        else
            isa(f, SplitFunction) ||
                throw(ArgumentError("Caching can only be used with SplitFunction"))
            ops = expRK_operators(alg, dt, _expRK_linear_operator(f))
        end
        if isa(f, SplitFunction) || SciMLBase.has_jac(f)
            uf = nothing
        else
            uf = UDerivativeWrapper(f, t, p)
        end
        return $Cache(ops, uf, dt)
    end
end

@cache mutable struct ERK32ZBCache{
        uType, rateType, JCType, FType, JType, opType, KsType, tType,
    } <: ExpRKCache
    u::uType
    uprev::uType
    utilde::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    Au::rateType
    F2::rateType
    F3::rateType
    F4::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    ops::opType
    KsCache::KsType
    dtcache::tType
end

function alg_cache(
        alg::ERK32ZB, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    utilde, tmp, dz = (zero(u) for i in 1:3)                             # uType caches
    rtmp, rtmp2, Au, F2, F3, F4, du1 = (zero(rate_prototype) for i in 1:7) # rateType caches
    plist = (3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2)
    uf, jac_config,
        J,
        ops,
        KsCache = alg_cache_expRK(
        alg, u, uEltypeNoUnits, uprev, f, t,
        dt, p, du1, tmp, dz, plist
    ) # other caches
    return ERK32ZBCache(
        u, uprev, utilde, tmp, dz, rtmp, rtmp2, Au, F2, F3, F4, du1, jac_config,
        uf, J, ops, KsCache, dt
    )
end

@cache mutable struct ERK43ZBCache{
        uType, rateType, JCType, FType, JType, opType, KsType, tType,
    } <: ExpRKCache
    u::uType
    uprev::uType
    utilde::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    Au::rateType
    F2::rateType
    F3::rateType
    F4::rateType
    F5::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    ops::opType
    KsCache::KsType
    dtcache::tType
end

function alg_cache(
        alg::ERK43ZB, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    utilde, tmp, dz = (zero(u) for i in 1:3)                                  # uType caches
    rtmp, rtmp2, Au, F2, F3, F4, F5, du1 = (zero(rate_prototype) for i in 1:8) # rateType caches
    plist = (3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 3)
    uf, jac_config,
        J,
        ops,
        KsCache = alg_cache_expRK(
        alg, u, uEltypeNoUnits, uprev, f, t,
        dt, p, du1, tmp, dz, plist
    ) # other caches
    return ERK43ZBCache(
        u, uprev, utilde, tmp, dz, rtmp, rtmp2, Au, F2, F3, F4, F5, du1,
        jac_config, uf, J, ops, KsCache, dt
    )
end

_expRK_linear_operator(f) = size(f.f1.f) == () ? convert(Number, f.f1.f) :
    convert(AbstractMatrix, f.f1.f)

"""
    update_expRK_operators!(cache, alg, f, dt)

Rebuild an embedded ExpRK pair's cached operators for the current `dt`. A no-op
when the operators are already built for `dt` or the step uses Krylov actions.
"""
@inline function update_expRK_operators!(cache, alg, f, dt)
    cache.ops === nothing && return nothing
    dt == cache.dtcache && return nothing
    cache.ops = expRK_operators(alg, dt, _expRK_linear_operator(f))
    cache.dtcache = dt
    return nothing
end

@inline function _expRK_scalar_operators!(cache::ExpRKScalarCache, alg, dt, a, context = nothing)
    tableau = cache[]
    T = if dt isa Union{Float32, Float64} && a isa ExpRKStandardScalar
        promote_type(typeof(dt), typeof(a))
    end
    entry = if T === Float32 || T === Float64 || T === ComplexF32 || T === ComplexF64
        n = alg isa ERK32ZB ? 10 : 20
        ExpRKScalarTableau{typeof(dt), typeof(a), typeof(context), NTuple{n, T}}
    else
        ExpRKScalarTableau{typeof(dt), typeof(a), typeof(context)}
    end
    if tableau isa entry &&
            isequal(dt, tableau.dt) && isequal(a, tableau.a) && isequal(context, tableau.context)
        ops = tableau.ops
        if dt isa Union{Float64, BigFloat} && a isa ExpRKBigScalar
            # Keep stage arithmetic concrete when the stored tuple permits it.
            ops isa Tuple{Vararg{typeof(a)}} && return ops
        else
            return ops
        end
    end
    dt = deepcopy(dt)
    ops = expRK_operators(alg, dt, a)
    cache[] = ExpRKScalarTableau(dt, a, context, ops)
    return ops
end

@inline function _expRK_pair_step_data!(cache, alg, f, A, u, p, t, dt)
    if cache.ops isa ExpRKScalarCache
        fixed = isconstant(A)
        a = fixed ? convert(Number, A) : _expRK_updated_coefficient(A, u, p, t)
        if isbits(a) && isbits(dt)
            ops = _expRK_scalar_operators!(cache.ops, alg, dt, a)
        else
            # The cached key must own its value across callbacks and stage updates.
            a = deepcopy(a)
            if (a isa ExpRKBigScalar || isbits(a)) && (dt isa BigFloat || isbits(dt))
                context = (precision(BigFloat), rounding(BigFloat), _expRK_big_precision(dt), _expRK_big_precision(a))
                ops = _expRK_scalar_operators!(cache.ops, alg, dt, a, context)
            else
                ops = expRK_operators(alg, dt, a)
            end
        end
        return ops, a * u, fixed ? nothing : a
    end
    update_expRK_operators!(cache, alg, f, dt)
    Au = _expRK_scalar_split(f, u) ? convert(Number, A) * u : A * u
    return cache.ops, Au, nothing
end

####################################
# EPIRK method caches
function _phiv_timestep_caches(u_prototype, maxiter::Int, p::Int)
    n = length(u_prototype)
    T = eltype(u_prototype)
    u = zero(u_prototype)                         # stores the current state
    W = Matrix{T}(undef, n, p + 1)                  # stores the w vectors
    P = Matrix{T}(undef, n, p + 2)                  # stores output from phiv!
    Ks = KrylovSubspace{T}(n, maxiter)            # stores output from arnoldi!
    phiv_cache = PhivCache(u_prototype, maxiter, p + 1) # cache used by phiv! (need +1 for error estimation)
    return u, W, P, Ks, phiv_cache
end

# Unified constructor for constant caches
for (Alg, Cache) in [
        (:Exp4, :Exp4ConstantCache),
        (:EPIRK4s3A, :EPIRK4s3AConstantCache),
        (:EPIRK4s3B, :EPIRK4s3BConstantCache),
        (:EPIRK5s3, :EPIRK5s3ConstantCache),
        (:EXPRB53s3, :EXPRB53s3ConstantCache),
        (:EPIRK5P1, :EPIRK5P1ConstantCache),
        (:EPIRK5P2, :EPIRK5P2ConstantCache),
    ]
    @eval struct $Cache{FType} <: ExpRKConstantCache
        uf::FType   # derivative wrapper
    end
    @eval function alg_cache(
            alg::$Alg, u, rate_prototype, ::Type{uEltypeNoUnits},
            ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev,
            uprev2, f, t, dt, reltol, p, calck,
            ::Val{false}, verbose
        ) where {
            uEltypeNoUnits, uBottomEltypeNoUnits,
            tTypeNoUnits,
        }
        if SciMLBase.has_jac(f)
            uf = nothing
        else
            uf = UDerivativeWrapper(f, t, p)
        end
        return $Cache(uf)
    end
end

@cache struct Exp4Cache{uType, rateType, JCType, FType, matType, JType, KsType, tsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    K::matType
    J::JType
    B::matType
    KsCache::KsType
    ts::tsType
end
function alg_cache(
        alg::Exp4, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                    # uType caches
    rtmp, rtmp2, du1 = (zero(rate_prototype) for i in 1:3) # rateType caches
    # Allocate jacobian and caches for ForwardDiff
    if SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    if SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), length(u), length(u))
    end
    # Allocate matrices
    # TODO: units
    n = length(u)
    T = eltype(u)
    K = Matrix{T}(undef, n, 3)
    B = fill(zero(T), n, 2)
    # Allocate caches for phiv_timestep
    maxiter = min(alg.m, n)
    KsCache = _phiv_timestep_caches(u, maxiter, 1)
    ts = Vector{typeof(dt)}(undef, 3)
    return Exp4Cache(u, uprev, tmp, dz, rtmp, rtmp2, du1, jac_config, uf, K, J, B, KsCache, ts)
end

@cache struct EPIRK4s3ACache{uType, rateType, JCType, FType, matType, JType, KsType, tsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    K::matType
    J::JType
    B::matType
    KsCache::KsType
    ts::tsType
end
function alg_cache(
        alg::EPIRK4s3A, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                    # uType caches
    rtmp, rtmp2, du1 = (zero(rate_prototype) for i in 1:3) # rateType caches
    # Allocate jacobian and caches for ForwardDiff
    if SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    if SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), length(u), length(u))
    end
    # Allocate matrices
    n = length(u)
    T = eltype(u)
    K = Matrix{T}(undef, n, 2)
    B = fill(zero(T), n, 5)
    # Allocate caches for phiv_timestep
    maxiter = min(alg.m, n)
    KsCache = _phiv_timestep_caches(u, maxiter, 4)
    ts = Vector{typeof(dt)}(undef, 2)
    return EPIRK4s3ACache(u, uprev, tmp, dz, rtmp, rtmp2, du1, jac_config, uf, K, J, B, KsCache, ts)
end

@cache struct EPIRK4s3BCache{uType, rateType, JCType, FType, matType, JType, KsType, tsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    K::matType
    J::JType
    B::matType
    KsCache::KsType
    ts::tsType
end
function alg_cache(
        alg::EPIRK4s3B, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                    # uType caches
    rtmp, rtmp2, du1 = (zero(rate_prototype) for i in 1:3) # rateType caches
    # Allocate jacobian and caches for ForwardDiff
    if SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    if SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), length(u), length(u))
    end
    # Allocate matrices
    n = length(u)
    T = eltype(u)
    K = Matrix{T}(undef, n, 2)
    B = fill(zero(T), n, 5)
    # Allocate caches for phiv_timestep
    maxiter = min(alg.m, n)
    KsCache = _phiv_timestep_caches(u, maxiter, 4)
    ts = Vector{typeof(dt)}(undef, 2)
    return EPIRK4s3BCache(u, uprev, tmp, dz, rtmp, rtmp2, du1, jac_config, uf, K, J, B, KsCache, ts)
end

@cache struct EPIRK5s3Cache{uType, rateType, JCType, FType, matType, JType, KsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    k::uType
    rtmp::rateType
    rtmp2::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    B::matType
    KsCache::KsType
end
function alg_cache(
        alg::EPIRK5s3, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz, k = (zero(u) for i in 1:3)                 # uType caches
    rtmp, rtmp2, du1 = (zero(rate_prototype) for i in 1:3) # rateType caches
    # Allocate jacobian and caches for ForwardDiff
    if SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    if SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), length(u), length(u))
    end
    # Allocate matrices
    n = length(u)
    T = eltype(u)
    B = fill(zero(T), n, 5)
    # Allocate caches for phiv_timestep
    maxiter = min(alg.m, n)
    KsCache = _phiv_timestep_caches(u, maxiter, 4)
    return EPIRK5s3Cache(u, uprev, tmp, dz, k, rtmp, rtmp2, du1, jac_config, uf, J, B, KsCache)
end

@cache struct EXPRB53s3Cache{uType, rateType, JCType, FType, matType, JType, KsType, tsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    K::matType
    J::JType
    B::matType
    KsCache::KsType
    ts::tsType
end
function alg_cache(
        alg::EXPRB53s3, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                    # uType caches
    rtmp, rtmp2, du1 = (zero(rate_prototype) for i in 1:3) # rateType caches
    # Allocate jacobian and caches for ForwardDiff
    if SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    if SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), length(u), length(u))
    end
    # Allocate matrices
    n = length(u)
    T = eltype(u)
    K = Matrix{T}(undef, n, 2)
    B = fill(zero(T), n, 5)
    # Allocate caches for phiv_timestep
    maxiter = min(alg.m, n)
    KsCache = _phiv_timestep_caches(u, maxiter, 4)
    ts = Vector{typeof(dt)}(undef, 2)
    return EXPRB53s3Cache(u, uprev, tmp, dz, rtmp, rtmp2, du1, jac_config, uf, K, J, B, KsCache, ts)
end

@cache struct EPIRK5P1Cache{uType, rateType, JCType, FType, matType, JType, KsType, tsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    K::matType
    J::JType
    B::matType
    KsCache::KsType
    ts::tsType
end
function alg_cache(
        alg::EPIRK5P1, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                    # uType caches
    rtmp, rtmp2, du1 = (zero(rate_prototype) for i in 1:3) # rateType caches
    # Allocate jacobian and caches for ForwardDiff
    if SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    if SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), length(u), length(u))
    end
    # Allocate matrices
    n = length(u)
    T = eltype(u)
    K = Matrix{T}(undef, n, 3)
    B = fill(zero(T), n, 4)
    # Allocate caches for phiv_timestep
    maxiter = min(alg.m, n)
    KsCache = _phiv_timestep_caches(u, maxiter, 3)
    ts = Vector{typeof(dt)}(undef, 3)
    return EPIRK5P1Cache(u, uprev, tmp, dz, rtmp, rtmp2, du1, jac_config, uf, K, J, B, KsCache, ts)
end

@cache struct EPIRK5P2Cache{uType, rateType, JCType, FType, matType, JType, KsType, tsType} <:
    ExpRKCache
    u::uType
    uprev::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    rtmp2::rateType
    dR::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    K::matType
    J::JType
    B::matType
    KsCache::KsType
    ts::tsType
end
function alg_cache(
        alg::EPIRK5P2, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    tmp, dz = (zero(u) for i in 1:2)                        # uType caches
    rtmp, rtmp2, dR, du1 = (zero(rate_prototype) for i in 1:4) # rateType caches
    # Allocate jacobian and caches for ForwardDiff
    if SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    if SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), length(u), length(u))
    end
    # Allocate matrices
    n = length(u)
    T = eltype(u)
    K = Matrix{T}(undef, n, 3)
    B = fill(zero(T), n, 4)
    # Allocate caches for phiv_timestep
    maxiter = min(alg.m, n)
    KsCache = _phiv_timestep_caches(u, maxiter, 3)
    ts = Vector{typeof(dt)}(undef, 3)
    return EPIRK5P2Cache(u, uprev, tmp, dz, rtmp, rtmp2, dR, du1, jac_config, uf, K, J, B, KsCache, ts)
end

####################################
# Adaptive exponential Rosenbrock method caches

## Constant caches
for (Alg, Cache) in [
        (:Exprb32, :Exprb32ConstantCache),
        (:Exprb43, :Exprb43ConstantCache),
    ]
    @eval struct $Cache{FType} <: ExpRKConstantCache
        uf::FType   # derivative wrapper
    end
    @eval function alg_cache(
            alg::$Alg, u, rate_prototype, ::Type{uEltypeNoUnits},
            ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev,
            uprev2, f, t, dt, reltol, p, calck,
            ::Val{false}, verbose
        ) where {
            uEltypeNoUnits, uBottomEltypeNoUnits,
            tTypeNoUnits,
        }
        if SciMLBase.has_jac(f)
            uf = nothing
        else
            uf = UDerivativeWrapper(f, t, p)
        end
        return $Cache(uf)
    end
end

## Mutable caches
"""
    alg_cache_exprb(alg, uEltypeNoUnits, uprev, f, t, p, du1, tmp, dz, plist)

Construct the non-standard caches (not uType or rateType) for Exprb integrators.

`plist` is a list of integers each corresponding to the order of a `phiv(!)`
call in `perform_step!`.
"""
function alg_cache_exprb(
        alg::OrdinaryDiffEqAdaptiveExponentialAlgorithm, u,
        ::Type{uEltypeNoUnits}, uprev, f, t, p, du1, tmp, dz,
        plist
    ) where {uEltypeNoUnits}
    if f isa SplitFunction
        error("Algorithm $alg cannot be used for split problems. Consider reformat to a regular `ODEProblem`")
    end
    n = length(u)
    T = eltype(u)
    # Allocate cache for ForwardDiff
    if SciMLBase.has_jac(f)
        uf = nothing
        jac_config = nothing
    else
        uf = UJacobianWrapper(f, t, p)
        jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dz)
    end
    # Allocate cache for the Jacobian
    if SciMLBase.has_jac(f) && f.jac_prototype !== nothing
        J = deepcopy(f.jac_prototype)
    else
        J = fill(zero(uEltypeNoUnits), n, n)
    end
    # Build up caches used by Krylov phiv
    m = min(alg.m, n)
    Ks = KrylovSubspace{T}(n, m)
    phiv_cache = PhivCache(u, m, maximum(plist))
    ws = [Matrix{T}(undef, n, plist[i] + 1) for i in 1:length(plist)]
    # `nothing`: the exponential Rosenbrock methods rebuild the Jacobian every step, so its
    # symmetry cannot be cached across the solve. `_arnoldi_kwargs` derives it per call.
    KsCache = (Ks, phiv_cache, ws, nothing)
    return uf, jac_config, J, KsCache
end

@cache struct Exprb32Cache{uType, rateType, JCType, FType, JType, KsType} <: ExpRKCache
    u::uType
    uprev::uType
    utilde::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    F2::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    KsCache::KsType
end
function alg_cache(
        alg::Exprb32, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    utilde, tmp, dz = (zero(u) for i in 1:3)         # uType caches
    rtmp, F2, du1 = (zero(rate_prototype) for i in 1:3) # rateType caches
    plist = (3, 3)
    uf, jac_config,
        J,
        KsCache = alg_cache_exprb(
        alg, u, uEltypeNoUnits, uprev, f, t, p,
        du1, tmp, dz, plist
    ) # other caches
    return Exprb32Cache(u, uprev, utilde, tmp, dz, rtmp, F2, du1, jac_config, uf, J, KsCache)
end

struct Exprb43Cache{uType, rateType, JCType, FType, JType, KsType} <: ExpRKCache
    u::uType
    uprev::uType
    utilde::uType
    tmp::uType
    dz::uType
    rtmp::rateType
    Au::rateType
    F2::rateType
    F3::rateType
    du1::rateType
    jac_config::JCType
    uf::FType
    J::JType
    KsCache::KsType
end
function alg_cache(
        alg::Exprb43, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    utilde, tmp, dz = (zero(u) for i in 1:3)                 # uType caches
    rtmp, Au, F2, F3, du1 = (zero(rate_prototype) for i in 1:5) # rateType caches
    plist = (1, 4, 4, 4)
    uf, jac_config,
        J,
        KsCache = alg_cache_exprb(
        alg, u, uEltypeNoUnits, uprev, f, t, p,
        du1, tmp, dz, plist
    ) # other caches
    return Exprb43Cache(
        u, uprev, utilde, tmp, dz, rtmp, Au, F2, F3, du1, jac_config, uf, J,
        KsCache
    )
end

####################################
# Multistep exponential method caches

#=
  Fsal separately the linear and nonlinear part, as well as the nonlinear
  part in the previous time step.
=#
mutable struct ETD2Fsal{rateType}
    lin::rateType
    nl::rateType
    nlprev::rateType

    function ETD2Fsal(lin, nl, nlprev)
        if size(lin) == ()
            # convert to same type if Number or AbstractSciMLScalarOperator
            T = promote_type(eltype.((lin, nl, nlprev))...)

            lin = convert(T, lin)
            nl = convert(T, nl)
            nlprev = convert(T, nlprev)
        end

        return new{typeof(lin)}(lin, nl, nlprev)
    end
end
function ETD2Fsal(rate_prototype)
    return ETD2Fsal(zero(rate_prototype), zero(rate_prototype), zero(rate_prototype))
end
function recursivecopy!(dest::ETD2Fsal, src::ETD2Fsal)
    recursivecopy!(dest.lin, src.lin)
    recursivecopy!(dest.nl, src.nl)
    return recursivecopy!(dest.nlprev, src.nlprev)
end

struct ETD2ConstantCache{expType} <: OrdinaryDiffEqConstantCache
    exphA::expType
    phihA::expType
    B1::expType # ϕ1(hA) + ϕ2(hA)
    B0::expType # -ϕ2(hA)
end

get_fsalfirstlast(cache::ETD2ConstantCache, u) = (ETD2Fsal(u), ETD2Fsal(u))

function alg_cache(
        alg::ETD2, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    A = size(f.f1.f) == () ? convert(Number, f.f1.f) : convert(AbstractMatrix, f.f1.f)
    Phi = phi(dt * A, 2)
    return ETD2ConstantCache(Phi[1], Phi[2], Phi[2] + Phi[3], -Phi[3])
end

@cache struct ETD2Cache{uType, rateType, expType} <: OrdinaryDiffEqMutableCache
    u::uType
    uprev::uType
    utmp::uType
    rtmp1::rateType
    rtmp2::rateType
    exphA::expType
    phihA::expType
    B1::expType # ϕ1(hA) + ϕ2(hA)
    B0::expType # -ϕ2(hA)
end
get_fsalfirstlast(cache::ETD2Cache, u) = (ETD2Fsal(cache.rtmp1), ETD2Fsal(cache.rtmp1))

function alg_cache(
        alg::ETD2, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits}, ::Type{tTypeNoUnits}, uprev, uprev2, f, t,
        dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    A = size(f.f1.f) == () ? convert(Number, f.f1.f) : convert(AbstractMatrix, f.f1.f)
    Phi = phi(dt * A, 2)
    return ETD2Cache(
        u, uprev, zero(u), zero(rate_prototype), zero(rate_prototype), Phi[1], Phi[2],
        Phi[2] + Phi[3], -Phi[3]
    )
end

function OrdinaryDiffEqCore.reset_fsal!(integrator, ::ETD2ConstantCache)
    fsalfirst = integrator.fsalfirst
    fsalfirst.nlprev = integrator.fsallast.nlprev
    fsalfirst.lin = integrator.f.f1(integrator.u, integrator.p, integrator.t)
    fsalfirst.nl = integrator.f.f2(integrator.u, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    integrator.stats.nf2 += 1
    return nothing
end

function OrdinaryDiffEqCore.reset_fsal!(integrator, ::ETD2Cache)
    fsalfirst = integrator.fsalfirst
    recursivecopy!(fsalfirst.nlprev, integrator.fsallast.nlprev)
    integrator.f.f1(fsalfirst.lin, integrator.u, integrator.p, integrator.t)
    integrator.f.f2(fsalfirst.nl, integrator.u, integrator.p, integrator.t)
    OrdinaryDiffEqCore.increment_nf!(integrator.stats, 1)
    integrator.stats.nf2 += 1
    return nothing
end
