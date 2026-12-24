abstract type FIRKMutableCache <: OrdinaryDiffEqMutableCache end
get_fsalfirstlast(cache::FIRKMutableCache, u) = (cache.fsalfirst, cache.k)

# A scalar tolerance applies at every state index, so the buffer must have the
# state's index structure without constrained entries: build structured leaves
# through their constructors instead of filling a similar state, which would
# try to write positive tolerances into constrained off-diagonal entries.
function firk_atol_buffer(u, ::Type{T}, val) where {T}
    if u isa ArrayPartition
        return ArrayPartition(map(x -> firk_atol_buffer(x, T, val), u.x)...)
    elseif u isa Diagonal
        return Diagonal(fill(val, length(u.diag)))
    elseif u isa Bidiagonal
        n = size(u, 1)
        return Bidiagonal(fill(val, max(n - 1, 0)), fill(val, n), u.uplo)
    elseif u isa Tridiagonal
        n = size(u, 1)
        return Tridiagonal(fill(val, max(n - 1, 0)), fill(val, n), fill(val, max(n - 1, 0)))
    elseif u isa SymTridiagonal
        n = size(u, 1)
        return SymTridiagonal(fill(val, n), fill(val, max(n - 1, 0)))
    elseif u isa Symmetric
        return Symmetric(fill(val, size(u)...))
    elseif u isa Hermitian
        return Hermitian(fill(val, size(u)...))
    else
        return fill!(similar(u, T, axes(u)), val)
    end
end

function firk_fill_tol!(buf, val)
    if buf isa ArrayPartition
        for x in buf.x
            firk_fill_tol!(x, val)
        end
    elseif buf isa Diagonal
        fill!(buf.diag, val)
    elseif buf isa Bidiagonal
        fill!(buf.dv, val)
        fill!(buf.ev, val)
    elseif buf isa Tridiagonal
        fill!(buf.dl, val)
        fill!(buf.d, val)
        fill!(buf.du, val)
    elseif buf isa SymTridiagonal
        fill!(buf.d, val)
        fill!(buf.e, val)
    elseif buf isa Symmetric
        fill!(buf.data, val)
    elseif buf isa Hermitian
        fill!(buf.data, val)
    else
        fill!(buf, val)
    end
    return buf
end

mutable struct RadauIIA3ConstantCache{F, Tab, Tol, Dt, U, JType} <:
    OrdinaryDiffEqConstantCache
    uf::F
    tab::Tab
    κ::Tol
    ηold::Tol
    iter::Int
    cont1::U # stages of the last step within tolerance, for the next initial guess
    cont2::U
    dtprev::Dt
    W_γdt::Dt
    status::NLStatus
    J::JType
    θ_meas::Tol #last contraction measured
    dt_meas::Dt #dt of that contraction
    nomeas::Int #steps since we measured
    jage::Int #age of jac
end

function alg_cache(
        alg::RadauIIA3, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UDerivativeWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)
    tab = RadauIIA3Tableau(uToltype, constvalue(tTypeNoUnits))

    κ = convert(uToltype, 1 // 100)
    J = false .* _vec(rate_prototype) .* _vec(rate_prototype)'

    return RadauIIA3ConstantCache(
        uf, tab, κ, one(uToltype), 10000, u, u, one(dt), dt,
        Convergence, J,
        zero(uToltype), zero(dt), 0, 0
    )
end

mutable struct RadauIIA3Cache{
        uType, cuType, uNoUnitsType, rateType, JType, W1Type, UF, JC,
        F1, Tab, Tol, Dt, rTol, aTol, StepLimiter,
    } <: FIRKMutableCache
    u::uType
    uprev::uType
    z1::uType
    z2::uType
    w1::uType
    w2::uType
    cont1::uType # stages of the last step within tolerance, for the next initial guess
    cont2::uType
    dw12::cuType
    cubuff::cuType
    du1::rateType
    fsalfirst::rateType
    k::rateType
    k2::rateType
    fw1::rateType
    fw2::rateType
    J::JType
    W1::W1Type
    uf::UF
    tab::Tab
    κ::Tol
    ηold::Tol
    iter::Int
    tmp::uType
    atmp::uNoUnitsType
    jac_config::JC
    linsolve::F1
    rtol::rTol
    atol::aTol
    dtprev::Dt
    W_γdt::Dt
    status::NLStatus
    step_limiter!::StepLimiter
    θ_meas::Tol
    dt_meas::Dt
    nomeas::Int
    jage::Int
end

function alg_cache(
        alg::RadauIIA3, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UJacobianWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)
    tab = RadauIIA3Tableau(uToltype, constvalue(tTypeNoUnits))

    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)

    z1 = zero(u)
    z2 = zero(u)
    w1 = zero(u)
    w2 = zero(u)
    cont1 = zero(u)
    cont2 = zero(u)
    dw12 = similar(u, Complex{eltype(u)})
    recursivefill!(dw12, false)
    cubuff = similar(u, Complex{eltype(u)})
    recursivefill!(cubuff, false)

    fsalfirst = zero(rate_prototype)
    k = zero(rate_prototype)
    k2 = zero(rate_prototype)
    fw1 = zero(rate_prototype)
    fw2 = zero(rate_prototype)

    du1 = zero(rate_prototype)

    tmp = zero(u)
    atmp = similar(u, uEltypeNoUnits)
    recursivefill!(atmp, false)
    jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dw12)

    J, W1 = build_J_W(alg, u, uprev, p, t, dt, f, jac_config, uEltypeNoUnits, Val(true))
    W1 = firk_real_W(alg, J, W1)
    W1 = build_complex_W(alg, f, u, J, W1)

    linprob = LinearProblem(W1, _vec(cubuff), (nothing, u, p, t); u0 = _vec(dw12))
    linsolve_tol = reltol isa Number ? reltol : minimum(reltol)
    linsolve = init(
        linprob, alg.linsolve; alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        abstol = linsolve_tol, reltol = linsolve_tol,
        assumptions = LinearSolve.OperatorAssumptions(true), verbose = verbose.linear_verbosity
    )
    #Pl = LinearSolve.InvPreconditioner(Diagonal(_vec(weight))),
    #Pr = Diagonal(_vec(weight)))

    rtol = reltol isa Number ? reltol : zero(reltol)
    atol = reltol isa Number ? firk_atol_buffer(u, typeof(reltol), reltol) : zero(reltol)

    return RadauIIA3Cache(
        u, uprev,
        z1, z2, w1, w2,
        cont1, cont2,
        dw12, cubuff,
        du1, fsalfirst, k, k2, fw1, fw2,
        J, W1,
        uf, tab, κ, one(uToltype), 10000,
        tmp, atmp, jac_config, linsolve, rtol, atol, one(dt), dt,
        Convergence, alg.step_limiter!,
        zero(uToltype), zero(dt), 0, 0
    )
end

mutable struct RadauIIA5ConstantCache{F, Tab, Tol, Dt, U, JType} <:
    OrdinaryDiffEqConstantCache
    uf::F
    tab::Tab
    κ::Tol
    ηold::Tol
    iter::Int
    cont1::U # stages of the last step within tolerance, for the next initial guess
    cont2::U
    cont3::U
    dtprev::Dt
    W_γdt::Dt
    status::NLStatus
    J::JType
    θ_meas::Tol
    dt_meas::Dt
    nomeas::Int
    jage::Int
end

function alg_cache(
        alg::RadauIIA5, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UDerivativeWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)
    tab = RadauIIA5Tableau(uToltype, constvalue(tTypeNoUnits))

    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)
    J = false .* _vec(rate_prototype) .* _vec(rate_prototype)'

    return RadauIIA5ConstantCache(
        uf, tab, κ, one(uToltype), 10000, u, u, u, one(dt), dt,
        Convergence, J,
        zero(uToltype), zero(dt), 0, 0
    )
end

mutable struct RadauIIA5Cache{
        uType, cuType, uNoUnitsType, rateType, JType, W1Type, W2Type,
        UF, JC, F1, F2, Tab, Tol, Dt, rTol, aTol, StepLimiter,
    } <:
    FIRKMutableCache
    u::uType
    uprev::uType
    z1::uType
    z2::uType
    z3::uType
    w1::uType
    w2::uType
    w3::uType
    cont1::uType # stages of the last step within tolerance, for the next initial guess
    cont2::uType
    cont3::uType
    dw1::uType
    ubuff::uType
    dw23::cuType
    cubuff::cuType
    du1::rateType
    fsalfirst::rateType
    k::rateType
    k1::rateType
    k2::rateType
    k3::rateType
    fw1::rateType
    fw2::rateType
    fw3::rateType
    J::JType
    W1::W1Type
    W2::W2Type # complex
    uf::UF
    tab::Tab
    κ::Tol
    ηold::Tol
    iter::Int
    tmp::uType
    atmp::uNoUnitsType
    jac_config::JC
    linsolve1::F1
    linsolve2::F2
    rtol::rTol
    atol::aTol
    dtprev::Dt
    W_γdt::Dt
    status::NLStatus
    step_limiter!::StepLimiter
    θ_meas::Tol
    dt_meas::Dt
    nomeas::Int
    jage::Int
end

function alg_cache(
        alg::RadauIIA5, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UJacobianWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)
    tab = RadauIIA5Tableau(uToltype, constvalue(tTypeNoUnits))

    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)

    z1 = zero(u)
    z2 = zero(u)
    z3 = zero(u)
    w1 = zero(u)
    w2 = zero(u)
    w3 = zero(u)
    cont1 = zero(u)
    cont2 = zero(u)
    cont3 = zero(u)
    dw1 = zero(u)
    ubuff = zero(u)
    dw23 = similar(u, Complex{eltype(u)})
    recursivefill!(dw23, false)
    cubuff = similar(u, Complex{eltype(u)})
    recursivefill!(cubuff, false)

    fsalfirst = zero(rate_prototype)
    k = zero(rate_prototype)
    k1 = zero(rate_prototype)
    k2 = zero(rate_prototype)
    k3 = zero(rate_prototype)
    fw1 = zero(rate_prototype)
    fw2 = zero(rate_prototype)
    fw3 = zero(rate_prototype)

    du1 = zero(rate_prototype)

    tmp = zero(u)
    atmp = similar(u, uEltypeNoUnits)
    recursivefill!(atmp, false)
    jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dw1)

    J, W1 = build_J_W(alg, u, uprev, p, t, dt, f, jac_config, uEltypeNoUnits, Val(true))
    W1 = firk_real_W(alg, J, W1)
    W2 = build_complex_W(alg, f, u, J, W1)

    linprob = LinearProblem(W1, _vec(ubuff), (nothing, u, p, t); u0 = _vec(dw1))
    linsolve1 = init(
        linprob, alg.linsolve, alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        assumptions = LinearSolve.OperatorAssumptions(true), verbose = verbose.linear_verbosity
    )
    #Pl = LinearSolve.InvPreconditioner(Diagonal(_vec(weight))),
    #Pr = Diagonal(_vec(weight)))
    linprob = LinearProblem(W2, _vec(cubuff), (nothing, u, p, t); u0 = _vec(dw23))
    linsolve2 = init(
        linprob, alg.linsolve, alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        assumptions = LinearSolve.OperatorAssumptions(true), verbose = verbose.linear_verbosity
    )
    #Pl = LinearSolve.InvPreconditioner(Diagonal(_vec(weight))),
    #Pr = Diagonal(_vec(weight)))

    rtol = reltol isa Number ? reltol : zero(reltol)
    atol = reltol isa Number ? firk_atol_buffer(u, typeof(reltol), reltol) : zero(reltol)

    return RadauIIA5Cache(
        u, uprev,
        z1, z2, z3, w1, w2, w3,
        cont1, cont2, cont3,
        dw1, ubuff, dw23, cubuff,
        du1, fsalfirst, k, k1, k2, k3, fw1, fw2, fw3,
        J, W1, W2,
        uf, tab, κ, one(uToltype), 10000,
        tmp, atmp, jac_config, linsolve1, linsolve2, rtol, atol, one(dt), dt,
        Convergence, alg.step_limiter!,
        zero(uToltype), zero(dt), 0, 0
    )
end

mutable struct RadauIIA9ConstantCache{F, Tab, Tol, Dt, U, JType} <:
    OrdinaryDiffEqConstantCache
    uf::F
    tab::Tab
    κ::Tol
    ηold::Tol
    iter::Int
    cont1::U # stages of the last step within tolerance, for the next initial guess
    cont2::U
    cont3::U
    cont4::U
    cont5::U
    dtprev::Dt
    W_γdt::Dt
    status::NLStatus
    J::JType
    θ_meas::Tol
    dt_meas::Dt
    nomeas::Int
    jage::Int
end

function alg_cache(
        alg::RadauIIA9, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UDerivativeWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)
    tab = RadauIIA9Tableau(uToltype, constvalue(tTypeNoUnits))

    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)
    J = false .* _vec(rate_prototype) .* _vec(rate_prototype)'

    return RadauIIA9ConstantCache(
        uf, tab, κ, one(uToltype), 10000, u, u, u, u, u, one(dt), dt,
        Convergence, J,
        zero(uToltype), zero(dt), 0, 0
    )
end

mutable struct RadauIIA9Cache{
        uType, cuType, uNoUnitsType, rateType, JType, W1Type, W2Type,
        UF, JC, F1, F2, Tab, Tol, Dt, rTol, aTol, StepLimiter,
    } <:
    FIRKMutableCache
    u::uType
    uprev::uType
    z1::uType
    z2::uType
    z3::uType
    z4::uType
    z5::uType
    w1::uType
    w2::uType
    w3::uType
    w4::uType
    w5::uType
    cont1::uType # stages of the last step within tolerance, for the next initial guess
    cont2::uType
    cont3::uType
    cont4::uType
    cont5::uType
    dw1::uType
    ubuff::uType
    dw23::cuType
    dw45::cuType
    cubuff1::cuType
    cubuff2::cuType
    du1::rateType
    fsalfirst::rateType
    k::rateType
    k1::rateType
    k2::rateType
    k3::rateType
    k4::rateType
    k5::rateType
    fw1::rateType
    fw2::rateType
    fw3::rateType
    fw4::rateType
    fw5::rateType
    J::JType
    W1::W1Type
    W2::W2Type # complex
    W3::W2Type
    uf::UF
    tab::Tab
    κ::Tol
    ηold::Tol
    iter::Int
    tmp::uType
    tmp2::uType
    tmp3::uType
    tmp4::uType
    tmp5::uType
    tmp6::uType
    tmp7::uType
    tmp8::uType
    tmp9::uType
    tmp10::uType
    atmp::uNoUnitsType
    jac_config::JC
    linsolve1::F1
    linsolve2::F2
    linsolve3::F2
    rtol::rTol
    atol::aTol
    dtprev::Dt
    W_γdt::Dt
    status::NLStatus
    step_limiter!::StepLimiter
    θ_meas::Tol
    dt_meas::Dt
    nomeas::Int
    jage::Int
end

function alg_cache(
        alg::RadauIIA9, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UJacobianWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)
    tab = RadauIIA9Tableau(uToltype, constvalue(tTypeNoUnits))

    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)

    z1 = zero(u)
    z2 = zero(u)
    z3 = zero(u)
    z4 = zero(u)
    z5 = zero(u)
    w1 = zero(u)
    w2 = zero(u)
    w3 = zero(u)
    w4 = zero(u)
    w5 = zero(u)
    cont1 = zero(u)
    cont2 = zero(u)
    cont3 = zero(u)
    cont4 = zero(u)
    cont5 = zero(u)
    dw1 = zero(u)
    ubuff = zero(u)
    dw23 = similar(u, Complex{eltype(u)})
    dw45 = similar(u, Complex{eltype(u)})
    recursivefill!(dw23, false)
    recursivefill!(dw45, false)
    cubuff1 = similar(u, Complex{eltype(u)})
    cubuff2 = similar(u, Complex{eltype(u)})
    recursivefill!(cubuff1, false)
    recursivefill!(cubuff2, false)

    fsalfirst = zero(rate_prototype)
    k = zero(rate_prototype)
    k1 = zero(rate_prototype)
    k2 = zero(rate_prototype)
    k3 = zero(rate_prototype)
    k4 = zero(rate_prototype)
    k5 = zero(rate_prototype)
    fw1 = zero(rate_prototype)
    fw2 = zero(rate_prototype)
    fw3 = zero(rate_prototype)
    fw4 = zero(rate_prototype)
    fw5 = zero(rate_prototype)

    du1 = zero(rate_prototype)

    tmp = zero(u)
    tmp2 = zero(u)
    tmp3 = zero(u)
    tmp4 = zero(u)
    tmp5 = zero(u)
    tmp6 = zero(u)
    tmp7 = zero(u)
    tmp8 = zero(u)
    tmp9 = zero(u)
    tmp10 = zero(u)
    atmp = similar(u, uEltypeNoUnits)
    recursivefill!(atmp, false)
    jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dw1)

    J, W1 = build_J_W(alg, u, uprev, p, t, dt, f, jac_config, uEltypeNoUnits, Val(true))
    W1 = firk_real_W(alg, J, W1)
    W2 = build_complex_W(alg, f, u, J, W1)
    W3 = build_complex_W(alg, f, u, J, W1)

    linprob = LinearProblem(W1, _vec(ubuff), (nothing, u, p, t); u0 = _vec(dw1))
    linsolve1 = init(
        linprob, alg.linsolve, alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        assumptions = LinearSolve.OperatorAssumptions(true), verbose = verbose.linear_verbosity
    )
    #Pl = LinearSolve.InvPreconditioner(Diagonal(_vec(weight))),
    #Pr = Diagonal(_vec(weight)))
    linprob = LinearProblem(W2, _vec(cubuff1), (nothing, u, p, t); u0 = _vec(dw23))
    linsolve2 = init(
        linprob, alg.linsolve, alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        assumptions = LinearSolve.OperatorAssumptions(true), verbose = verbose.linear_verbosity
    )
    #Pl = LinearSolve.InvPreconditioner(Diagonal(_vec(weight))),
    #Pr = Diagonal(_vec(weight)))
    linprob = LinearProblem(W3, _vec(cubuff2), (nothing, u, p, t); u0 = _vec(dw45))
    linsolve3 = init(
        linprob, alg.linsolve, alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        assumptions = LinearSolve.OperatorAssumptions(true), verbose = verbose.linear_verbosity
    )
    #Pl = LinearSolve.InvPreconditioner(Diagonal(_vec(weight))),
    #Pr = Diagonal(_vec(weight)))

    rtol = reltol isa Number ? reltol : zero(reltol)
    atol = reltol isa Number ? firk_atol_buffer(u, typeof(reltol), reltol) : zero(reltol)

    return RadauIIA9Cache(
        u, uprev,
        z1, z2, z3, z4, z5, w1, w2, w3, w4, w5,
        cont1, cont2, cont3, cont4, cont5,
        dw1, ubuff, dw23, dw45, cubuff1, cubuff2,
        du1, fsalfirst, k, k1, k2, k3, k4, k5, fw1, fw2, fw3, fw4, fw5,
        J, W1, W2, W3,
        uf, tab, κ, one(uToltype), 10000,
        tmp, tmp2, tmp3, tmp4, tmp5, tmp6, tmp7, tmp8, tmp9, tmp10, atmp, jac_config,
        linsolve1, linsolve2, linsolve3, rtol, atol, one(dt), dt,
        Convergence, alg.step_limiter!,
        zero(uToltype), zero(dt), 0, 0
    )
end

mutable struct AdaptiveRadauConstantCache{F, Tab, Tol, Dt, U, JType} <:
    OrdinaryDiffEqConstantCache
    uf::F
    tabs::Vector{Tab}
    κ::Tol
    ηold::Tol
    iter::Int
    cont::Vector{U} # stages of the last step within tolerance, for the next initial guess
    dtprev::Dt
    W_γdt::Dt
    status::NLStatus
    J::JType
    num_stages::Int
    step::Int
    hist_iter::Float64
    index::Int
    θ_meas::Tol
    dt_meas::Dt
    nomeas::Int
    jage::Int
end

function alg_cache(
        alg::AdaptiveRadau, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UDerivativeWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)

    max_order = alg.max_order
    min_order = alg.min_order
    max_stages = (max_order - 1) ÷ 4 * 2 + 1
    min_stages = (min_order - 1) ÷ 4 * 2 + 1
    if (alg.min_order < 5)
        error("min_order choice $min_order below 5 is not compatible with the algorithm")
    elseif (max_stages < min_stages)
        error("max_order $max_order is below min_order $min_order")
    end
    num_stages = min_stages

    tabs = [
        RadauIIATableau(uToltype, constvalue(tTypeNoUnits), i)
            for i in min_stages:2:max_stages
    ]
    cont = Vector{typeof(u)}(undef, max_stages)
    for i in 1:max_stages
        cont[i] = zero(u)
    end

    index = 1

    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)
    J = false .* _vec(rate_prototype) .* _vec(rate_prototype)'
    return AdaptiveRadauConstantCache(
        uf, tabs, κ, one(uToltype), 10000, cont, one(dt), dt,
        Convergence, J, num_stages, 1, 0.0, index,
        zero(uToltype), zero(dt), 0, 0
    )
end

mutable struct AdaptiveRadauCache{
        uType, cuType, tType, uNoUnitsType, rateType, JType, W1Type, W2Type,
        UF, JC, F1, F2, Tab, Tol, Dt, rTol, aTol, StepLimiter,
    } <:
    FIRKMutableCache
    u::uType
    uprev::uType
    z::Vector{uType}
    w::Vector{uType}
    cont::Vector{uType} # stages of the last step within tolerance, for the next initial guess
    c_prime::Vector{tType}
    αdt::Vector{tType}
    βdt::Vector{tType}
    dw1::uType
    ubuff::uType
    dw2::Vector{cuType}
    cubuff::Vector{cuType}
    dw::Vector{uType}
    derivatives::Matrix{uType}
    du1::rateType
    fsalfirst::rateType
    ks::Vector{rateType}
    k::rateType
    fw::Vector{rateType}
    J::JType
    W1::W1Type #real
    W2::Vector{W2Type} #complex
    uf::UF
    tabs::Vector{Tab}
    κ::Tol
    ηold::Tol
    iter::Int
    tmp::uType
    atmp::uNoUnitsType
    jac_config::JC
    linsolve1::F1 #real
    linsolve2::Vector{F2} #complex
    rtol::rTol
    atol::aTol
    dtprev::Dt
    W_γdt::Dt
    W_index::Int
    status::NLStatus
    step_limiter!::StepLimiter
    num_stages::Int
    step::Int
    hist_iter::Float64
    index::Int
    θ_meas::Tol
    dt_meas::Dt
    nomeas::Int
    jage::Int
end

function alg_cache(
        alg::AdaptiveRadau, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UJacobianWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)

    max_order = alg.max_order
    min_order = alg.min_order
    max_stages = (max_order - 1) ÷ 4 * 2 + 1
    min_stages = (min_order - 1) ÷ 4 * 2 + 1
    if (alg.min_order < 5)
        error("min_order choice $min_order below 5 is not compatible with the algorithm")
    elseif (max_stages < min_stages)
        error("max_order $max_order is below min_order $min_order")
    end
    num_stages = min_stages

    tabs = [
        RadauIIATableau(uToltype, constvalue(tTypeNoUnits), i)
            for i in min_stages:2:max_stages
    ]

    index = 1

    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)

    z = Vector{typeof(u)}(undef, max_stages)
    w = Vector{typeof(u)}(undef, max_stages)
    cont = Vector{typeof(u)}(undef, max_stages)
    for i in 1:max_stages
        z[i] = zero(u)
        w[i] = zero(u)
        cont[i] = zero(u)
    end

    αdt = [zero(t) for i in 1:max_stages]
    βdt = [zero(t) for i in 1:max_stages]
    c_prime = Vector{typeof(t)}(undef, max_stages) #time stepping
    for i in 1:max_stages
        c_prime[i] = zero(t)
    end

    dw1 = zero(u)
    ubuff = zero(u)
    dw2 = [similar(u, Complex{eltype(u)}) for _ in 1:((max_stages - 1) ÷ 2)]
    recursivefill!.(dw2, false)
    cubuff = [similar(u, Complex{eltype(u)}) for _ in 1:((max_stages - 1) ÷ 2)]
    recursivefill!.(cubuff, false)
    dw = [zero(u) for i in 1:max_stages]

    derivatives = Matrix{typeof(u)}(undef, max_stages, max_stages)
    for i in 1:max_stages, j in 1:max_stages

        derivatives[i, j] = zero(u)
    end
    fsalfirst = zero(rate_prototype)
    fw = [zero(rate_prototype) for i in 1:max_stages]
    ks = [zero(rate_prototype) for i in 1:max_stages]

    k = ks[1]

    du1 = zero(rate_prototype)

    tmp = zero(u)

    atmp = similar(u, uEltypeNoUnits)
    recursivefill!(atmp, false)

    jac_config = build_jac_config(alg, f, uf, du1, uprev, u, zero(u), dw1)

    J, W1 = build_J_W(alg, u, uprev, p, t, dt, f, jac_config, uEltypeNoUnits, Val(true))
    W1 = firk_real_W(alg, J, W1)
    W2 = [build_complex_W(alg, f, u, J, W1) for _ in 1:((max_stages - 1) ÷ 2)]

    linprob = LinearProblem(W1, _vec(ubuff), (nothing, u, p, t); u0 = _vec(dw1))
    linsolve1 = init(
        linprob, alg.linsolve, alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        assumptions = LinearSolve.OperatorAssumptions(true), verbose = verbose.linear_verbosity
    )

    linsolve2 = [
        init(
            LinearProblem(W2[i], _vec(cubuff[i]), (nothing, u, p, t); u0 = _vec(dw2[i])),
            alg.linsolve, alias = LinearAliasSpecifier(
                alias_A = true, alias_b = true
            ),
            assumptions = LinearSolve.OperatorAssumptions(true), verbose = verbose.linear_verbosity
        )
            for i in 1:((max_stages - 1) ÷ 2)
    ]

    rtol = reltol isa Number ? reltol : zero(reltol)
    atol = reltol isa Number ? firk_atol_buffer(u, typeof(reltol), reltol) : zero(reltol)

    return AdaptiveRadauCache(
        u, uprev,
        z, w, cont, c_prime, αdt, βdt, dw1, ubuff, dw2, cubuff, dw, derivatives,
        du1, fsalfirst, ks, k, fw,
        J, W1, W2,
        uf, tabs, κ, one(uToltype), 10000, tmp,
        atmp, jac_config,
        linsolve1, linsolve2, rtol, atol, one(dt), dt, 0,
        Convergence, alg.step_limiter!, num_stages, 1, 0.0, index,
        zero(uToltype), zero(dt), 0, 0
    )
end

mutable struct GaussLegendreConstantCache{F, Tab, Tol, Dt, U, JType} <:
    OrdinaryDiffEqConstantCache
    uf::F
    tab::Tab
    κ::Tol
    ηold::Tol
    iter::Int
    cont::Vector{U}
    dtprev::Dt
    W_γdt::Dt
    status::NLStatus
    J::JType
    num_stages::Int
    θ_meas::Tol
    dt_meas::Dt
    nomeas::Int
    jage::Int
end

function alg_cache(
        alg::GaussLegendre, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{false}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UDerivativeWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)
    num_stages = alg.num_stages
    tab = GaussLegendreTableau(uToltype, constvalue(tTypeNoUnits), num_stages)
    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)
    J = false .* _vec(rate_prototype) .* _vec(rate_prototype)'
    cont = Vector{typeof(u)}(undef, num_stages)
    for i in 1:num_stages
        cont[i] = zero(u)
    end
    return GaussLegendreConstantCache(
        uf, tab, κ, one(uToltype), 10000, cont, one(dt), dt,
        Convergence, J, num_stages,
        zero(uToltype), zero(dt), 0, 0
    )
end


mutable struct GaussLegendreCache{
        uType, tType, uNoUnitsType, rateType, JType, WType, Buff,
        UF, JC, F1, Tab, Tol, Dt, rTol, aTol, StepLimiter,
    } <: FIRKMutableCache
    u::uType
    uprev::uType
    z::Vector{uType}
    w::Vector{uType}
    c_prime::Vector{tType}
    dw::Vector{uType}
    ubuff::Buff
    utilde::uType
    derivatives::Matrix{uType}
    du1::rateType
    fsalfirst::rateType
    k::rateType
    ks::Vector{rateType}
    fw::Vector{rateType}
    J::JType
    W::WType
    uf::UF
    tab::Tab
    κ::Tol
    ηold::Tol
    iter::Int
    tmp::uType
    atmp::uNoUnitsType
    jac_config::JC
    linsolve::F1
    rtol::rTol
    atol::aTol
    dtprev::Dt
    W_γdt::Dt
    status::NLStatus
    step_limiter!::StepLimiter
    num_stages::Int
    θ_meas::Tol
    dt_meas::Dt
    nomeas::Int
    jage::Int
end

function alg_cache(
        alg::GaussLegendre, u, rate_prototype, ::Type{uEltypeNoUnits},
        ::Type{uBottomEltypeNoUnits},
        ::Type{tTypeNoUnits}, uprev, uprev2, f, t, dt, reltol, p, calck,
        ::Val{true}, verbose
    ) where {uEltypeNoUnits, uBottomEltypeNoUnits, tTypeNoUnits}
    uf = UJacobianWrapper(f, t, p)
    uToltype = constvalue(uBottomEltypeNoUnits)
    num_stages = alg.num_stages
    tab = GaussLegendreTableau(uToltype, constvalue(tTypeNoUnits), num_stages)
    κ = alg.κ !== nothing ? convert(uToltype, alg.κ) : convert(uToltype, 1 // 100)

    z = [zero(u) for _ in 1:num_stages]
    w = [zero(u) for _ in 1:num_stages]
    c_prime = Vector{typeof(t)}(undef, num_stages) #time stepping
    for i in 1:num_stages
        c_prime[i] = zero(t)
    end
    dw = [zero(u) for _ in 1:num_stages]
    n = length(_vec(u))
    ubuff = similar(_vec(u), num_stages * n)
    recursivefill!(ubuff, false)
    utilde = zero(u)

    derivatives = Matrix{typeof(u)}(undef, num_stages, num_stages)
    for i in 1:num_stages, j in 1:num_stages
        derivatives[i, j] = zero(u)
    end

    fsalfirst = zero(rate_prototype)
    k = zero(rate_prototype)
    ks = [zero(rate_prototype) for _ in 1:num_stages]
    fw = [zero(rate_prototype) for _ in 1:num_stages]
    du1 = zero(rate_prototype)

    tmp = zero(u)
    atmp = similar(u, uEltypeNoUnits)
    recursivefill!(atmp, false)
    jac_config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, dw[1])

    J, _ = build_J_W(alg, u, uprev, p, t, dt, f, jac_config, uEltypeNoUnits, Val(true))
    if J isa AbstractSciMLOperator
        error(
            "GaussLegendre does not support a matrix-free Jacobian: unlike the Radau " *
                "methods it solves a single coupled $(num_stages * n)-by-$(num_stages * n) " *
                "system rather than decoupled shifted systems, and no operator form of that " *
                "system is implemented. Use `RadauIIA3`, `RadauIIA5`, `RadauIIA9` or " *
                "`AdaptiveRadau` with a Krylov `linsolve`, or set `concrete_jac = true` " *
                "together with a factorization `linsolve`."
        )
    end

    W = similar(J, num_stages * n, num_stages * n)
    recursivefill!(W, false)
    linu0 = similar(_vec(ubuff))
    recursivefill!(linu0, false)
    linprob = LinearProblem(W, _vec(ubuff); u0 = linu0)
    linsolve = init(
        linprob, alg.linsolve,
        alias = LinearAliasSpecifier(alias_A = true, alias_b = true),
        assumptions = LinearSolve.OperatorAssumptions(true),
        verbose = verbose.linear_verbosity
    )

    rtol = reltol isa Number ? reltol : zero(reltol)
    atol = reltol isa Number ? firk_atol_buffer(u, typeof(reltol), reltol) : zero(reltol)

    return GaussLegendreCache(
        u, uprev, z, w, c_prime, dw, ubuff, utilde, derivatives,
        du1, fsalfirst, k, ks, fw,
        J, W,
        uf, tab, κ, one(uToltype), 10000,
        tmp, atmp, jac_config, linsolve, rtol, atol, one(dt), dt,
        Convergence, alg.step_limiter!, num_stages,
        zero(uToltype), zero(dt), 0, 0
    )
end
