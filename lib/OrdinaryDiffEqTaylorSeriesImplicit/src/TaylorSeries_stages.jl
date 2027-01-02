# In derivative-stage form the scaled coefficients v_k = h^k c_k(u) are unknowns:
#   R_0 = z + Σ_k b_k v_k - A_inc(uprev),                         u = uprev + z,
#   R_k = v_k - (h/k) F_{k-1}(u, v_1, …, v_{k-1}),               k = 1:Q.
# F_j is the j-th coefficient of f along the stage jet. Simplified Newton
# freezes J = f_u(u,t+h) and eliminates z, giving (I + C ⊗ hJ) δv = r,
# where r_1 = R_1 + hJ R_0, r_k = R_k for k ≥ 2, and δz = R_0 - Σ_k b_k δv_k.
# C has first row b_1 … b_Q and subdiagonal -1/k. Its eigendecomposition splits
# the system into I + λ_i hJ factors, one real per real eigenvalue and one
# complex per conjugate pair.

# C = T Λ T⁻¹ for the weights b_k (normalized Padé denominator coefficients), split into real
# eigenvalues and one representative (imag > 0) of each conjugate pair. The eigenvalues are
# -1/r over the roots r of D; the subdiagonal gives the eigenvectors in closed form,
# v_1 = 1, v_k = -v_{k-1}/(kλ).
const StageEigensystem = Tuple{
    Vector{Float64}, Vector{ComplexF64}, Matrix{Float64},
    Matrix{ComplexF64}, Matrix{Float64}, Matrix{ComplexF64},
}
# The eigensystem depends on the method alone: computed once per set of weights.
const STAGE_EIGENSYSTEMS = Dict{Vector{Float64}, StageEigensystem}()
const STAGE_EIGENSYSTEMS_LOCK = ReentrantLock()
function stage_eigensystem(weights)
    key = Float64[w for w in weights]
    return lock(STAGE_EIGENSYSTEMS_LOCK) do
        get!(() -> compute_stage_eigensystem(weights), STAGE_EIGENSYSTEMS, key)
    end::StageEigensystem
end
function compute_stage_eigensystem(weights)
    Q = length(weights) - 1
    roots = polynomial_roots([Float64(weights[k + 1]) / factorial(k) for k in 1:Q])
    λ = [-1 / r for r in roots]
    T = zeros(ComplexF64, Q, Q)
    for (i, l) in enumerate(λ)
        T[1, i] = 1
        for k in 2:Q
            T[k, i] = -T[k - 1, i] / (k * l)
        end
    end
    Tinv = small_inverse(T)
    isreal_λ = [abs(imag(l)) <= 1.0e-10 * abs(l) for l in λ]
    real_idx = findall(isreal_λ)
    cplx_idx = findall(i -> !isreal_λ[i] && imag(λ[i]) > 0, eachindex(λ))
    length(real_idx) + 2length(cplx_idx) == Q || error("stage eigensystem: unexpected eigenvalues $λ")
    return (
        real.(λ[real_idx]), λ[cplx_idx],
        real.(T[:, real_idx]), T[:, cplx_idx], real.(Tinv[real_idx, :]), Tinv[cplx_idx, :],
    )
end

# Inverse of a small matrix by Gauss-Jordan elimination with partial pivoting.
function small_inverse(A)
    Q = size(A, 1)
    M = hcat(copy(A), [i == j ? one(eltype(A)) : zero(eltype(A)) for i in 1:Q, j in 1:Q])
    for c in 1:Q
        p = argmax(i -> abs(M[i, c]), c:Q)
        if p != c
            for j in axes(M, 2)
                M[c, j], M[p, j] = M[p, j], M[c, j]
            end
        end
        pivot = M[c, c]
        for j in axes(M, 2)
            M[c, j] /= pivot
        end
        for i in 1:Q
            i == c && continue
            factor = M[i, c]
            for j in axes(M, 2)
                M[i, j] -= factor * M[c, j]
            end
        end
    end
    return M[:, (Q + 1):end]
end

# The factors (I + λ_i hJ) of the simplified Newton matrix, their solvers and work vectors.
struct StageFactors{T, LR, LC}
    λr::Vector{Float64}
    λc::Vector{ComplexF64}
    Tr::Matrix{Float64}        # Q × (real roots): columns of T
    Tc::Matrix{ComplexF64}     # Q × (pairs)
    Tir::Matrix{Float64}       # rows of T⁻¹
    Tic::Matrix{ComplexF64}
    Ar::Vector{Matrix{T}}
    Ac::Vector{Matrix{Complex{T}}}
    lr::Vector{LR}
    lc::Vector{LC}
    wr::Vector{Vector{T}}      # right-hand sides / solutions
    wc::Vector{Vector{Complex{T}}}
    direct::Bool               # factorize and solve in place with dense_lu!/dense_solve!
    pivr::Vector{Vector{Int}}  # their pivots
    pivc::Vector{Vector{Int}}
    bandr::Union{Nothing, Vector{TaylorBandLU{T}}}
    bandc::Union{Nothing, Vector{TaylorBandLU{Complex{T}}}}
    h::Base.RefValue{T}        # distance of the current factorizations
    hJ::Matrix{T}              # h J of the current factorizations
    rowchange::Vector{T}       # row sums of |hJ_new - hJ| and of the off-diagonal |hJ_new|
    rowsum::Vector{T}
end

# Use the in-place LU kernels for small dense factors with the default solver.
const DIRECT_LU_MAX = 24

function build_stage_factors(
        weights, J::AbstractMatrix{T}, linsolve_alg, linear_u, p, t;
        direct = linsolve_alg === nothing && size(J, 1) <= DIRECT_LU_MAX
    ) where {T}
    λr, λc, Tr, Tc, Tir, Tic = stage_eigensystem(weights)
    n = size(J, 1)
    make(A, b) = taylor_linear_workspace(A, b, linsolve_alg, linear_u, p, t)
    Ar = [zeros(T, n, n) for _ in λr]
    Ac = [zeros(Complex{T}, n, n) for _ in λc]
    wr = [zeros(T, n) for _ in λr]
    wc = [zeros(Complex{T}, n) for _ in λc]
    lr = direct ? Nothing[] : [make(Ar[i], wr[i]) for i in eachindex(λr)]
    lc = direct ? Nothing[] : [make(Ac[i], wc[i]) for i in eachindex(λc)]
    pivr = direct ? [zeros(Int, n) for _ in λr] : Vector{Int}[]
    pivc = direct ? [zeros(Int, n) for _ in λc] : Vector{Int}[]
    try_band = linsolve_alg === nothing && !direct && T <: Union{Float32, Float64}
    bandr = try_band ? [TaylorBandLU(A) for A in Ar] : nothing
    bandc = try_band ? [TaylorBandLU(A) for A in Ac] : nothing
    return StageFactors{T, eltype(lr), eltype(lc)}(
        λr, λc, Tr, Tc, Tir, Tic, Ar, Ac, lr, lc, wr, wc,
        direct, pivr, pivc, bandr, bandc,
        Ref(convert(T, NaN)), zeros(T, n, n), zeros(T, direct ? 0 : n), zeros(T, direct ? 0 : n)
    )
end

# LinearSolve determines its cache types when the factors are first built.
mutable struct DeferredStageFactors{F}
    value::Union{Nothing, F}
end

function deferred_stage_factors(J::AbstractMatrix{T}, direct) where {T}
    F = direct ? StageFactors{T, Nothing, Nothing} : StageFactors{T}
    return DeferredStageFactors{F}(nothing)
end

stage_factors!(S::StageFactors, integrator, cache, weights) = S
function stage_factors!(slot::DeferredStageFactors{F}, integrator, cache, weights) where {F}
    factors = slot.value
    if factors === nothing
        factors = build_stage_factors(
            weights, cache.J, nothing, integrator.u, integrator.p, integrator.t;
            direct = cache.direct_lu
        )
        slot.value = factors
    end
    return factors::F
end

function reset_stage_bands!(slot::DeferredStageFactors)
    slot.value === nothing || reset_stage_bands!(slot.value)
    return nothing
end

# Derivative stages need a dense copy of the validated endpoint Jacobian.
@inline copy_endpoint_jacobian!(dest, src) = copyto!(dest, src)
function copy_endpoint_jacobian!(dest, src::TaylorBandMatrix)
    src.upper < 0 && return copyto!(dest, src.data)
    fill!(dest, zero(eltype(dest)))
    @inbounds for j in axes(src, 2), i in stored_rows(src, j)
        dest[i, j, 1] = src.data[src.upper + 1 + i - j, j]
    end
    return dest
end

# A partial LU has incomplete pivots and must never reach back substitution.
function dense_lu!(A::AbstractMatrix, piv::AbstractVector{Int})
    lu_factor!(A, piv) ||
        throw(TaylorLinearSolveFailure("ImplicitTaylor encountered a singular or nonfinite LU factor"))
    return A
end
dense_solve!(A::AbstractMatrix, piv::AbstractVector{Int}, b::AbstractVector) =
    check_finite_solution(lu_solve!(A, piv, b))

# The two defects share the same pivots but can have different zero entries.
@inline function substitute_pair!(A, piv, n, B)
    @inbounds for k in 1:n
        p = piv[k]
        if p != k
            B[k, 1], B[p, 1] = B[p, 1], B[k, 1]
            B[k, 2], B[p, 2] = B[p, 2], B[k, 2]
        end
    end
    @inbounds for j in 1:2:(n - 1)
        x, y = B[j, 1], B[j, 2]
        a, b = B[j + 1, 1], B[j + 1, 2]
        if !iszero(x) && !iszero(y)
            a -= A[j + 1, j] * x
            b -= A[j + 1, j] * y
            B[j + 1, 1], B[j + 1, 2] = a, b
            if !iszero(a) && !iszero(b)
                for i in (j + 2):n
                    m, t = A[i, j], A[i, j + 1]
                    B[i, 1] = (B[i, 1] - m * x) - t * a
                    B[i, 2] = (B[i, 2] - m * y) - t * b
                end
                continue
            end
        else
            iszero(x) || (B[j + 1, 1] -= A[j + 1, j] * x)
            iszero(y) || (B[j + 1, 2] -= A[j + 1, j] * y)
        end
        # Sparse right-hand sides can have different active columns.
        for col in 1:2, k in j:(j + 1)
            c = B[k, col]
            iszero(c) && continue
            for i in (j + 2):n
                B[i, col] -= A[i, k] * c
            end
        end
    end
    @inbounds for j in n:-2:2
        x, y = B[j, 1] / A[j, j], B[j, 2] / A[j, j]
        a = (B[j - 1, 1] - A[j - 1, j] * x) / A[j - 1, j - 1]
        b = (B[j - 1, 2] - A[j - 1, j] * y) / A[j - 1, j - 1]
        B[j, 1], B[j, 2] = x, y
        B[j - 1, 1], B[j - 1, 2] = a, b
        for i in 1:(j - 2)
            m, t = A[i, j], A[i, j - 1]
            B[i, 1] = (B[i, 1] - m * x) - t * a
            B[i, 2] = (B[i, 2] - m * y) - t * b
        end
    end
    if isodd(n)
        @inbounds B[1, 1] /= A[1, 1]
        @inbounds B[1, 2] /= A[1, 1]
    end
    return check_finite_solution(B)
end

function dense_solve!(A::AbstractMatrix, piv::AbstractVector{Int}, B::AbstractMatrix)
    if size(B, 2) == 2 && A isa Matrix{<:Union{Float32, Float64}} && B isa Matrix{eltype(A)}
        return direct_kernel!(substitute_pair!, A, piv, B)
    end
    for j in axes(B, 2)
        dense_solve!(A, piv, @view(B[:, j]))
    end
    return B
end

nfactorizations(S::StageFactors) = length(S.λr) + length(S.λc)
nfactorizations(slot::DeferredStageFactors) = slot.value === nothing ? 0 : nfactorizations(slot.value)

@inline stage_band(::Nothing, i) = nothing
@inline stage_band(bands, i) = bands[i]

reset_stage_bands!(::Nothing) = nothing
function reset_stage_bands!(S::StageFactors)
    S.bandr === nothing || foreach(reset_band!, S.bandr)
    S.bandc === nothing || foreach(reset_band!, S.bandc)
    return nothing
end

# Form I + λ_i hJ for every root. Narrow factors are ready for back
# substitution here. Other solvers factorize on the next solve.
function form_stage_factors!(S::StageFactors, J, h)
    for (i, λ) in enumerate(S.λr)
        prepare_factor!(stage_band(S.bandr, i), S.Ar[i], J, true, λ * h)
    end
    for (i, λ) in enumerate(S.λc)
        prepare_factor!(stage_band(S.bandc, i), S.Ac[i], J, true, λ * h)
    end
    S.h[] = h
    S.hJ .= h .* J
    return nothing
end

# Check the row-relative change of every factor I + λ_i hJ. The off-diagonal
# differences are |λ_i| times the corresponding differences in hJ.
function stage_factors_outdated(S::StageFactors, J, h, cutoff)
    isnan(S.h[]) && return true
    n = size(J, 1)
    # Match the rounding of the workspace sums on the direct path.
    if S.direct
        T = eltype(S.hJ)
        @inbounds for k in 1:n
            change = offdiag = zero(T)
            for j in 1:n
                x = h * J[k, j]
                change = convert(T, change + abs(x - S.hJ[k, j]))
                k == j || (offdiag = convert(T, offdiag + abs(x)))
            end
            stage_row_changed(S, h * J[k, k], change, offdiag, cutoff) && return true
        end
        return false
    end
    change, offdiag = S.rowchange, S.rowsum
    fill!(change, zero(eltype(change)))
    fill!(offdiag, zero(eltype(offdiag)))
    @inbounds for j in 1:n
        for k in 1:n
            x = h * J[k, j]
            change[k] += abs(x - S.hJ[k, j])
            k == j || (offdiag[k] += abs(x))
        end
    end
    @inbounds for k in 1:n
        stage_row_changed(S, h * J[k, k], change[k], offdiag[k], cutoff) && return true
    end
    return false
end

@inline function stage_row_changed(S, x, change, offdiag, cutoff)
    for λ in S.λr
        abs(λ) * change > cutoff * max(one(x), abs(1 + λ * x) + abs(λ) * offdiag) && return true
    end
    for λ in S.λc
        abs(λ) * change > cutoff * max(one(x), abs(1 + λ * x) + abs(λ) * offdiag) && return true
    end
    return false
end

@inline function solve_stage_factor!(integrator, linsolve, A, w, factorize)
    # The linear solver's solution buffer must not alias its right-hand side.
    result = factorize ? checked_dolinsolve(integrator, linsolve; A, b = w) :
        checked_dolinsolve(integrator, linsolve; b = w)
    return copyto!(w, result.u)
end

# dv ← (I + C ⊗ hJ)⁻¹ rb, factorizing the formed factors first when `factorize`.
# The method order is known at the call site. Keep the short transform
# loops independent of the runtime state dimension and the linear backend.
function solve_stage_factors!(integrator, S::StageFactors, dv, rb, n, factorize, degree = size(S.Tr, 1))
    Q = _unwrap_val(degree)
    for i in eachindex(S.λr)
        w = S.wr[i]
        @inbounds for k in 1:n
            acc = zero(eltype(w))
            for m in 1:Q
                acc += S.Tir[i, m] * rb[(m - 1) * n + k]
            end
            w[k] = acc
        end
        if S.direct
            factorize && dense_lu!(S.Ar[i], S.pivr[i])
            dense_solve!(S.Ar[i], S.pivr[i], w)
        elseif band_active(stage_band(S.bandr, i))
            solve_band!(S.Ar[i], stage_band(S.bandr, i), w)
        else
            solve_stage_factor!(integrator, S.lr[i], S.Ar[i], w, factorize)
        end
    end
    for i in eachindex(S.λc)
        w = S.wc[i]
        @inbounds for k in 1:n
            acc = zero(eltype(w))
            for m in 1:Q
                acc += S.Tic[i, m] * rb[(m - 1) * n + k]
            end
            w[k] = acc
        end
        if S.direct
            factorize && dense_lu!(S.Ac[i], S.pivc[i])
            dense_solve!(S.Ac[i], S.pivc[i], w)
        elseif band_active(stage_band(S.bandc, i))
            solve_band!(S.Ac[i], stage_band(S.bandc, i), w)
        else
            solve_stage_factor!(integrator, S.lc[i], S.Ac[i], w, factorize)
        end
    end
    # A real Padé denominator normally has one real root for odd Q and
    # none for even Q. Always use the actual split if it differs.
    if length(S.λr) == Q % 2 && length(S.λc) == Q ÷ 2
        stage_back_transform!(dv, S, n, Q, Q % 2, Q ÷ 2)
    else
        stage_back_transform!(dv, S, n, Q, length(S.λr), length(S.λc))
    end
    return dv
end

@inline function stage_back_transform!(dv, S, n, Q, nr, nc)
    @inbounds for m in 1:Q, k in 1:n
        acc = zero(eltype(dv))
        for i in 1:nr
            acc += S.Tr[m, i] * S.wr[i][k]
        end
        for i in 1:nc
            acc += 2 * real(S.Tc[m, i] * S.wc[i][k])
        end
        dv[(m - 1) * n + k] = acc
    end
    return dv
end

@noinline function init_stage_workspace!(cache, alg::ImplicitTaylor{P, Q}, p) where {P, Q}
    n = length(cache.u)
    update_stage_kernels!(cache, SciMLBase.unwrapped_f(cache.wrapped_f), p, Q, n)
    T = eltype(cache.tmp)
    JT = eltype(cache.J)
    cache.V = zeros(T, n, Q)
    cache.V0 = zeros(T, n, Q)
    cache.Fst = zeros(T, n, Q)
    cache.Jst = zeros(JT, n, n, 1)
    cache.Jprev = zeros(JT, n, n, 1)
    cache.endpoint_jac_u = similar(cache.tmp)
    cache.rb = zeros(T, Q * n)
    cache.dv = zeros(T, Q * n)
    cache.r0 = similar(cache.tmp)
    cache.dz = similar(cache.tmp)
    cache.leak_p = similar(cache.tmp)
    cache.leak_q = similar(cache.tmp)
    cache.leak_w = similar(cache.tmp)
    cache.stage_initialized = true
    return nothing
end

@inline function same_state(a, b)
    length(a) == length(b) || return false
    @inbounds for i in eachindex(a, b)
        x, y = a[i], b[i]
        (x == y && x === y) || return false
    end
    return true
end

# R_0 into r0 and the right-hand side r_1 = R_1 + hJ R_0, r_k = R_k (k ≥ 2) into rb. The
# elimination term uses the matrix of the factors, `scale * J` (h0 J0 for kept factors).
function stage_residual!(rb, r0, z, V, Fst, J, A, weights, h, scale = h)
    n, Q = size(V, 1), length(weights) - 1
    @inbounds for i in 1:n
        acc = z[i] - A[i]
        for k in 1:Q
            acc += weights[k + 1] * V[i, k]
        end
        r0[i] = acc
    end
    # A wider accumulator must round only once, when stored in rb.
    Tacc = promote_type(eltype(V), eltype(Fst), eltype(J), eltype(r0), typeof(h), typeof(scale))
    if n <= DIRECT_LU_MAX || Tacc !== eltype(rb)
        @inbounds for i in 1:n
            acc = V[i, 1] - h * Fst[i, 1]
            for j in 1:n
                acc += scale * J[i, j] * r0[j]
            end
            rb[i] = acc
        end
    else
        @inbounds for i in 1:n
            rb[i] = V[i, 1] - h * Fst[i, 1]
        end
        @inbounds for j in 1:n
            x = scale * r0[j]
            for i in 1:n
                rb[i] += J[i, j] * x
            end
        end
    end
    @inbounds for k in 2:Q
        s = h / k
        b0 = (k - 1) * n
        for i in 1:n
            rb[b0 + i] = V[i, k] - s * Fst[i, k]
        end
    end
    return rb
end

# Stage predictor: the previous step's converged stages v_k = h0^k c_k(uprev) rescaled to h.
function stage_predictor!(V, V0, valid, h0, h)
    if valid && !iszero(h0)
        ratio = h / h0
        scale = one(ratio)
        @inbounds for k in axes(V, 2)
            scale *= ratio
            for i in axes(V, 1)
                V[i, k] = scale * V0[i, k]
            end
        end
    else
        fill!(V, zero(eltype(V)))
    end
    return V
end

# δz = R_0 - Σ_k b_k δv_k from the stage corrections.
function stage_increment_correction!(dz, r0, dv, V, weights)
    n, Q = size(V, 1), length(weights) - 1
    @inbounds for i in 1:n
        acc = r0[i]
        for k in 1:Q
            acc -= weights[k + 1] * dv[(k - 1) * n + i]
        end
        dz[i] = acc
    end
    return dz
end

# Scale the stage-value correction by the integration tolerances.
stage_correction_norm!(atmp, dz, uprev, u, abstol, reltol, internalnorm, t) =
    (
    @.. broadcast = false atmp = calculate_residuals(abs(dz), uprev, u, abstol, reltol, internalnorm, t);
    internalnorm(atmp, t)
)

# Recompute the equations at the updated iterate. A small correction to z can
# hide large, cancelling corrections to the auxiliary Taylor coefficients.
function check_derivative_defect!(integrator, cache, t, tc, h, uprev, weights)
    (; κ, uintermediate, utilde, V, Fst, tmp, tmp_embedded, stage_error, Mtmp) = cache
    (; adaptive, abstol, reltol, internalnorm) = integrator.opts
    Q = length(weights) - 1
    all(isfinite, V) || return oftype(κ, Inf), false
    cache.stage_values(Fst, uintermediate, V, tc, h)
    all(isfinite, Fst) || return oftype(κ, Inf), false

    filter_ready = false
    paired = false
    try_reduced = adaptive && (iszero(cache.reduced_check_h) || 2 * abs(h) < cache.reduced_check_h)
    if adaptive
        cache.polynomial_check(tmp, tmp_embedded, cache.Jcheck, uintermediate, tc, h)
        integrator.stats.njacs += 1
        cache.ncheckjac += 1
        # Reuse the filter for both the reduced equation and the embedded
        # residual when the backend supports two right-hand sides.
        if try_reduced
            @. stage_error = utilde + tmp - cache.rhs
            if all(isfinite, stage_error)
                paired = cache.linsolve_filter.u isa AbstractMatrix
                if paired
                    @. tmp_embedded = utilde + tmp_embedded - cache.rhs_embedded
                end
                filter_error!(
                    integrator, cache, stage_error, Q, weights[2], h, Mtmp,
                    paired ? tmp_embedded : nothing
                )
                filter_ready = true
                reduced = stage_correction_norm!(
                    cache.atmp, stage_error, uprev, uintermediate, abstol, reltol, internalnorm, t
                )
                if isfinite(reduced) && reduced <= κ
                    cache.reduced_check_h = zero(h)
                    return reduced, paired
                end
            end
        end
    end

    # Validate each lifted equation separately. R_0 is already in solution
    # units. R_k contributes to the eliminated residual through degree Q-k,
    # so apply k filter factors for adaptive steps. A fixed step needs no LTE
    # filter, which can have poles even when the Padé equation is invertible.
    r = cache.r0
    @inbounds for i in eachindex(r)
        value = utilde[i] - cache.rhs[i]
        for k in 1:Q
            value += weights[k + 1] * V[i, k]
        end
        r[i] = value
    end
    all(isfinite, r) || return oftype(κ, Inf), false
    defect = stage_correction_norm!(cache.atmp, r, uprev, uintermediate, abstol, reltol, internalnorm, t)
    for k in 1:Q
        @inbounds for i in eachindex(r)
            r[i] = V[i, k] - (h / k) * Fst[i, k]
        end
        all(isfinite, r) || return oftype(κ, Inf), false
        if adaptive
            if filter_ready
                apply_filter_factors!(integrator, cache, r, k)
            else
                filter_error!(integrator, cache, r, Q, weights[2], h, Mtmp; count = k)
                filter_ready = true
            end
        end
        defect = max(defect, stage_correction_norm!(cache.atmp, r, uprev, uintermediate, abstol, reltol, internalnorm, t))
    end
    # The reduced jet can be rounding-limited at large distances. Reconsider
    # it after halving the distance; the lifted check remains mandatory here.
    if try_reduced && isfinite(defect) && defect <= κ
        cache.reduced_check_h = abs(h)
    end
    return defect, paired
end

function apply_stage_correction!(z, V, dz, dv)
    n, Q = size(V, 1), size(V, 2)
    @inbounds for i in 1:n
        z[i] -= dz[i]
    end
    @inbounds for k in 1:Q, i in 1:n
        V[i, k] -= dv[(k - 1) * n + i]
    end
    return nothing
end

# :auto retries a failed reduced solve at the same step size in derivative form.
# In adaptive mode it also switches when slow convergence prevents proposed
# growth, and probes the reduced form again after fast steps, with backoff.
function hand_over_to_stages!(cache, adaptive)
    cache.recovery_since_accept = cache.stage_recovery
    if adaptive
        cache.stage_trial && (cache.stage_probe *= 2)
        cache.use_stages = true
        cache.stage_handover = true
    end
    cache.stage_trial = false
    cache.stage_streak = 0
    return nothing
end

# Mode bookkeeping at an accepted step (adaptive :auto), with the controller's
# effective q before Newton feedback (q < 1: growth).
function stage_mode_feedback!(state, q)
    held = state.newton_limit || state.recovery_since_accept
    if state.use_stages
        if state.newton_failed || held
            state.stage_streak = 0
        else
            state.stage_streak += 1
            if state.stage_streak >= state.stage_probe
                state.use_stages = false
                state.stage_trial = true
                state.stage_streak = 0
            end
        end
    elseif held && q < one(q)
        state.stage_trial && (state.stage_probe *= 2)
        state.use_stages = true
        state.stage_trial = false
        state.stage_streak = 0
    else
        state.stage_trial && (state.stage_probe = 1)
        state.stage_trial = false
    end
    state.stage_handover = false
    return nothing
end

# Estimate how a stage correction δ would leak into the next explicit Padé
# polynomial. Approximate the next Jacobian by J + (J - Jprev) and use
# Σ_k a_k h^k/k! [(2J - Jprev)^k - J^k] δ, then apply one error-filter factor
# and scale by the integration tolerances. The leak vanishes for constant J.
# The stopping rule scales the measured leak by η to estimate the remaining error.
function stage_leak_norm!(
        integrator, cache, δ, J, Jprev, h, Q, explicit_weights, b1, uprev, u,
        abstol, reltol, internalnorm, t
    )
    stage_error = stage_leak_error!(cache, δ, J, Jprev, h, explicit_weights)
    # Project the fast part out with one factor of the error filter (factorized here and
    # reused by the error estimate).
    filter_error!(integrator, cache, stage_error, Q, b1, h, J; count = 1)
    return stage_correction_norm!(cache.atmp, stage_error, uprev, u, abstol, reltol, internalnorm, t)
end

@inline function stage_leak_error!(cache, δ, J, Jprev, h, explicit_weights)
    (; leak_p, leak_q, leak_w, stage_error) = cache
    P = length(explicit_weights) - 1
    fill!(stage_error, zero(eltype(stage_error)))
    hk = one(h)
    kfact = 1
    for k in 1:P
        hk *= h
        kfact *= k
        c = explicit_weights[k + 1] * hk / kfact
        if k == 1
            matvec!(leak_q, J, δ, Jprev, zero(c))
            matvec!(leak_p, J, δ, Jprev, one(c))
        else
            # After J*q, the old q is free to hold (2J - Jprev)*p. Rotate
            # the three local buffers without copying or modifying δ.
            matvec!(leak_w, J, leak_q, Jprev, zero(c))
            matvec!(leak_q, J, leak_p, Jprev, one(c))
            leak_q, leak_p, leak_w = leak_w, leak_q, leak_p
        end
        @. stage_error += c * (leak_p - leak_q)
    end
    return stage_error
end

# w ← J x + α (J - B) x, column by column (α = 0: J x; α = 1: (2J - B) x).
function matvec!(w, J, x, B, α)
    n = length(x)
    fill!(w, zero(eltype(w)))
    @inbounds for j in 1:n
        xj = x[j]
        if iszero(α)
            @simd for i in 1:n
                w[i] += J[i, j] * xj
            end
        else
            @simd for i in 1:n
                w[i] += (J[i, j] + α * (J[i, j] - B[i, j])) * xj
            end
        end
    end
    return w
end

# Solve the derivative-stage equations with f_u evaluated at the predictor.
# Adaptive solves reuse factors within the row cutoff and refresh when needed.
function derivative_stage!(integrator, cache, t, dt, uprev, u, tc, distance, weights, new_step)
    if !cache.stage_initialized
        init_stage_workspace!(cache, unwrap_alg(integrator, true), integrator.p)
    end
    factors = stage_factors!(cache.stage_factors, integrator, cache, weights)
    return derivative_stage!(integrator, cache, t, dt, uprev, u, tc, distance, weights, new_step, factors)
end

function derivative_stage!(
        integrator, cache, t, dt, uprev, u, tc, distance, weights, new_step, stage_factors::StageFactors
    )
    (; κ, uintermediate, rhs, utilde) = cache
    (; V, V0, Fst, Jst, rb, r0, dz) = cache
    alg = unwrap_alg(integrator, true)
    (; internalnorm, abstol, reltol, adaptive) = integrator.opts
    (; maxiters) = alg
    stats = integrator.stats
    h = distance
    θ_slow = convert(typeof(κ), 1 // 2)
    κ_second = κ * convert(typeof(κ), 1 // 10)
    tiny = κ * convert(typeof(κ), 1 // 1000)
    ηleak = leak_stop_rate(cache, h)   # leak rate estimate: an earlier step's until measured here
    leak_measured = false
    dv = cache.dv
    n = length(uprev)
    J = @view Jst[:, :, 1]
    cache.embedded_filtered = false
    # A retry at the same predictor can reuse its Jacobian.
    evaluate = !(cache.stage_jac_valid && (cache.constant_stage_jacobian || (adaptive && !new_step)))
    force = !adaptive && !cache.constant_stage_jacobian
    η = ndw = ndwprev = θ = one(κ)
    converged = false
    measured = false
    cache_retry = false
    iter = 0
    total_iter = 0
    # Cache the start-of-step Jacobian for the leak estimate. Reuse the previous
    # step's validated endpoint Jacobian when the state and time match exactly.
    P, Q = _unwrap_val(alg.order), _unwrap_val(alg.order_q)
    leak_test = P >= 1 && !cache.constant_stage_jacobian
    if leak_test && (new_step || !cache.jprev_valid)
        if cache.endpoint_jac_valid && cache.endpoint_jac_t == t &&
                same_state(cache.endpoint_jac_u, uprev)
            copy_endpoint_jacobian!(cache.Jprev, cache.Mtmp)
        else
            copyto!(uintermediate, uprev)
            cache.stage_jac(Fst, cache.Jprev, uintermediate, V, t, h)
            stats.njacs += 1
        end
        cache.jprev_valid = true
    end
    cache.endpoint_jac_valid = false
    explicit_weights = pade_increment_coefficients(Val(P), Val(Q))[1]
    Jprev = @view cache.Jprev[:, :, 1]
    for attempt in 1:2
        taylor_initial_guess!(integrator, cache, alg, t, dt, uprev, true)
        @. uintermediate = uprev + utilde
        stage_predictor!(V, V0, cache.stages_valid, cache.stages_h, h)
        cache.status = VerySlowConvergence
        η = one(η)
        iter = 0
        jac_iter = 1
        θ_from = 3
        refresh = false       # refresh the matrix at the current iterate before the next solve
        refreshed = false     # at most one refresh per attempt
        fresh_matrix = false  # the matrix in use was evaluated in this attempt
        leak_prev = zero(κ)   # leak of the last tested correction and its iteration
        leak_iter = 0
        validation_previous = oftype(κ, Inf)
        while iter < maxiters
            iter += 1
            total_iter += 1
            stats.nnonliniter += 1
            factorize = false
            if iter == 1 || refresh || !adaptive
                jac_now = evaluate || refresh || (!adaptive && !cache.constant_stage_jacobian)
                if jac_now
                    cache.stage_jac(Fst, Jst, uintermediate, V, tc, h)
                    stats.njacs += 1
                    cache.ncoefjac += 1
                    cache.stage_jac_valid = true
                else
                    cache.stage_values(Fst, uintermediate, V, tc, h)
                end
                outdated = !cache.lu_stages_valid ||
                    (
                    adaptive ? stage_factors_outdated(stage_factors, J, h, matrix_cutoff(alg)) :
                        stage_factors.h[] != h
                )
                if force || refresh || outdated
                    form_stage_factors!(stage_factors, J, h)
                    cache.lu_stages_valid = true
                    factorize = true
                    # Kept factors are not fresh: if they fail, the attempt is retried.
                    jac_now && (fresh_matrix = true)
                end
                if refresh
                    cache.nendpoint_refresh += 1
                    cache.recovery_since_accept = true
                    refresh = false
                end
                jac_iter = iter
                θ_from = iter + 2
            else
                cache.stage_values(Fst, uintermediate, V, tc, h)
            end
            stage_residual!(rb, r0, utilde, V, Fst, stage_factors.hJ, rhs, weights, h, one(h))
            factorize && (stats.nw += nfactorizations(stage_factors))
            solve_stage_factors!(integrator, stage_factors, dv, rb, n, factorize, Val(Q))
            stats.nsolve += nfactorizations(stage_factors)
            stage_increment_correction!(dz, r0, dv, V, weights)
            iter > 1 && (ndwprev = ndw)
            ndw = stage_correction_norm!(cache.atmp, dz, uprev, uintermediate, abstol, reltol, internalnorm, t)
            if !isfinite(ndw)
                cache.status = Divergence
                break
            end
            apply_stage_correction!(utilde, V, dz, dv)
            @. uintermediate = uprev + utilde

            bad_convergence = false
            slow = false
            if iter >= θ_from
                θ = ndw / ndwprev
                bad_convergence = θ > 2 || (adaptive && θ >= one(θ))
                slow = adaptive && θ > θ_slow
                η = θ / (1 - θ)
            end
            candidate = ndw <= tiny || (adaptive ? iter == jac_iter + 1 : iter >= 2) && ndw < κ_second ||
                (iter >= θ_from && η >= zero(η) && η * ndw < κ)
            if candidate && !bad_convergence && leak_test
                # Bound the remaining correction’s effect on the next explicit polynomial.
                leak = stage_leak_norm!(
                    integrator, cache, dz, J, Jprev, h, Q, explicit_weights,
                    weights[2], uprev, uintermediate, abstol, reltol, internalnorm, t
                )
                if leak_iter > 0 && leak_prev > zero(leak_prev) && isfinite(leak)
                    # Per-iteration contraction of the leak since the last tested correction.
                    θf = (leak / leak_prev)^(1 // (iter - leak_iter))
                    ηleak = θf < θ_slow ? θf / (1 - θf) : one(θf)
                    leak_measured = true
                end
                leak_prev, leak_iter = leak, iter
                candidate = isfinite(leak) && ηleak * leak < κ
                candidate || (cache.nleak += 1)
            end
            if candidate && !bad_convergence
                defect, paired = check_derivative_defect!(integrator, cache, t, tc, h, uprev, weights)
                if isfinite(defect) && defect <= κ
                    cache.embedded_filtered = paired
                    converged = true
                    break
                end
                cache.nvalidation_fail += 1
                if !isfinite(defect)
                    cache.status = Divergence
                    break
                end
                # Let the verified residual contract and refresh once if it stalls.
                η = one(η)
                θ_from = iter + 2
                if !refreshed && defect >= θ_slow * validation_previous
                    refreshed = refresh = true
                end
                validation_previous = defect
                continue
            end
            if bad_convergence
                cache.status = Divergence
                break
            end
            if slow
                # A kept or stale matrix: refresh it at the current iterate once.
                if !refreshed
                    refreshed = true
                    refresh = true
                    continue
                end
                cache.status = VerySlowConvergence
                break
            end
            # The remaining budget cannot reach the tolerance at this θ.
            if adaptive && iter >= θ_from && θ < one(θ) &&
                    ndw * θ^(maxiters - iter) > κ * (1 - θ)
                cache.status = VerySlowConvergence
                break
            end
        end
        measured = iter >= θ_from
        # Retry once from the predictor with a fresh matrix unless this attempt already had one.
        (converged || fresh_matrix || attempt == 2) && break
        cache.nrestart += 1
        cache_retry = true
        evaluate = true
        force = true
    end
    cache.iter = total_iter
    if !converged
        cache.stage_jac_valid = false
        cache.lu_stages_valid = false
        cache.newton_failed = true
        adaptive && record_newton_failure!(cache, dt)
        integrator.force_stepfail = true
        stats.nnonlinconvfail += 1
        return false
    end
    cache.status = Convergence
    fast = !measured || zero(η) <= η <= fast_convergence_cutoff(alg)
    cache_retry && !fast && (cache.recovery_since_accept = true)
    leak_measured && (cache.ηleak = ηleak; cache.ηleak_h = abs(h))
    record_newton_convergence!(cache, measured, η, alg)
    # Only validated candidates contribute predictor history. Validation also
    # prepared the embedded polynomial and the endpoint Jacobian for adaptivity.
    copyto!(V0, V)
    cache.stages_h = h
    cache.stages_valid = true
    cache.fsallast_ready = true
    if !adaptive
        copyto!(cache.Mtmp, @view(Jst[:, :, 1]))
    elseif leak_test
        save_endpoint_jacobian!(cache, uintermediate, tc)
    end
    u .= uintermediate
    return true
end
