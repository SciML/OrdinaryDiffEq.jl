# Newton and filter matrices can require different permutations.
mutable struct TaylorBandLU{T}
    lower::Int   # -1 before the first factorization, -2 for LinearSolve
    upper::Int
    reordered::Bool
    perm::Vector{Int}
    piv::Vector{Int}
    work::Vector{T}
end

function TaylorBandLU(A::AbstractMatrix{T}) where {T}
    n = size(A, 1)
    return TaylorBandLU(-1, 0, false, Vector{Int}(undef, n), Vector{Int}(undef, n), Vector{T}(undef, n))
end

@inline band_active(::Nothing) = false
@inline band_active(F::TaylorBandLU) = F.lower >= 0
reset_band!(::Nothing) = nothing
function reset_band!(F::TaylorBandLU)
    F.lower = -1
    F.reordered = false
    return nothing
end

# Traverse the undirected pattern of A. A new mark reuses the visited array.
@inline function enqueue_neighbors!(queue, seen, A, j, tail, mark)
    @inbounds for i in axes(A, 1)
        if seen[i] != mark && !(iszero(A[i, j]) && iszero(A[j, i]))
            tail += 1
            queue[tail] = i
            seen[i] = mark
        end
    end
    return tail
end

function band_order_bfs!(perm, seen, A)
    fill!(seen, 0)
    head, tail = 1, 0
    @inbounds for start in axes(A, 1)
        iszero(seen[start]) || continue
        tail += 1
        perm[tail] = start
        seen[start] = 1
        while head <= tail
            j = perm[head]
            head += 1
            tail = enqueue_neighbors!(perm, seen, A, j, tail, 1)
        end
    end
    return nothing
end

# Return the depth and a minimum-degree vertex in the last level.
function bfs_eccentricity!(queue, seen, deg, A, start, mark)
    head = 1
    tail = 1
    queue[1] = start
    seen[start] = mark
    level_end = 1
    level_start = 1
    depth = 0
    @inbounds while head <= tail
        if head > level_end
            depth += 1
            level_start = head
            level_end = tail
        end
        j = queue[head]
        head += 1
        tail = enqueue_neighbors!(queue, seen, A, j, tail, mark)
    end
    far = queue[level_start]
    far_deg = deg[far]
    @inbounds for pos in (level_start + 1):tail
        v = queue[pos]
        dv = deg[v]
        if dv < far_deg || (dv == far_deg && v < far)
            far = v
            far_deg = dv
        end
    end
    return depth, far
end

# Cuthill–McKee ordering with a pseudo-peripheral start in each component.
function band_order!(perm, seen, A)
    n = size(A, 1)
    deg = Vector{Int}(undef, n)
    @inbounds for j in 1:n
        d = 0
        for i in 1:n
            if i != j && !(iszero(A[i, j]) && iszero(A[j, i]))
                d += 1
            end
        end
        deg[j] = d
    end
    queue = Vector{Int}(undef, n)
    probe_seen = zeros(Int, n)
    fill!(seen, 0)
    mark = 0
    head, tail = 1, 0
    @inbounds for seed in 1:n
        iszero(seen[seed]) || continue
        start = seed
        mark += 1
        best_depth, far = bfs_eccentricity!(queue, probe_seen, deg, A, start, mark)
        for _ in 1:4
            far == start && break
            mark += 1
            next_depth, next_far = bfs_eccentricity!(queue, probe_seen, deg, A, far, mark)
            if next_depth > best_depth
                start = far
                best_depth = next_depth
                far = next_far
            else
                break
            end
        end
        tail += 1
        perm[tail] = start
        seen[start] = 1
        while head <= tail
            j = perm[head]
            head += 1
            first_new = tail + 1
            tail = enqueue_neighbors!(perm, seen, A, j, tail, 1)
            # New neighbors arrive in index order, so a stable sort preserves ties.
            for p in (first_new + 1):tail
                v = perm[p]
                dv = deg[v]
                q = p - 1
                while q >= first_new && deg[perm[q]] > dv
                    perm[q + 1] = perm[q]
                    q -= 1
                end
                perm[q + 1] = v
            end
        end
    end
    return nothing
end

function has_at_most_half_nonzeros(A)
    limit = length(A) ÷ 2
    nnz = 0
    @inbounds for x in A
        if !iszero(x)
            nnz += 1
            nnz > limit && return false
        end
    end
    return true
end

# Pivoting can widen the upper band to l + u. Use band LU when the
# estimated n(l + 1)(l + u + 1) updates cost at most half of dense LU (n³/3).
@inline band_worthwhile(n, l, u) = 6 * (l + 1) * (l + u + 1) <= n * n

# LU reserves l extra superdiagonals for pivot fill. If retracing yields a
# dense pattern, upper = -1 selects square storage without changing cache type.
struct TaylorBandMatrix{T, M <: AbstractMatrix{T}} <: AbstractMatrix{T}
    data::M
    upper::Int
end

function TaylorBandMatrix(::Type{T}, n, band; factor = false) where {T}
    band === nothing && return TaylorBandMatrix(zeros(T, n, n), -1)
    l, u = band
    upper = factor ? l + u : u
    return TaylorBandMatrix(zeros(T, l + upper + 1, n), upper)
end

Base.size(A::TaylorBandMatrix) = (size(A.data, 2), size(A.data, 2))
@inline band_row(A, i, j) = A.upper < 0 ? i : A.upper + 1 + i - j
@inline stored_rows(A, j) = axes(A, 1)
@inline function stored_rows(A::TaylorBandMatrix, j)
    A.upper < 0 && return 1:size(A, 1)
    return max(1, j - A.upper):min(size(A, 1), j + size(A.data, 1) - A.upper - 1)
end

@inline function Base.getindex(A::TaylorBandMatrix{T}, i::Int, j::Int) where {T}
    @boundscheck checkbounds(A, i, j)
    r = band_row(A, i, j)
    1 <= r <= size(A.data, 1) || return zero(T)
    return @inbounds A.data[r, j]
end

@inline function Base.setindex!(A::TaylorBandMatrix, x, i::Int, j::Int)
    @boundscheck checkbounds(A, i, j)
    r = band_row(A, i, j)
    if 1 <= r <= size(A.data, 1)
        @inbounds A.data[r, j] = x
    elseif !iszero(x)
        throw(ArgumentError("nonzero outside the symbolic Taylor band"))
    end
    return A
end

@inline matrix_storage(A) = A
@inline matrix_storage(A::TaylorBandMatrix) = A.data
@inline first_jacobian(A, Jk) = @view Jk[:, :, 1]
@inline first_jacobian(A::TaylorBandMatrix, Jk) = TaylorBandMatrix(@view(Jk[:, :, 1]), A.upper)

function Base.copyto!(A::TaylorBandMatrix, B::TaylorBandMatrix)
    if A.upper == B.upper && size(A.data) == size(B.data)
        copyto!(A.data, B.data)
    else
        copyto!(A, Matrix(B))
    end
    return A
end

function bandwidths(A)
    n = size(A, 1)
    l = u = 0
    @inbounds for j in 1:n
        rows = stored_rows(A, j)
        for i in first(rows):(j - u - 1)
            if !iszero(A[i, j])
                u = j - i
                break
            end
        end
        for i in last(rows):-1:(j + l + 1)
            if !iszero(A[i, j])
                l = i - j
                break
            end
        end
        band_worthwhile(n, l, u) || break
    end
    return l, u
end

function copy_packed_factor!(A, src, shift)
    offset = A.upper - src.upper
    offset >= 0 && size(A.data) == (size(src.data, 1) + offset, size(src.data, 2)) ||
        throw(DimensionMismatch("incompatible Taylor factor and source bands"))
    @inbounds for j in axes(src.data, 2)
        for i in 1:offset
            A.data[i, j] = zero(eltype(A))
        end
        for i in axes(src.data, 1)
            A.data[offset + i, j] = src.data[i, j]
        end
        shift && (A.data[A.upper + 1, j] += one(eltype(A)))
    end
    return nothing
end

# A numerical band may be narrower than the symbolic one.
function prepare_factor!(
        F::TaylorBandLU, A::TaylorBandMatrix, src::TaylorBandMatrix,
        shift, ::Nothing = nothing, graph = src
    )
    if A.upper < 0
        return prepare_factor!(F, A.data, src.data, shift, nothing, matrix_storage(graph))
    end
    copy_packed_factor!(A, src, shift)
    F.lower == -2 && return nothing
    l, u = bandwidths(src)
    if factor_band!(A, F.piv, l, u)
        F.lower, F.upper = l, u
    else
        # Restore the input before the first call to the dense fallback.
        copy_packed_factor!(A, src, shift)
        F.lower = -2
    end
    return nothing
end

# Mkept already contains the identity, JW still needs it, and the stage
# factors use the original scaling order (λ*h)*J before adding the identity.
@inline function copy_factor_matrix!(A, src, shift, scale, perm = nothing)
    if perm === nothing
        if scale === nothing
            copyto!(A, src)
        else
            @inbounds @simd for idx in eachindex(A, src)
                A[idx] = scale * src[idx]
            end
        end
    else
        @inbounds for j in axes(A, 2)
            col = perm[j]
            for i in axes(A, 1)
                x = src[perm[i], col]
                A[i, j] = scale === nothing ? x : scale * x
            end
        end
    end
    if shift
        @inbounds for i in axes(A, 1)
            A[i, i] += one(eltype(A))
        end
    end
    return nothing
end

@inline prepare_factor!(::Nothing, A, src, shift, scale = nothing, graph = src) =
    copy_factor_matrix!(A, src, shift, scale)

# Reversing an asymmetric ordering can reduce pivot fill.
function reordered_bandwidths!(A, src, shift, scale, perm)
    copy_factor_matrix!(A, src, shift, scale, perm)
    l, u = bandwidths(A)
    u >= l && return l, u
    reverse!(perm)
    copy_factor_matrix!(A, src, shift, scale, perm)
    return bandwidths(A)
end

# The Jacobian graph suggests an ordering, but its polynomial can be wider.
function prepare_factor!(F::TaylorBandLU, A, src, shift, scale = nothing, graph = src)
    n = size(A, 1)
    F.lower == -2 && return copy_factor_matrix!(A, src, shift, scale)
    if F.reordered
        copy_factor_matrix!(A, src, shift, scale, F.perm)
    else
        copy_factor_matrix!(A, src, shift, scale)
    end
    l, u = bandwidths(A)
    if F.lower == -1 && !band_worthwhile(n, l, u) && has_at_most_half_nonzeros(A)
        band_order_bfs!(F.perm, F.piv, graph)
        F.reordered = true
        l, u = reordered_bandwidths!(A, src, shift, scale, F.perm)
        if !band_worthwhile(n, l, u)
            band_order!(F.perm, F.piv, graph)
            l, u = reordered_bandwidths!(A, src, shift, scale, F.perm)
        end
    end
    if band_worthwhile(n, l, u) && factor_band!(A, F.piv, l, u)
        F.lower, F.upper = l, u
    else
        # LinearSolve needs the original matrix even after a failed pivot.
        copy_factor_matrix!(A, src, shift, scale)
        F.lower = -2
        F.reordered = false
    end
    return nothing
end

# Check the pivot envelope once before indexing the stored factors directly.
struct StoredBandFactors{M}
    data::M
    upper::Int
end

@inline stored_factors(A, l, u) = A
@inline function stored_factors(A::TaylorBandMatrix, l, u)
    rows = size(A.data, 1)
    fits = A.upper < 0 ? rows == size(A, 1) :
        l + u <= A.upper && l < rows - A.upper
    fits || throw(DimensionMismatch("Taylor LU factor exceeds the allocated band"))
    return StoredBandFactors(A.data, A.upper)
end

Base.@propagate_inbounds function Base.getindex(A::StoredBandFactors, i::Int, j::Int)
    return A.data[band_row(A, i, j), j]
end

Base.@propagate_inbounds function Base.setindex!(A::StoredBandFactors, v, i::Int, j::Int)
    A.data[band_row(A, i, j), j] = v
    return A
end

# Keep the first maximum. A complex candidate with both components below
# m/2 cannot exceed m in magnitude.
@inline function pivot_row(A, k, last)
    @inbounds begin
        p, m = k, abs(A[k, k])
        for i in (k + 1):last
            v = A[i, k]
            if v isa Union{ComplexF32, ComplexF64} && max(abs(real(v)), abs(imag(v))) < m / 2
                continue
            end
            a = abs(v)
            a > m && ((p, m) = (i, a))
        end
    end
    return p, m
end

# Leave past multipliers in place and pivot the RHS just before each elimination.
function factor_band!(A, piv, l, u)
    n = size(A, 1)
    A = stored_factors(A, l, u)
    right = 0
    @inbounds for k in 1:n
        last = min(k + l, n)
        p, _ = pivot_row(A, k, last)
        d = A[p, k]
        (iszero(d) || !isfinite(d)) && return false
        # Only a pivot below k can extend the original right edge k+u.
        right = max(right, min(p + u, n))
        piv[k] = p
        if p != k
            for j in k:right
                A[k, j], A[p, j] = A[p, j], A[k, j]
            end
        end
        # A subnormal complex pivot can have a nonfinite reciprocal.
        inv_d = d isa Complex ? inv(d) : nothing
        if inv_d !== nothing && isfinite(inv_d)
            for i in (k + 1):last
                A[i, k] *= inv_d
            end
        else
            for i in (k + 1):last
                A[i, k] /= d
            end
        end
        for j in (k + 1):right
            a = A[k, j]
            iszero(a) && continue
            for i in (k + 1):last
                A[i, j] -= A[i, k] * a
            end
        end
    end
    return true
end

# Specialize on the column view or permutation buffer to avoid allocating a view.
function substitute_band!(A, F, x)
    (; lower, upper, piv) = F
    n = size(A, 1)
    A = stored_factors(A, lower, upper)
    @inbounds for k in 1:n
        p = piv[k]
        p != k && ((x[k], x[p]) = (x[p], x[k]))
        xk = x[k]
        for i in (k + 1):min(k + lower, n)
            x[i] -= A[i, k] * xk
        end
    end
    # Round the carried update as if it had been stored in the RHS.
    if n > 0
        @inbounds xk = x[n]
        @inbounds for k in n:-1:2
            xk = xk / A[k, k]
            x[k] = xk
            for i in max(1, k - lower - upper):(k - 2)
                x[i] -= A[i, k] * xk
            end
            xk = lower + upper > 0 ?
                convert(eltype(x), x[k - 1] - A[k - 1, k] * xk) : x[k - 1]
        end
        @inbounds x[1] = xk / A[1, 1]
    end
    return check_finite_solution(x)
end

function solve_band!(A, F::TaylorBandLU, b::AbstractVector)
    F.reordered || return substitute_band!(A, F, b)
    (; perm, work) = F
    @inbounds for i in eachindex(perm)
        work[i] = b[perm[i]]
    end
    substitute_band!(A, F, work)
    @inbounds for i in eachindex(perm)
        b[perm[i]] = work[i]
    end
    return b
end

function solve_band!(A, F::TaylorBandLU, b::AbstractMatrix)
    for col in eachcol(b)
        solve_band!(A, F, col)
    end
    return b
end

function substitute_band_pair!(A, F, b)
    (; lower, upper, piv) = F
    n = size(A, 1)
    A = stored_factors(A, lower, upper)
    @inbounds for k in 1:n
        p = piv[k]
        if p != k
            b[k, 1], b[p, 1] = b[p, 1], b[k, 1]
            b[k, 2], b[p, 2] = b[p, 2], b[k, 2]
        end
        x, y = b[k, 1], b[k, 2]
        for i in (k + 1):min(k + lower, n)
            a = A[i, k]
            b[i, 1] -= a * x
            b[i, 2] -= a * y
        end
    end
    if n > 0
        @inbounds x, y = b[n, 1], b[n, 2]
        @inbounds for k in n:-1:2
            x, y = x / A[k, k], y / A[k, k]
            b[k, 1], b[k, 2] = x, y
            for i in max(1, k - lower - upper):(k - 2)
                a = A[i, k]
                b[i, 1] -= a * x
                b[i, 2] -= a * y
            end
            if lower + upper > 0
                a = A[k - 1, k]
                x = convert(eltype(b), b[k - 1, 1] - a * x)
                y = convert(eltype(b), b[k - 1, 2] - a * y)
            else
                x, y = b[k - 1, 1], b[k - 1, 2]
            end
        end
        @inbounds b[1, 1], b[1, 2] = x / A[1, 1], y / A[1, 1]
    end
    return check_finite_solution(b)
end

# The same permutation applies to every power of W⁻¹. Keep both columns
# in factor order and publish neither defect until all solves succeed.
function filter_band_pair!(stats, A, F::TaylorBandLU, b, r, companion, count)
    (; reordered, perm) = F
    @inbounds for i in eachindex(perm)
        j = reordered ? perm[i] : i
        b[i, 1], b[i, 2] = r[j], companion[j]
    end
    for _ in 1:count
        substitute_band_pair!(A, F, b)
        stats.nsolve += 2
    end
    @inbounds for i in eachindex(perm)
        j = reordered ? perm[i] : i
        r[j], companion[j] = b[i, 1], b[i, 2]
    end
    return nothing
end
