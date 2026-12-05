module OrdinaryDiffEqDifferentiationSparseArraysExt

using OrdinaryDiffEqDifferentiation
import ADTypes
import DifferentiationInterface as DI
import OrdinaryDiffEqCore: alg_autodiff
import SparseArrays
import SparseArrays: nonzeros, nzrange, rowvals, spzeros, SparseMatrixCSC, AbstractSparseMatrix, nnz
import LinearSolve
import LinearAlgebra: Diagonal, UniformScaling, lu
import SciMLOperators: ScalarOperator

# Override the sparse checking functions
OrdinaryDiffEqDifferentiation.is_sparse(::AbstractSparseMatrix) = true
OrdinaryDiffEqDifferentiation.is_sparse_csc(::SparseMatrixCSC) = true
OrdinaryDiffEqDifferentiation.jac_from_pattern(::Type{T}, pattern::SparseMatrixCSC) where {T} =
    SparseMatrixCSC{T}(pattern)

function _missing_entry_error(i, j, reason)
    return DimensionMismatch(
        "$reason entry ($i, $j), which the stored Jacobian pattern, fixed when the \
        integrator was built, does not hold. Either `jac_prototype` does not cover the \
        pattern, or the pattern changed during the solve, which is not supported: pass a \
        `KnownJacobianSparsityDetector` with a `jac_prototype` holding the union of all \
        the patterns, or use a dense `autodiff`."
    )
end

# Position of row `i` in the stored entries of column `j` of `J`, or 0 if it is not stored.
function _stored_index(J::SparseMatrixCSC, i, j)
    rows = rowvals(J)
    stored = nzrange(J, j)
    k = searchsortedfirst(rows, i, first(stored), last(stored), Base.Order.Forward)
    return k <= last(stored) && rows[k] == i ? k : 0
end
_is_stored(J::SparseMatrixCSC, i, j) = _stored_index(J, i, j) != 0

# The detector cannot trace `f` here, so differentiate it one independent column at a time
# with reused buffers. Only nonzeros outside `J` are errors, since entries that are zero at
# this point add nothing; the values for `J`'s stored entries are staged and copied in once
# every column has passed, so a failure leaves `J` untouched.
# `f(out, x)` as a function of the single coordinate `x[j]`, so a finite-difference step is
# scaled by that coordinate alone rather than by the norm of the whole state.
mutable struct _CoordinateFunction{F, X}
    f::F
    x::X
    j::Int
end
function (c::_CoordinateFunction)(out, s)
    original = c.x[c.j]
    c.x[c.j] = s[1]
    try
        c.f(out, c.x)
    finally
        c.x[c.j] = original
    end
    return nothing
end

# Returns `column!(column, j)` writing `∂f/∂x[j]`. Finite differences differentiate the
# one-coordinate function with the backend's own stencil and step; AD backends push the
# basis vector `e_j` forward.
function _column_evaluator(dense::ADTypes.AutoFiniteDiff, f, fx, x)
    # A complex-step stencil perturbs the coordinate by an imaginary amount, so the working
    # state must be able to hold it.
    state = dense.fdjtype isa Val{:complex} ? complex.(x) : copy(x)
    coordinate = _CoordinateFunction(f, state, 1)
    s = [first(x)]
    jac = similar(fx, length(fx), 1)
    prep = DI.prepare_jacobian(coordinate, fx, dense, s; strict = Val(false))
    return function (column, j)
        coordinate.j = j
        s[1] = x[j]
        DI.jacobian!(coordinate, fx, jac, prep, dense, s)
        copyto!(column, jac)
        return column
    end
end
function _column_evaluator(dense, f, fx, x)
    tangent = zero(x)
    prep = DI.prepare_pushforward(f, fx, dense, x, (tangent,); strict = Val(false))
    return function (column, j)
        tangent[j] = one(eltype(tangent))
        try
            DI.pushforward!(f, fx, (column,), prep, dense, x, (tangent,))
        finally
            tangent[j] = zero(eltype(tangent))
        end
        return column
    end
end

# Reverse-mode backends differentiate one output row per sweep, so a column at a time would
# sweep every output once per input. Stream output basis vectors instead, through reused
# buffers, staging the stored values of each row.
function _fill_from_rows!(dense, f, fx, x, J)
    cotangent = zero(fx)
    row = similar(x)
    prep = try
        DI.prepare_pullback(f, fx, dense, x, (cotangent,); strict = Val(false))
    catch err
        err isa InterruptException && rethrow()
        throw(_unvalidatable_error())
    end
    staged = zero(nonzeros(J))
    for i in eachindex(fx)
        cotangent[i] = one(eltype(cotangent))
        try
            DI.pullback!(f, fx, (row,), prep, dense, x, (cotangent,))
        catch err
            err isa InterruptException && rethrow()
            throw(_unvalidatable_error())
        finally
            cotangent[i] = zero(eltype(cotangent))
        end
        for j in eachindex(row)
            iszero(row[j]) && continue
            idx = _stored_index(J, i, j)
            idx == 0 && throw(_missing_fallback_entry(i, j))
            staged[idx] = row[j]
        end
    end
    copyto!(nonzeros(J), staged)
    return true
end

_missing_fallback_entry(i, j) = _missing_entry_error(
    i, j,
    "The detector cannot trace the residual at this point, and uncompressed \
    differentiation finds a nonzero derivative at"
)

function _fill_from_columns!(ad, f, fx, x, J)
    dense = ADTypes.dense_ad(ad)
    ADTypes.mode(dense) isa ADTypes.ReverseMode && return _fill_from_rows!(dense, f, fx, x, J)
    column = similar(fx)
    column! = try
        _column_evaluator(dense, f, fx, x)
    catch err
        err isa InterruptException && rethrow()
        throw(_unvalidatable_error())
    end
    rows = rowvals(J)
    staged = similar(nonzeros(J))
    for j in axes(J, 2)
        try
            column!(column, j)
        catch err
            err isa InterruptException && rethrow()
            throw(_unvalidatable_error())
        end
        for i in eachindex(column)
            iszero(column[i]) || _is_stored(J, i, j) ||
                throw(_missing_fallback_entry(i, j))
        end
        for idx in nzrange(J, j)
            staged[idx] = column[rows[idx]]
        end
    end
    copyto!(nonzeros(J), staged)
    return true
end

_unvalidatable_error() = DimensionMismatch(
    "The automatically detected sparsity pattern of the DAE Jacobian cannot be validated \
    here because the detector cannot trace the residual at this point. Supply a \
    `KnownJacobianSparsityDetector` holding the union of the patterns, or a `jac_prototype`."
)

function OrdinaryDiffEqDifferentiation.check_pattern_stored(
        alg, f, fx, x, J::SparseMatrixCSC, explicit::Bool
    )
    ad = alg_autodiff(alg)
    ad isa ADTypes.AutoSparse || return false
    detector = ADTypes.sparsity_detector(ad)
    # A known pattern is fixed by the caller and was checked against `J` when it was built;
    # `NoSparsityDetector` detects nothing, its all-true pattern is only a fallback.
    detector isa Union{ADTypes.KnownJacobianSparsityDetector, ADTypes.NoSparsityDetector} &&
        return false
    # Storage holding every entry cannot miss one.
    length(nonzeros(J)) == length(J) && return false
    detected = try
        ADTypes.jacobian_sparsity(f, fx, x, detector)
    catch err
        err isa InterruptException && rethrow()
        # Storage the user supplied is theirs to vouch for. Automatically derived storage
        # must not be used unvalidated: a coloring could fold a missing entry into the
        # wrong one.
        explicit && return false
        return _fill_from_columns!(ad, f, fx, x, J)
    end
    # Detectors may return a dense Boolean matrix.
    detected isa SparseMatrixCSC || (detected = SparseMatrixCSC(detected))
    detected_rows = rowvals(detected)
    detected_vals = nonzeros(detected)
    for j in 1:size(detected, 2), idx in nzrange(detected, j)
        # A sparse Boolean pattern can store `false` entries, which detect nothing.
        iszero(detected_vals[idx]) && continue
        i = detected_rows[idx]
        _is_stored(J, i, j) ||
            throw(_missing_entry_error(i, j, "The detected sparsity pattern of the DAE Jacobian includes"))
    end
    return false
end

# Override the sparse array manipulation functions
OrdinaryDiffEqDifferentiation.nonzeros(A::AbstractSparseMatrix) = nonzeros(A)
OrdinaryDiffEqDifferentiation.spzeros(T::Type, m::Integer, n::Integer) = spzeros(T, m, n)

# Helper functions for accessing sparse matrix internals
OrdinaryDiffEqDifferentiation.get_nzval(A::AbstractSparseMatrix) = nonzeros(A)
OrdinaryDiffEqDifferentiation.set_all_nzval!(A::AbstractSparseMatrix, val) = (nonzeros(A) .= val; A)

# CPU sparse W assembly preserves stored zeros and widens the pattern to cover
# the Jacobian and required mass-matrix entries before filling values.

const _ScalarOrDiagonalMassMatrix = Union{UniformScaling, ScalarOperator, Diagonal}

# Every row index stored in `S`'s column `j` must also be stored in `W`'s.
@inline function _column_covers(Wrows, wrange, Srows, srange)
    wp = first(wrange)
    wend = last(wrange)
    @inbounds for sp in srange
        r = Srows[sp]
        while wp <= wend && Wrows[wp] < r
            wp += 1
        end
        (wp <= wend && Wrows[wp] == r) || return false
    end
    return true
end

# Which diagonal slots the mass matrix needs in `W`'s pattern: all of them for
# a scalar `M` (`W = J - λ/dtγ * I` materializes the whole diagonal), only the
# structurally nonzero ones (`nz(M)`) for a `Diagonal`. `parent(::Diagonal)` is
# the backing vector; `diag(::Diagonal)` would allocate a fresh one per call.
_diag_vec_nonzero(d, j) = !iszero(d[j])
_diag_needed(mass_matrix::Diagonal) = Base.Fix1(_diag_vec_nonzero, parent(mass_matrix))
_diag_needed(mass_matrix) = Returns(true)

# Position of `r` in `rows[range]`, or `0` when absent. CSC column indices are
# sorted, so binary search applies.
@inline function _row_pos(rows, r, range)
    lo = first(range)
    hi = last(range)
    @inbounds while lo < hi
        mid = (lo + hi) >>> 1
        if rows[mid] < r
            lo = mid + 1
        else
            hi = mid
        end
    end
    return lo <= hi && rows[lo] == r ? lo : 0
end

@inline _row_in_range(rows, r, range) = _row_pos(rows, r, range) != 0

# Identical nonzero structure: same stored rows and column extents.
function _same_pattern(A::SparseMatrixCSC, B::SparseMatrixCSC)
    size(A) == size(B) && nnz(A) == nnz(B) || return false
    rowvals(A) == rowvals(B) || return false
    @inbounds for j in axes(A, 2)
        length(nzrange(A, j)) == length(nzrange(B, j)) || return false
    end
    return true
end

# Whether `W`'s pattern covers every stored index of each matrix in `srcs` plus
# the diagonal slots `diag_needed` asks for.
function _pattern_covers(W::SparseMatrixCSC, srcs::Tuple, diag_needed)
    Wrows = rowvals(W)
    @inbounds for j in axes(W, 2)
        wrange = nzrange(W, j)
        for S in srcs
            _column_covers(Wrows, wrange, rowvals(S), nzrange(S, j)) ||
                return false
        end
        if j <= size(W, 1) && diag_needed(j) && !_row_in_range(Wrows, j, wrange)
            return false
        end
    end
    return true
end

# Sorted union of the sorted index lists `a` and `b`, appended to `out`.
function _merge_sorted!(out, a, b)
    i = firstindex(a)
    la = lastindex(a)
    j = firstindex(b)
    lb = lastindex(b)
    @inbounds while i <= la && j <= lb
        ra = a[i]
        rb = b[j]
        if ra == rb
            push!(out, ra)
            i += 1
            j += 1
        elseif ra < rb
            push!(out, ra)
            i += 1
        else
            push!(out, rb)
            j += 1
        end
    end
    append!(out, @view a[i:la])
    append!(out, @view b[j:lb])
    return out
end

# Give `W` the pattern `W ∪ ⋃ srcs ∪ {j : diag_needed(j)}`.
@noinline function _widen_pattern!(
        W::SparseMatrixCSC{Tv, Ti}, srcs::Tuple, diag_needed; preserve_values::Bool
    ) where {Tv, Ti}
    m, n = size(W)
    Wrows = rowvals(W)
    Wnz = nonzeros(W)
    colptr = Vector{Ti}(undef, n + 1)
    colptr[1] = one(Ti)
    rows = Ti[]
    vals = Tv[]
    for j in 1:n
        wrange = nzrange(W, j)
        wcol = @view(Wrows[wrange])
        merged = wcol
        for S in srcs
            merged = _merge_sorted!(
                Ti[], merged, @view(rowvals(S)[nzrange(S, j)])
            )
        end
        if j <= m && diag_needed(j)
            merged = _merge_sorted!(Ti[], merged, Ti[j])
        end
        colptr[j + 1] = colptr[j] + length(merged)
        for r in merged
            push!(rows, r)
            k = searchsortedfirst(wcol, r)
            push!(
                vals,
                preserve_values && k <= length(wcol) && wcol[k] == r ?
                    Wnz[first(wrange) + k - 1] : zero(Tv)
            )
        end
    end
    copyto!(W, SparseMatrixCSC{Tv, Ti}(m, n, colptr, rows, vals))
    return W
end

# Rewrite `nonzeros(W)` as `J - M/dtgamma` over `W`'s fixed pattern by merging
# `J`'s row indices into `W`'s column by column. Slots `J` doesn't store count
# as zero; the diagonal slot adds the mass-matrix contribution.
function _fill_J_minus_M!(
        W::SparseMatrixCSC, mass_matrix::_ScalarOrDiagonalMassMatrix,
        invdtgamma, J::SparseMatrixCSC
    )
    Wrows = rowvals(W)
    Wnz = nonzeros(W)
    Jrows = rowvals(J)
    Jnz = nonzeros(J)
    if mass_matrix isa Diagonal
        d = parent(mass_matrix)
        @inbounds for j in axes(W, 2)
            # Broadcast operand is `-M`: `+0` off the diagonal, `-d[j]` on it.
            aj = -d[j]
            jend = last(nzrange(J, j))
            jp = first(nzrange(J, j))
            for p in nzrange(W, j)
                i = Wrows[p]
                jv = zero(eltype(Jnz))
                if jp <= jend && Jrows[jp] == i
                    jv = Jnz[jp]
                    jp += 1
                end
                Wnz[p] = muladd(i == j ? aj : zero(aj), invdtgamma, jv)
            end
        end
    else
        λ = -OrdinaryDiffEqDifferentiation._scalar_massmatrix_λ(mass_matrix)
        # Scalar `M` copies `J` bitwise, so off-diagonal slots are the bare
        # `jv` (even a stored `-0.0`); only the diagonal takes the shift.
        @inbounds for j in axes(W, 2)
            jend = last(nzrange(J, j))
            jp = first(nzrange(J, j))
            for p in nzrange(W, j)
                i = Wrows[p]
                jv = zero(eltype(Jnz))
                if jp <= jend && Jrows[jp] == i
                    jv = Jnz[jp]
                    jp += 1
                end
                Wnz[p] = i == j ? muladd(λ, invdtgamma, jv) : jv
            end
        end
    end
    return W
end

# `W` and `J` share one pattern: values are a positional rewrite, and each
# column's diagonal slot is met during the walk. Off-diagonal values reproduce
# the caller's path bitwise — a scalar `M` copies `J` verbatim (a stored
# `-0.0` stays), while `muladd(-M, …)` broadcast supplies `+0.0` for a
# `Diagonal`'s off-diagonal slots (`fma(+0.0, c, -0.0) == +0.0`). Both return
# `false` when a needed diagonal slot is missing so the caller can widen the
# pattern first.
function _fill_same_pattern!(
        W::SparseMatrixCSC, mass_matrix, invdtgamma, J::SparseMatrixCSC
    )
    Wrows = rowvals(W)
    Wnz = nonzeros(W)
    Jnz = nonzeros(J)
    m = size(W, 1)
    λ = -OrdinaryDiffEqDifferentiation._scalar_massmatrix_λ(mass_matrix)
    @inbounds for j in axes(W, 2)
        found = false
        for p in nzrange(W, j)
            i = Wrows[p]
            if i == j
                found = true
                Wnz[p] = muladd(λ, invdtgamma, Jnz[p])
            else
                Wnz[p] = Jnz[p]
            end
        end
        j <= m && !found && return false
    end
    return true
end

function _fill_same_pattern!(
        W::SparseMatrixCSC, mass_matrix::Diagonal, invdtgamma, J::SparseMatrixCSC
    )
    Wrows = rowvals(W)
    Wnz = nonzeros(W)
    Jnz = nonzeros(J)
    d = parent(mass_matrix)
    m = size(W, 1)
    @inbounds for j in axes(W, 2)
        aj = j <= m ? -d[j] : zero(eltype(d))
        found = false
        for p in nzrange(W, j)
            i = Wrows[p]
            if i == j
                found = true
                Wnz[p] = muladd(aj, invdtgamma, Jnz[p])
            else
                Wnz[p] = muladd(zero(aj), invdtgamma, Jnz[p])
            end
        end
        j <= m && !found && !iszero(d[j]) && return false
    end
    return true
end

# Rewrite `nonzeros(W)` as `f` of the per-slot values of `S1` and `S2` over
# `W`'s fixed pattern. `W` may alias `S1` (for `A .-= B`): reads precede the
# write at each position, and both walks advance in row order.
function _fill_combine!(
        f, W::SparseMatrixCSC, S1::SparseMatrixCSC, S2::SparseMatrixCSC
    )
    Wrows = rowvals(W)
    Wnz = nonzeros(W)
    r1 = rowvals(S1)
    v1 = nonzeros(S1)
    r2 = rowvals(S2)
    v2 = nonzeros(S2)
    @inbounds for j in axes(W, 2)
        e1 = last(nzrange(S1, j))
        p1 = first(nzrange(S1, j))
        e2 = last(nzrange(S2, j))
        p2 = first(nzrange(S2, j))
        for p in nzrange(W, j)
            i = Wrows[p]
            a = zero(eltype(v1))
            if p1 <= e1 && r1[p1] == i
                a = v1[p1]
                p1 += 1
            end
            b = zero(eltype(v2))
            if p2 <= e2 && r2[p2] == i
                b = v2[p2]
                p2 += 1
            end
            Wnz[p] = f(a, b)
        end
    end
    return W
end

function OrdinaryDiffEqDifferentiation._factorization_matrix(
        A::SparseMatrixCSC, workspace,
        alg::LinearSolve.LUFactorization
    )
    # Unchecked symbolic reuse requires keeping the input pattern fixed.
    if alg.reuse_symbolic && !alg.check_pattern
        return A
    end
    return _compact_lu_matrix(A, workspace)
end

function OrdinaryDiffEqDifferentiation._factorization_matrix(
        A::SparseMatrixCSC, workspace,
        ::LinearSolve.GenericFactorization{typeof(lu)}
    )
    return _compact_lu_matrix(A, workspace)
end

_compact_lu_matrix(A, workspace) = SparseArrays.dropzeros(A)

function _compact_lu_matrix(A::SparseMatrixCSC{T, Ti}, workspace::SparseMatrixCSC{T, Ti}) where {T, Ti}
    if A === workspace || size(A) != size(workspace)
        return SparseArrays.dropzeros(A)
    end
    rows, values = rowvals(A), nonzeros(A)
    compact_rows, compact_values = rowvals(workspace), nonzeros(workspace)
    for j in axes(A, 2)
        k = first(nzrange(workspace, j))
        lastk = last(nzrange(workspace, j))
        for p in nzrange(A, j)
            if !iszero(values[p])
                if k > lastk || rows[p] != compact_rows[k]
                    return SparseArrays.dropzeros!(copyto!(workspace, A))
                end
                compact_values[k] = values[p]
                k += 1
            end
        end
        if k <= lastk
            return SparseArrays.dropzeros!(copyto!(workspace, A))
        end
    end
    return workspace
end

function OrdinaryDiffEqDifferentiation.jacobian2W!(
        W::SparseMatrixCSC, mass_matrix::_ScalarOrDiagonalMassMatrix,
        dtgamma::Number, J::SparseMatrixCSC
    )::Nothing
    iijj = axes(W)
    @boundscheck (iijj == axes(J) && length(iijj) == 2) ||
        OrdinaryDiffEqDifferentiation._throwWJerror(W, J)
    OrdinaryDiffEqDifferentiation._is_scalar_massmatrix(mass_matrix) ||
        @boundscheck axes(mass_matrix) == axes(W) ||
        OrdinaryDiffEqDifferentiation._throwWMerror(W, mass_matrix)
    @inbounds begin
        invdtgamma = inv(dtgamma)
        if W !== J && _same_pattern(W, J) &&
                _fill_same_pattern!(W, mass_matrix, invdtgamma, J)
            return nothing
        end
        diag_needed = _diag_needed(mass_matrix)
        _pattern_covers(W, (J,), diag_needed) ||
            _widen_pattern!(W, (J,), diag_needed; preserve_values = W === J)
        _fill_J_minus_M!(W, mass_matrix, invdtgamma, J)
    end
    return nothing
end

function OrdinaryDiffEqDifferentiation.dae_jacobian2W!(
        W::SparseMatrixCSC, J_u::SparseMatrixCSC,
        J_du::SparseMatrixCSC, cj::Number
    )::Nothing
    @boundscheck axes(W) == axes(J_u) == axes(J_du) ||
        throw(DimensionMismatch("W, J_u, J_du must have matching axes"))
    @inbounds begin
        if _same_pattern(W, J_u) && _same_pattern(W, J_du)
            nonzeros(W) .= muladd.(cj, nonzeros(J_du), nonzeros(J_u))
            return nothing
        end
        _pattern_covers(W, (J_u, J_du), Returns(false)) ||
            _widen_pattern!(W, (J_u, J_du), Returns(false); preserve_values = W === J_u || W === J_du)
        _fill_combine!(W, J_u, J_du) do vu, vdu
            muladd(cj, vdu, vu)
        end
    end
    return nothing
end

# `A .-= B` over a pattern widened once to `A ∪ B`. `A`'s own stored values are
# carried over by `_widen_pattern!`, so the fill can read them back.
function OrdinaryDiffEqDifferentiation._sparse_pattern_stable_sub!(
        A::SparseMatrixCSC, B::SparseMatrixCSC
    )
    @boundscheck axes(A) == axes(B) ||
        throw(DimensionMismatch("A, B must have matching axes"))
    @inbounds begin
        if _same_pattern(A, B)
            nonzeros(A) .-= nonzeros(B)
            return true
        end
        _pattern_covers(A, (B,), Returns(false)) ||
            _widen_pattern!(A, (B,), Returns(false); preserve_values = true)
        _fill_combine!(-, A, A, B)
    end
    return true
end

end
