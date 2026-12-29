module OrdinaryDiffEqDifferentiationSparseArraysExt

using OrdinaryDiffEqDifferentiation
import ADTypes
import DifferentiationInterface as DI
import OrdinaryDiffEqCore: alg_autodiff
import LinearAlgebra: Diagonal
import SparseArrays: nonzeros, nzrange, rowvals, spzeros, SparseMatrixCSC, AbstractSparseMatrix

# Traverse stored entries and the contiguous gaps between them to avoid a sparse
# lookup for every element of the dense Newton matrix.
function OrdinaryDiffEqDifferentiation.jacobian2W!(
        W::Matrix, mass_matrix::SparseMatrixCSC{<:AbstractFloat}, dtgamma::Number, J::Matrix
    )::Nothing
    @boundscheck axes(W) == axes(J) == axes(mass_matrix) ||
        throw(DimensionMismatch("W: $(axes(W)), J: $(axes(J)), mass matrix: $(axes(mass_matrix))"))
    invdtgamma = inv(dtgamma)
    zero_shift = -zero(eltype(mass_matrix))
    rows = rowvals(mass_matrix)
    values = nonzeros(mass_matrix)
    @inbounds for j in axes(W, 2)
        start = 1
        for k in nzrange(mass_matrix, j)
            row = Int(rows[k])
            @simd for i in start:(row - 1)
                W[i, j] = muladd(zero_shift, invdtgamma, J[i, j])
            end
            W[row, j] = muladd(-values[k], invdtgamma, J[row, j])
            start = row + 1
        end
        @simd for i in start:size(W, 1)
            W[i, j] = muladd(zero_shift, invdtgamma, J[i, j])
        end
    end
    return nothing
end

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

function _same_csc_pattern(W, A, B)
    return length(nonzeros(W)) == length(nonzeros(A)) == length(nonzeros(B)) &&
        all(j -> nzrange(W, j) == nzrange(A, j) == nzrange(B, j), axes(W, 2)) &&
        rowvals(W) == rowvals(A) == rowvals(B)
end

function OrdinaryDiffEqDifferentiation.dae_jacobian2W!(
        W::SparseMatrixCSC, J_u::SparseMatrixCSC, J_du::SparseMatrixCSC, cj::Number
    )::Nothing
    if axes(W) == axes(J_u) == axes(J_du) &&
            iszero(muladd(cj, zero(eltype(J_du)), zero(eltype(J_u))))
        return _assemble_sparse_W!(W, J_du, cj, J_u, _add_partial)
    end
    return invoke(
        OrdinaryDiffEqDifferentiation.dae_jacobian2W!,
        Tuple{AbstractMatrix, AbstractMatrix, AbstractMatrix, Number},
        W, J_u, J_du, cj
    )
end

function OrdinaryDiffEqDifferentiation._update_sparse_diagonal!(
        W::SparseMatrixCSC, λ, invdtgamma, J
    )
    n = size(W, 2)
    size(W, 1) == n || throw(BoundsError(W, (size(W, 1), n)))
    rows = rowvals(W)
    vals = nonzeros(W)
    @inbounds for j in 1:n
        colrange = nzrange(W, j)
        localidx = searchsortedfirst(@view(rows[colrange]), j)
        if localidx <= length(colrange) && rows[first(colrange) + localidx - 1] == j
            pos = first(colrange) + localidx - 1
            vals[pos] = muladd(λ, invdtgamma, vals[pos])
        else
            for i in j:n
                W[i, i] = muladd(λ, invdtgamma, J[i, i])
            end
            return true
        end
    end
    return true
end

# Merge each column of J into the existing slots of W. Return false if the
# pattern must grow. Values already written will be recomputed after widening.
function _fill_sparse_W!(W, d::AbstractVector, invdtgamma, J, _)
    wr, wv = rowvals(W), nonzeros(W)
    jr, jv = rowvals(J), nonzeros(J)
    @inbounds for j in axes(W, 2)
        a = -d[j]
        found = iszero(a)
        col = nzrange(J, j)
        q = first(col)
        for p in nzrange(W, j)
            i = wr[p]
            # A skipped row means the current sum could be incomplete.
            q <= last(col) && jr[q] < i && return false
            if q <= last(col) && jr[q] == i
                v = jv[q]
                q += 1
            else
                v = zero(eltype(J))
            end
            found |= i == j
            wv[p] = muladd(i == j ? a : zero(a), invdtgamma, v)
        end
        found && q > last(col) || return false
    end
    return true
end

_subtract_mass(a, shift, v) = muladd(-a, shift, v)
_add_partial(a, shift, v) = muladd(shift, a, v)

function _fill_sparse_W!(W, M::SparseMatrixCSC, shift, J, combine)
    wr, wv = rowvals(W), nonzeros(W)
    jr, jv = rowvals(J), nonzeros(J)
    mr, mv = rowvals(M), nonzeros(M)
    @inbounds for j in axes(W, 2)
        jc, mc = nzrange(J, j), nzrange(M, j)
        q, r = first(jc), first(mc)
        for p in nzrange(W, j)
            i = wr[p]
            q <= last(jc) && jr[q] < i && return false
            r <= last(mc) && mr[r] < i && return false
            has_j = q <= last(jc) && jr[q] == i
            if has_j
                v = jv[q]
                q += 1
            else
                v = zero(eltype(J))
            end
            if r <= last(mc) && mr[r] == i
                wv[p] = combine(mv[r], shift, v)
                r += 1
            elseif combine === _add_partial
                # Drop couplings absent from both current DAE partials.
                has_j || return false
                wv[p] = combine(zero(eltype(M)), shift, v)
            else
                # Off-pattern entries of -M are positive zero.
                wv[p] = muladd(zero(-zero(eltype(M))), shift, v)
            end
        end
        q > last(jc) && r > last(mc) || return false
    end
    return true
end

# Keep the current union of the two partials for DAEs. The mass-matrix
# path also preserves extra prototype entries in W.
function _rebuild_sparse_W(W, M, J, combine)
    rows, cols = Int[], Int[]
    matrices = combine === _add_partial ? (J, M) :
        M isa SparseMatrixCSC ? (W, J, M) : (W, J)
    for A in matrices, j in axes(A, 2), p in nzrange(A, j)
        push!(rows, rowvals(A)[p])
        push!(cols, j)
    end
    if M isa AbstractVector
        for j in eachindex(M)
            iszero(M[j]) && continue
            push!(rows, j)
            push!(cols, j)
        end
    end
    return spzeros(eltype(W), rows, cols, size(W)...)
end

# Distinct vector headers (for example two calls to vec) can share storage.
function _overlap(x::Vector, y::Vector)
    GC.@preserve x y begin
        a, b = UInt(pointer(x)), UInt(pointer(y))
        return a < b + sizeof(y) && b < a + sizeof(x)
    end
end

function OrdinaryDiffEqDifferentiation.jacobian2W!(
        W::SparseMatrixCSC, mass_matrix::Union{Diagonal, SparseMatrixCSC},
        dtgamma::Number, J::SparseMatrixCSC
    )::Nothing
    invdtgamma = inv(dtgamma)
    # Let the generic method report shape errors and handle implicit zeros
    # when multiplying them by the shift can produce NaN.
    if axes(W) != axes(J) || axes(W) != axes(mass_matrix) ||
            !iszero(zero(invdtgamma) * invdtgamma)
        return invoke(
            OrdinaryDiffEqDifferentiation.jacobian2W!,
            Tuple{AbstractMatrix, Any, Number, AbstractMatrix}, W, mass_matrix, dtgamma, J
        )
    end
    return _assemble_sparse_W!(W, mass_matrix, invdtgamma, J, _subtract_mass)
end

function _assemble_sparse_W!(W, mass_matrix, shift, J, combine)
    # Combined DAE Jacobian extraction writes back into J. Identical layouts
    # read each slot once and cannot require a retry, even in this case.
    if mass_matrix isa SparseMatrixCSC && _same_csc_pattern(W, mass_matrix, J)
        wv, mv, jv = nonzeros(W), nonzeros(mass_matrix), nonzeros(J)
        mv !== wv && _overlap(wv, mv) && (mv = copy(mv))
        jv !== wv && _overlap(wv, jv) && (jv = copy(jv))
        @inbounds @simd for p in eachindex(wv, mv, jv)
            wv[p] = combine(mv[p], shift, jv[p])
        end
        return nothing
    end
    # A retry after widening must see both original inputs. A diagonal may
    # also be a view into W.
    M = if mass_matrix isa Diagonal
        d = parent(mass_matrix)
        d isa Vector && !_overlap(d, nonzeros(W)) ? d : copy(d)
    else
        _overlap(nonzeros(W), nonzeros(mass_matrix)) ? copy(mass_matrix) : mass_matrix
    end
    source = _overlap(nonzeros(W), nonzeros(J)) ? copy(J) : J
    if !_fill_sparse_W!(W, M, shift, source, combine)
        rebuilt = _rebuild_sparse_W(W, M, source, combine)
        _fill_sparse_W!(rebuilt, M, shift, source, combine) ||
            error("CSC union did not cover the input matrices")
        copyto!(W, rebuilt)
    end
    return nothing
end

# Sparse index-1 LHL elimination currently densifies coupled algebraic blocks.
function OrdinaryDiffEqDifferentiation._has_coupled_algebraic_block(
        J_u::SparseMatrixCSC, J_du
    )
    diag_zero = BitVector(iszero(J_du[i, i]) for i in axes(J_du, 2))
    any(diag_zero) || return false
    rows = rowvals(J_u)
    vals = nonzeros(J_u)
    for j in axes(J_u, 2)
        diag_zero[j] || continue
        for k in nzrange(J_u, j)
            i = rows[k]
            if i != j && !iszero(vals[k]) && diag_zero[i]
                return true
            end
        end
    end
    return false
end

end
