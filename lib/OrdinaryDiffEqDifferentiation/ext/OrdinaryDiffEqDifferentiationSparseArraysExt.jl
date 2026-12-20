module OrdinaryDiffEqDifferentiationSparseArraysExt

using OrdinaryDiffEqDifferentiation
import ADTypes
import DifferentiationInterface as DI
import OrdinaryDiffEqCore: alg_autodiff
import LinearSolve
import SciMLBase: remake
import LinearAlgebra: Diagonal, lu
import SparseArrays: nonzeros, nzrange, rowvals, spzeros, SparseMatrixCSC, AbstractSparseMatrix, nnz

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

function OrdinaryDiffEqDifferentiation.dae_jacobian2W!(
        W::SparseMatrixCSC, J_u::SparseMatrixCSC, J_du::SparseMatrixCSC, cj::Number
    )::Nothing
    if axes(W) == axes(J_u) == axes(J_du) &&
            all(j -> nzrange(W, j) == nzrange(J_u, j) == nzrange(J_du, j), axes(W, 2)) &&
            rowvals(W) == rowvals(J_u) == rowvals(J_du) &&
            iszero(muladd(cj, zero(eltype(J_du)), zero(eltype(J_u))))
        # A fixed Jacobian prototype can store zeros needed at later steps.
        vals, u, du = nonzeros(W), nonzeros(J_u), nonzeros(J_du)
        @inbounds @simd for i in eachindex(vals, u, du)
            vals[i] = muladd(cj, du[i], u[i])
        end
        return nothing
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

function _same_pattern(A::SparseMatrixCSC, B::SparseMatrixCSC)
    size(A) == size(B) && nnz(A) == nnz(B) || return false
    rowvals(A) == rowvals(B) || return false
    @inbounds for j in axes(A, 2)
        length(nzrange(A, j)) == length(nzrange(B, j)) || return false
    end
    return true
end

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

function _pattern_covers(W, J, diagonal)
    Wrows, Jrows = rowvals(W), rowvals(J)
    @inbounds for j in axes(W, 2)
        _column_covers(Wrows, nzrange(W, j), Jrows, nzrange(J, j)) || return false
        !iszero(diagonal[j]) && !_is_stored(W, j, j) && return false
    end
    return true
end

function _union_pattern(
        W::SparseMatrixCSC{T, Ti}, J::SparseMatrixCSC, needs_diagonal
    ) where {T, Ti}
    m, n = size(W)
    colptr = Vector{Ti}(undef, n + 1)
    colptr[1] = one(Ti)
    rows = Ti[]
    Wrows, Jrows = rowvals(W), rowvals(J)
    @inbounds for j in 1:n
        _merge_sorted!(rows, @view(Wrows[nzrange(W, j)]), @view(Jrows[nzrange(J, j)]))
        if needs_diagonal(j)
            pos = searchsortedfirst(rows, j, Int(colptr[j]), length(rows), Base.Order.Forward)
            if pos > length(rows) || rows[pos] != j
                insert!(rows, pos, j)
            end
        end
        colptr[j + 1] = length(rows) + 1
    end
    return SparseMatrixCSC{T, Ti}(m, n, colptr, rows, Vector{T}(undef, length(rows)))
end

function _fill_diagonal_W!(W, diagonal, invdtgamma, J)
    Wrows, Wnz = rowvals(W), nonzeros(W)
    Jrows, Jnz = rowvals(J), nonzeros(J)
    @inbounds for j in axes(W, 2)
        aj = -diagonal[j]
        jrange = nzrange(J, j)
        jp = first(jrange)
        for p in nzrange(W, j)
            i = Wrows[p]
            jv = zero(eltype(Jnz))
            if jp <= last(jrange) && Jrows[jp] == i
                jv = Jnz[jp]
                jp += 1
            end
            Wnz[p] = muladd(i == j ? aj : zero(aj), invdtgamma, jv)
        end
    end
    return W
end

function OrdinaryDiffEqDifferentiation.jacobian2W!(
        W::SparseMatrixCSC, mass_matrix::Diagonal, dtgamma::Number, J::SparseMatrixCSC
    )::Nothing
    @boundscheck axes(W) == axes(J) || OrdinaryDiffEqDifferentiation._throwWJerror(W, J)
    @boundscheck axes(mass_matrix) == axes(W) ||
        OrdinaryDiffEqDifferentiation._throwWMerror(W, mass_matrix)
    invdtgamma = inv(dtgamma)
    if !iszero(muladd(zero(eltype(mass_matrix)), invdtgamma, zero(eltype(J))))
        return invoke(
            OrdinaryDiffEqDifferentiation.jacobian2W!,
            Tuple{AbstractMatrix, Any, Number, AbstractMatrix}, W, mass_matrix, dtgamma, J
        )
    end
    # The positional fill can return `false` after writing, so it must not overwrite J's values.
    if nonzeros(W) !== nonzeros(J) && _same_pattern(W, J) &&
            _fill_same_pattern!(W, mass_matrix, invdtgamma, J)
        return nothing
    end
    diagonal = parent(mass_matrix)
    if _pattern_covers(W, J, diagonal)
        _fill_diagonal_W!(W, diagonal, invdtgamma, J)
    else
        widened = _union_pattern(W, J, j -> !iszero(diagonal[j]))
        copyto!(W, _fill_diagonal_W!(widened, diagonal, invdtgamma, J))
    end
    return nothing
end

function OrdinaryDiffEqDifferentiation._factorization_matrix(
        A::SparseMatrixCSC, workspace,
        alg::Union{LinearSolve.LUFactorization, LinearSolve.UMFPACKFactorization}, ::Diagonal
    )
    if !_owns_compact_storage(A, workspace)
        # Each cache must start with its own symbolic factorization.
        refresh = alg.reuse_symbolic ? remake(alg; reuse_symbolic = false) : nothing
        return _compact_sparse(A), refresh
    end
    if alg.reuse_symbolic && !alg.check_pattern
        _copy_compact_values!(workspace, A) && return workspace, nothing
        expanded = _union_pattern(workspace, _compact_sparse(A), Returns(false))
        _copy_compact_values!(expanded, A)
        copyto!(workspace, expanded)
        return workspace, remake(alg; reuse_symbolic = false)
    end
    return _compact_lu_matrix(A, workspace), nothing
end

function OrdinaryDiffEqDifferentiation._factorization_matrix(
        A::SparseMatrixCSC, workspace, ::LinearSolve.GenericFactorization{typeof(lu)}, ::Diagonal
    )
    return _compact_lu_matrix(A, workspace), nothing
end

function OrdinaryDiffEqDifferentiation._factorization_matrix(
        A::SparseMatrixCSC, workspace, alg::Union{Nothing, LinearSolve.KLUFactorization}, ::Diagonal
    )
    if alg !== nothing && alg.reuse_symbolic && !alg.check_pattern
        if !_owns_compact_storage(A, workspace)
            return _compact_sparse(A), remake(alg; reuse_symbolic = false)
        end
        _copy_compact_values!(workspace, A) && return workspace, nothing
        expanded = _union_pattern(workspace, _compact_sparse(A), Returns(false))
        _copy_compact_values!(expanded, A)
        return expanded, remake(alg; reuse_symbolic = false)
    end
    # Symbolic analysis can alias the CSC indices of the factorization input.
    return _compact_lu_matrix(A, workspace; replace_on_pattern_change = true), nothing
end

function _compact_sparse(A::SparseMatrixCSC{T, Ti}) where {T, Ti}
    m, n = size(A)
    rows, values = rowvals(A), nonzeros(A)
    colptr = Vector{Ti}(undef, n + 1)
    colptr[1] = one(Ti)
    total = 0
    @inbounds for j in 1:n
        for p in nzrange(A, j)
            iszero(values[p]) || (total += 1)
        end
        colptr[j + 1] = Ti(total + 1)
    end
    compact_rows = Vector{Ti}(undef, total)
    compact_values = Vector{T}(undef, total)
    k = 1
    @inbounds for j in 1:n
        for p in nzrange(A, j)
            v = values[p]
            if !iszero(v)
                compact_rows[k] = rows[p]
                compact_values[k] = v
                k += 1
            end
        end
    end
    return SparseMatrixCSC{T, Ti}(m, n, colptr, compact_rows, compact_values)
end

_owns_compact_storage(A, workspace) = false
function _owns_compact_storage(A::SparseMatrixCSC{T, Ti}, workspace::SparseMatrixCSC{T, Ti}) where {T, Ti}
    return A !== workspace && size(A) == size(workspace)
end

function _compact_lu_matrix(A, workspace; replace_on_pattern_change = false)
    _owns_compact_storage(A, workspace) || return _compact_sparse(A)
    _copy_active_values!(workspace, A) && return workspace
    compact = _compact_sparse(A)
    return replace_on_pattern_change ? compact : copyto!(workspace, compact)
end

function _copy_active_values!(workspace, A)
    rows, values = rowvals(A), nonzeros(A)
    compact_rows, compact_values = rowvals(workspace), nonzeros(workspace)
    @inbounds for j in axes(A, 2)
        compact_range = nzrange(workspace, j)
        k = first(compact_range)
        for p in nzrange(A, j)
            if !iszero(values[p])
                if k > last(compact_range) || rows[p] != compact_rows[k]
                    return false
                end
                compact_values[k] = values[p]
                k += 1
            end
        end
        k <= last(compact_range) && return false
    end
    return true
end

function _copy_compact_values!(workspace, A)
    rows, values = rowvals(A), nonzeros(A)
    compact_rows, compact_values = rowvals(workspace), nonzeros(workspace)
    @inbounds for j in axes(A, 2)
        compact_range = nzrange(workspace, j)
        k = first(compact_range)
        for p in nzrange(A, j)
            row = rows[p]
            while k <= last(compact_range) && compact_rows[k] < row
                compact_values[k] = zero(eltype(compact_values))
                k += 1
            end
            if k <= last(compact_range) && compact_rows[k] == row
                compact_values[k] = values[p]
                k += 1
            elseif !iszero(values[p])
                return false
            end
        end
        while k <= last(compact_range)
            compact_values[k] = zero(eltype(compact_values))
            k += 1
        end
    end
    return true
end

end
