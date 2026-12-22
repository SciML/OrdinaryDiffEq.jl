module OrdinaryDiffEqDifferentiationCUDAExt

import CUDA
import CUDA: CuVector, i32
import LinearAlgebra: Diagonal, I, UniformScaling
import CUDA.cuSPARSE: CuSparseMatrixCSR
import OrdinaryDiffEqDifferentiation
import SparseArrays: nonzeros, nzrange, rowvals, sparse, spzeros

function OrdinaryDiffEqDifferentiation.dae_jacobian2W!(
        W::CuSparseMatrixCSR{T}, J_u::CuSparseMatrixCSR{T},
        J_du::CuSparseMatrixCSR{T}, cj::Number
    )::Nothing where {T}
    @boundscheck axes(W) == axes(J_u) == axes(J_du) ||
        throw(DimensionMismatch("W, J_u, J_du must have matching axes"))
    # Match the coefficient conversion used by the allocating GPU path.
    shift = convert(T, cj)
    if iszero(muladd(shift, zero(T), zero(T)))
        _assemble_csr!(W, J_du, shift, J_u, Val(true))
    else
        # Nonfinite shifts can produce a dense device result. Convert it back to CSR
        # before copying so that the copy never falls back to scalar indexing.
        copyto!(W, CuSparseMatrixCSR(J_u + shift * J_du))
    end
    return nothing
end

_csr_data(A) = (A.rowPtr, A.colVal, nonzeros(A))

# A dimensioned similar(A, size(A)) can be an empty output with just one
# pointer. A row kernel cannot discover the missing entries in that layout.
_has_rows(A) = length(A.rowPtr) == size(A, 1) + 1

# One thread per stored entry avoids serializing a dense constraint row.
# Only write speculatively when a retry can still read both original inputs.
function _match_entries!(missing, W, M, shift, J, write)
    p = (CUDA.blockIdx().x - 1i32) * CUDA.blockDim().x + CUDA.threadIdx().x
    wr, wc, wv = W
    mr, mc, mv = M
    jr, jc, jv = J
    @inbounds begin
        if (p <= length(wr) && !(wr[p] == mr[p] == jr[p])) ||
                (p <= length(wc) && !(wc[p] == mc[p] == jc[p]))
            CUDA.@atomic missing[1] |= 1i32
        elseif write && p <= length(wc)
            wv[p] = muladd(shift, mv[p], jv[p])
        end
    end
    return
end

function _try_matching!(W, M, shift, J)
    w, m, j = nonzeros(W), nonzeros(M), nonzeros(J)
    length(w) == length(m) == length(j) || return false
    # Offset aliases need independent copies. An exact alias can be updated
    # elementwise after the layout check succeeds.
    w !== j && _overlap(w, j) && return false
    w !== m && _overlap(w, m) && return false
    write = w !== j && w !== m
    n = max(length(W.rowPtr), length(w))
    threads = min(n, 256)
    missing = CUDA.zeros(Int32, 1)
    CUDA.@cuda threads = threads blocks = cld(n, threads) _match_entries!(
        missing, _csr_data(W), _csr_data(M), shift, _csr_data(J), write
    )
    iszero(only(Array(missing))) || return false
    write || (w .= muladd.(shift, m, j))
    return true
end

# Bound the serial work even when a constraint couples an entire row.
# Short rows need only their row worker. Long rows split at aligned tile
# boundaries, where a second set of workers picks up the merge.
const ROW_TILE = 32i32

@inline function _lower_bound(cols, lo, hi, key)
    while lo < hi
        mid = lo + ((hi - lo) >>> 1)
        if @inbounds cols[mid] < key
            lo = mid + 1i32
        else
            hi = mid
        end
    end
    return lo
end

# Half-open column intervals assign every source slot to exactly one tile.
# The two outer intervals also catch columns missing at either end of W.
@inline function _slice_row(ptr, cols, i, wc, start, stop, left, right)
    @inbounds begin
        lo, hi = ptr[i], ptr[i + 1]
        a = left ? _lower_bound(cols, lo, hi, wc[start]) : lo
        b = right ? _lower_bound(cols, lo, hi, wc[stop]) : hi
    end
    return a, b
end

function _fill_rows!(missing, W, M, shift, J, ::Val{dae}) where {dae}
    worker = (CUDA.blockIdx().x - 1i32) * CUDA.blockDim().x + CUDA.threadIdx().x
    wr, wc, wv = W
    jr, jc, jv = J
    @inbounds begin
        if worker < length(wr)
            i = worker
            start = wr[i]
        else
            # One potential continuation per tile boundary in the value buffer.
            start = (worker - (length(wr) - 1)) * ROW_TILE + 1
            start > length(wc) && return
            i = _lower_bound(wr, 1, length(wr), start + 1) - 1
            (start == wr[i] || wr[i + 1] - wr[i] <= ROW_TILE) && return
        end
        stop = wr[i + 1]
        if stop - wr[i] > ROW_TILE
            stop = min(stop, ((start - 1) ÷ ROW_TILE + 1) * ROW_TILE + 1)
        end
        left, right = start > wr[i], stop < wr[i + 1]
        q, qend = _slice_row(jr, jc, i, wc, start, stop, left, right)
        if M isa Tuple
            mr, mc, mv = M
            r, rend = _slice_row(mr, mc, i, wc, start, stop, left, right)
        else
            a = M isa Number ? M : M[i]
            found = iszero(a) || (left && i < wc[start]) || (right && i >= wc[stop])
        end
        for p in start:(stop - 1)
            j = wc[p]
            if (left || right) && p > wr[i] && wc[p - 1] >= j
                CUDA.@atomic missing[1] |= 1i32
                return
            end
            v = zero(eltype(jv))
            has_j = q < qend && jc[q] == j
            if has_j
                v = jv[q]
                q += 1i32
            end
            if M isa Tuple
                if r < rend && mc[r] == j
                    v = muladd(shift, mv[r], v)
                    r += 1i32
                elseif dae && !has_j
                    CUDA.@atomic missing[1] |= 1i32
                    return
                end
            elseif i == j && !found
                v = muladd(shift, a, v)
                found = true
            end
            wv[p] = v
        end
        if q != qend || (M isa Tuple ? r != rend : !found)
            CUDA.@atomic missing[1] |= 1i32
        end
    end
    return
end

function _fill_csr!(W, M, shift, J, dae)
    n = size(W, 1)
    iszero(n) && return true
    workers = n + max(0, length(nonzeros(W)) - 1) ÷ ROW_TILE
    missing = CUDA.zeros(Int32, 1)
    threads = min(workers, 256)
    CUDA.@cuda threads = threads blocks = cld(workers, threads) _fill_rows!(
        missing, _csr_data(W), M, shift, _csr_data(J), dae
    )
    return iszero(only(Array(missing)))
end

# A contiguous view of device storage is itself a CuVector.
function _overlap(x::CuVector, y::CuVector)
    GC.@preserve x y begin
        a, b = UInt(pointer(x)), UInt(pointer(y))
        return a < b + sizeof(y) && b < a + sizeof(x)
    end
end

# A CSR row is a CSC column of the transpose. Only the exceptional rebuild
# needs host indices. Work in Int until packing the new layout for W.
function _csr_coordinates(A)
    ptr, cols = Array(A.rowPtr), Array(A.colVal)
    rows = Vector{Int}(undef, length(cols))
    canonical = true
    for i in axes(A, 1)
        previous = 0
        for p in ptr[i]:(ptr[i + 1] - 1)
            rows[p] = i
            canonical &= previous < cols[p]
            previous = cols[p]
        end
    end
    return rows, cols, canonical
end

function _pack_csr(W::CuSparseMatrixCSR{T, Ti}, At) where {T, Ti}
    ptr = Ti[first(nzrange(At, i)) for i in axes(At, 2)]
    push!(ptr, length(nonzeros(At)) + 1)
    return CuSparseMatrixCSR{T, Ti}(
        CuVector(ptr), CuVector(Ti.(rowvals(At))), CuVector(nonzeros(At)), size(W)
    )
end

# A cursor can miss an entry even when W is large enough if a source row
# is unsorted or has duplicates. Sort and sum only those inputs privately.
function _include_csr!(rows, cols, A)
    if !_has_rows(A)
        isempty(nonzeros(A)) || throw(DimensionMismatch("incomplete CSR row pointers"))
        return _pack_csr(A, spzeros(eltype(A), reverse(size(A))...))
    end
    r, c, canonical = _csr_coordinates(A)
    append!(rows, r)
    append!(cols, c)
    canonical && return A
    return _pack_csr(A, sparse(c, r, Array(nonzeros(A)), reverse(size(A))...))
end

function _assemble_csr!(W, M, shift, J, dae)
    complete = _has_rows(W) && _has_rows(J) && (!(M isa CuSparseMatrixCSR) || _has_rows(M))
    if complete && M isa CuSparseMatrixCSR && _try_matching!(W, M, shift, J)
        return nothing
    end
    # A missing slot requires a retry, so do not overwrite either input.
    source = _overlap(nonzeros(W), nonzeros(J)) ? copy(J) : J
    if M isa CuSparseMatrixCSR
        _overlap(nonzeros(W), nonzeros(M)) && (M = copy(M))
    elseif M isa CuVector
        _overlap(nonzeros(W), M) && (M = copy(M))
    end
    data = M isa CuSparseMatrixCSR ? _csr_data(M) : M
    complete && _fill_csr!(W, data, shift, source, dae) && return nothing

    # For DAEs keep exactly the positions stored by either current partial,
    # including numerical zeros. Only mass-matrix updates keep W-only slots.
    rows, cols = Int[], Int[]
    if dae isa Val{false} && _has_rows(W)
        wr, wc, _ = _csr_coordinates(W)
        rows = wr
        cols = Int.(wc)
    end
    source = _include_csr!(rows, cols, source)
    if M isa CuSparseMatrixCSR
        data = _csr_data(_include_csr!(rows, cols, M))
    else
        append!(rows, axes(W, 1))
        append!(cols, axes(W, 1))
    end
    rebuilt = _pack_csr(W, spzeros(eltype(W), cols, rows, reverse(size(W))...))
    _fill_csr!(rebuilt, data, shift, source, dae) ||
        error("CSR union did not cover the input matrices")
    copyto!(W, rebuilt)
    return nothing
end

function OrdinaryDiffEqDifferentiation.jacobian2W!(
        W::CuSparseMatrixCSR{T},
        mass_matrix::Union{CuSparseMatrixCSR{T}, Diagonal{T, <:CuVector}, UniformScaling},
        dtgamma::Number, J::CuSparseMatrixCSR{T}
    )::Nothing where {T}
    axes(W) == axes(J) || throw(DimensionMismatch("W and J must have matching axes"))
    if mass_matrix isa UniformScaling
        size(W, 1) == size(W, 2) || throw(DimensionMismatch("W must be square"))
    else
        axes(W) == axes(mass_matrix) ||
            throw(DimensionMismatch("W and the mass matrix must have matching axes"))
    end
    shift = inv(dtgamma)
    if !iszero(shift * zero(T))
        if mass_matrix isa UniformScaling
            copyto!(W, J + (-mass_matrix.λ * shift) * I)
        else
            A = if mass_matrix isa Diagonal
                n = size(W, 1)
                Ti = eltype(J.rowPtr)
                CuSparseMatrixCSR{T, Ti}(
                    CuVector(Ti.(1:(n + 1))), CuVector(Ti.(1:n)),
                    copy(parent(mass_matrix)), size(W)
                )
            else
                mass_matrix
            end
            copyto!(W, CuSparseMatrixCSR(J - shift * A))
        end
        return nothing
    end
    M = mass_matrix isa UniformScaling ? mass_matrix.λ :
        mass_matrix isa Diagonal ? parent(mass_matrix) : mass_matrix
    return _assemble_csr!(W, M, -shift, J, Val(false))
end

end
