module OrdinaryDiffEqDifferentiationCUDAExt

import CUDA
import CUDA: CuVector, i32
import LinearAlgebra: Diagonal, I, UniformScaling
import CUDA.cuSPARSE: CuSparseMatrixCSR
import OrdinaryDiffEqDifferentiation
import SparseArrays: nnz, nonzeros

function same_csr_pattern(W, J_u, J_du)
    rows, rows_u, rows_du = W.rowPtr, J_u.rowPtr, J_du.rowPtr
    columns, columns_u, columns_du = W.colVal, J_u.colVal, J_du.colVal
    nrows, ncols = length(rows), length(columns)
    # Use a device array to select GPU broadcast and check both index streams
    # in one reduction, with a single synchronization for the Boolean result.
    domain = nrows >= ncols ? rows : columns
    function entry_matches(i, _)
        @inbounds return (i > nrows || rows[i] == rows_u[i] == rows_du[i]) &&
            (i > ncols || columns[i] == columns_u[i] == columns_du[i])
    end
    matches = Base.Broadcast.instantiate(
        Base.Broadcast.broadcasted(entry_matches, eachindex(domain), domain)
    )
    return mapreduce(identity, &, matches; init = true)
end

function OrdinaryDiffEqDifferentiation.dae_jacobian2W!(
        W::CuSparseMatrixCSR{T}, J_u::CuSparseMatrixCSR{T},
        J_du::CuSparseMatrixCSR{T}, cj::Number
    )::Nothing where {T}
    @boundscheck axes(W) == axes(J_u) == axes(J_du) ||
        throw(DimensionMismatch("W, J_u, J_du must have matching axes"))
    # Match the coefficient conversion used by the allocating GPU path.
    shift = convert(T, cj)
    if nnz(W) == nnz(J_u) == nnz(J_du) &&
            iszero(muladd(shift, zero(T), zero(T))) &&
            same_csr_pattern(W, J_u, J_du)
        # Keep the factorization's structural indices and update the device values.
        nonzeros(W) .= muladd.(shift, nonzeros(J_du), nonzeros(J_u))
    else
        # Nonfinite shifts can produce a dense device result. Convert it back to CSR
        # before copying so that the copy never falls back to scalar indexing.
        copyto!(W, CuSparseMatrixCSR(J_u + shift * J_du))
    end
    return nothing
end

_csr_data(A) = (A.rowPtr, A.colVal, nonzeros(A))

function _fill_rows!(missing, W, M, shift, J)
    i = (CUDA.blockIdx().x - 1i32) * CUDA.blockDim().x + CUDA.threadIdx().x
    wr, wc, wv = W
    jr, jc, jv = J
    i >= length(wr) && return
    @inbounds begin
        q, qend = jr[i], jr[i + 1]
        if M isa Tuple
            mr, mc, mv = M
            r, rend = mr[i], mr[i + 1]
        else
            a = M isa Number ? M : M[i]
            found = iszero(a)
        end
        for p in wr[i]:(wr[i + 1] - 1i32)
            j = wc[p]
            v = zero(eltype(jv))
            if q < qend && jc[q] == j
                v = jv[q]
                q += 1i32
            end
            if M isa Tuple
                if r < rend && mc[r] == j
                    v = muladd(-mv[r], shift, v)
                    r += 1i32
                end
            elseif i == j
                v = muladd(-a, shift, v)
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

function _fill_csr!(W, M, shift, J)
    n = size(W, 1)
    iszero(n) && return true
    missing = CUDA.zeros(Int32, 1)
    threads = min(n, 256)
    CUDA.@cuda threads = threads blocks = cld(n, threads) _fill_rows!(
        missing, _csr_data(W), M, shift, _csr_data(J)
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
            A = mass_matrix isa Diagonal ? one(J) : mass_matrix
            mass_matrix isa Diagonal && copyto!(nonzeros(A), parent(mass_matrix))
            copyto!(W, CuSparseMatrixCSR(J - shift * A))
        end
        return nothing
    end
    # A missing slot requires a retry, so do not overwrite either input.
    source = _overlap(nonzeros(W), nonzeros(J)) ? copy(J) : J
    M = if mass_matrix isa CuSparseMatrixCSR
        _overlap(nonzeros(W), nonzeros(mass_matrix)) ? copy(mass_matrix) : mass_matrix
    elseif mass_matrix isa Diagonal
        d = parent(mass_matrix)
        _overlap(nonzeros(W), d) ? copy(d) : d
    else
        mass_matrix.λ
    end
    data = M isa CuSparseMatrixCSR ? _csr_data(M) : M
    if !_fill_csr!(W, data, shift, source)
        # Sparse addition builds the union, including W-only slots. Recompute
        # the values on the new layout since W may be partially updated.
        widened = W + source + (M isa CuSparseMatrixCSR ? M : one(source))
        _fill_csr!(widened, data, shift, source) ||
            error("Sparse addition did not cover the mass matrix and Jacobian")
        copyto!(W, widened)
    end
    return nothing
end

end
