module OrdinaryDiffEqDifferentiationCUDAExt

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

end
