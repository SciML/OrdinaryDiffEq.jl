module OrdinaryDiffEqCoreSparseArraysExt

import ArrayInterface
using SparseArrays: AbstractSparseMatrix, SparseMatrixCSC, SparseVector, nonzeros
import OrdinaryDiffEqCore: _device_sparse, _mass_matrix_for_checks, _isdiag,
    find_algebraic_vars_eqs, _find_large_jac_entries!, _build_callback_cache
import OrdinaryDiffEqCore.DiffEqBase

# Sparse GPU wrappers can advertise fast scalar indexing even when their
# storage is device-only. Keep the initialization checks sparse on the host.
_device_sparse(M::AbstractSparseMatrix) =
    applicable(nonzeros, M) && !ArrayInterface.fast_scalar_indexing(nonzeros(M))
_mass_matrix_for_checks(M::AbstractSparseMatrix) = _device_sparse(M) ? SparseMatrixCSC(M) : M

# Residuals of a callback condition are dense even when the state is sparse, so a
# sparse prototype must not produce sparse condition and sign buffers.
function _build_callback_cache(
        u, max_len, ::Val{false}, ::Type{uBottomEltype}, ::SparseVector
    ) where {uBottomEltype}
    T = real(uBottomEltype)
    return DiffEqBase.CallbackCache(max_len, T, T)
end

# Efficient O(nnz) isdiag check for sparse matrices.
# Standard isdiag is O(n²) which is prohibitively slow for large sparse matrices.
"""
    _isdiag(A::SparseMatrixCSC)

Check if a sparse matrix is diagonal in O(nnz) time by traversing the CSC structure directly.
Returns `true` if all non-zero elements are on the diagonal.
"""
function _isdiag(A::SparseMatrixCSC)
    m, n = size(A)
    m != n && return false
    @inbounds for j in 1:n
        for k in A.colptr[j]:(A.colptr[j + 1] - 1)
            A.rowval[k] != j && return false
        end
    end
    return true
end

# only look at nonzero vals
function _find_large_jac_entries!(rows::Set{Int}, cols::Set{Int}, entries::Vector, jac::SparseMatrixCSC)
    return @inbounds for j in axes(jac, 2)
        for k in jac.colptr[j]:(jac.colptr[j + 1] - 1)
            val = jac.nzval[k]
            if !isfinite(val) || abs(val) > 1.0e6
                i = jac.rowval[k]
                push!(rows, i)
                push!(cols, j)
                push!(entries, (i, j, val))
            end
        end
    end
end
"""
    find_algebraic_vars_eqs(M::SparseMatrixCSC)

O(nnz) detection of algebraic variables (zero columns) and equations (zero rows).
"""
function find_algebraic_vars_eqs(M::SparseMatrixCSC)
    n_cols = size(M, 2)
    n_rows = size(M, 1)

    algebraic_vars = fill(true, n_cols)
    algebraic_eqs = fill(true, n_rows)

    @inbounds for j in 1:n_cols
        for idx in M.colptr[j]:(M.colptr[j + 1] - 1)
            if !iszero(M.nzval[idx])
                algebraic_vars[j] = false
                algebraic_eqs[M.rowval[idx]] = false
            end
        end
    end

    return algebraic_vars, algebraic_eqs
end

end
