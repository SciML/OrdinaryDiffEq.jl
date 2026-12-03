module OrdinaryDiffEqDefaultBandedMatricesExt

using BandedMatrices: BandedMatrix, bandeddata, bandwidths
using LinearAlgebra: qr
using LinearSolve: GenericFactorization
import OrdinaryDiffEqDefault: has_structured_jac_prototype, jacobian_storage_bandwidths,
    mass_matrix_within_bands, storage_linsolve
import OrdinaryDiffEqDifferentiation: fill_stored!

jacobian_storage_bandwidths(A::BandedMatrix{<:Any, <:StridedMatrix}) = bandwidths(A)

function mass_matrix_within_bands(M::BandedMatrix{<:Any, <:StridedMatrix}, lower, upper)
    m_lower, m_upper = bandwidths(M)
    return m_lower <= lower && m_upper <= upper
end

function storage_linsolve(A::BandedMatrix, f)
    return has_structured_jac_prototype(A, f) ? GenericFactorization(; fact_alg = qr) : nothing
end

fill_stored!(A::BandedMatrix, v) = (fill!(bandeddata(A), v); A)

end
