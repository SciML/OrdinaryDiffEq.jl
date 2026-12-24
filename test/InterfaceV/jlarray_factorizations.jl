#=
`JLArray` emulates a GPU array on the CPU, but unlike `CuArray` it has no dense
factorizations, and since JLArrays 0.5 it refuses the conversion to a host pointer that let
LAPACK run on it. Emulate the device library here: factorize a host copy and keep the
factors in `JLArray`s. Any other call that hands a `JLArray` to LAPACK still errors.
=#
using JLArrays, LinearAlgebra
using LinearAlgebra: BlasFloat, QRCompactWY

function LinearAlgebra.lu!(A::JLMatrix{<:BlasFloat}, pivot::RowMaximum; kwargs...)
    F = lu!(Array(A), pivot; kwargs...)
    return LU(copyto!(A, F.factors), jl(F.ipiv), F.info)
end

function LinearAlgebra.qr!(A::JLMatrix{<:BlasFloat}, pivot::NoPivot; kwargs...)
    F = qr!(Array(A), pivot; kwargs...)
    return QRCompactWY(copyto!(A, F.factors), jl(F.T))
end

# `cholesky` reaches LAPACK only for a Hermitian matrix.
function LinearAlgebra.LAPACK.potrf!(uplo::AbstractChar, A::JLMatrix{<:BlasFloat})
    factors, info = LinearAlgebra.LAPACK.potrf!(uplo, Array(A))
    return copyto!(A, factors), info
end

host(F::LU) = LU(Array(F.factors), Array(F.ipiv), F.info)
host(F::QRCompactWY) = QRCompactWY(Array(F.factors), Array(F.T))

const JLFactorization{T} = Union{LU{T, <:JLMatrix{T}}, QRCompactWY{T, <:JLMatrix{T}}}

function LinearAlgebra.ldiv!(F::JLFactorization{T}, b::JLVector{T}) where {T <: BlasFloat}
    return copyto!(b, ldiv!(host(F), Array(b)))
end

function Base.:\(F::JLFactorization{T}, b::JLVector{T}) where {T <: BlasFloat}
    return ldiv!(F, copy(b))
end
