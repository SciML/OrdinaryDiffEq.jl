#=
`JLArray` emulates a GPU array on the CPU, but unlike `CuArray` it has no dense
factorizations, and since JLArrays 0.5 it refuses the conversion to a host pointer that let
LAPACK run on it. Emulate the ones the implicit solvers use: factorize a host copy and keep
the factors in `JLArray`s. Any other call that hands a `JLArray` to LAPACK still errors.
=#
using JLArrays, LinearAlgebra
using LinearAlgebra: BlasFloat, LAPACK, QRCompactWY

function LinearAlgebra.lu!(A::JLMatrix{<:BlasFloat}, pivot::RowMaximum; kwargs...)
    F = lu!(Array(A), pivot; kwargs...)
    return LU(copyto!(A, F.factors), jl(F.ipiv), F.info)
end

function Base.:\(F::LU{T, <:JLMatrix{T}}, b::JLVector{T}) where {T <: BlasFloat}
    return jl(LU(Array(F.factors), Array(F.ipiv), F.info) \ Array(b))
end

function LinearAlgebra.qr!(A::JLMatrix{<:BlasFloat}, pivot::NoPivot)
    F = qr!(Array(A), pivot)
    return QRCompactWY(copyto!(A, F.factors), jl(F.T))
end

function LinearAlgebra.ldiv!(F::QRCompactWY{T, <:JLMatrix{T}}, b::JLVector{T}) where {T <: BlasFloat}
    return copyto!(b, ldiv!(QRCompactWY(Array(F.factors), Array(F.T)), Array(b)))
end

# LinearSolve's default algorithm also initializes a Cholesky factorization, which reaches
# LAPACK only if the still unfilled matrix happens to be Hermitian.
function LAPACK.potrf!(uplo::AbstractChar, A::JLMatrix{<:BlasFloat})
    factors, info = LAPACK.potrf!(uplo, Array(A))
    return copyto!(A, factors), info
end
