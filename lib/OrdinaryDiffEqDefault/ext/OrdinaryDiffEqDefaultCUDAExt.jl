module OrdinaryDiffEqDefaultCUDAExt

using CUDA.cuSPARSE: CuSparseMatrixCSR
using LinearAlgebra: UniformScaling
using LinearSolve: LinearSolve
import OrdinaryDiffEqDefault: has_structured_jac_prototype

function has_structured_jac_prototype(A::CuSparseMatrixCSR, f)
    return f.mass_matrix isa Union{UniformScaling, typeof(A)} &&
        Base.get_extension(LinearSolve, :LinearSolveCUDAExt) !== nothing &&
        Base.get_extension(LinearSolve, :LinearSolveCUDSSExt) !== nothing
end

end
