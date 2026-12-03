module OrdinaryDiffEqDefaultBlockDiagonalsExt

using BlockDiagonals: BlockDiagonal, blocks
using LinearAlgebra: istril, istriu
using LinearSolve: LinearSolve
import OrdinaryDiffEqDefault: has_structured_jac_prototype, mass_matrix_within_bands
import OrdinaryDiffEqDifferentiation: fill_stored!

const DenseBlockDiagonal = BlockDiagonal{<:Any, <:StridedMatrix}

function mass_matrix_within_bands(M::DenseBlockDiagonal, lower, upper)
    return all(blocks(M)) do b
        size(b, 1) == size(b, 2) && istriu(b, -lower) && istril(b, upper)
    end
end

block_mass_matrix_fits(A, M) = mass_matrix_within_bands(M, 0, 0)

function block_mass_matrix_fits(A, M::DenseBlockDiagonal)
    return size(A) == size(M) && all(b -> size(b, 1) == size(b, 2), blocks(M)) &&
        issubset(cumsum(size.(blocks(A), 1)), cumsum(size.(blocks(M), 1)))
end

@static if pkgversion(LinearSolve) >= v"5.15"
    function has_structured_jac_prototype(A::DenseBlockDiagonal, f)
        return all(b -> size(b, 1) == size(b, 2), blocks(A)) &&
            block_mass_matrix_fits(A, f.mass_matrix)
    end
end

function fill_stored!(A::BlockDiagonal, v)
    foreach(b -> fill_stored!(b, v), blocks(A))
    return A
end

end
