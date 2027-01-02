module OrdinaryDiffEqDifferentiationBandedMatricesExt

using OrdinaryDiffEqDifferentiation
import BandedMatrices: BandedMatrix, colrange

# `fill!` on a `BandedMatrix` throws for nonzero values, as for LinearAlgebra's
# banded structured matrices, so write only the entries inside the bands.
function OrdinaryDiffEqDifferentiation.fill_stored!(A::BandedMatrix, v)
    for j in axes(A, 2), i in colrange(A, j)
        A[i, j] = v
    end
    return A
end

end
