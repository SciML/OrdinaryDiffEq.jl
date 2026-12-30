module OrdinaryDiffEqDifferentiationBandedMatricesExt

using OrdinaryDiffEqDifferentiation
import BandedMatrices: BandedMatrix, bandeddata

# `fill!` on a `BandedMatrix` throws for nonzero values, as for LinearAlgebra's
# banded structured matrices, so write the stored bands directly.
OrdinaryDiffEqDifferentiation.fill_stored!(A::BandedMatrix, v) = (fill!(bandeddata(A), v); A)

end
