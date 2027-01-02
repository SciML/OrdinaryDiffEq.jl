using OrdinaryDiffEqBDF, Test

@testset "BDF kappa keywords" begin
    coefficient = -1 // 8
    @test QNDF1(; kappa = coefficient).kappa === coefficient

    coefficients = (coefficient, -1 // 9, 0 // 1, 0 // 1, 0 // 1)
    qndf = QNDF(; kappa = coefficients, κ = coefficient)
    @test qndf.kappa === coefficients
    @test qndf.κ === coefficient

    @test FBDF().κ === nothing
    @test FBDF(; κ = coefficient).κ === coefficient
    @test FBDF(; kappa = coefficient).κ === coefficient
    @test FBDF(; kappa = nothing, κ = coefficient).κ === nothing
    @test remake(FBDF(; κ = coefficient)).κ === coefficient
    @test remake(FBDF(; κ = coefficient); kappa = 0).κ === 0
end
