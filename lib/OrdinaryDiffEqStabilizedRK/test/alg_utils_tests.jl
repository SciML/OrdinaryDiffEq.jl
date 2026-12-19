using OrdinaryDiffEqStabilizedRK, Test
using OrdinaryDiffEqCore: alg_adaptive_order

@testset "Stabilized RK adaptive-order metadata" begin
    @test alg_adaptive_order(RKL1()) == 1
    @test alg_adaptive_order(RKL2()) == 1
    @test alg_adaptive_order(RKG1()) == 1
    @test alg_adaptive_order(RKG2()) == 1
    @test alg_adaptive_order(RKMC2()) == 1
end
