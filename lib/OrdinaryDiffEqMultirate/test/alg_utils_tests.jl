using OrdinaryDiffEqMultirate, Test
using OrdinaryDiffEqCore: alg_order, alg_adaptive_order

@testset "MRAB order metadata" begin
    for k in 1:5
        @test alg_order(MRAB(k = k)) == 1
    end
    for k in 2:5
        @test alg_adaptive_order(MRAB(k = k)) == k - 1
    end
end
