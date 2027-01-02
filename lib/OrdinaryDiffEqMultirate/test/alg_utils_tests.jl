using OrdinaryDiffEqMultirate, Test
using OrdinaryDiffEqCore: alg_order, alg_adaptive_order, beta1_default, beta2_default

@testset "MRAB order metadata" begin
    for k in 1:5
        alg = MRAB(; k)
        @test alg_order(alg) == 1
        beta2 = beta2_default(alg)
        @test beta2 == 2 // (5 * k)
        @test beta1_default(alg, beta2) == 7 // (10 * k)
    end
    for k in 2:5
        @test alg_adaptive_order(MRAB(k = k)) == k - 1
    end
end
