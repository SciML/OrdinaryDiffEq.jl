using OrdinaryDiffEqRosenbrock, Test
using OrdinaryDiffEqCore: alg_adaptive_order

@testset "Rosenbrock adaptive-order metadata" begin
    @test alg_adaptive_order(Rosenbrock23()) == 2
    @test alg_adaptive_order(Rosenbrock32()) == 2
    @test alg_adaptive_order(ROS34PW3()) == 2
    @test alg_adaptive_order(Scholz4_7()) == 1
end
