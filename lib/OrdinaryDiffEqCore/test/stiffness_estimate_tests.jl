using OrdinaryDiffEqCore: ODE_DEFAULT_NORM, eigen_est_from_stages
using Test

@testset "Componentwise error weights" begin
    k = [1.0, 10.0]
    g = [1.0, 1.0]
    z = zeros(2)
    uprev = [1.0, 1000.0]
    u = [2.0, 100.0]
    expected = hypot(1 / 1.2, 10 / 101) / hypot(1 / 1.2, 1 / 101)
    for abstol in (1.0, [1.0, 1.0], (1.0, 1.0))
        est = @inferred eigen_est_from_stages(k, z, g, z, uprev, u, abstol, 0.1, ODE_DEFAULT_NORM, 0.0)
        @test est ≈ expected
    end
    @test eigen_est_from_stages(7.0, 1.0, 4.0, 2.0, 3.0, 4.0, 1.0, 0.1, ODE_DEFAULT_NORM, 0.0) ≈ 3

    empty = Float64[]
    @test iszero(eigen_est_from_stages(empty, empty, empty, empty, empty, empty, 1.0, 0.1, ODE_DEFAULT_NORM, 0.0))
end

@testset "Scaled norm quotient" begin
    for magnitude in (1.0f-30, 1.0f20)
        k = Float32[2magnitude, 4magnitude]
        g = Float32[magnitude, 2magnitude]
        z = zeros(Float32, 2)
        for abstol in (1.0f0, (1.0f0, 1.0f0))
            @test eigen_est_from_stages(k, z, g, z, z, z, abstol, 0.0f0, ODE_DEFAULT_NORM, 0.0f0) ≈ 2
        end
    end
end
