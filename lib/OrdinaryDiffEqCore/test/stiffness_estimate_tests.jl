using OrdinaryDiffEqCore: ODE_DEFAULT_NORM, eigen_est_from_stages
using Test

@testset "Componentwise error weights" begin
    k = [1.0, 10.0]
    g = [1.0, 1.0]
    z = zeros(2)
    uprev = [1.0, 1000.0]
    u = [2.0, 100.0]
    expected = hypot(1 / 0.201, 10 / 100.001) / hypot(1 / 0.201, 1 / 100.001)
    for abstol in (1.0e-3, [1.0e-3, 1.0e-3], (1.0e-3, 1.0e-3))
        est = @inferred eigen_est_from_stages(k, z, g, z, uprev, u, abstol, 0.1, ODE_DEFAULT_NORM, 0.0)
        @test est ≈ expected
    end
    @test eigen_est_from_stages(7.0, 1.0, 4.0, 2.0, 3.0, 4.0, 1.0, 0.1, ODE_DEFAULT_NORM, 0.0) ≈ 3

    empty = Float64[]
    @test iszero(eigen_est_from_stages(empty, empty, empty, empty, empty, empty, 1.0, 0.1, ODE_DEFAULT_NORM, 0.0))
end

@testset "Resolved relative-tolerance components" begin
    u = [1.0e-4, 1.0, 1.0]
    k = [1.0e-4, 1.0e-4, 0.0]
    g = [1.0e-4, 1.0e-5, 0.01]
    z = zeros(3)
    for abstol in (1.0e-6, (1.0e-6, 1.0e-6, 1.0e-6))
        @test eigen_est_from_stages(k, z, g, z, u, u, abstol, 1.0e-3, ODE_DEFAULT_NORM, 0.0) ≈ 10
        rounded_g = [g[1], nextfloat(1.0), g[3]]
        gprev = [0.0, 1.0, 0.0]
        scale = [1.1e-6, 0.001001, 0.001001]
        expected = hypot((k ./ scale)...) / hypot(((rounded_g .- gprev) ./ scale)...)
        @test eigen_est_from_stages(k, z, rounded_g, gprev, u, u, abstol, 1.0e-3, ODE_DEFAULT_NORM, 0.0) ≈ expected
    end
end

@testset "Resolved absolute-tolerance components" begin
    u = [1.0e4, 0.0]
    k = [1.0e4, 0.02]
    g = [1.0e4, 2.0e-6]
    z = zeros(2)
    for abstol in (1.0e-6, [1.0e-6, 1.0e-6], (1.0e-6, 1.0e-6))
        est = @inferred eigen_est_from_stages(k, z, g, z, u, u, abstol, 1.0e-4, ODE_DEFAULT_NORM, 0.0)
        @test est ≈ 1.0e4
    end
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

@testset "Proportional stage differences" begin
    g = collect(range(0.125, 4.0; length = 32))
    g[16] = 0
    k = -2g
    z = zeros(32)
    uprev = g .* 100
    u = reverse(uprev)
    @test (@inferred eigen_est_from_stages(k, z, g, z, uprev, u, 0.01, 0.1, ODE_DEFAULT_NORM, 0.0)) ≈ 2
end
