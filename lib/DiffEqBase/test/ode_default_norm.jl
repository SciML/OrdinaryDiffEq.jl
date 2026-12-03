using Test, RecursiveArrayTools, RecursiveArrayToolsRaggedArrays, StaticArrays, ForwardDiff

using DiffEqBase: UNITLESS_ABS2, recursive_length, ODE_DEFAULT_NORM

@test recursive_length(1.0) == 1

n = UNITLESS_ABS2(3.0 + 4.0im)
@test n == 25.0
@test typeof(n) <: Real

@test ODE_DEFAULT_NORM(3.0 + 4.0im, 0.0) == 5.0

u1 = ones(3)
@test UNITLESS_ABS2(u1) == 3.0
@test recursive_length(u1) == 3
@test ODE_DEFAULT_NORM(u1, 0.0) == 1.0

u2 = [SA[1.0 1.0; 1.0 1.0] for i in 1:3]
@test UNITLESS_ABS2(u2) == 12.0
@test recursive_length(u2) == 12
@test ODE_DEFAULT_NORM(u2, 0.0) == 1.0

u3 = VectorOfArray([ones(5), ones(5)])
@test UNITLESS_ABS2(u3) == 10.0
@test recursive_length(u3) == 10
@test ODE_DEFAULT_NORM(u3, 0.0) == 1.0

u4 = ArrayPartition(u1, u2, u3)
@test UNITLESS_ABS2(u4) == 25.0
@test recursive_length(u4) == 25
@test ODE_DEFAULT_NORM(u4, 0.0) == 1.0

u5 = ArrayPartition(u4, u4)
@test UNITLESS_ABS2(u5) == 50.0
@test recursive_length(u5) == 50
@test ODE_DEFAULT_NORM(u5, 0.0) == 1.0

u6 = ArrayPartition(1.0, 1.0)
@test UNITLESS_ABS2(u6) == 2.0
@test recursive_length(u6) == 2
@test ODE_DEFAULT_NORM(u6, 0.0) == 1.0

u7 = ArrayPartition(u1, ones(0))
@test UNITLESS_ABS2(u7) == 3.0
@test recursive_length(u7) == 3
@test ODE_DEFAULT_NORM(u7, 0.0) == 1.0

@test ODE_DEFAULT_NORM(Float64[], 0.0) == 0.0
@test ODE_DEFAULT_NORM(SVector{0, Float64}(), 0.0) == 0.0

@testset "Integer RMS norm" begin
    integers = Int16[128, 128]
    complex_integers = Complex{Int16}[128 + 128im, 1 + 1im]
    @test ODE_DEFAULT_NORM(integers, 0.0) == 128.0
    @test ODE_DEFAULT_NORM(complex_integers, 0.0) == sqrt(16385.0)
    @test ODE_DEFAULT_NORM(ArrayPartition(integers, integers), 0.0) == 128.0
    @test ODE_DEFAULT_NORM(SVector{2}(complex_integers), 0.0) == sqrt(16385.0)

    for u in (integers, [128.0, 128.0], SA[128.0, 128.0])
        @test ODE_DEFAULT_NORM(Int16, u, 0.0) == 128.0
    end
    values = Int16[3, 4]
    for u in (values, view(values, :), SVector{2}(values))
        @test ODE_DEFAULT_NORM(Float32, u, 0.0) === sqrt(12.5f0)
    end
    @test ODE_DEFAULT_NORM(x -> Float32.(x), ArrayPartition(Int16[3], Int16[4]), 0.0) === sqrt(12.5f0)
    @test ODE_DEFAULT_NORM(first, zip(complex_integers), 0.0) == sqrt(16385.0)
    @test ODE_DEFAULT_NORM(>(3), Float32[3, 4], 0.0f0) === sqrt(0.5f0)
end

# https://github.com/SciML/DiffEqBase.jl/issues/1023
u8 = ForwardDiff.Dual{:b}.(ForwardDiff.Dual{:a}.([1.0, 2.0, 3.0], true), true)
u8_ref = 1.2909944487358056
@test ODE_DEFAULT_NORM(u8, 4.0) isa Float64
@test ODE_DEFAULT_NORM(u8, 4.0) ≈ u8_ref
@test ODE_DEFAULT_NORM(u8, ForwardDiff.Dual{:b}(4.0, true)) isa Float64
@test ODE_DEFAULT_NORM(u8, ForwardDiff.Dual{:b}(4.0, true)) ≈ u8_ref

r = RaggedVectorOfArray([ones(3), ones(3)])  # 6 ones
@test UNITLESS_ABS2(r) ≈ 6.0
@test recursive_length(r) == 6
# RMS norm of 6 ones = sqrt(6/6) = 1
@test ODE_DEFAULT_NORM(r, 0.0) ≈ 1.0
# Unnormalised Euclidean norm would be sqrt(6) ≈ 2.449 — make sure we don't get that
@test ODE_DEFAULT_NORM(r, 0.0) < 2.0

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/4595
# `@fastmath`/`sqrt_fast` let LLVM fold `isnan`/`isfinite` on the norm result. The check
# must live inside a compiled function — a top-level assertion does not reproduce the fold.
@testset "ODE_DEFAULT_NORM preserves NaN/Inf through isnan/isfinite" begin
    isnan_norm(u) = isnan(ODE_DEFAULT_NORM(u, 0.0))
    isfinite_norm(u) = isfinite(ODE_DEFAULT_NORM(u, 0.0))
    @test isnan_norm([NaN, 0.5])
    @test !isfinite_norm([Inf, 0.5])
    @test isnan_norm(SA[NaN, 0.5])
    @test !isfinite_norm(SA[Inf, 0.5])
end

@testset "Scalar complex magnitude" begin
    isnan_scalar(norm, z) = isnan(norm(z))
    isfinite_scalar(norm, z) = isfinite(norm(z))
    for T in (Float32, Float64), norm in (
                z -> ODE_DEFAULT_NORM(z, 0.0), z -> ODE_DEFAULT_NORM(identity, z, 0.0),
            )
        @test isnan_scalar(norm, complex(T(NaN), one(T)))
        @test !isfinite_scalar(norm, complex(one(T), T(Inf)))
        @test norm(complex(T(3), T(4))) === T(5)
        @test norm(complex(T(Inf), T(NaN))) === T(Inf)
        for v in (zero(T), nextfloat(zero(T)), floatmin(T), floatmax(T))
            @test norm(complex(v, zero(T))) === v
        end
        v = sqrt(floatmax(T) / 2)
        @test norm(complex(v, v)) ≈ abs(complex(v, v))
    end
end

@testset "Weighted zip norm" begin
    @test ODE_DEFAULT_NORM(first, zip([3.0, 4.0, 999.0], zeros(2)), 0.0) == sqrt(12.5)
    @test ODE_DEFAULT_NORM(splat(-), zip([4.0, 6.0], [1.0, 2.0]), 0.0) == sqrt(12.5)
    isnan_zip(a, b) = isnan(ODE_DEFAULT_NORM(first, zip(a, b), 0.0))
    isfinite_zip(a, b) = isfinite(ODE_DEFAULT_NORM(first, zip(a, b), 0.0))
    @test isnan_zip([NaN, 0.5], zeros(2))
    @test !isfinite_zip([Inf, 0.5], zeros(2))
end
