using Test, Random, RecursiveArrayTools, RecursiveArrayToolsRaggedArrays, StaticArrays,
    ForwardDiff

using DiffEqBase: UNITLESS_ABS2, recursive_length, ODE_DEFAULT_NORM, abs2_and_sum,
    value

@testset "Nested ArrayPartition norm in a fresh process" begin
    code = """
    using Test, DiffEqBase, RecursiveArrayTools, StaticArrays
    u = ArrayPartition(ones(3), ArrayPartition(ones(2), ones(Float32, 2)), ones(4))
    u_voa = ArrayPartition(
        ones(3), [SA[1.0 1.0; 1.0 1.0] for _ in 1:3], VectorOfArray([ones(5), ones(5)])
    )
    allocated_norm(u) = @allocated DiffEqBase.ODE_DEFAULT_NORM(u, 0.0)
    @test @inferred(DiffEqBase.ODE_DEFAULT_NORM(u_voa, 0.0)) == 1.0
    allocated_norm(u_voa)
    @test allocated_norm(u_voa) == 0
    allocated_norm(u)
    @test allocated_norm(u) == 0
    """
    @test success(
        pipeline(
            `$(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) -e $code`;
            stdout, stderr
        )
    )
end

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

# ArrayPartition UNITLESS_ABS2 / ODE_DEFAULT_NORM must be allocation-free and
# bitwise-identical to mapreduce(..., init=) for 3+ partitions (left fold from init).
@testset "ArrayPartition ODE_DEFAULT_NORM allocations" begin
    u_hom = ArrayPartition(ones(4), ones(4))
    u_mix = ArrayPartition(ones(4), ones(Float32, 4))
    ODE_DEFAULT_NORM(u_hom, 0.0)
    ODE_DEFAULT_NORM(u_mix, 0.0)
    @test (@allocated ODE_DEFAULT_NORM(u_hom, 0.0)) == 0
    @test (@allocated ODE_DEFAULT_NORM(u_mix, 0.0)) == 0
    @test (@allocated UNITLESS_ABS2(u_hom)) == 0
    @test (@allocated UNITLESS_ABS2(u_mix)) == 0
end

@testset "ArrayPartition UNITLESS_ABS2 left-fold vs mapreduce" begin
    allocated_unitless_abs2(u) = @allocated UNITLESS_ABS2(u)
    allocated_ode_default_norm(u) = @allocated ODE_DEFAULT_NORM(u, 0.0)
    mapreduce_ref(x) = mapreduce(
        UNITLESS_ABS2, abs2_and_sum, x.x;
        init = zero(real(value(eltype(x))))
    )
    # Minimal F64/F32/F32 case: left fold and right fold differ in the low bits
    # (0.14000000640749932 vs 0.14000001013278962). Integer `ones(...)` inputs
    # do not discriminate association order.
    u_min = ArrayPartition([0.1], Float32[0.2], Float32[0.3])
    @test UNITLESS_ABS2(u_min) === 0.14000000640749932
    @test UNITLESS_ABS2(u_min) === mapreduce_ref(u_min)

    rng = Xoshiro(1)
    cases = (
        ArrayPartition(rand(rng, 4), rand(rng, Float32, 3), rand(rng, Float32, 2)),
        ArrayPartition(rand(rng, 3), rand(rng, 3), rand(rng, 3), rand(rng, 3)),
        ArrayPartition(
            rand(rng, 3), ArrayPartition(rand(rng, 2), rand(rng, Float32, 2)), rand(rng, 4)
        ),
        ArrayPartition(ntuple(i -> isodd(i) ? rand(rng, 2) : rand(rng, Float32, 3), 40)...),
    )
    for u in cases
        @test UNITLESS_ABS2(u) === mapreduce_ref(u)
        @test ODE_DEFAULT_NORM(u, 0.0) ===
            Base.FastMath.sqrt_fast(mapreduce_ref(u) / max(recursive_length(u), 1))
        allocated_unitless_abs2(u)
        allocated_ode_default_norm(u)
        @test allocated_unitless_abs2(u) == 0
        @test allocated_ode_default_norm(u) == 0
    end
end

@testset "Wide ArrayPartition norm" begin
    allocations(u) = (
        @allocated(UNITLESS_ABS2(u)),
        @allocated(recursive_length(u)),
        @allocated(ODE_DEFAULT_NORM(u, 0.0)),
    )
    u_33_hom = ArrayPartition(ntuple(_ -> ones(4), 33)...)
    u_33_het = ArrayPartition(ntuple(i -> isodd(i) ? ones(2) : ones(Float32, 3), 33)...)
    u_33_sv = ArrayPartition(ntuple(i -> @SVector(ones(i)), 33)...)
    for (u, n) in ((u_33_hom, 132), (u_33_het, 82), (u_33_sv, 561))
        @test @inferred(UNITLESS_ABS2(u)) == n
        @test @inferred(recursive_length(u)) == n
        @test @inferred(ODE_DEFAULT_NORM(u, 0.0)) == 1.0
        allocations(u)
        @test allocations(u) == (0, 0, 0)
    end
end
