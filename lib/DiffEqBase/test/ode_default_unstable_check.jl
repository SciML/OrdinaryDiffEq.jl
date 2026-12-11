using Test, RecursiveArrayTools, StaticArrays, SparseArrays

using DiffEqBase: DiffEqBase, NAN_CHECK, INFINITE_OR_GIANT

@static if VERSION >= v"1.11"
    @test Base.ispublic(DiffEqBase, :NAN_CHECK)
end

@test !NAN_CHECK(3.0 + 4.0im)
@test NAN_CHECK(NaN)

u1 = ones(3)
@test !NAN_CHECK(u1)
u1′ = copy(u1)
u1′[2] = NaN
@test NAN_CHECK(u1′)

u2 = [SA[1.0 1.0; 1.0 1.0] for i in 1:3]
@test !NAN_CHECK(u2)
u2′ = copy(u2)
u2′[2] = SA[1.0 NaN; 1.0 1.0]
@test NAN_CHECK(u2′)

u3 = VectorOfArray([ones(5), ones(5)])
@test !NAN_CHECK(u3)
u3′ = recursivecopy(u3)
u3′[3, 2] = NaN
@test NAN_CHECK(u3′)

u4 = ArrayPartition(u1, u2, u3)
@test !NAN_CHECK(u4)
u4_1 = ArrayPartition(u1′, u2, u3)
@test NAN_CHECK(u4_1)
u4_2 = ArrayPartition(u1, u2′, u3)
@test NAN_CHECK(u4_2)
u4_3 = ArrayPartition(u1, u2, u3′)
@test NAN_CHECK(u4_3)

@test !NAN_CHECK(ArrayPartition(u4, u4))
@test NAN_CHECK(ArrayPartition(u4, u4_1))
@test NAN_CHECK(ArrayPartition(u4, u4_2))
@test NAN_CHECK(ArrayPartition(u4, u4_3))

u5 = spzeros(1, 1)
@test !NAN_CHECK(u5)
u5[1, 1] = NaN
@test NAN_CHECK(u5)

@testset "ArrayPartition INFINITE_OR_GIANT" begin
    u_hom = ArrayPartition(ones(4), ones(4))
    u_mix = ArrayPartition(ones(4), ones(4), ones(Float32, 3))
    @test !INFINITE_OR_GIANT(u_hom)
    @test !INFINITE_OR_GIANT(u_mix)
    @test INFINITE_OR_GIANT(ArrayPartition([1.0, Inf], ones(2)))
    @test INFINITE_OR_GIANT(ArrayPartition(ones(2), ones(2), Float32[1.0f0, Inf32]))
    INFINITE_OR_GIANT(u_hom)
    INFINITE_OR_GIANT(u_mix)
    @test (@allocated INFINITE_OR_GIANT(u_hom)) == 0
    @test (@allocated INFINITE_OR_GIANT(u_mix)) == 0
end

struct LoggedPartition <: AbstractVector{Float64}
    values::Vector{Float64}
    id::Int
    reads::Vector{Tuple{Int, Int}}
end
Base.size(x::LoggedPartition) = size(x.values)
function Base.getindex(x::LoggedPartition, i::Int)
    push!(x.reads, (x.id, i))
    return x.values[i]
end

@testset "INFINITE_OR_GIANT with $N partitions" for N in (16, 17, 33, 100)
    unstable(u) = DiffEqBase.ODE_DEFAULT_UNSTABLE_CHECK(0.01, u, nothing, 0.0)
    allocations(u) = (@allocated(INFINITE_OR_GIANT(u)), @allocated(unstable(u)))
    homogeneous(last) = ArrayPartition(ntuple(i -> [1.0, i == N ? last : 1.0], N)...)
    mixed(last) = ArrayPartition(
        ntuple(i -> isodd(i) ? [1.0, i == N ? last : 1.0] : Float32[1, i == N ? last : 1], N)...
    )
    for make in (homogeneous, mixed), (last, expected) in ((1.0, false), (Inf, true))
        u = make(last)
        @test @inferred(INFINITE_OR_GIANT(u)) === expected
        @test @inferred(unstable(u)) === expected
        allocations(u)
        @test allocations(u) == (0, 0)
    end

    for mix in (false, true), bad in unique((1, 16, min(17, N), N))
        reads = Tuple{Int, Int}[]
        parts = ntuple(N) do i
            x = LoggedPartition([1.0, i == bad ? Inf : 1.0, 1.0], i, reads)
            mix && iseven(i) ? view(x, 1:3) : x
        end
        @test INFINITE_OR_GIANT(ArrayPartition(parts...))
        @test reads == [(i, j) for i in 1:bad for j in 1:(i == bad ? 2 : 3)]
    end
end

@testset "INFINITE_OR_GIANT with 33 partition types" begin
    u = ArrayPartition(ntuple(i -> ones(SVector{i}), 33)...)
    allocations(u) = @allocated INFINITE_OR_GIANT(u)
    @test @inferred(INFINITE_OR_GIANT(u)) === false
    allocations(u)
    @test allocations(u) == 0
end

mutable struct MutableLoggedPartition{K} <: AbstractVector{Float64}
    values::Vector{Float64}
    id::Int
    reads::Vector{Tuple{Int, Int}}
end
Base.size(x::MutableLoggedPartition) = size(x.values)
function Base.getindex(x::MutableLoggedPartition, i::Int)
    push!(x.reads, (x.id, i))
    return x.values[i]
end

@testset "INFINITE_OR_GIANT order with $N partitions of $K mutable types" for N in
        (17, 33, 100), K in (2, 5)
    for bad in (1, 16, 17, N)
        reads = Tuple{Int, Int}[]
        parts = ntuple(N) do i
            MutableLoggedPartition{mod1(i, K)}([1.0, i == bad ? Inf : 1.0, 1.0], i, reads)
        end
        @test INFINITE_OR_GIANT(ArrayPartition(parts...))
        @test reads == [(i, j) for i in 1:bad for j in 1:(i == bad ? 2 : 3)]
    end
end

@testset "INFINITE_OR_GIANT with $N partitions of $K array types" for (N, K) in
    ((17, 5), (100, 5), (500, 2), (1000, 2))
    unstable(u) = DiffEqBase.ODE_DEFAULT_UNSTABLE_CHECK(0.01, u, nothing, 0.0)
    allocations(u) = (@allocated(INFINITE_OR_GIANT(u)), @allocated(unstable(u)))
    makers = (
        x -> [1.0, x], x -> Float32[1, x], x -> Float16[1, x],
        x -> [1.0 x], x -> Float32[1 x],
    )
    for (last, expected) in ((1.0, false), (Inf, true))
        u = ArrayPartition(ntuple(i -> makers[mod1(i, K)](i == N ? last : 1.0), N))
        @test @inferred(INFINITE_OR_GIANT(u)) === expected
        @test @inferred(unstable(u)) === expected
        allocations(u)
        @test allocations(u) == (0, 0)
    end
end

@testset "Instability check body does not grow with the number of arrays" begin
    body(N) = only(
        code_lowered(
            DiffEqBase._partition_any,
            map(typeof, (INFINITE_OR_GIANT, ntuple(i -> isodd(i) ? ones(4) : ones(Float32, 4), N)))
        )
    ).code
    @test length(body(100)) == length(body(1000))
end

@testset "Wide ArrayPartition reductions have bounded method bodies" begin
    xs = ntuple(i -> isodd(i) ? ones(2) : ones(Float32, 2), 100)
    xs_static = ntuple(i -> isodd(i) ? SA[1.0, 1.0] : SA[1.0f0, 1.0f0], 100)
    ncalls(f, args...) = count(
        st -> Meta.isexpr(st, :call), only(code_lowered(f, map(typeof, args))).code
    )
    @test ncalls(DiffEqBase._partition_any, INFINITE_OR_GIANT, xs) < 50
    @test ncalls(DiffEqBase._partition_any, INFINITE_OR_GIANT, xs_static) < 50
    @test ncalls(
        DiffEqBase._partition_mapreduce, DiffEqBase.UNITLESS_ABS2, +, xs, 0.0
    ) < 50
end
