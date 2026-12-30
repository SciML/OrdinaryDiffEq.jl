# Trajectories solved on several threads share `p`, so the reverse passes of their
# `solve_up` rules all add to the same shadow, and so does Enzyme's own code for a loop
# body that reads `p`. The array is long so that the additions of different threads overlap.
using DiffEqBase, OrdinaryDiffEqTsit5, SciMLSensitivity, Test
using DiffEqBase: ArrayInterface
using Enzyme: Enzyme

@test Threads.nthreads() > 1

f!(du, u, p, t) = (du[1] = sum(p) * u[1]; nothing)
trajectory(p) = sum(
    Array(solve(ODEProblem(f!, [1.0], (0.0, 1.0), p), Tsit5(); dt = 0.5, adaptive = false))
)
trajectory_and_read(p) = trajectory(p) + sum(p)
function threaded_loss(p, f::F, n) where {F}
    out = zeros(n)
    Threads.@threads for i in 1:n
        out[i] = f(p)
    end
    return sum(out)
end

p = fill(1.0e-6, 10^6)
mode = Enzyme.set_runtime_activity(Enzyme.Reverse)
n = 64
@testset "$f" for f in (trajectory, trajectory_and_read)
    single = Enzyme.gradient(mode, f, p)[1]
    for _ in 1:5
        g = Enzyme.gradient(mode, threaded_loss, p, Enzyme.Const(f), Enzyme.Const(n))[1]
        @test maximum(abs, g .- n .* single) < 1.0e-8
    end
end

# `BigFloat` has no atomic additions and takes the lock.
const enzyme_ext = Base.get_extension(DiffEqBase, :DiffEqBaseEnzymeExt)
const add! = enzyme_ext._add_to_shadow!
@testset "Concurrent additions, $T" for T in (Float32, Float64, ComplexF32, ComplexF64, BigFloat)
    m = T === BigFloat ? 100 : 10^4
    s = T <: Complex ? T.(1:m, 2:(m + 1)) : T.(1:m)
    d = zeros(T, m, 2)
    Threads.@threads for i in 1:n
        add!(vec(d), [s; s])
        add!(view(d, :, 2), s)
    end
    @test d == [n .* s (2n) .* s]
end

@testset "Additions broadcast" begin
    for (d, s) in (
            (ones(2, 3), 2), (ones(2, 3), [1, 2]), (ones(2, 3), [1 2 3; 4 5 6]),
            (ones(2, 3), [1 2; 3 4; 5 6]'), (view(ones(3, 4), 2:3, [4, 1]), [1 2; 3 4]),
        )
        expected = d .+ s
        add!(d, s)
        @test d == expected
    end
    @test_throws DimensionMismatch add!(ones(2), ones(3))
end

# Detect routing through the wrapper's setindex! without relying on a race.
mutable struct TestWrappedShadow{A <: AbstractVector{Float32}} <: AbstractVector{Float32}
    data::A
    writes::Int
end
Base.size(d::TestWrappedShadow) = size(d.data)
Base.getindex(d::TestWrappedShadow, i::Int) = d.data[i]
function Base.setindex!(d::TestWrappedShadow, x, i::Int)
    d.writes += 1
    return setindex!(d.data, x, i)
end
Base.view(d::TestWrappedShadow, inds::Base.OneTo) = view(d.data, inds)
ArrayInterface.parent_type(::Type{TestWrappedShadow{A}}) where {A} = A

@testset "Dense wrapped shadow storage" begin
    d = TestWrappedShadow(zeros(Float32, 4), 0)
    add!(d, Float32[1, 2, 3, 4])
    @test d.data == Float32[1, 2, 3, 4]
    @test d.writes == 0

    add!(d, TestWrappedShadow(zeros(Float32, 4), 0))
    @test d.data == Float32[1, 2, 3, 4]
    @test d.writes == 0

    dview = TestWrappedShadow(view(d.data, 1:2:4), 0)
    add!(dview, Float32[1, 2])
    @test d.data == Float32[2, 2, 5, 4]
    @test dview.writes == 2
end

@testset "Wrapped atomic writes share the broadcast lock" begin
    d = TestWrappedShadow(zeros(Float32, 4), 0)
    source = ones(Float32, 4)
    task = Task(() -> add!(d, source))
    @lock enzyme_ext.SHADOW_LOCK begin
        yield(task)
        @test !istaskdone(task)
        @test all(iszero, d.data)
    end
    wait(task)
    @test d.data == source
    @test d.writes == 0
end

struct DenseWrappedShadow <: AbstractVector{Float32}
    data::Vector{Float32}
end
Base.size(d::DenseWrappedShadow) = size(d.data)
Base.getindex(d::DenseWrappedShadow, i::Int) = d.data[i]
Base.setindex!(d::DenseWrappedShadow, x, i::Int) = setindex!(d.data, x, i)
Base.view(d::DenseWrappedShadow, inds::Base.OneTo) = view(d.data, inds)
ArrayInterface.parent_type(::Type{DenseWrappedShadow}) = Vector{Float32}

@testset "Mixed sources for a dense wrapped shadow" begin
    len = 2^15
    d = DenseWrappedShadow(zeros(Float32, len))
    sources = (ones(Float32, len), view(ones(Float32, 2len), 1:2:2len))
    Threads.@threads for i in eachindex(sources)
        for _ in 1:32
            add!(d, sources[i])
        end
    end
    @test all(==(64.0f0), d.data)
end
