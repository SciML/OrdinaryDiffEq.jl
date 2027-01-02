using OrdinaryDiffEqCore, OrdinaryDiffEqTsit5, JLArrays, SparseArrays, StaticArrays, Test
using RecursiveArrayTools: ArrayPartition
using ComponentArrays: ComponentArray
using SparseArrays: sparsevec

f(u, p, t) = @. -u / 2
build_vcc(affect!) = VectorContinuousCallback(
    (out, u, t, integrator) -> (out .= u .- 0.5),
    affect!, 2
)

@testset "Out-of-place VectorContinuousCallback with JLArray u" begin
    JLArrays.allowscalar(false)
    u0 = JLArray([1.0, 2.0])
    sol = solve(
        ODEProblem(f, u0, (0.0, 1.0)), Tsit5();
        callback = build_vcc((integrator, idx) -> nothing),
        callback_residual_prototype = u0
    )
    @test sol.retcode == ReturnCode.Success
    @test sol.u[end] isa JLArray
end

@testset "Out-of-place scalar-write condition keeps dense host scratch by default" begin
    JLArrays.allowscalar(false)
    recorded = Int8[]
    affect! = (integrator, idx) -> begin
        empty!(recorded)
        append!(recorded, idx)
        terminate!(integrator)
    end
    cb = VectorContinuousCallback(
        (out, u, t, integrator) -> (out[1] = t - 0.3), affect!, 1
    )
    sol = solve(ODEProblem(f, JLArray([1.0, 2.0]), (0.0, 5.0)), Tsit5(); callback = cb)
    @test sol.retcode == ReturnCode.Terminated
    @test sol.t[end] ≈ 0.3 rtol = 1.0e-6
    @test recorded == Int8[1]
end

@testset "Out-of-place device broadcast condition with a residual prototype" begin
    JLArrays.allowscalar(false)
    recorded = Int8[]
    affect! = (integrator, idx) -> begin
        empty!(recorded)
        append!(recorded, idx)
        terminate!(integrator)
    end
    cb = VectorContinuousCallback(
        (out, u, t, integrator) -> (out .= u .- 0.75), affect!, 1
    )
    u0 = JLArray([1.0])
    sol = solve(
        ODEProblem(f, u0, (0.0, 5.0)), Tsit5();
        callback = cb, callback_residual_prototype = u0
    )
    @test sol.retcode == ReturnCode.Terminated
    @test sol.t[end] ≈ 2 * log(4 / 3) rtol = 1.0e-4
    @test recorded == Int8[-1]
end

@testset "Vector u gives the analytic event time" begin
    # u0 = [1.0, 2.0] decays as exp(-t/2); component 1 crosses 0.5 at t = 2log(2).
    u0 = [1.0, 2.0]
    sol = solve(ODEProblem(f, u0, (0.0, 5.0)), Tsit5(); callback = build_vcc((integrator, idx) -> terminate!(integrator)))
    @test sol.retcode == ReturnCode.Terminated
    @test sol.t[end] ≈ 2 * log(2) rtol = 1.0e-4
end

@testset "Out-of-place VectorContinuousCallback with a JLArray ArrayPartition" begin
    JLArrays.allowscalar(false)
    for len in (2, 3)
        recorded = Int8[]
        affect! = (integrator, idx) -> begin
            empty!(recorded)
            append!(recorded, idx)
            terminate!(integrator)
        end
        cb = VectorContinuousCallback(
            (out, u, t, integrator) -> (out .= t - 0.3), affect!, len
        )
        u0 = ArrayPartition(JLArray([1.0]), JLArray([2.0]))
        cache = OrdinaryDiffEqCore._build_callback_cache(
            u0, len, Val(false), Float64, u0
        )
        @test cache.tmp_condition isa JLArray
        @test Base.promote_op(
            OrdinaryDiffEqCore._build_callback_cache, typeof(u0), Int,
            Val{false}, Type{Float64}, typeof(u0)
        ) == typeof(cache)
        sol = solve(
            ODEProblem(f, u0, (0.0, 5.0)), Tsit5();
            callback = cb, callback_residual_prototype = u0
        )
        @test sol.retcode == ReturnCode.Terminated
        @test sol.t[end] ≈ 0.3 rtol = 1.0e-6
        @test recorded == ones(Int8, len)
    end
end

@testset "Out-of-place VectorContinuousCallback with a strided SubArray of JLArray" begin
    JLArrays.allowscalar(false)
    u0 = view(JLArray(collect(1.0:4.0)), 1:2:3)
    sol = solve(
        ODEProblem(f, u0, (0.0, 1.0)), Tsit5();
        callback = build_vcc((integrator, idx) -> nothing),
        callback_residual_prototype = u0
    )
    @test sol.retcode == ReturnCode.Success
end

@testset "Out-of-place VectorContinuousCallback with ComponentArray u" begin
    u0 = ComponentArray(a = 1.0, b = 2.0)
    sol = solve(ODEProblem(f, u0, (0.0, 1.0)), Tsit5(); callback = build_vcc((integrator, idx) -> nothing))
    @test sol.retcode == ReturnCode.Success
end

@testset "Out-of-place VectorContinuousCallback with SparseVector u uses a dense cache" begin
    u0 = sparsevec([1, 2], [1.0, 2.0], 2)
    cache = OrdinaryDiffEqCore._build_callback_cache(u0, 2, Val(false), Float64)
    @test cache.tmp_condition isa Vector{Float64}
    @test cache.next_condition isa Vector{Float64}
    @test cache.next_sign isa Vector{Float64}
    @test cache.prev_sign isa Vector{Float64}

    recorded = Int8[]
    affect! = (integrator, idx) -> begin
        empty!(recorded)
        append!(recorded, idx)
        terminate!(integrator)
    end
    cb = VectorContinuousCallback(
        (out, u, t, integrator) -> (out .= u .- 0.75), affect!, 2
    )
    sol = solve(ODEProblem(f, u0, (0.0, 5.0)), Tsit5(); callback = cb)
    @test sol.retcode == ReturnCode.Terminated
    @test sol.t[end] ≈ 2 * log(4 / 3) rtol = 1.0e-4
    @test recorded == Int8[-1, 0]

    cache = OrdinaryDiffEqCore._build_callback_cache(u0, 2, Val(false), Float64, u0)
    @test cache.tmp_condition isa Vector{Float64}
    @test cache.next_condition isa Vector{Float64}
    @test cache.next_sign isa Vector{Float64}
    @test cache.prev_sign isa Vector{Float64}
    empty!(recorded)
    sol = solve(
        ODEProblem(f, u0, (0.0, 5.0)), Tsit5();
        callback = cb, callback_residual_prototype = u0
    )
    @test sol.retcode == ReturnCode.Terminated
    @test sol.t[end] ≈ 2 * log(4 / 3) rtol = 1.0e-4
    @test recorded == Int8[-1, 0]
end

@testset "Out-of-place VectorContinuousCallback with SVector u is unaffected" begin
    # SVector is immutable under both `Base.ismutable` and `ArrayInterface.ismutable`,
    # so `_build_callback_cache` keeps using the CPU-`zeros` constructor unchanged.
    u0 = SVector(1.0, 2.0)
    sol = solve(ODEProblem(f, u0, (0.0, 1.0)), Tsit5(); callback = build_vcc((integrator, idx) -> nothing))
    @test sol.retcode == ReturnCode.Success
    @test sol.u[end] ≈ u0 .* exp(-1.0 / 2) rtol = 1.0e-6
end

@testset "VectorContinuousCallback with a sparse-first ArrayPartition" begin
    len = 33_000
    sparse_part = sparsevec(Int16[1], [1.0], 1)
    u0 = ArrayPartition(sparse_part, ones(len - 1))
    # Match Tsit5's stage buffer index type on Julia versions that widen it in zero.
    inplace_sparse_part = zero(sparse_part)
    inplace_sparse_part[1] = 1.0
    inplace_u0 = ArrayPartition(inplace_sparse_part, ones(len - 1))
    crossing = 0.05
    function condition!(out, u, t, integrator)
        out .= t + 0.5
        out[end] = t - crossing
        return nothing
    end
    expected_mask = zeros(Int8, len)
    expected_mask[end] = 1

    inplace = ODEProblem((du, u, p, t) -> fill!(du, 0), inplace_u0, (0.0, 0.1))
    outofplace = ODEProblem((u, p, t) -> zero(u), u0, (0.0, 0.1))
    @testset "$mode" for (mode, prob, kwargs) in (
            ("In-place default", inplace, (;)),
            ("Out-of-place prototype", outofplace, (; callback_residual_prototype = u0)),
        )
        recorded = Int8[]
        function affect!(integrator, mask)
            append!(recorded, mask)
            cache = integrator.callback_cache
            if isempty(kwargs)
                @test cache.tmp_condition isa typeof(inplace_u0)
            else
                @test cache.tmp_condition isa Vector{Float64}
                @test cache.next_condition isa Vector{Float64}
                @test cache.next_sign isa Vector{Float64}
                @test cache.prev_sign isa Vector{Float64}
            end
            return terminate!(integrator)
        end
        cb = VectorContinuousCallback(condition!, affect!, len)
        sol = solve(prob, Tsit5(); callback = cb, dt = 0.1, adaptive = false, kwargs...)
        @test sol.retcode == ReturnCode.Terminated
        @test sol.t[end] ≈ crossing
        @test recorded == expected_mask
    end
end
