using DiffEqBase, Test

struct GenericEventArray{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(array::GenericEventArray) = size(array.data)
Base.getindex(array::GenericEventArray, index::Int) = array.data[index]
Base.setindex!(array::GenericEventArray, value, index::Int) = array.data[index] = value

@testset "generic vector callback event storage" begin
    @test DiffEqBase.is_event_occurrence(-1.0, 1.0)
    @test DiffEqBase.is_event_occurrence(1.0, -1.0)
    @test DiffEqBase.is_event_occurrence(1.0, 0.0)
    @test !DiffEqBase.is_event_occurrence(0.0, 1.0)
    @test !DiffEqBase.is_event_occurrence(1.0, 1.0)
    @test !DiffEqBase.is_event_occurrence(-1.0, -1.0)

    next_generic = GenericEventArray([1.0, -1.0, 1.0, -1.0])
    prev_generic = GenericEventArray([-1.0, 1.0, 0.0, -1.0])
    @test DiffEqBase.findall_events!(next_generic, prev_generic)
    @test next_generic == [1.0, 1.0, 0.0, 0.0]

    next_array = [1.0, -1.0, 1.0, -1.0]
    prev_array = [-1.0, 1.0, 0.0, -1.0]
    @test DiffEqBase.findall_events!(next_array, prev_array)
    @test next_array == [1.0, 1.0, 0.0, 0.0]

    next_parent = [1.0, -1.0, 1.0, -1.0, 5.0]
    prev_parent = [-1.0, 1.0, 0.0, -1.0, 1.0]
    @test DiffEqBase.findall_events!(view(next_parent, 1:4), view(prev_parent, 1:4))
    @test next_parent == [1.0, 1.0, 0.0, 0.0, 5.0]
end


condition = function (u, t, integrator) # Event when event_f(u,t,k) == 0
    return t - 2.95
end

affect! = function (integrator)
    integrator.u = integrator.u + 2
    return
end

rootfind = true
save_positions = (true, true)
callback = ContinuousCallback(condition, affect!; save_positions)

cbs = CallbackSet(nothing)
@test typeof(cbs.discrete_callbacks) <: Tuple
@test typeof(cbs.continuous_callbacks) <: Tuple
cbs = CallbackSet(callback, nothing)
@test typeof(cbs.discrete_callbacks) <: Tuple
@test typeof(cbs.continuous_callbacks) <: Tuple
cbs = CallbackSet(callback, CallbackSet())
@test typeof(cbs.discrete_callbacks) <: Tuple
@test typeof(cbs.continuous_callbacks) <: Tuple

condition = function (integrator)
    return true
end
affect! = function (integrator) end
save_positions = (true, false)
saving_callback = DiscreteCallback(condition, affect!; save_positions)

cbs1 = CallbackSet(callback, saving_callback)

@test length(cbs1.discrete_callbacks) == 1
@test length(cbs1.continuous_callbacks) == 1

cbs2 = CallbackSet(callback)
@test length(cbs2.continuous_callbacks) == 1
@test length(cbs2.discrete_callbacks) == 0

cbs3 = CallbackSet(saving_callback)
@test length(cbs3.discrete_callbacks) == 1
@test length(cbs3.continuous_callbacks) == 0

cbs4 = CallbackSet()
@test length(cbs4.discrete_callbacks) == 0
@test length(cbs4.continuous_callbacks) == 0

cbs5 = CallbackSet(cbs1, cbs2)

@test length(cbs5.discrete_callbacks) == 1
@test length(cbs5.continuous_callbacks) == 2

# For the purposes of this test, create a empty integrator type and
# override find_callback_time, since we don't actually care about testing
# the find callback time aspect, just the inference failure
mutable struct EmptyIntegrator
    u::Vector{Float64}
    tdir::Int
    last_event_error::Float64
    callback_cache::DiffEqBase.CallbackCache{Vector{Float64}, Vector{Float64}}
    event_last_time::Int
end
function DiffEqBase.find_callback_time(
        integrator::EmptyIntegrator,
        callback::ContinuousCallback, counter
    )
    return 1.0 + counter, 0.9 + counter, true, counter, 0.0
end
function DiffEqBase.find_callback_time(
        integrator::EmptyIntegrator,
        callback::VectorContinuousCallback, counter
    )
    return 1.0 + counter, 0.9 + counter, true, counter, 0.0
end
find_first_integrator = EmptyIntegrator(
    [1.0, 2.0], 1, 0.0,
    DiffEqBase.CallbackCache(2, Float64, Float64),
    0,
)
vector_affect! = function (integrator, events)
    for (idx, dir) in enumerate(events)
        iszero(dir) && continue
        integrator.u = integrator.u .+ idx
    end
    return
end

cond_1(u, t, integrator) = t - 1.0
cond_2(u, t, integrator) = t - 1.1
cond_3(u, t, integrator) = t - 1.2
cond_4(u, t, integrator) = t - 1.3
cond_5(u, t, integrator) = t - 1.4
cond_6(u, t, integrator) = t - 1.5
cond_7(u, t, integrator) = t - 1.6
cond_8(u, t, integrator) = t - 1.7
cond_9(u, t, integrator) = t - 1.8
cond_10(u, t, integrator) = t - 1.9
# Setup a lot of callbacks so the recursive inference failure happens
callbacks = (
    ContinuousCallback(cond_1, affect!),
    ContinuousCallback(cond_2, affect!),
    ContinuousCallback(cond_3, affect!),
    ContinuousCallback(cond_4, affect!),
    ContinuousCallback(cond_5, affect!),
    ContinuousCallback(cond_6, affect!),
    ContinuousCallback(cond_7, affect!),
    ContinuousCallback(cond_8, affect!),
    ContinuousCallback(cond_9, affect!),
    ContinuousCallback(cond_10, affect!),
    VectorContinuousCallback(cond_1, vector_affect!, 2),
    VectorContinuousCallback(cond_2, vector_affect!, 2),
    VectorContinuousCallback(cond_3, vector_affect!, 2),
    VectorContinuousCallback(cond_4, vector_affect!, 2),
    VectorContinuousCallback(cond_5, vector_affect!, 2),
    VectorContinuousCallback(cond_6, vector_affect!, 2),
);
function test_find_first_callback(callbacks, int)
    return @timed(DiffEqBase.find_first_continuous_callback(int, callbacks...))
end
test_find_first_callback(callbacks, find_first_integrator);
@test test_find_first_callback(callbacks, find_first_integrator).bytes == 0

# https://github.com/SciML/DiffEqBase.jl/issues/1233
@testset "Inexact rootfinding" begin
    # function with irrational root (sqrt(2))
    irrational_f(x, p = 0.0) = x^2 - 2

    # Forward integration
    is_forward = true
    tspan = (1.0, 2.0)
    before = DiffEqBase.find_root(irrational_f, tspan, SciMLBase.LeftRootFind)
    after = DiffEqBase.find_root(irrational_f, tspan, SciMLBase.RightRootFind)
    @test irrational_f(before) < 0.0
    @test irrational_f(after) > 0.0
    @test nextfloat(before) == after

    # Backward integration
    is_forward = false
    tspan = (2.0, 1.0)
    before = DiffEqBase.find_root(irrational_f, tspan, SciMLBase.LeftRootFind)
    after = DiffEqBase.find_root(irrational_f, tspan, SciMLBase.RightRootFind)
    @test irrational_f(before) > 0.0
    @test irrational_f(after) < 0.0
    @test nextfloat(after) == before
end

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/4388
@testset "Dual rootfinding partials" begin
    using ForwardDiff: Dual, value, partials
    q = Dual{:t}(0.4, 1.0, -2.0)
    tspan = (Dual{:t}(0.0, 0.0, 0.0), Dual{:t}(2.0, 0.0, 0.0))
    cases = (
        (t -> sin(t) - q, asin(0.4), 1 / sqrt(1 - 0.4^2)),
        (t -> t^3 - q, cbrt(0.4), 1 / (3 * cbrt(0.4)^2)),
        (t -> exp(t) - q - 1, log(1.4), 1 / 1.4),
    )
    for (g, root, droot) in cases, rootfind in (SciMLBase.LeftRootFind, SciMLBase.RightRootFind)
        zero_func(t, p = nothing) = g(t)
        r = DiffEqBase.find_root(zero_func, tspan, rootfind)
        @test value(r) == DiffEqBase.find_root((t, p = nothing) -> value(g(t)), value.(tspan), rootfind)
        @test value(r) ≈ root atol = 4 * eps(root)
        @test partials(r)[1] ≈ droot rtol = 16 * eps()
        @test partials(r)[2] ≈ -2 * droot rtol = 16 * eps()
    end
end

@testset "Dual rootfinding without partials" begin
    using ForwardDiff: Dual, value, partials
    D = Dual{:empty, Float64, 0}
    zero_func(t, p = nothing) = sin(t) - D(0.4)
    for tspan in ((D(0.0), D(2.0)), (D(2.0), D(0.0))),
            rootfind in (SciMLBase.LeftRootFind, SciMLBase.RightRootFind)
        r = DiffEqBase.find_root(zero_func, tspan, rootfind)
        @test r isa D
        @test value(r) == DiffEqBase.find_root((t, p = nothing) -> sin(t) - 0.4, value.(tspan), rootfind)
        @test value(r) ≈ asin(0.4) atol = 4 * eps(asin(0.4))
        @test isempty(partials(r))
    end
end

@testset "Dual rootfinding residuals" begin
    using ForwardDiff: Dual, partials, value

    @testset "Scaled Float32 partials" begin
        D = Dual{:scaled, Float32, 2}
        tspan = (D(0.0f0), D(1.0f0))
        for scale in (1.0f0, 1.0f8), ratio in (0.0f0, 2.0f0),
                rootfind in (SciMLBase.LeftRootFind, SciMLBase.RightRootFind)
            q = Dual{:scaled}(0.0f0, scale, ratio * scale)
            f(t, p = nothing) = atan(1.0f4 * (t - 0.73f0)) / 1.0f4 - q
            r = DiffEqBase.find_root(f, tspan, rootfind)
            @test value(r) ≈ 0.73f0 rtol = 4eps(Float32)
            @test partials(r)[1] ≈ scale rtol = 16eps(Float32)
            @test partials(r)[2] ≈ ratio * scale rtol = 16eps(Float32)
        end
    end

    @testset "Two-argument residual" begin
        q = Dual{:arity}(0.73, 1.0)
        f(t, ::SciMLBase.NullParameters) = t - q
        tspan = (zero(q), one(q))
        for rootfind in (SciMLBase.LeftRootFind, SciMLBase.RightRootFind)
            r = DiffEqBase.find_root(f, tspan, rootfind)
            @test value(r) ≈ 0.73 rtol = 4eps(Float64)
            @test partials(r)[1] ≈ 1.0 rtol = 16eps(Float64)
        end
    end

    @testset "Float64 residual with Float32 roots" begin
        q = Dual{:mixed}(0.0f0, 1.0f0)
        f(t, p = nothing) = t - 0.7 - q
        for tspan in ((zero(q), one(q)), (one(q), zero(q)))
            left = DiffEqBase.find_root(f, tspan, SciMLBase.LeftRootFind)
            right = DiffEqBase.find_root(f, tspan, SciMLBase.RightRootFind)
            @test left isa typeof(q) && right isa typeof(q)
            lower, upper = first(tspan) < last(tspan) ? (left, right) : (right, left)
            @test value(lower) < 0.7 < value(upper)
            @test nextfloat(value(lower)) == value(upper)
            @test partials(lower)[1] == partials(upper)[1] == 1.0f0
        end
    end
end

mutable struct ErasedReturnIntegrator{S}
    t::Float64
    tdir::Int
    last_event_error::Float64
    callback_cache::DiffEqBase.CallbackCache{Vector{Float64}, Vector{Float64}}
    crossing::S
end
for CB in (ContinuousCallback, VectorContinuousCallback)
    @eval function DiffEqBase.find_callback_time(
            integrator::ErasedReturnIntegrator, callback::$CB, counter
        )
        return 1.0 + counter, integrator.crossing, true, Float64(counter), 0.0
    end
end

@testset "Continuous callback return contract" begin
    for crossing in (-1.0, view([-1.0, 1.0], :))
        integ = ErasedReturnIntegrator(
            0.0, 1, 0.0, DiffEqBase.CallbackCache(2, Float64, Float64), crossing
        )
        cbs = crossing isa Number ? callbacks[1:2] : callbacks[(end - 1):end]
        expected = DiffEqBase.find_first_continuous_callback(integ, cbs...)
        actual = DiffEqBase.find_first_continuous_callback(integ, collect(cbs))
        @test typeof(actual) === typeof(expected)
        @test actual == expected
        concrete = DiffEqBase.find_first_continuous_callback(integ, collect(cbs), Val(true))
        @test concrete isa Tuple{Float64, Int8, Bool, Int, Int, Int}
        @test concrete[2] === (crossing isa Number ? Int8(-1) : Int8(0))
        @test concrete[3:end] == expected[3:end]
        @test concrete[1] == expected[1]
    end
end

struct Int32LengthCallbacks{T} <: AbstractVector{T}
    callbacks::Vector{T}
end
Base.size(v::Int32LengthCallbacks) = size(v.callbacks)
Base.getindex(v::Int32LengthCallbacks, i::Int) = v.callbacks[i]
Base.length(v::Int32LengthCallbacks) = Int32(length(v.callbacks))

@testset "Non-Int callback collection length" begin
    integ = ErasedReturnIntegrator(
        0.0, 1, 0.0, DiffEqBase.CallbackCache(2, Float64, Float64), -1.0
    )
    cbs = Int32LengthCallbacks(collect(callbacks[1:2]))
    for args in ((), (Val(false),))
        native = DiffEqBase.find_first_continuous_callback(integ, cbs, args...)
        @test native isa Tuple{Float64, Float64, Bool, Float64, Int, Int32}
        @test native == (2.0, -1.0, true, 1.0, 1, 2)
    end
    concrete = DiffEqBase.find_first_continuous_callback(integ, cbs, Val(true))
    @test concrete isa Tuple{Float64, Int8, Bool, Int, Int, Int}
    @test concrete == (2.0, -1, true, 1, 1, 2)
end
