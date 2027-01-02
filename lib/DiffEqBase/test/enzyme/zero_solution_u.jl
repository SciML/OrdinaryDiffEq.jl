using DiffEqBase, OrdinaryDiffEqTsit5, SciMLSensitivity, Test
using Enzyme: Enzyme, Duplicated, Forward, Reverse, set_runtime_activity

const _zero_solution_u! = Base.get_extension(
    DiffEqBase, :DiffEqBaseEnzymeExt
)._zero_solution_u!

struct _TestImmutableVec2 <: AbstractVector{Float64}
    a::Float64
    b::Float64
end
Base.size(::_TestImmutableVec2) = (2,)
Base.getindex(v::_TestImmutableVec2, i::Int) = i == 1 ? v.a : v.b

mutable struct _TestMutableVec2 <: AbstractVector{Float64}
    a::Float64
    b::Float64
end
Base.size(::_TestMutableVec2) = (2,)
Base.getindex(v::_TestMutableVec2, i::Int) = i == 1 ? v.a : v.b

_allocs_of(f, x) = (f(x); @allocated f(x))

@testset "_zero_solution_u! correctness and allocations" begin
    v_scalar = [1.0, 2.0, 3.0]
    _zero_solution_u!(v_scalar)
    @test all(iszero, v_scalar)
    @test _allocs_of(_zero_solution_u!, [1.0, 2.0]) == 0

    v_vec = [Float32[1, 2], Float32[3, 4]]
    _zero_solution_u!(v_vec)
    @test v_vec == [Float32[0, 0], Float32[0, 0]]
    @test _allocs_of(_zero_solution_u!, [Float32[1, 2], Float32[3, 4]]) == 0

    v_mat = [ones(2, 2), fill(2.0, 2, 2)]
    _zero_solution_u!(v_mat)
    @test all(x -> all(iszero, x), v_mat)
    @test _allocs_of(_zero_solution_u!, [ones(2, 2), ones(2, 2)]) == 0

    v_nested = [[Float32[1, 2]], [Float32[3, 4]]]
    _zero_solution_u!(v_nested)
    @test v_nested == [[Float32[0, 0]], [Float32[0, 0]]]
    @test _allocs_of(_zero_solution_u!, [[Float32[1, 2]], [Float32[3, 4]]]) == 0

    # Aliased inner arrays are idempotently zeroed.
    shared = Float32[5, 6]
    v_aliased = [shared, shared]
    _zero_solution_u!(v_aliased)
    @test shared == Float32[0, 0] && v_aliased[1] === v_aliased[2]

    # Unassigned slots do not throw UndefRefError.
    v_undef = Vector{Vector{Float64}}(undef, 3)
    v_undef[1] = [1.0, 2.0]
    v_undef[3] = [3.0, 4.0]
    _zero_solution_u!(v_undef)
    @test v_undef[1] == [0.0, 0.0]
    @test !isassigned(v_undef, 2)
    @test v_undef[3] == [0.0, 0.0]

    # Mutable AbstractArray elements (like MVector) are zeroed per-element.
    v_mut = [_TestMutableVec2(1.0, 2.0), _TestMutableVec2(3.0, 4.0)]
    _zero_solution_u!(v_mut)
    @test all(v -> v.a == 0.0 && v.b == 0.0, v_mut)
    if pkgversion(Enzyme) >= v"0.13.235"
        @test _allocs_of(_zero_solution_u!, [_TestMutableVec2(1.0, 2.0)]) == 0
    end

    # Immutable AbstractArray elements (like SVector) fall back to Enzyme.make_zero!(u)
    # and replace slots in place rather than throwing on make_zero!(v).
    v_immut = [_TestImmutableVec2(1.0, 2.0), _TestImmutableVec2(3.0, 4.0)]
    _zero_solution_u!(v_immut)
    @test v_immut == [_TestImmutableVec2(0.0, 0.0), _TestImmutableVec2(0.0, 0.0)]
    if pkgversion(Enzyme) >= v"0.13.235"
        @test _allocs_of(_zero_solution_u!, [_TestImmutableVec2(1.0, 2.0)]) == 0
    end

    # Non-concrete element types fall back to Enzyme.make_zero!(u).
    v_abs = AbstractVector{Float64}[_TestImmutableVec2(1.0, 2.0), [3.0, 4.0]]
    _zero_solution_u!(v_abs)
    @test v_abs[1] == _TestImmutableVec2(0.0, 0.0)
    @test v_abs[2] == [0.0, 0.0]
end

@testset "_zero_solution_u! forward-mode AD" begin
    for (name, mk) in (
            ("Vector{Float64}", () -> [1.0, 2.0]),
            ("Vector{Vector{Float32}}", () -> [Float32[1, 2], Float32[3, 4]]),
            ("Vector{Matrix{Float64}}", () -> [ones(2, 2), fill(2.0, 2, 2)]),
            ("Vector{Vector{Vector{Float32}}}", () -> [[Float32[1, 2]], [Float32[3, 4]]]),
        )
        @testset "$name" begin
            u, du = mk(), mk()
            Enzyme.autodiff(Forward, _zero_solution_u!, Duplicated(u, du))
            @test all(x -> all(iszero, x), u)
            @test all(x -> all(iszero, x), du)

            u2, du2 = mk(), mk()
            Enzyme.autodiff(set_runtime_activity(Forward), _zero_solution_u!, Duplicated(u2, du2))
            @test all(x -> all(iszero, x), u2)
            @test all(x -> all(iszero, x), du2)

            # Runtime-inactive aliased shadow (du === u).
            u3 = mk()
            Enzyme.autodiff(set_runtime_activity(Forward), _zero_solution_u!, Duplicated(u3, u3))
            @test all(x -> all(iszero, x), u3)
        end
    end
end

@testset "ODE solve_up reverse rule with vector and matrix states" begin
    function loss_vec(p)
        prob = ODEProblem((du, u, p, t) -> (du .= p .* u; nothing), [1.0, 2.0], (0.0, 1.0), p)
        sol = solve(prob, Tsit5(); dt = 0.25, adaptive = false)
        return sum(abs2, Array(sol))
    end
    p_vec = [0.3, -0.4]
    g_vec = Enzyme.gradient(Reverse, loss_vec, copy(p_vec))[1]
    ts = 0.0:0.25:1.0
    # u_i(t) = u0_i * exp(p_i * t) => d/dp_i sum_t u_i(t)^2 = sum_t 2 t u0_i^2 exp(2 p_i t)
    expected_vec = [sum(2 * t * u0^2 * exp(2 * pi * t) for t in ts) for (u0, pi) in zip((1.0, 2.0), p_vec)]
    @test g_vec ≈ expected_vec rtol = 1.0e-5

    function loss_mat(p)
        prob = ODEProblem((du, u, p, t) -> (du .= p .* u; nothing), [1.0 2.0; 3.0 4.0], (0.0, 1.0), p)
        sol = solve(prob, Tsit5(); dt = 0.25, adaptive = false)
        return sum(abs2, Array(sol))
    end
    p_mat = [0.2 -0.3; 0.1 -0.2]
    g_mat = Enzyme.gradient(Reverse, loss_mat, copy(p_mat))[1]
    expected_mat = [sum(2 * t * u0^2 * exp(2 * pi * t) for t in ts) for (u0, pi) in zip([1.0 2.0; 3.0 4.0], p_mat)]
    @test g_mat ≈ expected_mat rtol = 1.0e-5
end
