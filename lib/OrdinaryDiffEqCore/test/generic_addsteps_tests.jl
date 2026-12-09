using OrdinaryDiffEqCore, Test

struct DummyConstCache <: OrdinaryDiffEqCore.OrdinaryDiffEqConstantCache end
struct DummyMutCache <: OrdinaryDiffEqCore.OrdinaryDiffEqMutableCache end

@testset "Generic _ode_addsteps! respects force_calc_end" begin
    @testset "Out-of-place (constant cache)" begin
        calls = Ref(0)
        f(u, p, t) = (calls[] += 1; 2.0 * u + t)
        k = Float64[]

        # Initial fill populates both k[1] and k[2]
        OrdinaryDiffEqCore._ode_addsteps!(k, 0.0, 1.0, 2.0, 0.5, f, nothing, DummyConstCache())
        @test length(k) == 2
        @test k[1] == 2.0
        @test k[2] == 4.5
        @test calls[] == 2

        # Without force_calc_end or always_calc_begin, existing k is untouched
        calls[] = 0
        OrdinaryDiffEqCore._ode_addsteps!(k, 0.0, 1.0, 3.0, 0.5, f, nothing, DummyConstCache(), false, true, false)
        @test k[1] == 2.0
        @test k[2] == 4.5
        @test calls[] == 0

        # force_calc_end refreshes k[2] only, without recomputing k[1]
        calls[] = 0
        OrdinaryDiffEqCore._ode_addsteps!(k, 0.0, 1.0, 3.0, 0.5, f, nothing, DummyConstCache(), false, true, true)
        @test k[1] == 2.0
        @test k[2] == 6.5
        @test calls[] == 1

        # always_calc_begin refreshes both k[1] and k[2]
        calls[] = 0
        OrdinaryDiffEqCore._ode_addsteps!(k, 0.0, 4.0, 5.0, 0.5, f, nothing, DummyConstCache(), true, true, true)
        @test k[1] == 8.0
        @test k[2] == 10.5
        @test calls[] == 2
    end

    @testset "In-place (mutable cache)" begin
        calls = Ref(0)
        function f!(du, u, p, t)
            calls[] += 1
            du .= 2.0 .* u .+ t
            return nothing
        end
        k = Vector{Float64}[]
        uprev = [1.0, -1.0]
        u = [2.0, 0.5]

        # Initial fill populates both k[1] and k[2]
        OrdinaryDiffEqCore._ode_addsteps!(k, 0.0, uprev, u, 0.5, f!, nothing, DummyMutCache())
        @test length(k) == 2
        @test k[1] == [2.0, -2.0]
        @test k[2] == [4.5, 1.5]
        @test calls[] == 2

        # Without force_calc_end or always_calc_begin, existing k is untouched
        calls[] = 0
        u2 = [3.0, 1.5]
        OrdinaryDiffEqCore._ode_addsteps!(k, 0.0, uprev, u2, 0.5, f!, nothing, DummyMutCache(), false, true, false)
        @test k[1] == [2.0, -2.0]
        @test k[2] == [4.5, 1.5]
        @test calls[] == 0

        # force_calc_end refreshes k[2] only, without recomputing k[1]
        calls[] = 0
        OrdinaryDiffEqCore._ode_addsteps!(k, 0.0, uprev, u2, 0.5, f!, nothing, DummyMutCache(), false, true, true)
        @test k[1] == [2.0, -2.0]
        @test k[2] == [6.5, 3.5]
        @test calls[] == 1

        # always_calc_begin refreshes both k[1] and k[2]
        calls[] = 0
        uprev2 = [4.0, -2.0]
        u3 = [5.0, 2.5]
        OrdinaryDiffEqCore._ode_addsteps!(k, 0.0, uprev2, u3, 0.5, f!, nothing, DummyMutCache(), true, true, true)
        @test k[1] == [8.0, -4.0]
        @test k[2] == [10.5, 5.5]
        @test calls[] == 2
    end
end
