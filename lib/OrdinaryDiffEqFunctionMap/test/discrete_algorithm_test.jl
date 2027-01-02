using OrdinaryDiffEq, Test
using OrdinaryDiffEqFunctionMap: FunctionMap
using OrdinaryDiffEqLowOrderRK: Euler
using SciMLBase: DiscreteProblem, DiscreteFunction
using ODEProblemLibrary: prob_ode_2Dlinear, prob_ode_linear
using DiffEqDevTools: TestSolution, appxtrue

@testset "Integer TestSolution errors" begin
    approximate = solve(
        DiscreteProblem((u, p, t) -> u + 1, 0, (0, 2)), FunctionMap(); dt = 1,
        dense = false
    )
    reference = solve(
        DiscreteProblem((u, p, t) -> u, 0, (0, 2)), FunctionMap(); dt = 1,
        dense = false
    )
    for result in (
            appxtrue(approximate, TestSolution(reference)),
            appxtrue(approximate, reference; timeseries_errors = true),
        )
        @test result.errors[:final] == 2
        @test result.errors[:l∞] == 2
        @test result.errors[:l2] ≈ sqrt(5 / 3)
    end
end

@testset "Scalar Discrete Problem" begin
    prob = DiscreteProblem(0.5, (0.0, 1.0))
    sol = solve(prob, FunctionMap())
    @test sol.u[1] == sol.u[end]
    @test sol(0.5:0.1:0.7) == [sol.u[1], sol.u[1], sol.u[1]]

    sol = solve(prob_ode_linear, FunctionMap())
    @test sol.u[end] ≈ 0.505
    sol = solve(prob_ode_linear, FunctionMap(scale_by_time = true), dt = 1 / 4)
    sol2 = solve(prob_ode_linear, Euler(), dt = 1 / 4)
    @test sol.u[end] == sol2.u[end]
    @test sol(0.53) != sol2(0.53)
end

@testset "Array Discrete Problem" begin
    prob2 = DiscreteProblem(rand(4, 2), (0.0, 1.0))
    sol = solve(prob2, FunctionMap())
    @test sol[:, 1] == sol[:, end]
    @test sol(0.5) == sol[:, 1]

    @test_nowarn sol = solve(prob_ode_2Dlinear, FunctionMap())
    @test_nowarn sol2 = solve(prob_ode_2Dlinear, Euler(), dt = 1)
    sol = solve(prob_ode_2Dlinear, FunctionMap(scale_by_time = true), dt = 1 / 4)
    sol2 = solve(prob_ode_2Dlinear, Euler(), dt = 1 / 4)
    @test sol[:, end] == sol2[:, end]
    @test sol(0.35) != sol2(0.53)
end

@testset "Discrete Problem (Henon Map)" begin
    function henon_map!(u_next, u, _p, t)
        u_next[1] = 1 + u[2] - 1.4 * u[1]^2
        u_next[2] = 0.3 * u[1]
    end

    prob = DiscreteProblem(henon_map!, [0.5, 0.5], (0, 100)) # Integer time
    sol = solve(prob, FunctionMap())
    @test eltype(sol.t) <: Integer
end

@testset "DiscreteProblem in-place time definition" begin
    function f(un, p, t_np1)
        un + t_np1
    end

    prob2 = DiscreteProblem(f, 0, (0, 5))
    sol2 = solve(prob2, FunctionMap())

    @test sol2.u == [0, 1, 3, 6, 10, 15]

    function f!(u_np1, un, p, t_np1)
        u_np1[1] = un[1] + 1
        u_np1[2] = un[2] + t_np1
    end

    prob3 = DiscreteProblem(f!, [0, 0], (0, 5))
    sol3 = solve(prob3, FunctionMap())

    @test sol3.u == [[0, 0], [1, 1], [2, 3], [3, 6], [4, 10], [5, 15]]
end

@testset "FunctionMap keyword validation" begin
    current_limiter!(u, integrator, p, t) = nothing
    legacy_limiter!(u, integrator, p, t) = nothing

    @test FunctionMap(step_limiter = current_limiter!).step_limiter! === current_limiter!
    @test FunctionMap(; step_limiter! = legacy_limiter!).step_limiter! === legacy_limiter!
    @test_throws ArgumentError("Unsupported keyword argument(s): (:unsupported,)") FunctionMap(
        unsupported = true
    )
    @test_throws ArgumentError(
        "Unsupported keyword argument(s): (:unsupported, :also_unsupported)"
    ) FunctionMap(unsupported = true, also_unsupported = true)
end
