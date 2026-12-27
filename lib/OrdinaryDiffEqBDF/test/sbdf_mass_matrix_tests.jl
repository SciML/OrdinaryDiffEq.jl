using OrdinaryDiffEqBDF, LinearAlgebra, Test
using RecursiveArrayTools: ArrayPartition
using SciMLBase: SplitFunction, SplitODEProblem, successful_retcode

# `M u' = M (-4u) + M (-u)` is `u' = -5u`, so the endpoint is `exp(-5) u0`.
@testset "SBDF split solve keeps a diagonal mass matrix" begin
    M = Diagonal([2.0, 3.0])
    u0 = [1.0, 2.0]
    exact = exp(-5) .* u0
    f1!(du, u, p, t) = (du .= M * (-4 .* u); nothing)
    f2!(du, u, p, t) = (du .= M * (-1 .* u); nothing)
    f1(u, p, t) = M * (-4 .* u)
    f2(u, p, t) = M * (-1 .* u)

    @testset "inplace=$inplace, matrix on f1=$on_f1" for inplace in (true, false),
            on_f1 in (false, true)
        f1f = inplace ? f1! : f1
        f2f = inplace ? f2! : f2
        f1wrap = on_f1 ? ODEFunction{inplace}(f1f; mass_matrix = M) : f1f
        prob = SplitODEProblem(SplitFunction{inplace}(f1wrap, f2f; mass_matrix = M), u0, (0.0, 1.0))
        sol = solve(prob, SBDF2(); dt = 1.0e-4, adaptive = false)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ exact atol = 1.0e-6
    end

    # `M u' = -5u` with `f` not multiplied by `M`.
    M2 = Diagonal([2.0, 1.25])
    exact2 = exp.(-5 ./ diag(M2))
    f1a!(du, u, p, t) = (du .= -4 .* u; nothing)
    f2a!(du, u, p, t) = (du .= -1 .* u; nothing)
    f1a(u, p, t) = -4 .* u
    f2a(u, p, t) = -1 .* u
    @testset "unscaled RHS, inplace=$inplace" for inplace in (true, false)
        f1f = inplace ? ODEFunction{true}(f1a!; mass_matrix = M2) :
            ODEFunction{false}(f1a; mass_matrix = M2)
        f2f = inplace ? f2a! : f2a
        prob = SplitODEProblem(
            SplitFunction{inplace}(f1f, f2f; mass_matrix = M2), ones(2), (0.0, 1.0)
        )
        sol = solve(prob, SBDF2(); dt = 1.0e-4, adaptive = false)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ exact2 atol = 1.0e-6
    end

    @testset "non-diagonal mass matrix, inplace=$inplace" for inplace in (true, false)
        f1f, f2f = inplace ? (f1a!, f2a!) : (f1a, f2a)
        f = SplitFunction{inplace}(f1f, f2f; mass_matrix = [2.0 1.0; 1.0 3.0])
        prob = SplitODEProblem(f, u0, (0.0, 1.0))
        @test_throws ArgumentError init(prob, SBDF2(); dt = 1.0e-4, adaptive = false)
    end
end

@testset "SBDF preserves the out-of-place partition with diagonal mass" begin
    M = Diagonal([2.0, 3.0])
    u0 = ArrayPartition([1.0], [2.0])
    f2(u, p, t) = -ArrayPartition(2 * u.x[1], 3 * u.x[2])
    f1(u, p, t) = 4 * f2(u, p, t)
    prob = SplitODEProblem(SplitFunction{false}(f1, f2; mass_matrix = M), u0, (0.0, 1.0))
    @testset "order=$(alg.order), ark=$(alg.ark)" for alg in
        (SBDF2(), SBDF3(), SBDF4(), IMEXEulerARK())
        sol = solve(prob, alg; dt = 2.5e-5, adaptive = false)
        @test successful_retcode(sol)
        @test sol.u[end] isa typeof(u0)
        @test sol.u[end] ≈ exp(-5) * u0 atol = 1.0e-5
    end
end
