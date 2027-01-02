using OrdinaryDiffEqBDF, LinearAlgebra, Test
using RecursiveArrayTools: ArrayPartition
using SciMLBase: MatrixOperator, NoInit, SplitFunction, SplitODEProblem, successful_retcode
using SparseArrays: sparse
using StaticArrays: SMatrix, SVector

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

    @testset "uniform scaling, inplace=$inplace" for inplace in (true, false)
        f1f, f2f = inplace ? (f1a!, f2a!) : (f1a, f2a)
        f = SplitFunction{inplace}(f1f, f2f; mass_matrix = 2I)
        sol = solve(SplitODEProblem(f, u0, (0.0, 1.0)), SBDF2(); dt = 1.0e-4)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ exp(-2.5) * u0 atol = 1.0e-7
    end
end

@testset "SBDF split solve with concrete and wrapped mass matrices" begin
    u0 = [1.0, -1.0]
    @testset "mass=$matrix, wrapped=$wrapped, inplace=$inplace" for
        matrix in (Diagonal(ones(2)), [2.0 1.0; 1.0 2.0], [3.0 1.0; 1.0 3.0]),
            wrapped in (false, true), inplace in (true, false)
        M = copy(matrix)
        f1(u, p, t) = -4 * (M * u)
        f2(u, p, t) = -((u[1] - u[2]) / 2) * u0
        f1!(du, u, p, t) = (du .= f1(u, p, t); nothing)
        f2!(du, u, p, t) = (du .= f2(u, p, t); nothing)
        mass_matrix = wrapped ? MatrixOperator(M) : M
        f1f, f2f = inplace ? (f1!, f2!) : (f1, f2)
        f = SplitFunction{inplace}(ODEFunction{inplace}(f1f; mass_matrix), f2f)
        prob = SplitODEProblem(f, u0, (0.0, 1.0))
        integrator = init(prob, SBDF2(); dt = 1.0e-4, adaptive = false, save_everystep = false)
        sol = solve!(integrator)
        exact = exp(-4 - inv(M[1, 1] - M[1, 2])) * u0
        @test successful_retcode(sol)
        @test norm(sol.u[end] - exact, Inf) < 1.0e-7
        @test M == matrix

        if matrix[1, 1] == 3
            M[1, 1] = M[2, 2] = 4
            reinit!(integrator)
            sol = solve!(integrator)
            fresh = solve(prob, SBDF2(); dt = 1.0e-4, adaptive = false, save_everystep = false)
            @test successful_retcode(sol)
            @test successful_retcode(fresh)
            @test norm(sol.u[end] - exp(-4 - 1 / 3) * u0, Inf) < 1.0e-7
            @test sol.u[end] ≈ fresh.u[end] atol = 1.0e-12
            @test M == [4.0 1.0; 1.0 4.0]
        end
    end
end

@testset "SBDF preserves an in-place matrix state with diagonal mass" begin
    M = Diagonal([2.0, 3.0, 4.0, 5.0])
    u0 = ones(2, 2)
    f1!(du, u, p, t) = (vec(du) .= -(M * vec(u)); nothing)
    f2!(du, u, p, t) = (fill!(du, 0); nothing)
    f = SplitFunction{true}(ODEFunction{true}(f1!; mass_matrix = M), f2!; mass_matrix = M)
    sol = solve(SplitODEProblem(f, u0, (0.0, 1.0)), SBDF2(); dt = 0.001)
    @test successful_retcode(sol)
    @test sol.u[end] isa typeof(u0)
    @test axes(sol.u[end]) == axes(u0)
    @test norm(sol.u[end] - exp(-1) * u0, Inf) < 1.0e-6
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

@testset "SBDF preserves static states with a coupled mass matrix" begin
    M = SMatrix{2, 2}(2.0, 1.0, 1.0, 2.0)
    u0 = SVector(1.0, -1.0)
    f1(u, p, t) = -4 * (M * u)
    f2(u, p, t) = -((u[1] - u[2]) / 2) * u0
    @testset "explicit rate=$rate" for (explicit, rate) in ((f2, 1), ((u, p, t) -> zero(u), 0))
        f = SplitFunction{false}(f1, explicit; mass_matrix = M)
        sol = solve(SplitODEProblem(f, u0, (0.0, 1.0)), SBDF2(); dt = 1.0e-4)
        @test successful_retcode(sol)
        @test sol.u[end] isa typeof(u0)
        @test sol.u[end] ≈ exp(-4 - rate) * u0 atol = 1.0e-6
    end
end

@testset "SBDF preserves consistent coupled singular mass solves" begin
    M = [1.0 0 0; 0 1 1; 0 1 1]
    u0 = ones(3)
    f1(u, p, t) = -(M * u) + [0, u[3] - u[2], u[2] - u[3]]
    f2(u, p, t) = [-u[1], 0, 0]
    f1!(du, u, p, t) = (du .= f1(u, p, t); nothing)
    f2!(du, u, p, t) = (du .= f2(u, p, t); nothing)
    @testset "inplace=$inplace" for inplace in (true, false)
        implicit, explicit = inplace ? (f1!, f2!) : (f1, f2)
        f = SplitFunction{inplace}(ODEFunction{inplace}(implicit; mass_matrix = M), explicit)
        sol = solve(
            SplitODEProblem(f, u0, (0.0, 1.0)), SBDF2();
            dt = 0.001, initializealg = NoInit()
        )
        @test successful_retcode(sol)
        @test sol.u[end] ≈ exp.([-2, -1, -1]) atol = 1.0e-6
        @test sol.u[end][2] ≈ sol.u[end][3] atol = 1.0e-10
    end
end

@testset "SBDF in-place sparse mass solve" begin
    M = sparse([1.0 0 0; 0 3 1; 0 1 3])
    u0 = [1.0, 2.0, 3.0]
    f1!(du, u, p, t) = (mul!(du, M, u, -1, 0); nothing)
    f2!(du, u, p, t) = (du .= (-u[1], 0, 0); nothing)
    f = SplitFunction{true}(ODEFunction{true}(f1!; mass_matrix = M), f2!)
    sol = solve(SplitODEProblem(f, u0, (0.0, 1.0)), SBDF2(); dt = 0.001)
    @test successful_retcode(sol)
    @test sol.u[end] ≈ u0 .* exp.([-2, -1, -1]) atol = 1.0e-6
end
