using OrdinaryDiffEqTaylorSeries, SparseArrays, Test

function sparse_rhs(u, p, t)
    du = similar(u)
    du[1] = u[3]
    du[2] = 2one(t)
    du[3] = one(t)
    return du
end

function coupled_sparse_rhs(u, p, t)
    du = similar(u)
    du[1] = u[3] + t
    du[2] = 2t - u[1]
    du[3] = 1 + t
    return du
end

@testset "Out-of-place sparse Taylor jets" begin
    u0 = sparsevec([3], [3.0], 3)
    @testset "$(nameof(typeof(solver)))" for solver in (
            ExplicitTaylor(order = Val(5)),
            ExplicitTaylorAdaptiveOrder(min_order = Val(4), max_order = Val(6)),
        )
        @testset "Implicit zeros with nonzero first coefficients" begin
            exact(t) = [3t + t^2 / 2, 2t, 3 + t]
            prob = ODEProblem{false, FullSpecialize}(sparse_rhs, u0, (0.0, 0.1))
            sol = solve(prob, solver; dt = 0.01, adaptive = false)
            @test successful_retcode(sol)
            @test sol.u[end] isa SparseVector
            @test Array(sol.u[end]) ≈ exact(0.1) atol = 1.0e-12 rtol = 0
            @test Array(sol(0.015)) ≈ exact(0.015) atol = 1.0e-12 rtol = 0
        end

        @testset "Coupled polynomial" begin
            exact(t) = [3t + t^2 + t^3 / 6, -t^2 / 2 - t^3 / 3 - t^4 / 24, 3 + t + t^2 / 2]
            prob = ODEProblem{false, FullSpecialize}(coupled_sparse_rhs, u0, (0.0, 0.1))
            sol = solve(prob, solver; dt = 0.005, adaptive = true, abstol = 1.0e-10, reltol = 1.0e-10)
            @test successful_retcode(sol)
            @test axes(sol.u[end]) == axes(u0)
            for t in (0.0, 0.0017, 0.05, 0.1)
                @test Array(sol(t)) ≈ exact(t) atol = 1.0e-11 rtol = 0
            end
        end
    end
end

function implicit_zero_rhs!(du, u, p, t)
    du[1] = u[2]
    du[2] = one(t)
    du[3] = t
    return nothing
end

function implicit_zero_rhs(u, p, t)
    du = similar(u)
    implicit_zero_rhs!(du, u, p, t)
    return du
end

@testset "Taylor2 sparse seeds keep derivatives of zero entries" begin
    u0 = sparsevec([3], [1.0], 3)
    exact(t) = [t^2 / 2, t, 1 + t^2 / 2]
    @testset "$(iip ? "In-place" : "Out-of-place")" for (iip, rhs) in (
            (true, implicit_zero_rhs!), (false, implicit_zero_rhs),
        )
        prob = ODEProblem{iip, FullSpecialize}(rhs, u0, (0.0, 0.1))
        sol = solve(prob, ExplicitTaylor2(); dt = 0.1, adaptive = false)
        @test successful_retcode(sol)
        @test Array(sol.u[end]) ≈ exact(0.1) atol = 1.0e-14 rtol = 0
        @test Array(sol(0.025)) ≈ exact(0.025) atol = 1.0e-14 rtol = 0
    end
end

function promoted_sparse_rhs(u, p, t)
    du = similar(u, promote_type(eltype(u), typeof(p), typeof(t)))
    du[1] = p + t
    du[2] = u[1]
    return du
end

@testset "Sparse Float32 states with promoted coefficients" begin
    u0 = sparsevec([2], Float32[1], 2)
    p = 0.3
    exact(t) = [p * t + t^2 / 2, 1 + p * t^2 / 2 + t^3 / 6]
    @testset "$(nameof(typeof(solver))), $T time" for solver in (
                ExplicitTaylor(order = Val(5)),
                ExplicitTaylorAdaptiveOrder(min_order = Val(4), max_order = Val(6)),
            ), T in (Float32, Float64)
        prob = ODEProblem{false, FullSpecialize}(promoted_sparse_rhs, u0, (zero(T), T(0.1)), p)
        sol = solve(prob, solver; dt = T(0.1), adaptive = false)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] isa SparseVector{Float32}
        @test Array(sol.u[end]) ≈ exact(0.1) atol = 4eps(Float32) rtol = 0
        @test Array(sol(T(0.025))) ≈ exact(0.025) atol = 4eps(Float32) rtol = 0
    end
end
