using OrdinaryDiffEqTaylorSeries, SparseArrays, Test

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

@testset "Higher-order methods reject out-of-place sparse states" begin
    u0 = sparsevec([3], [1.0], 3)
    prob = ODEProblem{false, FullSpecialize}(implicit_zero_rhs, u0, (0.0, 0.1))
    @testset "$(nameof(typeof(solver)))" for solver in (
            ExplicitTaylor(order = Val(5)),
            ExplicitTaylorAdaptiveOrder(min_order = Val(4), max_order = Val(6)),
        )
        @test_throws ArgumentError solve(prob, solver; dt = 0.1, adaptive = false)
    end
end
