using StochasticDiffEqWeak
using Test

f_time_dependent(u, p, t) = [cos(t) + (1 + sin(t))^2 - u[1]^2]
g_zero(u, p, t) = zero(u)

function f_time_dependent!(du, u, p, t)
    du[1] = cos(t) + (1 + sin(t))^2 - u[1]^2
    return nothing
end

function g_zero!(du, u, p, t)
    fill!(du, zero(eltype(du)))
    return nothing
end

function time_dependent_drift_error(f, g, alg, n)
    prob = SDEProblem(f, g, [1.0], (0.0, 2.0))
    sol = solve(prob, alg; dt = 2 / n, adaptive = false)
    return abs(sol.u[end][1] - (1 + sin(2.0)))
end

function time_dependent_drift_orders(f, g, alg)
    errors = [time_dependent_drift_error(f, g, alg, n) for n in (16, 32, 64, 128)]
    return log2.(errors[1:(end - 1)] ./ errors[2:end])
end

@testset "time-dependent drift uses stage times" begin
    for (alg, deterministic_order) in (
            (NON(), 4), (NON2(), 4), (COM(), 4),
            (PL1WM(), 2), (PL1WMA(), 2), (W2Ito1(), 3),
        )
        algname = nameof(typeof(alg))
        @testset "$algname out-of-place" begin
            orders = time_dependent_drift_orders(f_time_dependent, g_zero, alg)
            @test orders[end] > deterministic_order - 0.25
        end
        @testset "$algname in-place" begin
            orders = time_dependent_drift_orders(f_time_dependent!, g_zero!, alg)
            @test orders[end] > deterministic_order - 0.25
        end
    end
end
