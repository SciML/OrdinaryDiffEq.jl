using StochasticDiffEqWeak
using DiffEqDevTools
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

function time_dependent_drift_order(f, g, alg)
    prob = SDEProblem(f, g, [1.0], (0.0, 2.0))
    ensemble_prob = EnsembleProblem(
        prob;
        output_func = (sol, ctx) -> (sol.u[end][1], false),
    )
    sim = test_convergence(
        2 .// [16, 32, 64, 128], ensemble_prob, alg;
        trajectories = 1, save_everystep = false, save_start = false,
        adaptive = false, weak_timeseries_errors = false,
        weak_dense_errors = false, expected_value = 1 + sin(2.0),
    )
    return sim.𝒪est[:weak_final]
end

@testset "time-dependent drift uses stage times" begin
    for (alg, deterministic_order) in (
            (NON(), 4), (NON2(), 4), (COM(), 4),
            (PL1WM(), 2), (PL1WMA(), 2), (W2Ito1(), 3),
        )
        algname = nameof(typeof(alg))
        @testset "$algname out-of-place" begin
            order = time_dependent_drift_order(f_time_dependent, g_zero, alg)
            @test order > deterministic_order - 0.25
        end
        @testset "$algname in-place" begin
            order = time_dependent_drift_order(f_time_dependent!, g_zero!, alg)
            @test order > deterministic_order - 0.25
        end
    end
end

f_commuting_time(u, p, t) = [0.1 * u[1] + sin(t), -0.05 * u[2] + cos(t)]

function g_commuting_time(u, p, t)
    a = 0.2 + 0.1 * t
    c = 0.1 - 0.05 * t
    return [
        a * u[1] + 0.05 * u[2] c * u[1] + 0.02 * u[2]
        a * u[2] c * u[2]
    ]
end

f_commuting_augmented(u, p, t) = [0.1 * u[1] + sin(u[3]), -0.05 * u[2] + cos(u[3]), 1.0]

function g_commuting_augmented(u, p, t)
    a = 0.2 + 0.1 * u[3]
    c = 0.1 - 0.05 * u[3]
    return [
        a * u[1] + 0.05 * u[2] c * u[1] + 0.02 * u[2]
        a * u[2] c * u[2]
        0.0 0.0
    ]
end

function f_commuting_time!(du, u, p, t)
    du[1] = 0.1 * u[1] + sin(t)
    du[2] = -0.05 * u[2] + cos(t)
    return nothing
end

function g_commuting_time!(du, u, p, t)
    a = 0.2 + 0.1 * t
    c = 0.1 - 0.05 * t
    du[1, 1] = a * u[1] + 0.05 * u[2]
    du[1, 2] = c * u[1] + 0.02 * u[2]
    du[2, 1] = a * u[2]
    du[2, 2] = c * u[2]
    return nothing
end

function f_commuting_augmented!(du, u, p, t)
    du[1] = 0.1 * u[1] + sin(u[3])
    du[2] = -0.05 * u[2] + cos(u[3])
    du[3] = 1.0
    return nothing
end

function g_commuting_augmented!(du, u, p, t)
    a = 0.2 + 0.1 * u[3]
    c = 0.1 - 0.05 * u[3]
    du[1, 1] = a * u[1] + 0.05 * u[2]
    du[1, 2] = c * u[1] + 0.02 * u[2]
    du[2, 1] = a * u[2]
    du[2, 2] = c * u[2]
    du[3, 1] = 0.0
    du[3, 2] = 0.0
    return nothing
end

function autonomous_augmentation_error(f, g, fa, ga, alg)
    prob = remake(
        SDEProblem(f, g, [1.0, 0.5], (0.0, 0.2); noise_rate_prototype = zeros(2, 2)),
        seed = 123,
    )
    proba = remake(
        SDEProblem(fa, ga, [1.0, 0.5, 0.0], (0.0, 0.2); noise_rate_prototype = zeros(3, 2)),
        seed = 123,
    )
    sol = solve(prob, alg; dt = 0.01, adaptive = false)
    sola = solve(proba, alg; dt = 0.01, adaptive = false)
    state_error = maximum(abs, sol.u[end][1:2] - sola.u[end][1:2])
    time_error = abs(sola.u[end][3] - 0.2)
    return state_error, time_error
end

@testset "time-dependent coefficients match the autonomous augmentation" begin
    for alg in (NON(), NON2(), COM(), PL1WM(), W2Ito1())
        algname = nameof(typeof(alg))
        @testset "$algname out-of-place" begin
            state_error, time_error = autonomous_augmentation_error(
                f_commuting_time, g_commuting_time,
                f_commuting_augmented, g_commuting_augmented, alg,
            )
            @test state_error < 1.0e-12
            @test time_error < 1.0e-12
        end
        @testset "$algname in-place" begin
            state_error, time_error = autonomous_augmentation_error(
                f_commuting_time!, g_commuting_time!,
                f_commuting_augmented!, g_commuting_augmented!, alg,
            )
            @test state_error < 1.0e-12
            @test time_error < 1.0e-12
        end
    end
end
