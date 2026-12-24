using Random
using StochasticDiffEq, DiffEqDevTools, Test
using SDEProblemLibrary: prob_sde_additivesystem, prob_sde_linear
using SciMLLogging: None

linear_prob = remake(prob_sde_linear, tspan = (0.0, 0.1))
wp_default_dts = WorkPrecisionSet(
    linear_prob, [1.0e-2, 1.0e-3], [1.0e-2, 1.0e-3], [Dict(:alg => SRIW1())];
    numruns = 1, numruns_error = 1, error_estimate = :l2
)
@test wp_default_dts.wps[1].dts == zeros(2)

prob = prob_sde_additivesystem
prob = SDEProblem(prob.f, prob.g, prob.u0, (0.0, 0.1), prob.p)

reltols = 1.0 ./ 10.0 .^ (1:4)
abstols = reltols #[0.0 for i in eachindex(reltols)]
setups = [
    Dict(:alg => SRIW1())
    Dict(
        :alg => EM(), :dts => 1.0 ./ 5.0 .^ ((1:length(reltols)) .+ 1),
        :adaptive => false
    )
    Dict(
        :alg => RKMil(), :dts => 1.0 ./ 5.0 .^ ((1:length(reltols)) .+ 1),
        :adaptive => false
    )
    Dict(
        :alg => SRIW1(), :dts => 1.0 ./ 5.0 .^ ((1:length(reltols)) .+ 1),
        :adaptive => false
    )
    Dict(
        :alg => SRA1(), :dts => 1.0 ./ 5.0 .^ ((1:length(reltols)) .+ 1),
        :adaptive => false
    )
    Dict(:alg => SRA1())
]

threaded_prob = SDEProblem(
    (du, u, p, t) -> (du .= u), (du, u, p, t) -> (du .= 0.1 .* u),
    [1.0, 1.0], (0.0, 0.1)
)
threaded_setups = [
    Dict(:alg => SRIW1()),
    Dict(:alg => RKMil(), :dts => fill(0.001, length(reltols)), :adaptive => false),
]
threaded_wp = WorkPrecisionSet(
    threaded_prob, abstols, reltols, threaded_setups, 0.01;
    numruns = 1, numruns_error = max(32, Threads.nthreads()),
    parallel_type = :threads, error_estimate = :final,
    appxsol_setup = Dict(:alg => SRIW1(), :abstol => 1.0e-4, :reltol => 1.0e-4)
)
@test length(threaded_wp.wps) == 2

_names = ["SRIW1", "EM", "RKMil", "SRIW1 Fixed", "SRA1 Fixed", "SRA1"]
test_dt = 0.1
wp = WorkPrecisionSet(
    prob, abstols, reltols, setups, test_dt;
    numruns = 5, names = _names, error_estimate = :l2
)

se = get_sample_errors(prob, setups[1], numruns = 100, solution_runs = 100)
se = get_sample_errors(
    prob, setups[1], numruns = [5, 10, 25, 50, 100, 1000],
    solution_runs = 100
)

println("Now weak error without analytical solution")

prob2 = SDEProblem(
    (du, u, p, t) -> prob.f(du, u, p, t), prob.g, prob.u0, (0.0, 0.1),
    prob.p
)
test_dt = 1 / 10^4
appxsol_setup = Dict(:alg => SRIW1(), :abstol => 1.0e-4, :reltol => 1.0e-4)
wp = WorkPrecisionSet(
    prob2, abstols, reltols, setups, test_dt;
    appxsol_setup,
    numruns = 5, names = _names, error_estimate = :weak_final
)

println("Get sample errors")

se2 = get_sample_errors(
    prob2, setups[1], test_dt; appxsol_setup,
    numruns = [5, 10, 25, 50, 100], solution_runs = 20
)

@test all(se[1:5] - se2 .< 1.0e-1)

# Ensemble Problem with non-commutative noise process

function prob_func(prob, ctx)
    i = ctx.sim_id
    repeat = ctx.repeat
    return remake(prob, seed = seeds[i])
end

u₀ = [1.0, 1.0]
function f2!(du, u, p, t)
    du[1] = -273 // 512 * u[1]
    du[2] = -1 // 160 * u[1] - (-785 // 512 + sqrt(2) / 8) * u[2]
    return nothing
end
function g2!(du, u, p, t)
    du[1, 1] = 1 // 4 * u[1]
    du[1, 2] = 1 // 16 * u[1]
    du[2, 1] = (1 - 2 * sqrt(2)) / 4 * u[1]
    du[2, 2] = 1 // 10 * u[1] + 1 // 16 * u[2]
    return nothing
end
dts = 1 .// 2 .^ (3:-1:0)
tspan = (0.0, 3.0)

h2(z) = z^2 # but apply it only to u[1]

prob = SDEProblem(f2!, g2!, u₀, tspan, noise_rate_prototype = zeros(2, 2))

numtraj = Int(1.0e5)
seed = 100
Random.seed!(seed)
seeds = rand(UInt, numtraj)
ensemble_prob = EnsembleProblem(
    prob;
    output_func = (sol, ctx) -> (h2(sol[1, end]), false),
    prob_func
)

reltols = 1.0 ./ 4.0 .^ (1:4)
abstols = reltols #[0.0 for i in eachindex(reltols)]
setups = [
    Dict(:alg => EM(), :dts => dts),
    Dict(:alg => SimplifiedEM(), :dts => dts),
    Dict(:alg => DRI1(), :dts => dts, :adaptive => false),
]
test_dt = 1 // 1000
appxsol_setup = Dict(:alg => EM(), :dt => test_dt)

# without analytical expectation value
wp1 = @time WorkPrecisionSet(
    ensemble_prob, abstols, reltols, setups, test_dt;
    maxiters = 1.0e7,
    verbose = None(), save_everystep = false, save_start = false,
    appxsol_setup,
    trajectories = numtraj, error_estimate = :weak_final
)

# with analytical expectation value
wp2 = @time WorkPrecisionSet(
    ensemble_prob, abstols, reltols, setups, test_dt;
    maxiters = 1.0e7,
    verbose = None(), save_everystep = false, save_start = false,
    appxsol_setup, expected_value = exp(-3.0),
    trajectories = numtraj, error_estimate = :weak_final
)

err1 = [wp1.wps[i].errors.weak_final for i in 1:length(setups)]
err2 = [wp2.wps[i].errors.weak_final for i in 1:length(setups)]

@test isapprox(err1, err2, atol = 1.0e-3)

@testset "Ensemble weak_final precision promotion and singleton target" begin
    prob_const = SDEProblem(
        (du, u, p, t) -> (du[1] = 0.0; nothing),
        (du, u, p, t) -> (du[1] = 0.0; nothing),
        [100.0],
        (0.0, 0.1),
    )
    ens_const(T) = EnsembleProblem(prob_const; output_func = (sol, ctx) -> (T(sol.u[end][1]), false))
    function weak_err(T, target, n)
        wps = WorkPrecisionSet(
            ens_const(T), [0.01], [0.01], [Dict(:alg => EM(), :dts => [0.05])];
            expected_value = target, trajectories = n, numruns = 1,
            ensemblealg = EnsembleSerial(),
        )
        return only(only(wps.wps).errors.weak_final)
    end
    @test weak_err(Float16, 100.0, 1000) == 0.0
    @test weak_err(Float64, [101.0], 3) == 1.0
    @test weak_err(Float64, 101.0, 3) == 1.0
end
