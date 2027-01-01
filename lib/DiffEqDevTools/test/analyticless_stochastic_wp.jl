using StableRNGs: StableRNG
using LinearAlgebra: I
using Random: RandomDevice
using Unitful: @u_str
using StochasticDiffEq, DiffEqDevTools, Test
using SDEProblemLibrary: prob_sde_additivesystem, prob_sde_linear
using SciMLLogging: None
using SciMLBase: NonlinearProblem, ReturnCode, build_solution, terminate!

linear_prob = remake(prob_sde_linear, tspan = (0.0, 0.1))
wp_default_dts = WorkPrecisionSet(
    linear_prob, [1.0e-2, 1.0e-3], [1.0e-2, 1.0e-3], [Dict(:alg => SRIW1())];
    numruns = 1, numruns_error = 1, error_estimate = :l2, rng = StableRNG(100)
)
@test wp_default_dts.wps[1].dts == zeros(2)

prob = prob_sde_additivesystem
prob = SDEProblem(prob.f, prob.g, prob.u0, (0.0, 0.1), prob.p)

@testset "Work precision with RandomDevice" begin
    setup = Dict(:alg => EM(), :dts => [0.025], :adaptive => false)
    wp = WorkPrecisionSet(
        prob, [1.0e-2], [1.0e-2], [setup];
        numruns = 1, numruns_error = 4, parallel_type = :threads, rng = RandomDevice()
    )
    @test isfinite(only(only(wp.wps).errors.final))
end

@testset "Work precision with $(RNG)" for RNG in (ObservedRNG, GaussianOnlyRNG)
    em_prob, em_setup = additive_em_fixture()
    serial, threaded = map((:none, :threads)) do parallel_type
        wp = WorkPrecisionSet(
            em_prob, [1.0e-2], [1.0e-2], [em_setup];
            numruns = 1, numruns_error = 4, parallel_type, rng = RNG(Random.Xoshiro(100))
        )
        only(only(wp.wps).errors.final)
    end
    @test 0 <= serial <= 8eps(Float64)
    @test serial == threaded
end

@testset "Work precision with representation-changing RNG copies" begin
    em_prob, em_setup = additive_em_fixture()
    serial, threaded = map((:none, :threads)) do parallel_type
        wp = WorkPrecisionSet(
            em_prob, [1.0e-2], [1.0e-2], [em_setup];
            numruns = 1, numruns_error = 4, parallel_type,
            rng = LazyXoshiro(UInt64(100), nothing)
        )
        only(only(wp.wps).errors.final)
    end
    @test 0 <= serial <= 8eps(Float64)
    @test serial == threaded
end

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
    parallel_type = :threads, error_estimate = :final, rng = StableRNG(100),
    appxsol_setup = Dict(:alg => SRIW1(), :abstol => 1.0e-4, :reltol => 1.0e-4)
)
@test length(threaded_wp.wps) == 2

_names = ["SRIW1", "EM", "RKMil", "SRIW1 Fixed", "SRA1 Fixed", "SRA1"]
test_dt = 0.1
wp = WorkPrecisionSet(
    prob, abstols, reltols, setups, test_dt;
    numruns = 5, names = _names, error_estimate = :l2, rng = StableRNG(100)
)

se = get_sample_errors(prob, setups[1], numruns = 100, solution_runs = 100, rng = StableRNG(100))
se = get_sample_errors(
    prob, setups[1], numruns = [5, 10, 25, 50, 100, 1000],
    solution_runs = 100, rng = StableRNG(101)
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
    numruns = 5, names = _names, error_estimate = :weak_final, rng = StableRNG(100)
)

println("Get sample errors")

se2 = get_sample_errors(
    prob2, setups[1], test_dt; appxsol_setup,
    numruns = [5, 10, 25, 50, 100], solution_runs = 20, rng = StableRNG(100)
)

@test all(se[1:5] - se2 .< 1.0e-1)

# Ensemble Problem with non-commutative noise process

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
ensemble_prob = EnsembleProblem(prob; output_func = (sol, ctx) -> (h2(sol[1, end]), false))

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
    trajectories = numtraj, error_estimate = :weak_final, rng_func = ctx -> StableRNG(100 + ctx.sim_id)
)

# with analytical expectation value
wp2 = @time WorkPrecisionSet(
    ensemble_prob, abstols, reltols, setups, test_dt;
    maxiters = 1.0e7,
    verbose = None(), save_everystep = false, save_start = false,
    appxsol_setup, expected_value = exp(-3.0),
    trajectories = numtraj, error_estimate = :weak_final, rng_func = ctx -> StableRNG(100 + ctx.sim_id)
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
            ensemblealg = EnsembleSerial(), rng_func = ctx -> StableRNG(100 + ctx.sim_id),
        )
        return only(only(wps.wps).errors.weak_final)
    end
    @test weak_err(Float16, 100.0, 1000) == 0.0
    @test weak_err(Float64, [101.0], 3) == 1.0
    @test weak_err(Float64, 101.0, 3) == 1.0
end

@testset "RODE/Ensemble WorkPrecisionSet omits sentinel dt = 0.0" begin
    @test DiffEqDevTools._dt_kwargs(Dict(:alg => EM()), [0.0], 1) === (;)
    @test DiffEqDevTools._dt_kwargs(Dict(:alg => EM(), :dt => 0.25), [0.0], 1) === (;)
    @test DiffEqDevTools._dt_kwargs(
        Dict(:alg => EM(), :dts => [0.5, 0.25]), [0.5, 0.25], 2
    ) === (; dt = 0.25)

    prob_det = SDEProblem(
        SDEFunction((u, p, t) -> -u, (u, p, t) -> 0.0; analytic = (u0, p, t, W) -> u0 * exp(-t)),
        1.0, (0.0, 1.0),
    )
    euler_final = (1.0 - 0.25)^4
    expected_final = exp(-1.0)
    expected_err = abs(euler_final - expected_final)

    setup_dt = [Dict(:alg => EM(), :dt => 0.25, :adaptive => false)]

    wp_rode = WorkPrecisionSet(
        prob_det, [0.01], [0.01], setup_dt;
        numruns = 1, numruns_error = 1, error_estimate = :final, rng = StableRNG(100),
    )
    @test isapprox(only(wp_rode.wps[1].errors.final), expected_err; atol = 1.0e-12)

    ens_det = EnsembleProblem(prob_det; output_func = (sol, ctx) -> (sol.u[end], false))
    wp_ens = WorkPrecisionSet(
        ens_det, [0.01], [0.01], setup_dt;
        expected_value = expected_final, trajectories = 2, numruns = 1,
        ensemblealg = EnsembleSerial(), error_estimate = :weak_final, rng_func = ctx -> StableRNG(100 + ctx.sim_id),
    )
    @test isapprox(only(wp_ens.wps[1].errors.weak_final), expected_err; atol = 1.0e-12)
end

@testset "Ensemble weak_final returns NaN on failed solution trajectories" begin
    prob_det = SDEProblem((u, p, t) -> -u, (u, p, t) -> 0.0, 1.0, (0.0, 1.0))
    sol_ok = solve(prob_det, EM(); dt = 0.25, adaptive = false, verbose = None(), rng = StableRNG(100))
    sol_fail = solve(prob_det, EM(); dt = 0.25, adaptive = false, maxiters = 1, verbose = None(), rng = StableRNG(100))
    @test DiffEqDevTools.SciMLBase.successful_retcode(sol_ok)
    @test !DiffEqDevTools.SciMLBase.successful_retcode(sol_fail)
    @test isnan(DiffEqDevTools._ensemble_weak_final_error([sol_ok, sol_fail], exp(-1.0), true))
    @test isapprox(
        DiffEqDevTools._ensemble_weak_final_error([sol_ok.u[end], sol_ok.u[end]], exp(-1.0), false),
        abs((1.0 - 0.25)^4 - exp(-1.0));
        atol = 1.0e-12,
    )

    ens_raw_sol = EnsembleProblem(prob_det)
    wp_fail = WorkPrecisionSet(
        ens_raw_sol, [0.01], [0.01],
        [Dict(:alg => EM(), :dts => [0.25], :adaptive => false)];
        expected_value = exp(-1.0), trajectories = 2, numruns = 1,
        ensemblealg = EnsembleSerial(), maxiters = 1, verbose = None(), rng_func = ctx -> StableRNG(100 + ctx.sim_id),
        error_estimate = :weak_final,
    )
    @test isnan(only(wp_fail.wps[1].errors.weak_final))
end

@testset "Direct weak profile rejects invalid ensembles" begin
    for parallel_type in (:none, :threads), fail_on_call in (1, 9)
        visits = Threads.Atomic{Int}(0)
        function condition(u, t, integ)
            return t == 0.5 && Threads.atomic_add!(visits, 1) + 1 == fail_on_call
        end
        fail!(integ) = terminate!(integ, ReturnCode.Unstable)
        affect! = fail_on_call == 1 ? terminate! : fail!
        callback = DiscreteCallback(condition, affect!)
        prob = SDEProblem((u, p, t) -> 1.0, (u, p, t) -> 0.0, 0.0, (0.0, 1.0); callback)
        prof = NonstiffSDE(;
            coverage = :core, error_mode = :weak, expected_value = 1.25,
            dts = [0.25], abstols = [0.01], reltols = [0.01],
            numruns = 3, numruns_error = 4, exclude = [:dri1, :rdi1wm], parallel_type,
        )
        report = autobenchmark(prob, prof; env = @__MODULE__, verbose = None(), rng_func = ctx -> StableRNG(100 + ctx.sim_id))
        @test isnan(only(report.weak[1].errors.weak_final))
        @test isnan(only(report.weak[1].times))
        @test length(report.failures) == 1
        @test isempty(pareto_frontier(report.weak))
        @test visits[] == (fail_on_call == 1 ? 4 : 12)
    end
end

@testset "Expected-value ensemble work-precision samples" begin
    for ensemblealg in (EnsembleSerial(), EnsembleThreads())
        prob = SDEProblem((u, p, t) -> 1.0, (u, p, t) -> 0.0, 0.0, (0.0, 1.0))
        setups = [Dict(:alg => EM(), :dts => [0.25], :adaptive => false)]
        options = (; ensemblealg, numruns = 3, trajectories = 4, save_everystep = false, verbose = None(), rng_func = ctx -> StableRNG(100 + ctx.sim_id))
        function benchmark(prob, target = 1.25)
            return WorkPrecisionSet(prob, [0.01], [0.01], setups; expected_value = target, options...)
        end

        stop = DiscreteCallback((u, t, i) -> t == 0.5, terminate!)
        for fail_on_visit in (1, 3)
            visits = zeros(Int, 4)
            function prob_func(prob, ctx)
                visits[ctx.sim_id] += 1
                if ctx.sim_id == 1 && visits[1] == fail_on_visit
                    return remake(prob; callback = stop)
                end
                return prob
            end
            wp_set = benchmark(EnsembleProblem(prob; prob_func))
            @test isnan(only(wp_set[1].errors.weak_final))
            @test isnan(only(wp_set[1].times))
            @test isempty(pareto_frontier(wp_set))
            @test visits == fill(fail_on_visit, 4)
        end

        finish = DiscreteCallback((u, t, i) -> t == 1.0, terminate!)
        wp_set = benchmark(EnsembleProblem(remake(prob; callback = finish)))
        @test only(wp_set[1].errors.weak_final) == 0.25
        @test only(wp_set[1].times) > 0

        stopped = remake(prob; callback = stop)
        custom = EnsembleProblem(stopped; output_func = (sol, ctx) -> (2 * sol.u[end], false))
        wp_set = benchmark(custom, 1.25)
        @test only(wp_set[1].errors.weak_final) == 0.25
        @test only(wp_set[1].times) > 0
    end
end

@testset "Expected-value ensemble invalid batch error units" begin
    prob = SDEProblem((u, p, t) -> 1.0f0, (u, p, t) -> 0.0f0, 0.0f0, (0.0f0, 1.0f0))
    setups = [Dict(:alg => EM(), :dts => [0.25f0], :adaptive => false)]
    trajectories = 4
    numruns = 3

    for (observable_units, error_units) in ((1.0f0, 1.0f0), (u"m", u"m"), (u"°C", u"K"))
        expected_error = 0.25f0 * error_units
        for (scenario, valid_batches, timeout, batches) in (
                ("success", 4, nothing, 4),
                ("initial failure", 0, nothing, 1),
                ("timed failure", 2, nothing, 3),
                ("timeout", 4, 0.0, 2),
            )
            @testset "$observable_units, $scenario" begin
                calls = Ref(0)
                function output_func(sol, ctx)
                    calls[] += 1
                    sample = calls[] <= valid_batches * trajectories ? sol.u[end] : Float32(NaN)
                    return (sample * observable_units, false)
                end
                ensemble_prob = EnsembleProblem(prob; output_func)
                wp_set = WorkPrecisionSet(
                    ensemble_prob, [0.01f0], [0.01f0], setups;
                    expected_value = 1.25f0 * observable_units, trajectories, numruns,
                    ensemblealg = EnsembleSerial(), timeout, save_everystep = false, rng_func = ctx -> StableRNG(100 + ctx.sim_id),
                )
                err = only(wp_set[1].errors.weak_final)
                elapsed = only(wp_set[1].times)
                @test typeof(err) === typeof(expected_error)
                if scenario == "success"
                    @test err == expected_error
                    @test isfinite(elapsed) && elapsed > 0
                else
                    @test isnan(err)
                    @test isnan(elapsed)
                end
                @test calls[] == batches * trajectories
            end
        end
    end
end

@testset "Expected-value ensemble observable arithmetic" begin
    prob = SDEProblem((u, p, t) -> 1.0, (u, p, t) -> 0.0, 0.0, (0.0, 1.0))
    setups = [Dict(:alg => EM(), :dts => [0.25], :adaptive => false)]
    function benchmark(ensemble, target; kwargs...)
        return WorkPrecisionSet(
            ensemble, [0.01], [0.01], setups; expected_value = target,
            ensemblealg = EnsembleSerial(), trajectories = 4, numruns = 2, rng_func = ctx -> StableRNG(100 + ctx.sim_id), kwargs...,
        )[1]
    end

    @testset "Matrix target $(typeof(target)), diagonal $diagonal" for
        target in (I, Matrix{Float64}(I, 2, 2)), diagonal in (1.25, NaN)
        output_func(sol, ctx) = ([1.0 0.0; 0.0 diagonal], false)
        wp = benchmark(EnsembleProblem(prob; output_func), target)
        if isfinite(diagonal)
            @test only(wp.errors.weak_final) == 0.25
            @test isfinite(only(wp.times)) && only(wp.times) > 0
        else
            @test isnan(only(wp.errors.weak_final))
            @test isnan(only(wp.times))
        end
    end

    @testset "Solution observable with $nsaves saves" for nsaves in (3, 5)
        function output_func(sol, ctx)
            return (nsaves == 5 ? sol : sol[1:nsaves], false)
        end
        wp = benchmark(EnsembleProblem(prob; output_func), collect(0.0:0.25:((nsaves - 1) / 4)))
        @test iszero(only(wp.errors.weak_final))
        @test isfinite(only(wp.times)) && only(wp.times) > 0
    end

    @testset "Failed solution observable with fewer saves than the target" begin
        ensemble = EnsembleProblem(prob; output_func = (sol, ctx) -> (sol, false))
        wp = benchmark(ensemble, collect(0.0:0.25:1.0); maxiters = 1, verbose = None())
        @test isnan(only(wp.errors.weak_final))
        @test isnan(only(wp.times))
    end

    @testset "Nonfinite value in timed solution slice" begin
        calls = Ref(0)
        function output_func(sol, ctx)
            calls[] += 1
            observable = sol[1:3]
            if calls[] > 4
                observable.u[2] = NaN
            end
            return (observable, false)
        end
        wp = benchmark(EnsembleProblem(prob; output_func), [0.0, 0.25, 0.5])
        @test isnan(only(wp.errors.weak_final))
        @test isnan(only(wp.times))
        @test calls[] == 8
    end

    @testset "Invalid timed nonlinear solution, retcode $retcode" for
        retcode in (ReturnCode.Unstable, ReturnCode.Success)
        calls = Ref(0)
        root_problem = NonlinearProblem((u, p) -> u .- 1.0, [1.0])
        function output_func(sol, ctx)
            calls[] += 1
            if calls[] <= 4
                return (build_solution(root_problem, nothing, [1.0], [0.0]; retcode = ReturnCode.Success), false)
            end
            value = retcode == ReturnCode.Success ? NaN : 1.0
            return (build_solution(root_problem, nothing, [value], [0.0]; retcode), false)
        end
        wp = benchmark(EnsembleProblem(prob; output_func), [1.0])
        @test isnan(only(wp.errors.weak_final))
        @test isnan(only(wp.times))
        @test calls[] == 8
    end

    @testset "Raw trajectory with no saved states" begin
        wp = benchmark(
            EnsembleProblem(prob), 1.25; save_start = false,
            save_end = false, save_everystep = false,
        )
        @test isnan(only(wp.errors.weak_final))
        @test isnan(only(wp.times))
    end

    @testset "Identity target for unsaved matrix trajectories" begin
        matrix_prob = SDEProblem(
            (u, p, t) -> zero(u), (u, p, t) -> zero(u),
            Matrix{Float64}(I, 2, 2), (0.0, 1.0),
        )
        wp = benchmark(
            EnsembleProblem(matrix_prob), I; save_start = false,
            save_end = false, save_everystep = false,
        )
        @test isnan(only(wp.errors.weak_final))
        @test isnan(only(wp.times))
    end
end
