using Test
using OrdinaryDiffEq, StochasticDiffEq, DiffEqDevTools, Plots
import SDEProblemLibrary: prob_sde_additivesystem
import ODEProblemLibrary: prob_ode_linear
using OrdinaryDiffEqLowOrderRK: Euler, Heun, BS3, DP5
using OrdinaryDiffEqTsit5: Tsit5
using OrdinaryDiffEqRosenbrock: Rosenbrock23

using Random
Random.seed!(123)

gr()

@testset "ODE WorkPrecisionSet" begin
    # Linear ODE system
    f_rode_lin = function (du, u, p, t)
        @inbounds for i in eachindex(u)
            du[i] = cos(t) * u[i]
        end
    end

    f_rode_lin_analytic = function (u₀, p, t)
        u₀ * exp(sin(t))
    end

    tspan = (0.0, 10.0)
    prob = ODEProblem(
        ODEFunction(f_rode_lin, analytic = f_rode_lin_analytic), rand(10, 10),
        tspan
    )

    abstols = 1.0 ./ 10.0 .^ (3:8)
    reltols = 1.0 ./ 10.0 .^ (0:5)

    setups = [
        Dict(:alg => DP5())
        Dict(:alg => Tsit5())
    ]
    wp_names = ["DP5", "Tsit5"]
    wp = WorkPrecisionSet(
        prob, abstols, reltols, setups, names = wp_names,
        save_everystep = false,
        numruns = 100
    )

    plt = @test_nowarn plot(wp)
    @test plt[1][1][:x] ≈ getproperty(wp[1].errors, wp[1].error_estimate)
    @test plt[1][2][:x] ≈ getproperty(wp[2].errors, wp[2].error_estimate)
    @test plt[1][1][:label] == wp_names[1]
    @test plt[1][2][:label] == wp_names[2]
    @test_nowarn plot(wp, color = [1 2])
    @test_nowarn plot(wp, color = :blue)
    @test_throws ArgumentError plot(wp, view = :dt_convergence)

    @test_nowarn plot(wp, x = :abstols, y = :final)
    @test_nowarn plot(wp, x = :reltols, y = :nf)
    @test_nowarn plot(wp, x = :naccept, y = :nreject)
    @test_throws ArgumentError plot(wp, x = :notakey, y = :final)

    dts = 1.0 ./ 2.0 .^ ((1:length(reltols)) .+ 1)
    setups = [
        Dict(:alg => Euler(), :dts => dts)
        Dict(:alg => Heun(), :dts => dts)
        Dict(:alg => Tsit5(), :dts => dts, :adaptive => false)
        Dict(:alg => Tsit5())
    ]
    wp_names = ["Euler", "Heun", "Tsit5 fixed step", "Tsit5 adaptive"]
    wp = WorkPrecisionSet(
        prob, abstols, reltols, setups, names = wp_names,
        save_everystep = false,
        numruns = 100
    )

    plt = @test_nowarn plot(wp)
    @test all(plt[1][i][:x] ≈ getproperty(wp[i].errors, wp[i].error_estimate) for i in 1:4)
    @test all(plt[1][i][:label] == wp_names[i] for i in 1:4)

    plt_dts = @test_nowarn plot(wp, x = :dts, y = :final)
    @test length(plt_dts.series_list) == 4
    @test all(plt_dts[1][i][:x] == dts for i in 1:3)
    @test all(plt_dts[1][i][:label] == wp_names[i] for i in 1:4)
    plt_dts_id = @test_nowarn plot(wp, x = :dts, y = :final, xscale = :identity)
    @test length(plt_dts_id.series_list) == 4
    @test plt_dts_id[1][:xaxis][:scale] == :identity
    @test all(plt_dts_id[1][i][:x] == dts for i in 1:3)

    plt = @test_nowarn plot(wp, view = :dt_convergence, legend = :bottomright)
    @test all(plt[1][i][:x] == plt[1][i + 3][:x] == dts == wp.setups[i][:dts] for i in 1:3)
    @test all(
        plt[1][i + 3][:y] ≈ getproperty(wp[i].errors, wp[i].error_estimate)
            for i in 1:3
    )
    @test all(startswith(plt[1][i + 3][:label], wp_names[i]) for i in 1:3)
    @test_throws BoundsError plt[1][7]
    @test_nowarn plot(wp, view = :dt_convergence, color = [:red :orange :green])
    @test_nowarn plot(
        wp, view = :dt_convergence, color = :lightblue, title = "Δt Convergence"
    )
end

@testset "Tag-based plotting" begin
    prob = prob_ode_linear
    abstols = 1.0 ./ 10.0 .^ (3:6)
    reltols = 1.0 ./ 10.0 .^ (3:6)

    setups = [
        Dict{Symbol, Any}(:alg => DP5(), :tags => [:rk, :fifth_order]),
        Dict{Symbol, Any}(:alg => Tsit5(), :tags => [:rk, :fifth_order]),
        Dict{Symbol, Any}(:alg => BS3(), :tags => [:rk, :third_order]),
        Dict{Symbol, Any}(:alg => Rosenbrock23(), :tags => [:rosenbrock, :reference]),
    ]
    wp = WorkPrecisionSet(
        prob, abstols, reltols, setups; numruns = 2, error_estimates = [:final, :l2]
    )
    @test available_errors(wp) == [:final, :l2]

    labels(plt) = [series[:label] for series in plt.series_list]

    @test labels(@test_nowarn plot(wp, tags = [:fifth_order])) == ["DP5", "Tsit5"]
    @test labels(@test_nowarn plot(wp, exclude_tags = [:reference])) ==
        ["DP5", "Tsit5", "BS3"]
    @test labels(@test_nowarn plot(wp, tags = [:third_order], include_tags = [:reference])) ==
        ["BS3", "Rosenbrock23"]
    @test labels(@test_nowarn plot(wp, tags = :fifth_order)) == ["DP5", "Tsit5"]

    @testset "reference styling" begin
        plt = @test_nowarn plot(
            wp, reference_tags = [:reference],
            reference_style = (linestyle = :dot, linewidth = 2, alpha = 0.25)
        )
        # References are drawn first, in their own style
        @test labels(plt) == ["Rosenbrock23", "DP5", "Tsit5", "BS3"]
        @test plt[1][1][:linestyle] == :dot
        @test plt[1][1][:linewidth] == 2
        @test plt[1][1][:seriesalpha] == 0.25
        @test plt[1][2][:linewidth] == 3
        @test plt[1][1][:x] ≈ getproperty(wp[4].errors, wp[4].error_estimate)
    end

    @testset "two-tier standard and Pareto reference styling" begin
        plt = @test_nowarn plot(
            wp; reference_tags = [:reference], pareto_reference_names = ["Tsit5"]
        )
        @test labels(plt) == ["Rosenbrock23", "Tsit5 (Pareto)", "DP5", "BS3"]
        @test plt[1][1][:linestyle] == :dash
        @test plt[1][1][:seriesalpha] == 0.65
        @test plt[1][2][:linestyle] == :dash
        @test plt[1][2][:linewidth] == 2
        @test plt[1][2][:seriesalpha] == 0.85
        @test plt[1][3][:linewidth] == 3
        c_std = plt[1][1][:seriescolor]
        c_par = plt[1][2][:seriescolor]
        @test c_std == :black || (hasproperty(c_std, :r) && c_std.r == 0 && c_std.g == 0 && c_std.b == 0)
        @test c_par == :red || (hasproperty(c_par, :r) && c_par.r == 1 && c_par.g == 0 && c_par.b == 0)

        # Pareto reference takes precedence over standard reference tag/name
        plt_ov = @test_nowarn plot(
            wp; reference_tags = [:reference], pareto_reference_names = ["Rosenbrock23"]
        )
        @test labels(plt_ov) == ["Rosenbrock23 (Pareto)", "DP5", "Tsit5", "BS3"]

        # Scalar AbstractString selectors match one-element vectors
        plt_std_str = @test_nowarn plot(wp; reference_names = "DP5")
        plt_std_vec = @test_nowarn plot(wp; reference_names = ["DP5"])
        @test labels(plt_std_str) == labels(plt_std_vec)
        @test plt_std_str[1][1][:linestyle] == :dash
        @test plt_std_str[1][1][:seriescolor] == plt_std_vec[1][1][:seriescolor]

        plt_par_str = @test_nowarn plot(wp; pareto_reference_names = "Tsit5")
        plt_par_vec = @test_nowarn plot(wp; pareto_reference_names = ["Tsit5"])
        @test labels(plt_par_str) == labels(plt_par_vec)
        @test plt_par_str[1][1][:linestyle] == :dash
        @test plt_par_str[1][1][:seriescolor] == plt_par_vec[1][1][:seriescolor]

        # Custom reference_style without :color works cleanly
        plt_nocol = @test_nowarn plot(
            wp; reference_tags = [:reference],
            reference_style = (linestyle = :dot, linewidth = 1, alpha = 0.4),
        )
        @test plt_nocol[1][1][:linestyle] == :dot
        @test plt_nocol[1][1][:seriesalpha] == 0.4
    end

    # With nothing to contrast against, references are still drawn
    @test labels(@test_nowarn plot(wp, tags = [:reference], reference_tags = [:reference])) ==
        ["Rosenbrock23"]

    @test labels(@test_nowarn plot(wp, x = :l2, tags = [:rk])) == ["DP5", "Tsit5", "BS3"]
end

@testset "SDE WorkPrecisionSet" begin
    prob = remake(prob_sde_additivesystem, tspan = (0.0, 1.0))

    reltols = 1.0 ./ 10.0 .^ (1:5)
    abstols = reltols #[0.0 for i in eachindex(reltols)]
    setups = [
        Dict(:alg => SRIW1())
        Dict(:alg => EM(), :dts => 1.0 ./ 5.0 .^ ((1:length(reltols)) .+ 1))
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
    names = ["SRIW1", "EM", "RKMil", "SRIW1 Fixed", "SRA1 Fixed", "SRA1"]
    wp = WorkPrecisionSet(
        prob, abstols, reltols, setups; numruns = 10,
        names, maxiters = 1.0e7, error_estimate = :l2
    )

    plt = @test_nowarn plot(wp)
    for i in 1:length(names)
        @test plt[1][i][:x] ≈ getproperty(wp[i].errors, wp[i].error_estimate)
        @test plt[1][i][:label] == names[i]
    end
end

@testset "Ensemble weak WorkPrecisionSet" begin
    f!(du, u, p, t) = (du[1] = -u[1]; nothing)
    g!(du, u, p, t) = (du[1] = u[1]; nothing)
    prob = SDEProblem(f!, g!, [1.0], (0.0, 0.1))
    seeds = rand(UInt, 4)
    ensemble_prob = EnsembleProblem(
        prob;
        output_func = (sol, ctx) -> (sol.u[end][1], false),
        prob_func = (prob, ctx) -> remake(prob; seed = seeds[ctx.sim_id])
    )
    tolerances = 1.0 ./ 4.0 .^ (1:2)
    setups = [Dict(:alg => EM(), :dts => [0.05, 0.025], :adaptive => false)]
    wp = WorkPrecisionSet(
        ensemble_prob, tolerances, tolerances, setups;
        numruns = 1, trajectories = 4, expected_value = exp(-0.1),
        save_everystep = false, save_start = false, error_estimate = :weak_final,
        ensemblealg = EnsembleSerial()
    )

    @test propertynames(wp[1].errors) == (:weak_final,)
    plt = plot(wp)
    @test plt[1][1][:x] == wp[1].errors.weak_final
end
