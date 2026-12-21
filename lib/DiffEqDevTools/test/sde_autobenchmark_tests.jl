using DiffEqDevTools
using Random
using SDEProblemLibrary: prob_sde_additivesystem, prob_sde_linear
using SciMLBase
using StochasticDiffEqCore
using StochasticDiffEqLowOrder
using StochasticDiffEqMilstein
using StochasticDiffEqHighOrder
using StochasticDiffEqImplicit
using StochasticDiffEqROCK
using StochasticDiffEqWeak
using Test

@testset "SDEAlgSpec discovery and catalog filtering" begin
    cat = default_catalog(; env = @__MODULE__)
    sde_ids = Set(s.id for s in cat.specs if s.provider === :stochasticdiffeq)
    expected_ids = Set(
        [
            # LowOrder
            :em, :simplified_em, :lamba_em, :euler_heun, :lamba_euler_heun,
            :rkmil, :rkmil_commute,
            # Milstein
            :rkmil_general,
            # HighOrder
            :sriw1, :sriw2, :sri, :sosri, :sosri2,
            :sra1, :sra2, :sra3, :sosra, :sosra2,
            # Implicit
            :implicit_em, :implicit_rkmil, :issem, :skencarp,
            # ROCK
            :srock1, :srockem, :sksrock, :tang_xiao_srock2,
            # Weak
            :dri1, :rdi1wm, :rdi2wm, :pl1wm, :ri1, :ri3, :ri5, :ri6, :w2ito1,
        ]
    )
    prob_dummy = remake(prob_sde_linear, tspan = (0.0, 0.1))
    ctx_dummy = benchmark_context(prob_dummy, NonstiffSDE(); env = @__MODULE__)
    for id in expected_ids
        @test id in sde_ids
        spec = only(filter(s -> s.id === id, cat.specs))
        @test spec.factory(ctx_dummy, @__MODULE__) isa SciMLBase.AbstractSDEAlgorithm
    end

    # Family/provider/variant tag kinds
    for fam in (:euler_maruyama, :milstein, :sri, :sra, :implicit_sde, :srock, :weak_srk)
        @test tag_kind(fam) === :family
    end
    @test tag_kind(:stochasticdiffeq) === :provider
    @test tag_kind(:stratonovich) === :variant
    @test tag_kind(:weak) === :variant

    # External filtering treats :stochasticdiffeq as built-in
    nonstiff_builtin = catalog_specs(cat; domain = :nonstiff, coverage = :comprehensive, external = :none)
    @test any(s -> s.id === :sriw1, nonstiff_builtin)
    @test any(s -> s.id === :em, nonstiff_builtin)

    # Noise-type filtering
    additive_ids = Set(s.id for s in catalog_specs(cat; domain = :nonstiff, coverage = :comprehensive, noise_type = :additive))
    @test :sra1 in additive_ids
    @test :sosra in additive_ids
    @test :sriw1 in additive_ids
    @test :em in additive_ids

    diag_ids = Set(s.id for s in catalog_specs(cat; domain = :nonstiff, coverage = :comprehensive, noise_type = :diagonal))
    @test :sriw1 in diag_ids
    @test :rkmil in diag_ids
    @test :rkmil_commute in diag_ids
    @test :rkmil_general in diag_ids
    @test :sra1 ∉ diag_ids
    @test :sosra ∉ diag_ids

    nondiag_ids = Set(s.id for s in catalog_specs(cat; domain = :nonstiff, coverage = :comprehensive, noise_type = :non_diagonal))
    @test :em in nondiag_ids
    @test :lamba_em in nondiag_ids
    @test :rkmil_general in nondiag_ids
    @test :rkmil ∉ nondiag_ids
    @test :rkmil_commute ∉ nondiag_ids
    @test :sriw1 ∉ nondiag_ids
    @test :sra1 ∉ nondiag_ids

    stiff_additive = Set(s.id for s in catalog_specs(cat; domain = :stiff, coverage = :comprehensive, noise_type = :additive))
    @test :skencarp in stiff_additive
    @test :implicit_em in stiff_additive
    @test :srock1 in stiff_additive

    stiff_nondiag = Set(s.id for s in catalog_specs(cat; domain = :stiff, coverage = :comprehensive, noise_type = :non_diagonal))
    @test :implicit_em in stiff_nondiag
    @test :issem in stiff_nondiag
    @test :skencarp ∉ stiff_nondiag
    @test :implicit_rkmil ∉ stiff_nondiag
end

@testset "SDE profile planning, filtering, and validation" begin
    prob_diag = remake(prob_sde_linear, tspan = (0.0, 0.1))
    prob_nondiag = SDEProblem(
        (du, u, p, t) -> (du .= -0.5 .* u),
        (du, u, p, t) -> (du .= 0.1 .* u),
        [1.0, 1.0],
        (0.0, 0.1);
        noise_rate_prototype = zeros(2, 2),
    )

    # Validation: non-analytic problem requires appxsol_setup or expected_value
    @test_throws ArgumentError benchmark_plan(prob_nondiag, NonstiffSDE(); env = @__MODULE__)
    @test_throws ArgumentError benchmark_plan(
        prob_nondiag,
        NonstiffSDE(appxsol_setup = Dict(:alg => EM(), :dt => 0.01));
        env = @__MODULE__,
    ) # missing test_dt for AbstractRODEProblem
    @test_throws ArgumentError benchmark_plan(prob_nondiag, StiffSDE(); env = @__MODULE__)

    # Non-SDE problem rejected
    ode_prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    @test_throws ArgumentError benchmark_plan(ode_prob, NonstiffSDE(); env = @__MODULE__)

    # Auto-detection: diagonal vs non-diagonal
    plan_diag = benchmark_plan(prob_diag, NonstiffSDE(coverage = :comprehensive); env = @__MODULE__)
    @test !isempty(plan_diag.lanes)
    @test plan_diag.lanes[1].name === :strong
    diag_plan_ids = Set(plan_diag.lanes[1].spec_ids)
    @test :sriw1 in diag_plan_ids
    @test :sra1 ∉ diag_plan_ids

    plan_nondiag = benchmark_plan(
        prob_nondiag,
        NonstiffSDE(
            coverage = :comprehensive,
            appxsol_setup = Dict(:alg => EM(), :dt => 0.005),
            test_dt = 0.01,
            dts = [0.02, 0.01],
        );
        env = @__MODULE__,
    )
    nondiag_plan_ids = Set(plan_nondiag.lanes[1].spec_ids)
    @test :em in nondiag_plan_ids
    @test :rkmil_general in nondiag_plan_ids
    @test :sriw1 ∉ nondiag_plan_ids
    @test :rkmil ∉ nondiag_plan_ids

    # Stratonovich vs Ito filtering
    plan_ito = benchmark_plan(
        prob_diag,
        NonstiffSDE(coverage = :comprehensive, interpretation = :ito, dts = [0.02, 0.01]);
        env = @__MODULE__,
    )
    ito_ids = Set(plan_ito.lanes[1].spec_ids)
    @test :euler_heun ∉ ito_ids
    @test :lamba_euler_heun ∉ ito_ids
    @test :em in ito_ids

    plan_strat = benchmark_plan(
        prob_diag,
        NonstiffSDE(coverage = :comprehensive, interpretation = :stratonovich, dts = [0.02, 0.01]);
        env = @__MODULE__,
    )
    strat_ids = Set(plan_strat.lanes[1].spec_ids)
    @test :euler_heun in strat_ids
    @test :lamba_euler_heun in strat_ids
    @test :sriw1 ∉ strat_ids
    @test :em ∉ strat_ids

    # Fixed-step dts inclusion and skipping when dts === nothing
    plan_no_dts = benchmark_plan(
        prob_diag,
        NonstiffSDE(coverage = :core);
        env = @__MODULE__,
    )
    @test :em ∉ Set(plan_no_dts.lanes[1].spec_ids)
    @test any(d -> d.spec_id === :em && !d.included && occursin("dts", d.reason), plan_no_dts.skipped)

    plan_with_dts = benchmark_plan(
        prob_diag,
        NonstiffSDE(coverage = :core, dts = [0.05, 0.025, 0.0125]);
        env = @__MODULE__,
    )
    em_idx = findfirst(==(:em), plan_with_dts.lanes[1].spec_ids)
    @test em_idx !== nothing
    @test plan_with_dts.lanes[1].setups[em_idx][:dts] == [0.05, 0.025, 0.0125]
    @test plan_with_dts.lanes[1].setups[em_idx][:adaptive] === false

    # include_fixed_step = false skips even with dts
    plan_no_fixed = benchmark_plan(
        prob_diag,
        NonstiffSDE(coverage = :core, include_fixed_step = false, dts = [0.05, 0.025, 0.0125]);
        env = @__MODULE__,
    )
    @test :em ∉ Set(plan_no_fixed.lanes[1].spec_ids)

    # StiffSDE include_explicit
    plan_stiff_only = benchmark_plan(
        prob_diag,
        StiffSDE(coverage = :core, include_explicit = false, dts = [0.05, 0.025, 0.0125]);
        env = @__MODULE__,
    )
    stiff_only_ids = Set(plan_stiff_only.lanes[1].spec_ids)
    @test :implicit_em in stiff_only_ids
    @test :srock1 in stiff_only_ids
    @test :sriw1 ∉ stiff_only_ids

    plan_stiff_exp = benchmark_plan(
        prob_diag,
        StiffSDE(coverage = :core, include_explicit = true, dts = [0.05, 0.025, 0.0125]);
        env = @__MODULE__,
    )
    stiff_exp_ids = Set(plan_stiff_exp.lanes[1].spec_ids)
    @test :implicit_em in stiff_exp_ids
    @test :srock1 in stiff_exp_ids
    @test :sriw1 in stiff_exp_ids

    # Default reference_ids
    @test NonstiffSDE().reference_ids == (:sriw1, :sosri, :sosra)
    @test NonstiffSDE(error_mode = :weak).reference_ids == (:em, :dri1)
    @test StiffSDE().reference_ids == (:implicit_em, :skencarp, :srock1)

    # Fingerprint reflects SDE knobs
    fp1 = benchmark_plan(prob_diag, NonstiffSDE(coverage = :core); env = @__MODULE__).fingerprint
    fp2 = benchmark_plan(prob_diag, NonstiffSDE(coverage = :core, noise_type = :additive); env = @__MODULE__).fingerprint
    fp3 = benchmark_plan(prob_diag, StiffSDE(coverage = :core, include_explicit = false); env = @__MODULE__).fingerprint
    fp4 = benchmark_plan(prob_diag, StiffSDE(coverage = :core, include_explicit = true); env = @__MODULE__).fingerprint
    @test fp1 != fp2
    @test fp3 != fp4
end

@testset "SDE strong/weak execution, persistence, and pareto views" begin
    Random.seed!(42)
    prob_add = remake(prob_sde_additivesystem, tspan = (0.0, 0.1))

    # Strong execution on analytic additive SDE with pareto plot plan
    strong_profile = NonstiffSDE(
        coverage = :core,
        noise_type = :additive,
        error_mode = :strong,
        dts = [0.05, 0.025],
        abstols = [1.0e-2, 1.0e-3],
        reltols = [1.0e-2, 1.0e-3],
        numruns = 1,
        numruns_error = 2,
        exclude = [:rkmil, :sriw1, :sosri, :sra1],
    )
    strong_plan = benchmark_plan(
        prob_add, strong_profile;
        env = @__MODULE__, problem_name = "AdditiveSDE", best_ranking = :pareto,
    )
    @test :strong in [l.name for l in strong_plan.lanes]
    strong_report = execute_plan(strong_plan)
    @test haskey(strong_report.lanes, :strong)
    @test length(strong_report.strong.wps) == 2 # :em and :sosra
    @test all(wp -> all(isfinite, getproperty(wp.errors, :final)), strong_report.strong.wps)

    # Pareto plot views
    views = plot_views(strong_report)
    @test !isempty(views)
    @test any(p -> p.first.kind === :best_of_families_pareto, views)

    # Persistence round-trip with appxsol_setup
    nonanalytic_prob = SDEProblem(
        (du, u, p, t) -> (du .= -0.5 .* u),
        (du, u, p, t) -> (du .= 0.1),
        [1.0, 1.0],
        (0.0, 0.1),
    )
    save_profile = NonstiffSDE(
        coverage = :core,
        noise_type = :additive,
        error_mode = :strong,
        dts = [0.05, 0.025],
        test_dt = 0.01,
        appxsol_setup = Dict(:alg => SOSRA(), :abstol => 1.0e-3, :reltol => 1.0e-3),
        abstols = [1.0e-2, 1.0e-3],
        reltols = [1.0e-2, 1.0e-3],
        numruns = 1,
        numruns_error = 2,
        exclude = [:rkmil, :sriw1, :sosri, :sra1],
    )
    nonanalytic_report = autobenchmark(nonanalytic_prob, save_profile; env = @__MODULE__, problem_name = "NonAnalyticSDE")
    mktempdir() do dir
        path = joinpath(dir, "sde_report.jls")
        save_report(path, nonanalytic_report)
        loaded = load_report(path; expected_fingerprint = nonanalytic_report.fingerprint)
        @test loaded.fingerprint == nonanalytic_report.fingerprint
        @test loaded.plan.profile isa NonstiffSDE
        @test !haskey(loaded.plan.profile.appxsol_setup, :alg)
        @test loaded.plan.profile.appxsol_setup[:abstol] == 1.0e-3
        @test loaded.strong.N == nonanalytic_report.strong.N
    end

    # Weak execution on analytic SDE
    weak_profile = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        dts = [0.05, 0.025],
        abstols = [1.0e-2, 1.0e-3],
        reltols = [1.0e-2, 1.0e-3],
        numruns = 1,
        numruns_error = 2,
        exclude = [:rdi1wm],
    )
    weak_report = autobenchmark(remake(prob_sde_linear, tspan = (0.0, 0.1)), weak_profile; env = @__MODULE__, problem_name = "WeakLinearSDE")
    @test haskey(weak_report.lanes, :weak)
    @test :em in weak_report.plan.lanes[1].spec_ids
    @test :dri1 in weak_report.plan.lanes[1].spec_ids
    @test all(wp -> all(isfinite, getproperty(wp.errors, :weak_final)), weak_report.weak.wps)

    # Weak execution on EnsembleProblem
    f_ens(u, p, t) = -u
    g_ens(u, p, t) = 0.0
    ens_base = SDEProblem(f_ens, g_ens, 1.0, (0.0, 0.1))
    ens_prob = EnsembleProblem(ens_base; output_func = (sol, i) -> (sol[end], false))
    @test_throws ArgumentError benchmark_plan(
        ens_prob,
        NonstiffSDE(error_mode = :strong, expected_value = exp(-0.1));
        env = @__MODULE__,
    )
    ens_profile = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = exp(-0.1),
        trajectories = 8,
        dts = [0.05, 0.025],
        abstols = [1.0e-2, 1.0e-3],
        reltols = [1.0e-2, 1.0e-3],
        numruns = 1,
        exclude = [:rdi1wm],
    )
    ens_report = autobenchmark(ens_prob, ens_profile; env = @__MODULE__, problem_name = "WeakEnsembleSDE")
    @test haskey(ens_report.lanes, :weak)
    @test all(wp -> all(isfinite, getproperty(wp.errors, :weak_final)), ens_report.weak.wps)
end
