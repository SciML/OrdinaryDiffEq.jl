using DiffEqDevTools
using StableRNGs: StableRNG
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
        env = @__MODULE__, problem_name = "AdditiveSDE", best_ranking = :pareto, rng = StableRNG(42),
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
    nonanalytic_report = autobenchmark(nonanalytic_prob, save_profile; env = @__MODULE__, problem_name = "NonAnalyticSDE", rng = StableRNG(42))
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
    weak_report = autobenchmark(remake(prob_sde_linear, tspan = (0.0, 0.1)), weak_profile; env = @__MODULE__, problem_name = "WeakLinearSDE", rng = StableRNG(42))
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
    ens_report = autobenchmark(ens_prob, ens_profile; env = @__MODULE__, problem_name = "WeakEnsembleSDE", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    @test haskey(ens_report.lanes, :weak)
    @test all(wp -> all(isfinite, getproperty(wp.errors, :weak_final)), ens_report.weak.wps)
end

@testset "Astra round-1 regressions: weak target, serial callbacks, additive layout, fingerprint, validation" begin
    # 1. Direct weak SDE with expected_value honors requested expectation and sample budget
    f_bm(u, p, t) = 1.0
    g_bm(u, p, t) = 1.0
    analytic_bm(u0, p, t, W) = u0 + t + W
    prob_bm_analytic = SDEProblem(SDEFunction(f_bm, g_bm; analytic = analytic_bm), 0.0, (0.0, 0.1))
    prob_bm_nonanalytic = SDEProblem(f_bm, g_bm, 0.0, (0.0, 0.1))
    target_mean = 0.1

    direct_weak_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = target_mean,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        numruns_error = 1,
        parallel_type = :none,
        exclude = [:dri1, :rdi1wm],
    )
    direct_rep = autobenchmark(prob_bm_analytic, direct_weak_prof; env = @__MODULE__, problem_name = "DirectWeakTarget", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    direct_err = only(getproperty(only(direct_rep.weak.wps).errors, :weak_final))

    ens_bm = EnsembleProblem(prob_bm_analytic; output_func = (sol, i) -> (sol[end], false))
    ens_weak_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = target_mean,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        trajectories = 1,
        parallel_type = :none,
        exclude = [:dri1, :rdi1wm],
    )
    ens_rep = autobenchmark(ens_bm, ens_weak_prof; env = @__MODULE__, problem_name = "EnsWeakTarget", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    ens_err = only(getproperty(only(ens_rep.weak.wps).errors, :weak_final))

    ref_sol = solve(prob_bm_analytic, EM(); dt = 0.05, adaptive = false, rng = StableRNG(38))
    formula_err = abs(ref_sol[end] - target_mean)
    @test isapprox(direct_err, formula_err; atol = 1.0e-12)
    @test isapprox(ens_err, formula_err; atol = 1.0e-12)

    # Non-analytic direct weak with expected_value only (no appxsol_setup / test_dt) succeeds
    nonana_direct_rep = autobenchmark(prob_bm_nonanalytic, direct_weak_prof; env = @__MODULE__, problem_name = "NonAnalyticDirectWeak", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    nonana_direct_err = only(getproperty(only(nonana_direct_rep.weak.wps).errors, :weak_final))
    @test isapprox(nonana_direct_err, formula_err; atol = 1.0e-12)

    # 2. Early ArgumentError for insufficient references
    # Non-analytic direct strong with only expected_value must fail early
    @test_throws ArgumentError benchmark_plan(
        prob_bm_nonanalytic,
        NonstiffSDE(error_mode = :strong, expected_value = target_mean);
        env = @__MODULE__,
    )
    # Analytic ensemble without expected_value or appxsol_setup must fail early
    @test_throws ArgumentError benchmark_plan(
        ens_bm,
        NonstiffSDE(error_mode = :weak);
        env = @__MODULE__,
    )

    # 3. Serial ensemble callback isolation (parallel_type = :none -> EnsembleSerial)
    active = Threads.Atomic{Int}(0)
    peak = Threads.Atomic{Int}(0)
    scratch = Ref{Float64}(0.0)
    function _update_peak!(val)
        while true
            cur = peak[]
            val <= cur && return nothing
            Threads.atomic_cas!(peak, cur, val) == cur && return nothing
        end
    end
    const_base = SDEProblem((u, p, t) -> 0.0, (u, p, t) -> 0.0, 0.0, (0.0, 0.1))
    serial_ens = EnsembleProblem(
        const_base;
        prob_func = (prob, ctx) -> remake(prob, u0 = Float64(ctx.sim_id)),
        output_func = (sol, i) -> begin
            n = Threads.atomic_add!(active, 1) + 1
            _update_peak!(n)
            try
                scratch[] = sol[end]
                yield()
                return (scratch[], false)
            finally
                Threads.atomic_sub!(active, 1)
            end
        end,
    )
    serial_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = 4.5,
        trajectories = 8,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        parallel_type = :none,
        exclude = [:dri1, :rdi1wm],
    )
    for _ in 1:3
        peak[] = 0
        rep_serial = autobenchmark(serial_ens, serial_prof; env = @__MODULE__, problem_name = "SerialCallback", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
        @test peak[] == 1
        @test only(getproperty(only(rep_serial.weak.wps).errors, :weak_final)) == 0.0
    end

    # Threaded path runs cleanly with a thread-safe callback
    threaded_ens = EnsembleProblem(
        const_base;
        prob_func = (prob, ctx) -> remake(prob, u0 = Float64(ctx.sim_id)),
        output_func = (sol, i) -> (sol[end], false),
    )
    threaded_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = 4.5,
        trajectories = 8,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        parallel_type = :threads,
        exclude = [:dri1, :rdi1wm],
    )
    rep_threaded = autobenchmark(threaded_ens, threaded_prof; env = @__MODULE__, problem_name = "ThreadedCallback", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    @test only(getproperty(only(rep_threaded.weak.wps).errors, :weak_final)) == 0.0

    # 4. Additive noise layout filtering: matrix vs diagonal diffusion
    prob_add_matrix = SDEProblem(
        (du, u, p, t) -> (du .= -0.5 .* u),
        (du, u, p, t) -> (du .= 0.1),
        [1.0, 1.0],
        (0.0, 0.1);
        noise_rate_prototype = zeros(2, 2),
    )
    add_mat_prof = NonstiffSDE(
        coverage = :core,
        noise_type = :additive,
        error_mode = :strong,
        dts = [0.05],
        test_dt = 0.025,
        appxsol_setup = Dict(:alg => SOSRA(), :abstol => 1.0e-3, :reltol => 1.0e-3),
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        numruns_error = 1,
    )
    add_mat_plan = benchmark_plan(prob_add_matrix, add_mat_prof; env = @__MODULE__, problem_name = "AdditiveMatrix", rng = StableRNG(42))
    mat_ids = Set(add_mat_plan.lanes[1].spec_ids)
    @test :sra1 in mat_ids
    @test :sosra in mat_ids
    @test :em in mat_ids
    for diag_id in (:rkmil, :sriw1, :sosri)
        @test diag_id ∉ mat_ids
        disp = only(d for d in add_mat_plan.skipped if d.spec_id === diag_id)
        @test occursin("diagonal", lowercase(disp.reason))
    end
    add_mat_rep = execute_plan(add_mat_plan)
    @test all(wp -> all(isfinite, getproperty(wp.errors, :final)), add_mat_rep.strong.wps)

    # Diagonal additive still includes :rkmil, :sriw1, :sosri
    prob_add_diag = remake(prob_sde_additivesystem, tspan = (0.0, 0.1))
    add_diag_plan = benchmark_plan(prob_add_diag, add_mat_prof; env = @__MODULE__, problem_name = "AdditiveDiag")
    diag_ids = Set(add_diag_plan.lanes[1].spec_ids)
    @test :rkmil in diag_ids
    @test :sriw1 in diag_ids
    @test :sosri in diag_ids

    # 5. Fingerprint includes numeric expected_value (shape and values)
    p_fp1 = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = exp(-0.1),
        trajectories = 8,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        exclude = [:dri1, :rdi1wm],
    )
    p_fp1_same = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = exp(-0.1),
        trajectories = 8,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        exclude = [:dri1, :rdi1wm],
    )
    p_fp2 = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = 1.0,
        trajectories = 8,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        exclude = [:dri1, :rdi1wm],
    )
    fp_base = SDEProblem((u, p, t) -> -u, (u, p, t) -> 0.0, 1.0, (0.0, 0.1))
    fp_ens = EnsembleProblem(fp_base; output_func = (sol, i) -> (sol[end], false))
    plan_fp1 = benchmark_plan(fp_ens, p_fp1; env = @__MODULE__, problem_name = "FPCheck", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    plan_fp1_same = benchmark_plan(fp_ens, p_fp1_same; env = @__MODULE__, problem_name = "FPCheck", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    plan_fp2 = benchmark_plan(fp_ens, p_fp2; env = @__MODULE__, problem_name = "FPCheck", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    @test plan_fp1.fingerprint == plan_fp1_same.fingerprint
    @test plan_fp1.fingerprint != plan_fp2.fingerprint

    rep_fp1 = execute_plan(plan_fp1)
    rep_fp2 = execute_plan(plan_fp2)
    mktempdir() do dir
        path = joinpath(dir, "fp1.jls")
        save_report(path, rep_fp1)
        loaded = load_report(path; expected_fingerprint = rep_fp1.fingerprint)
        @test loaded.fingerprint == rep_fp1.fingerprint
        @test_throws ArgumentError load_report(path; expected_fingerprint = rep_fp2.fingerprint)
    end
    @test_throws ArgumentError diff_reports(rep_fp1, rep_fp2)

    # 6. Lazy validation errors name the offending option
    err_mode_exc = try
        NonstiffSDE(error_mode = :bogus)
        nothing
    catch e
        e
    end
    @test err_mode_exc isa ArgumentError
    @test occursin("error_mode", err_mode_exc.msg)
    @test occursin("bogus", err_mode_exc.msg)

    dts_len_exc = try
        NonstiffSDE(dts = [0.1, 0.05], abstols = [1.0e-2])
        nothing
    catch e
        e
    end
    @test dts_len_exc isa ArgumentError
    @test occursin("dts", dts_len_exc.msg)
    @test occursin("abstols", dts_len_exc.msg)
    @test tag_kind(:diagonal_only) === :trait

    # 7. One- and two-argument applicable callback convention on SDEAlgSpec
    if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :SDEAlgSpec)
        app1_spec = DiffEqDevTools.SciMLBenchmarkTools._spec_from_scimlbase(
            EM,
            SciMLBase.SDEAlgSpec(
                id = :mock_app1,
                name = "MockApp1",
                families = (:euler_maruyama,),
                domains = (:nonstiff,),
                noise_types = (:diagonal,),
                applicable = ctx -> ctx.domain === :nonstiff,
            ),
        )
        app2_spec = DiffEqDevTools.SciMLBenchmarkTools._spec_from_scimlbase(
            EM,
            SciMLBase.SDEAlgSpec(
                id = :mock_app2,
                name = "MockApp2",
                families = (:euler_maruyama,),
                domains = (:nonstiff,),
                noise_types = (:diagonal,),
                applicable = (ctx, _env) -> ctx.domain === :nonstiff,
            ),
        )
        ctx_ns = benchmark_context(prob_bm_analytic, NonstiffSDE(); env = @__MODULE__)
        @test app1_spec.applicable(ctx_ns, @__MODULE__) === true
        @test app2_spec.applicable(ctx_ns, @__MODULE__) === true
    end
end

@testset "Astra round-2 regressions: vector weak target, failed direct solves, snapshot, sample budgets" begin
    # 1. Vector direct weak and endpoint-wrapped weak errors with 2 and 3 trajectories
    f_vec!(du, u, p, t) = (du[1] = -u[1]; du[2] = 0.0; nothing)
    g_vec!(du, u, p, t) = (du[1] = 0.0; du[2] = 0.0; nothing)
    analytic_vec(u0, p, t, W) = [u0[1] * exp(-t), u0[2]]
    prob_vec = SDEProblem(SDEFunction(f_vec!, g_vec!; analytic = analytic_vec), [1.0, 2.0], (0.0, 0.1))
    target_vec = [exp(-0.1), 2.0]
    expected_vec_err = abs(0.95^2 - exp(-0.1))
    for n in (2, 3)
        dir_prof = NonstiffSDE(
            coverage = :core,
            error_mode = :weak,
            expected_value = target_vec,
            dts = [0.05],
            abstols = [1.0e-2],
            reltols = [1.0e-2],
            numruns = 1,
            numruns_error = n,
            trajectories = 9,
            exclude = [:dri1, :rdi1wm],
        )
        dir_rep = autobenchmark(prob_vec, dir_prof; env = @__MODULE__, problem_name = "VecDirectWeak_$n", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
        dir_wp = only(dir_rep.weak.wps)
        @test isapprox(only(getproperty(dir_wp.errors, :weak_final)), expected_vec_err; atol = 1.0e-12)
        @test dir_rep.weak.numruns == n

        ens_vec = EnsembleProblem(prob_vec; output_func = (sol, i) -> (sol.u[end], false))
        ens_prof = NonstiffSDE(
            coverage = :core,
            error_mode = :weak,
            expected_value = target_vec,
            dts = [0.05],
            abstols = [1.0e-2],
            reltols = [1.0e-2],
            numruns = 1,
            numruns_error = 9,
            trajectories = n,
            exclude = [:dri1, :rdi1wm],
        )
        ens_rep = autobenchmark(ens_vec, ens_prof; env = @__MODULE__, problem_name = "VecEnsWeak_$n", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
        ens_wp = only(ens_rep.weak.wps)
        @test isapprox(only(getproperty(ens_wp.errors, :weak_final)), expected_vec_err; atol = 1.0e-12)
        @test ens_rep.weak.numruns == n
    end

    # Seeded stochastic vector direct weak probe matches full endpoint mean formula
    prob_vec_stoch = SDEProblem(
        (du, u, p, t) -> (du[1] = 1.0; du[2] = 0.0; nothing),
        (du, u, p, t) -> (du[1] = 1.0; du[2] = 0.0; nothing),
        [0.0, 0.0],
        (0.0, 0.1),
    )
    vec_stoch_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = [0.1, 0.0],
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        numruns_error = 2,
        parallel_type = :none,
        exclude = [:dri1, :rdi1wm],
    )
    vec_stoch_rep = autobenchmark(prob_vec_stoch, vec_stoch_prof; env = @__MODULE__, problem_name = "VecStochWeak", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    vec_stoch_err = only(getproperty(only(vec_stoch_rep.weak.wps).errors, :weak_final))
    s1 = solve(prob_vec_stoch, EM(); dt = 0.05, adaptive = false, rng = StableRNG(38))
    s2 = solve(prob_vec_stoch, EM(); dt = 0.05, adaptive = false, rng = StableRNG(39))
    manual_vec_err = sqrt(sum(abs2, ((s1.u[end] .+ s2.u[end]) ./ 2) .- [0.1, 0.0]))
    @test isapprox(vec_stoch_err, manual_vec_err; atol = 1.0e-12)

    # 2. Failed direct SDE trajectories produce nonfinite error and failure entry (never finite score)
    prob_det = SDEProblem((u, p, t) -> 1.0, (u, p, t) -> 0.0, 0.0, (0.0, 0.1))
    fail_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = 0.1,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        numruns_error = 2,
        maxiters = 1,
        exclude = [:dri1, :rdi1wm],
    )
    fail_rep = autobenchmark(prob_det, fail_prof; env = @__MODULE__, problem_name = "FailDirectWeak", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    @test length(fail_rep.failures) == 1
    @test only(fail_rep.failures).algorithm_id === :em
    @test !isfinite(only(getproperty(only(fail_rep.weak.wps).errors, :weak_final)))

    ok_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = 0.1,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        numruns_error = 2,
        maxiters = 10,
        exclude = [:dri1, :rdi1wm],
    )
    ok_rep = autobenchmark(prob_det, ok_prof; env = @__MODULE__, problem_name = "OkDirectWeak", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    @test isempty(ok_rep.failures)
    @test only(getproperty(only(ok_rep.weak.wps).errors, :weak_final)) == 0.0

    # 3. Mutable expected_value is snapshotted for reproducible reports and fingerprints
    mutable_target = [0.1]
    prob_mut = SDEProblem((du, u, p, t) -> (du[1] = 1.0; nothing), (du, u, p, t) -> (du[1] = 0.0; nothing), [0.0], (0.0, 0.1))
    mut_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = mutable_target,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        numruns_error = 2,
        exclude = [:dri1, :rdi1wm],
    )
    rep_mut1 = autobenchmark(prob_mut, mut_prof; env = @__MODULE__, problem_name = "MutableTarget", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    mutable_target[1] = 0.2
    rep_mut2 = autobenchmark(prob_mut, mut_prof; env = @__MODULE__, problem_name = "MutableTarget", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    @test rep_mut1.fingerprint == rep_mut2.fingerprint
    @test rep_mut1.plan.profile.expected_value == [0.1]
    @test only(getproperty(only(rep_mut1.weak.wps).errors, :weak_final)) == 0.0
    @test only(getproperty(only(rep_mut2.weak.wps).errors, :weak_final)) == 0.0

    mut_prof_fresh = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = mutable_target,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        numruns_error = 2,
        exclude = [:dri1, :rdi1wm],
    )
    plan_fresh = benchmark_plan(prob_mut, mut_prof_fresh; env = @__MODULE__, problem_name = "MutableTarget")
    @test plan_fresh.fingerprint != rep_mut1.fingerprint
end

@testset "Astra round-3 regressions: Float16 weak overflow and profile target mutation" begin
    prob_const = SDEProblem(
        (du, u, p, t) -> (du[1] = 0.0; nothing),
        (du, u, p, t) -> (du[1] = 0.0; nothing),
        [100.0],
        (0.0, 0.1),
    )
    ens_f16 = EnsembleProblem(prob_const; output_func = (sol, ctx) -> (Float16(sol.u[end][1]), false))
    f16_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = 100.0,
        trajectories = 1000,
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        parallel_type = :none,
        exclude = [:dri1, :rdi1wm],
    )
    f16_rep = autobenchmark(ens_f16, f16_prof; env = @__MODULE__, problem_name = "Float16ConstWeak", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    @test isempty(f16_rep.failures)
    @test only(getproperty(only(f16_rep.weak.wps).errors, :weak_final)) == 0.0

    # Mutating profile.expected_value after planning must not alter earlier plan/report/saved file
    prob_pmut = SDEProblem(
        (du, u, p, t) -> (du[1] = 1.0; nothing),
        (du, u, p, t) -> (du[1] = 0.0; nothing),
        [0.0],
        (0.0, 0.1),
    )
    pmut_prof = NonstiffSDE(
        coverage = :core,
        error_mode = :weak,
        expected_value = [0.1],
        dts = [0.05],
        abstols = [1.0e-2],
        reltols = [1.0e-2],
        numruns = 1,
        numruns_error = 2,
        exclude = [:dri1, :rdi1wm],
    )
    plan_pmut = benchmark_plan(prob_pmut, pmut_prof; env = @__MODULE__, problem_name = "ProfileMutSnap", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    pmut_prof.expected_value[1] = 0.3
    rep_pmut = execute_plan(plan_pmut)
    @test rep_pmut.plan.profile.expected_value == [0.1]
    @test only(getproperty(only(rep_pmut.weak.wps).errors, :weak_final)) == 0.0
    mktempdir() do dir
        path = joinpath(dir, "pmut.jls")
        save_report(path, rep_pmut)
        loaded = load_report(path; expected_fingerprint = plan_pmut.fingerprint)
        @test loaded.plan.profile.expected_value == [0.1]
        @test loaded.fingerprint == plan_pmut.fingerprint
    end
    plan_pmut_after = benchmark_plan(prob_pmut, pmut_prof; env = @__MODULE__, problem_name = "ProfileMutSnap", rng_func = ctx -> StableRNG(37 + ctx.sim_id))
    @test plan_pmut_after.profile.expected_value == [0.3]
    @test plan_pmut_after.fingerprint != plan_pmut.fingerprint
end


@testset "SDE outputs, save_everystep, and strong :l2 lanes" begin
    # Output validation and :timeseries -> :l2 normalization
    @test_throws ArgumentError NonstiffSDE(error_mode = :strong, outputs = (:bogus,))
    @test_throws ArgumentError StiffSDE(error_mode = :strong, outputs = (:bogus,))
    @test_throws ArgumentError NonstiffSDE(error_mode = :weak, outputs = (:l2,))
    @test_throws ArgumentError NonstiffSDE(error_mode = :weak, outputs = (:timeseries,))
    @test_throws ArgumentError StiffSDE(error_mode = :weak, outputs = (:l2,))
    @test NonstiffSDE(error_mode = :strong, outputs = (:timeseries,)).outputs == (:l2,)
    @test NonstiffSDE(error_mode = :strong, outputs = (:l2, :timeseries)).outputs == (:l2,)
    @test NonstiffSDE(error_mode = :strong, outputs = (:endpoint, :timeseries)).outputs == (:endpoint, :l2)

    prob_sde_short = remake(prob_sde_linear, tspan = (0.0, 0.1))

    # save_everystep = false on strong :final and weak :weak_final lanes
    plan_strong_ep = benchmark_plan(
        prob_sde_short,
        NonstiffSDE(coverage = :core, error_mode = :strong, outputs = (:endpoint,), dts = [0.05, 0.025]);
        env = @__MODULE__,
    )
    @test [l.name for l in plan_strong_ep.lanes] == [:strong]
    @test plan_strong_ep.lanes[1].default_error_estimate === :final
    @test plan_strong_ep.lanes[1].solve_kwargs.save_everystep === false

    plan_weak_ep = benchmark_plan(
        prob_sde_short,
        NonstiffSDE(coverage = :core, error_mode = :weak, dts = [0.05, 0.025]);
        env = @__MODULE__,
    )
    @test [l.name for l in plan_weak_ep.lanes] == [:weak]
    @test plan_weak_ep.lanes[1].default_error_estimate === :weak_final
    @test plan_weak_ep.lanes[1].solve_kwargs.save_everystep === false

    # Strong :l2 lane via outputs = (:l2,) and :timeseries alias
    plan_l2 = benchmark_plan(
        prob_sde_short,
        NonstiffSDE(coverage = :core, error_mode = :strong, outputs = (:l2,), dts = [0.05, 0.025]);
        env = @__MODULE__,
    )
    @test [l.name for l in plan_l2.lanes] == [:l2]
    @test plan_l2.lanes[1].default_error_estimate === :l2
    @test plan_l2.lanes[1].error_estimates == [:l2]
    @test plan_l2.lanes[1].solve_kwargs.save_everystep === true

    plan_ts = benchmark_plan(
        prob_sde_short,
        NonstiffSDE(coverage = :core, error_mode = :strong, outputs = (:timeseries,), dts = [0.05, 0.025]);
        env = @__MODULE__,
    )
    @test [l.name for l in plan_ts.lanes] == [:l2]
    @test plan_ts.lanes[1].default_error_estimate === :l2
    @test plan_ts.lanes[1].solve_kwargs.save_everystep === true

    # Combined :endpoint + :l2 creates both lanes with distinct save_everystep kwargs
    plan_both = benchmark_plan(
        prob_sde_short,
        NonstiffSDE(coverage = :core, error_mode = :strong, outputs = (:endpoint, :l2), dts = [0.05, 0.025]);
        env = @__MODULE__,
    )
    @test [l.name for l in plan_both.lanes] == [:strong, :l2]
    @test plan_both.lanes[1].default_error_estimate === :final
    @test plan_both.lanes[1].solve_kwargs.save_everystep === false
    @test plan_both.lanes[2].default_error_estimate === :l2
    @test plan_both.lanes[2].solve_kwargs.save_everystep === true

    # Execute strong :l2 lane on analytic SDE
    l2_profile = NonstiffSDE(
        coverage = :core,
        error_mode = :strong,
        outputs = (:l2,),
        dts = [0.05, 0.025],
        abstols = [1.0e-2, 1.0e-3],
        reltols = [1.0e-2, 1.0e-3],
        numruns = 1,
        numruns_error = 2,
        exclude = [:rkmil, :sriw1, :sosri, :sra1, :sosra],
    )
    l2_report = autobenchmark(prob_sde_short, l2_profile; env = @__MODULE__, problem_name = "StrongL2SDE", rng = StableRNG(42))
    @test haskey(l2_report.lanes, :l2)
    @test all(wp -> all(isfinite, getproperty(wp.errors, :l2)), l2_report.l2.wps)
end
