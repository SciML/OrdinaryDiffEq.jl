using OrdinaryDiffEq, DiffEqDevTools, Plots, Test
using ADTypes: AutoFiniteDiff, AutoForwardDiff
using ODEProblemLibrary: prob_ode_linear, prob_ode_vanderpol_stiff
using SciMLLogging: None

ENV["GKSwstype"] = "100"

@testset "Catalog & Custom Provider Registration" begin
    cat = default_catalog(; env = @__MODULE__)
    @test !isempty(cat.specs)
    @test any(s -> s.id === :tsit5, cat.specs)
    @test any(s -> s.id === :rodas5p, cat.specs)

    # Loaded SciMLBase.alg_spec solvers are discovered regardless of env,
    # while unloaded external adapters report unavailable_reason in an empty env.
    empty_env = Module(:EmptySolverEnv)
    unavail_cat = default_catalog(; env = empty_env)
    tsit = only(s for s in unavail_cat.specs if s.id === :tsit5)
    @test tsit.unavailable_reason === nothing
    @test count(s -> s.id === :tsit5, unavail_cat.specs) == 1
    lsoda_spec = only(s for s in unavail_cat.specs if s.id === :lsoda)
    @test lsoda_spec.unavailable_reason !== nothing

    register_catalog_provider!(
        :custom_test_provider, _env -> [
            AlgorithmSpec(
                id = :custom_tsit5,
                name = "CustomTsit5",
                factory = (_ctx, _e) -> Tsit5(),
                families = (:explicit_rk,),
                provider = :custom_test_provider,
                domains = (:nonstiff,),
                coverage = :core,
            ),
        ]
    )
    try
        cat2 = default_catalog(; env = @__MODULE__)
        @test any(s -> s.id === :custom_tsit5, cat2.specs)
        core_nonstiff = catalog_specs(cat2; domain = :nonstiff, coverage = :core, external = :none)
        @test all(s -> s.coverage === :core, core_nonstiff)
    finally
        unregister_catalog_provider!(:custom_test_provider)
    end
end

@testset "NonstiffODE benchmark_plan & autobenchmark" begin
    prob = prob_ode_linear
    profile = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint, :dense),
        external = :none,
        abstols = 1.0 ./ 10.0 .^ (4:6),
        reltols = 1.0 ./ 10.0 .^ (4:6),
        numruns = 2,
    )
    plan1 = benchmark_plan(prob, profile; env = @__MODULE__, problem_name = "LinearODE")
    plan2 = benchmark_plan(prob, profile; env = @__MODULE__, problem_name = "LinearODE")
    @test plan1.fingerprint == plan2.fingerprint
    @test [l.name for l in plan1.lanes] == [:endpoint, :dense_output]
    @test occursin("BenchmarkPlan(\"LinearODE\"", repr(plan1))

    report = autobenchmark(prob, profile; env = @__MODULE__, problem_name = "LinearODE", verbose = None())
    @test report.lane_order == [:endpoint, :dense_output]
    @test report.endpoint.error_estimate == :final
    @test report.dense_output.error_estimate == :L2
    @test :L2 in available_errors(report.dense_output)
    @test haskey(report.metadata, :julia_version)
    @test haskey(report.metadata, :diffeqdevtools_version)

    views = autoplot(report)
    @test !isempty(views)
    @test any(k -> occursin("best_of_families", k), keys(views))
    @test any(k -> occursin("family_explicit_rk", k), keys(views))
    for (_k, subset) in views
        plt = plot(subset)
        @test plt !== nothing
    end

    md = report_summary_markdown(report)
    @test occursin("# Benchmark Report: LinearODE", md)
    @test occursin("Lane: `:endpoint`", md)
    @test occursin("Lane: `:dense_output`", md)
end

@testset "StiffODE autobenchmark with AD variants and failure tracking" begin
    prob = prob_ode_vanderpol_stiff
    sol = solve(prob, Rodas5P(); abstol = 1.0e-10, reltol = 1.0e-10)
    ref = TestSolution(sol)

    # First verify normal StiffODE execution with AD variants
    profile = StiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        ad_backends = [AutoForwardDiff(), AutoFiniteDiff()],
        abstols = [1.0e-4, 1.0e-6],
        reltols = [1.0e-4, 1.0e-6],
        numruns = 2,
    )
    report = autobenchmark(
        prob, profile; reference = ref, env = @__MODULE__, problem_name = "VanDerPol", verbose = None()
    )
    @test :endpoint in report.lane_order
    @test :autodiff_variants in report.lane_order
    @test any(s -> :autodiff_forwarddiff in s[:tags], report.autodiff_variants.setups)
    @test any(s -> :autodiff_finitediff in s[:tags], report.autodiff_variants.setups)
    @test length(plot_views(report)) >= 2

    # Verify failed/maxiters-exhausted tolerances surface in report.failures & failure_table
    tight_profile = StiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-3, 1.0e-12],
        reltols = [1.0e-3, 1.0e-12],
        numruns = 1,
        maxiters = 5,
    )
    fail_report = autobenchmark(
        prob, tight_profile; reference = ref, env = @__MODULE__, problem_name = "VanDerPolFail", verbose = None()
    )
    @test !isempty(fail_report.failures)
    @test occursin("| Lane | Algorithm |", failure_table(fail_report))
end

@testset "Exclusion reporting when reference missing or external disabled" begin
    f_nonanalytic(u, p, t) = -u
    prob = ODEProblem(f_nonanalytic, [1.0], (0.0, 1.0))
    @test_throws ArgumentError benchmark_plan(prob, NonstiffODE(); env = @__MODULE__)

    sol = solve(prob, Tsit5(); abstol = 1.0e-12, reltol = 1.0e-12)
    profile = NonstiffODE(
        coverage = :comprehensive,
        outputs = (:endpoint,),
        external = :available,
        abstols = [1.0e-5, 1.0e-7],
        reltols = [1.0e-4, 1.0e-6],
        numruns = 1,
    )
    plan = benchmark_plan(prob, profile; reference = sol, env = @__MODULE__)
    # Any external providers not loaded in this test env appear explicitly in plan.skipped
    @test any(d -> d.spec_id === :lsoda, plan.skipped)
    report = execute_plan(plan; verbose = None())
    @test occursin("lsoda", exclusion_table(report))

    # external = :none excludes external providers even if loaded in the session
    no_ext_plan = benchmark_plan(
        prob,
        NonstiffODE(
            coverage = :comprehensive,
            outputs = (:endpoint,),
            external = :none,
            abstols = [1.0e-5, 1.0e-7],
            reltols = [1.0e-4, 1.0e-6],
            numruns = 1,
        );
        reference = sol,
        env = @__MODULE__,
    )
    @test all(d.provider === :ordinarydiffeq for d in no_ext_plan.dispositions if d.included)
end

struct _DummyCatalogAlg <: OrdinaryDiffEq.SciMLBase.AbstractODEAlgorithm end
OrdinaryDiffEq.SciMLBase.alg_spec(::Type{<:_DummyCatalogAlg}) =
    OrdinaryDiffEq.SciMLBase.ODEAlgSpec(
    id = :dummy_scimlbase_alg,
    name = "DummySciMLBaseAlg",
    provider = :custom_scimlbase,
    families = (:explicit_rk,),
    domains = (:nonstiff,),
    coverage = :core,
    dense = true,
    static = false,
)

struct _DummyNonODESpec <: OrdinaryDiffEq.SciMLBase.AbstractAlgSpec end
struct _DummyNonODEAlg <: OrdinaryDiffEq.SciMLBase.AbstractNonlinearAlgorithm end
OrdinaryDiffEq.SciMLBase.alg_spec(::Type{<:_DummyNonODEAlg}) = _DummyNonODESpec()

@testset "SciMLBase.alg_spec Co-located Traits" begin
    tsit_spec = OrdinaryDiffEq.SciMLBase.alg_spec(Tsit5)
    @test tsit_spec isa OrdinaryDiffEq.SciMLBase.ODEAlgSpec
    @test tsit_spec.id === :tsit5
    @test OrdinaryDiffEq.SciMLBase.alg_spec(Tsit5()) == tsit_spec
    @test OrdinaryDiffEq.SciMLBase.alg_spec(prob_ode_linear, Tsit5()) == tsit_spec
    @test OrdinaryDiffEq.SciMLBase.alg_spec(FBDF).id === :fbdf
    @test OrdinaryDiffEq.SciMLBase.alg_spec(FBDF()).id === :fbdf
    @test OrdinaryDiffEq.SciMLBase.alg_spec(FBDF).autodiff === true
    @test OrdinaryDiffEq.SciMLBase.alg_spec(Vern7).static === true
    @test OrdinaryDiffEq.SciMLBase.alg_spec(Rodas5P).domains == (:stiff,)

    cat_trait = default_catalog(; env = @__MODULE__)
    dummy = only(s for s in cat_trait.specs if s.id === :dummy_scimlbase_alg)
    @test dummy.provider === :custom_scimlbase
    @test dummy.coverage === :core
    @test dummy.factory(nothing, @__MODULE__) isa _DummyCatalogAlg
    # Non-ODE AbstractAlgSpec subtypes are ignored cleanly by the ODE catalog
    @test !any(s -> s.id === :_dummynonodealg, cat_trait.specs)
end

@testset "Out-of-place-only ODEAlgSpec (inplace = false), SDC, and extra_setups :lanes" begin
    using OrdinaryDiffEqSIMDRK: MER5v2
    using OrdinaryDiffEqSDC: SDC
    using LinearAlgebra: mul!
    using StaticArrays: SA

    @test OrdinaryDiffEq.SciMLBase.alg_spec(MER5v2).inplace === false
    @test OrdinaryDiffEq.SciMLBase.alg_spec(MER5v2).static === true
    sdc_specs = OrdinaryDiffEq.SciMLBase.alg_spec(SDC)
    @test sdc_specs isa Tuple
    @test length(sdc_specs) == 2

    f_iip(du, u, p, t) = (du[1] = -u[1]; nothing)
    f_oop(u, p, t) = -u
    prob_iip = ODEProblem(f_iip, [1.0], (0.0, 1.0))
    prob_static = ODEProblem{false}(f_oop, SA[1.0], (0.0, 1.0))
    sol_iip = solve(prob_iip, Tsit5(); abstol = 1.0e-12, reltol = 1.0e-12)
    sol_static = solve(prob_static, Tsit5(); abstol = 1.0e-12, reltol = 1.0e-12)

    # Without static_prob, inplace = false solver (MER5v2) is skipped on an in-place problem
    plan_no_static = benchmark_plan(
        prob_iip,
        NonstiffODE(
            coverage = :comprehensive,
            outputs = (:endpoint,),
            external = :none,
            include_simd = true,
            include_sdc = true,
            abstols = [1.0e-5, 1.0e-6],
            reltols = [1.0e-3, 1.0e-4],
            numruns = 1,
        );
        reference = sol_iip,
        env = @__MODULE__,
    )
    mer_disp = only(d for d in plan_no_static.skipped if d.spec_id === :mer5v2)
    @test occursin("in-place", mer_disp.reason)
    @test any(d -> d.spec_id === :sdc_fe_4_4 && d.included, plan_no_static.dispositions)
    @test any(d -> d.spec_id === :sdc_fe_4_7 && d.included, plan_no_static.dispositions)

    # With static_prob, MER5v2 runs ONLY as prob_choice == 2 ("MER5v2 Static")
    extra = [
        Dict{Symbol, Any}(
            :alg => Tsit5(),
            :name => "EndpointOnlyExtra",
            :tags => [:ordinarydiffeq, :explicit_rk],
            :lanes => (:endpoint,),
        ),
    ]
    plan_with_static = benchmark_plan(
        prob_iip,
        NonstiffODE(
            coverage = :comprehensive,
            outputs = (:endpoint, :dense),
            external = :none,
            include_static = true,
            include_simd = true,
            abstols = [1.0e-5, 1.0e-6],
            reltols = [1.0e-3, 1.0e-4],
            numruns = 1,
        );
        static_prob = prob_static,
        reference = [sol_iip, sol_static],
        dense_reference = [sol_iip, sol_static],
        extra_setups = extra,
        env = @__MODULE__,
    )
    ep_lane = only(l for l in plan_with_static.lanes if l.name === :endpoint)
    dense_lane = only(l for l in plan_with_static.lanes if l.name === :dense_output)
    mer_setups = [s for s in ep_lane.setups if occursin("MER5v2", get(s, :name, ""))]
    @test length(mer_setups) == 1
    @test mer_setups[1][:name] == "MER5v2 Static"
    @test mer_setups[1][:prob_choice] == 2
    @test any(s -> get(s, :name, "") == "EndpointOnlyExtra", ep_lane.setups)
    @test !any(s -> get(s, :name, "") == "EndpointOnlyExtra", dense_lane.setups)
end


struct _DummyNoMMStiffAlg <: OrdinaryDiffEq.SciMLBase.AbstractODEAlgorithm end
OrdinaryDiffEq.SciMLBase.alg_spec(::Type{<:_DummyNoMMStiffAlg}) =
    OrdinaryDiffEq.SciMLBase.ODEAlgSpec(
    id = :dummy_no_mm_stiff,
    name = "DummyNoMMStiff",
    provider = :ordinarydiffeq,
    families = (:stabilized_rk,),
    domains = (:stiff,),
    coverage = :comprehensive,
    mass_matrix = false,
)

struct _DummyUnspecifiedMMStiffAlg <: OrdinaryDiffEq.SciMLBase.AbstractODEAlgorithm end
OrdinaryDiffEq.SciMLBase.alg_spec(::Type{<:_DummyUnspecifiedMMStiffAlg}) =
    OrdinaryDiffEq.SciMLBase.ODEAlgSpec(
    id = :dummy_unspecified_mm_stiff,
    name = "DummyUnspecifiedMMStiff",
    provider = :ordinarydiffeq,
    families = (:stabilized_rk,),
    domains = (:stiff,),
    coverage = :comprehensive,
)

@testset "Review regressions: mass_matrix, static references, dense validation, min time, docstrings" begin
    using OrdinaryDiffEqFIRK: RadauIIA5
    using LinearAlgebra: mul!
    using StaticArrays: SA

    # 1. default_catalog docstring is attached to default_catalog
    @test occursin("AlgorithmCatalog", string(@doc default_catalog))
    @test occursin("benchmark_plan(", string(@doc benchmark_plan))

    # 2. mass_matrix semantics: explicit true included, nothing/false excluded on mass-matrix ODEs
    @test OrdinaryDiffEq.SciMLBase.alg_spec(Rodas5P).mass_matrix === true
    @test OrdinaryDiffEq.SciMLBase.alg_spec(FBDF).mass_matrix === true
    @test OrdinaryDiffEq.SciMLBase.alg_spec(RadauIIA5).mass_matrix === true
    @test OrdinaryDiffEq.SciMLBase.alg_spec(Tsit5).mass_matrix === nothing
    mm_f = ODEFunction((du, u, p, t) -> (du[1] = -u[1]; du[2] = u[1] - u[2]; nothing); mass_matrix = [1.0 0.0; 0.0 0.0])
    mm_prob = ODEProblem(mm_f, [1.0, 1.0], (0.0, 1.0))
    mm_sol = solve(mm_prob, Rodas5P(); abstol = 1.0e-10, reltol = 1.0e-10)
    mm_plan = benchmark_plan(
        mm_prob,
        StiffODE(
            coverage = :comprehensive,
            outputs = (:endpoint,),
            external = :none,
            abstols = [1.0e-4],
            reltols = [1.0e-4],
            numruns = 1,
        );
        reference = mm_sol,
        env = @__MODULE__,
    )
    @test any(d -> d.spec_id === :rodas5p && d.included, mm_plan.dispositions)
    @test any(d -> d.spec_id === :fbdf && d.included, mm_plan.dispositions)
    @test any(d -> d.spec_id === :radauiia5 && d.included, mm_plan.dispositions)
    @test any(d -> d.spec_id === :dummy_no_mm_stiff && !d.included && occursin("does not support mass matrices", d.reason), mm_plan.skipped)
    @test any(d -> d.spec_id === :dummy_unspecified_mm_stiff && !d.included && occursin("does not declare mass-matrix support", d.reason), mm_plan.skipped)

    # 3. static_prob with analytic ODE (reference = nothing) and with single shared ODESolution
    f_ana_iip = ODEFunction(
        (du, u, p, t) -> (du[1] = -u[1]; nothing);
        analytic = (u0, p, t) -> u0 .* exp(-t),
    )
    f_ana_oop = ODEFunction(
        (u, p, t) -> -u;
        analytic = (u0, p, t) -> u0 * exp(-t),
    )
    prob_ana_iip = ODEProblem(f_ana_iip, [1.0], (0.0, 1.0))
    prob_ana_static = ODEProblem{false}(f_ana_oop, SA[1.0], (0.0, 1.0))
    ana_report = autobenchmark(
        prob_ana_iip,
        NonstiffODE(
            coverage = :core,
            outputs = (:endpoint,),
            external = :none,
            include_static = true,
            abstols = [1.0e-4, 1.0e-6],
            reltols = [1.0e-4, 1.0e-6],
            numruns = 1,
        );
        static_prob = prob_ana_static,
        env = @__MODULE__,
        verbose = None(),
    )
    @test any(wp -> occursin("Static", wp.name), ana_report.endpoint.wps)

    f_iip(du, u, p, t) = (du[1] = -u[1]; nothing)
    f_oop(u, p, t) = -u
    prob_iip = ODEProblem(f_iip, [1.0], (0.0, 1.0))
    prob_static = ODEProblem{false}(f_oop, SA[1.0], (0.0, 1.0))
    sol_shared = solve(prob_iip, Tsit5(); abstol = 1.0e-12, reltol = 1.0e-12)
    shared_report = autobenchmark(
        prob_iip,
        NonstiffODE(
            coverage = :core,
            outputs = (:endpoint,),
            external = :none,
            include_static = true,
            abstols = [1.0e-4, 1.0e-6],
            reltols = [1.0e-4, 1.0e-6],
            numruns = 1,
        );
        static_prob = prob_static,
        reference = sol_shared,
        env = @__MODULE__,
        verbose = None(),
    )
    @test any(wp -> occursin("Static", wp.name), shared_report.endpoint.wps)
    @test_throws ArgumentError DiffEqDevTools._build_lane_appxsol([prob_iip, prob_static], [sol_shared])

    # 4. Non-interpolating reference rejected when :dense lane is requested
    sol_nodense = solve(prob_iip, Tsit5(); abstol = 1.0e-12, reltol = 1.0e-12, save_everystep = false)
    @test_throws ArgumentError benchmark_plan(
        prob_iip,
        NonstiffODE(coverage = :core, outputs = (:endpoint, :dense), external = :none);
        reference = sol_nodense,
        env = @__MODULE__,
    )
    @test_throws ArgumentError benchmark_plan(
        prob_iip,
        NonstiffODE(coverage = :core, outputs = (:endpoint, :dense), external = :none);
        reference = TestSolution(sol_nodense),
        env = @__MODULE__,
    )

    # 5. report_summary_markdown Min time (s) reports minimum usable time, not time at best error
    wp_synth = WorkPrecision(
        prob_iip,
        [1.0e-4, 1.0e-6],
        [1.0e-4, 1.0e-6],
        DiffEqDevTools.StructArrays.StructArray((final = [1.0e-3, 1.0e-8],)),
        [0.012, 0.456],
        nothing,
        [nothing, nothing],
        "SynthAlg",
        :final,
        2,
        [:explicit_rk],
    )
    wpset_synth = WorkPrecisionSet([wp_synth], 1, [1.0e-4, 1.0e-6], [1.0e-4, 1.0e-6], prob_iip, Dict[], ["SynthAlg"], :final, 1, [:final])
    plan_synth = benchmark_plan(
        prob_iip,
        NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        reference = sol_shared,
        env = @__MODULE__,
    )
    rep_synth = BenchmarkReport(
        plan_synth,
        Dict(:endpoint => wpset_synth),
        [:endpoint],
        BenchmarkFailure[],
        CandidateDisposition[],
        Dict{Symbol, Any}(),
        plan_synth.fingerprint,
    )
    md_synth = report_summary_markdown(rep_synth)
    @test occursin("| SynthAlg | 2/2 | 1e-08 | 0.012 |", md_synth)
end


@testset "Astra review regressions: diagonal vs non-diagonal mass matrices and per-problem dense refs" begin
    using LinearAlgebra: mul!
    using StaticArrays: SA

    # 1. Diagonal vs non-diagonal mass matrix execution
    M_diag = [2.0 0.0; 0.0 1.0]
    M_full = [2.0 0.25; 0.25 1.0]
    f_diag = ODEFunction(
        (du, u, p, t) -> (mul!(du, M_diag, u); du .*= -1; nothing);
        mass_matrix = M_diag,
        analytic = (u0, p, t) -> u0 .* exp(-t),
    )
    f_full = ODEFunction(
        (du, u, p, t) -> (mul!(du, M_full, u); du .*= -1; nothing);
        mass_matrix = M_full,
        analytic = (u0, p, t) -> u0 .* exp(-t),
    )
    prob_diag = ODEProblem(f_diag, [1.0, 2.0], (0.0, 1.0))
    prob_full = ODEProblem(f_full, [1.0, 2.0], (0.0, 1.0))

    stiff_prof = StiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-5, 1.0e-7],
        reltols = [1.0e-5, 1.0e-7],
        numruns = 1,
    )
    ctx_diag = benchmark_context(prob_diag, stiff_prof; env = @__MODULE__)
    ctx_full = benchmark_context(prob_full, stiff_prof; env = @__MODULE__)
    @test ctx_diag.has_mass_matrix && ctx_diag.mass_matrix_structure === :diagonal
    @test ctx_full.has_mass_matrix && ctx_full.mass_matrix_structure === :general

    # Diagonal mass matrix retains Rosenbrock23 and Rodas5P and runs cleanly
    rep_diag = autobenchmark(prob_diag, stiff_prof; env = @__MODULE__, verbose = None())
    @test any(d -> d.spec_id === :rosenbrock23 && d.included, rep_diag.plan.dispositions)
    @test any(d -> d.spec_id === :rodas5p && d.included, rep_diag.plan.dispositions)
    @test isempty(rep_diag.failures)

    # Non-diagonal mass matrix skips Rosenbrock23 & TRBDF2 with reason and runs Rodas5P cleanly
    rep_full = autobenchmark(prob_full, stiff_prof; env = @__MODULE__, verbose = None())
    @test any(d -> d.spec_id === :rodas5p && d.included, rep_full.plan.dispositions)
    @test any(d -> d.spec_id === :rosenbrock23 && !d.included && occursin("diagonal", d.reason), rep_full.plan.skipped)
    @test any(d -> d.spec_id === :trbdf2 && !d.included && occursin("diagonal", d.reason), rep_full.plan.skipped)
    @test isempty(rep_full.failures)
    rodas_wp = only(wp for wp in rep_full.endpoint.wps if wp.name == "Rodas5P")
    @test all(isfinite, rodas_wp.errors.final)
    @test minimum(rodas_wp.errors.final) < 1.0e-5

    # 2. Mixed per-problem dense reference: [dense_sol, nothing] with analytic static variant
    f_num_iip(du, u, p, t) = (du[1] = -u[1]; nothing)
    f_ana_oop = ODEFunction((u, p, t) -> -u; analytic = (u0, p, t) -> u0 * exp(-t))
    prob_num = ODEProblem(f_num_iip, [1.0], (0.0, 1.0))
    prob_ana_s = ODEProblem{false}(f_ana_oop, SA[1.0], (0.0, 1.0))
    sol_num_dense = solve(prob_num, Tsit5(); abstol = 1.0e-12, reltol = 1.0e-12)
    mixed_rep = autobenchmark(
        prob_num,
        NonstiffODE(
            coverage = :core,
            outputs = (:dense,),
            external = :none,
            include_static = true,
            abstols = [1.0e-7],
            reltols = [1.0e-7],
            numruns = 1,
        );
        static_prob = prob_ana_s,
        reference = [sol_num_dense, nothing],
        env = @__MODULE__,
        verbose = None(),
    )
    @test isempty(mixed_rep.failures)
    tsit_wps = [wp for wp in mixed_rep.dense_output.wps if occursin("Tsit5", wp.name)]
    @test length(tsit_wps) == 2
    @test all(wp -> isfinite(wp.errors.L2[1]) && wp.errors.L2[1] < 1.0e-6, tsit_wps)

    # 3. Explicit non-dense numerical reference on an analytic problem:
    #    endpoint succeeds, dense throws ArgumentError, interpolating dense_reference succeeds
    f_ana_iip = ODEFunction(
        (du, u, p, t) -> (du[1] = -u[1]; nothing);
        analytic = (u0, p, t) -> u0 .* exp(-t),
    )
    prob_ana = ODEProblem(f_ana_iip, [1.0], (0.0, 1.0))
    sol_ana_nodense = solve(prob_ana, Tsit5(); abstol = 1.0e-12, reltol = 1.0e-12, save_everystep = false)
    sol_ana_dense = solve(prob_ana, Tsit5(); abstol = 1.0e-12, reltol = 1.0e-12)

    ep_only = autobenchmark(
        prob_ana,
        NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, abstols = [1.0e-5], reltols = [1.0e-5], numruns = 1);
        reference = sol_ana_nodense,
        env = @__MODULE__,
        verbose = None(),
    )
    @test isempty(ep_only.failures)
    @test_throws ArgumentError benchmark_plan(
        prob_ana,
        NonstiffODE(coverage = :core, outputs = (:dense,), external = :none);
        reference = sol_ana_nodense,
        env = @__MODULE__,
    )
    dense_ok = autobenchmark(
        prob_ana,
        NonstiffODE(coverage = :core, outputs = (:dense,), external = :none, abstols = [1.0e-6], reltols = [1.0e-6], numruns = 1);
        reference = sol_ana_nodense,
        dense_reference = sol_ana_dense,
        env = @__MODULE__,
        verbose = None(),
    )
    @test isempty(dense_ok.failures)
end

@testset "UniformScaling mass matrix classification" begin
    using LinearAlgebra: Diagonal, I
    using SciMLLogging: None

    rhs! = (du, u, p, t) -> begin
        du[1] = -u[1]
        du[2] = -2.0 * u[2]
        nothing
    end
    prob_us = ODEProblem(ODEFunction(rhs!; mass_matrix = 2.0I), [1.0, 2.0], (0.0, 1.0))
    prob_diag = ODEProblem(ODEFunction(rhs!; mass_matrix = Diagonal([2.0, 2.0])), [1.0, 2.0], (0.0, 1.0))

    prof = StiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
    )
    ctx_us = benchmark_context(prob_us, prof; env = @__MODULE__)
    ctx_diag = benchmark_context(prob_diag, prof; env = @__MODULE__)
    @test ctx_us.has_mass_matrix
    @test ctx_us.mass_matrix_structure === :diagonal
    @test ctx_diag.mass_matrix_structure === :diagonal

    ref_us = solve(prob_us, Rodas5P(); abstol = 1.0e-12, reltol = 1.0e-12)
    ref_diag = solve(prob_diag, Rodas5P(); abstol = 1.0e-12, reltol = 1.0e-12)

    plan_us = benchmark_plan(prob_us, prof; reference = ref_us, env = @__MODULE__)
    plan_diag = benchmark_plan(prob_diag, prof; reference = ref_diag, env = @__MODULE__)
    us_ids = Set(plan_us.lanes[1].spec_ids)
    diag_ids = Set(plan_diag.lanes[1].spec_ids)
    @test :trbdf2 in us_ids
    @test :rosenbrock23 in us_ids
    @test :trbdf2 in diag_ids
    @test :rosenbrock23 in diag_ids
    rep_us = autobenchmark(prob_us, prof; reference = ref_us, env = @__MODULE__, verbose = None())
    rep_diag = autobenchmark(prob_diag, prof; reference = ref_diag, env = @__MODULE__, verbose = None())
    @test isempty(rep_us.failures)
    @test isempty(rep_diag.failures)

    for nm in ("TRBDF2", "Rosenbrock23")
        wp_u = only([wp for wp in rep_us.endpoint.wps if wp.name == nm])
        wp_d = only([wp for wp in rep_diag.endpoint.wps if wp.name == nm])
        @test isfinite(wp_u.errors.final[1]) && wp_u.errors.final[1] < 1.0e-3
        @test isfinite(wp_d.errors.final[1]) && wp_d.errors.final[1] < 1.0e-3
        @test isapprox(wp_u.errors.final[1], wp_d.errors.final[1]; rtol = 1.0e-2, atol = 1.0e-10)
    end
end
