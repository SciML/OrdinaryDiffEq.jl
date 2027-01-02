using OrdinaryDiffEq, DiffEqDevTools, Plots, Test
import LinearSolve
import SparseArrays
using ADTypes: AutoFiniteDiff, AutoForwardDiff
using ODEProblemLibrary: prob_ode_linear, prob_ode_vanderpol_stiff
using SciMLLogging: None
using StaticArrays: SA
import OrdinaryDiffEqCore
import OrdinaryDiffEqExtrapolation
import OrdinaryDiffEqSDC

module _MockSundials
    struct ARKODE
        order::Int
        etable::Any
        itable::Any
    end
end
SciMLBase.alg_order(::_MockSundials.ARKODE) = 5

struct _UnavailableStochasticSolver <: SciMLBase.AbstractSDEAlgorithm end
if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :SDEAlgSpec)
    SciMLBase.alg_spec(::Type{<:_UnavailableStochasticSolver}) =
        SciMLBase.SDEAlgSpec(
        id = :unavailable_empty_noise_sde,
        noise_types = (),
        domains = (:weak, :nonstiff),
        coverage = :comprehensive,
        applicable = ctx -> false,
    )
end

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
    @test !any(k -> occursin("best_of_families", k), keys(views))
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

    # 6. report_summary_markdown uses length(wp.times), not wp.N (which counts setups for SDEs)
    wp_stoch = WorkPrecision(
        prob_iip,
        [1.0e-2, 1.0e-3, 1.0e-4],
        [1.0e-2, 1.0e-3, 1.0e-4],
        DiffEqDevTools.StructArrays.StructArray((final = [1.0e-2, NaN, 1.0e-4],)),
        [0.1, 0.2, 0.3],
        nothing,
        [nothing, nothing, nothing],
        "StochAlg",
        :final,
        5,
        [:sde],
    )
    wp_stoch_empty = WorkPrecision(
        prob_iip,
        [1.0e-2, 1.0e-3, 1.0e-4],
        [1.0e-2, 1.0e-3, 1.0e-4],
        DiffEqDevTools.StructArrays.StructArray((final = [NaN, NaN, NaN],)),
        [0.1, 0.2, 0.3],
        nothing,
        [nothing, nothing, nothing],
        "EmptyStochAlg",
        :final,
        5,
        [:sde],
    )
    wpset_stoch = WorkPrecisionSet(
        [wp_stoch, wp_stoch_empty], 2,
        [1.0e-2, 1.0e-3, 1.0e-4], [1.0e-2, 1.0e-3, 1.0e-4],
        prob_iip, Dict[], ["StochAlg", "EmptyStochAlg"], :final, 2, [:final],
    )
    rep_stoch = BenchmarkReport(
        plan_synth,
        Dict(:endpoint => wpset_stoch),
        [:endpoint],
        BenchmarkFailure[],
        CandidateDisposition[],
        Dict{Symbol, Any}(),
        plan_synth.fingerprint,
    )
    md_stoch = report_summary_markdown(rep_stoch)
    @test occursin("| StochAlg | 2/3 | 0.0001 | 0.1 |", md_stoch)
    @test occursin("| EmptyStochAlg | 0/3 | — | — |", md_stoch)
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


@testset "Astra round-4 regressions: external fallbacks, identity mass matrices, lane refs, dispositions & budget fingerprint" begin
    using LinearAlgebra: Diagonal, I
    using SciMLLogging: None
    using StaticArrays: SA

    # 1 & 2. External fallback mass-matrix gating and IRKGL16 supports_dense = false
    fake_ext_mod = Module(:_FakeExtFallbackEnv)
    Core.eval(fake_ext_mod, :(using OrdinaryDiffEq))
    Core.eval(
        fake_ext_mod,
        :(
            module Sundials
            struct CVODE_Adams end
            struct CVODE_BDF end
            end
        ),
    )
    Core.eval(
        fake_ext_mod,
        :(
            module IRKGaussLegendre
            struct IRKGL16
                simd::Bool
            end
            IRKGL16(; simd::Bool = false) = IRKGL16(simd)
            end
        ),
    )
    Core.eval(fake_ext_mod, :(using .Sundials: CVODE_Adams, CVODE_BDF))
    Core.eval(fake_ext_mod, :(using .IRKGaussLegendre: IRKGL16))

    f_lin_iip! = (du, u, p, t) -> (du[1] = -u[1]; du[2] = -2.0 * u[2]; nothing)
    prob_id = ODEProblem(
        ODEFunction(f_lin_iip!; analytic = (u0, p, t) -> [u0[1] * exp(-t), u0[2] * exp(-2.0 * t)]),
        [1.0, 2.0],
        (0.0, 1.0),
    )
    prob_mm_diag = ODEProblem(
        ODEFunction(f_lin_iip!; mass_matrix = Diagonal([2.0, 2.0])),
        [1.0, 2.0],
        (0.0, 1.0),
    )
    ref_mm_diag = solve(prob_mm_diag, Rodas5P(); abstol = 1.0e-12, reltol = 1.0e-12)

    # Stiff non-identity mass matrix excludes CVODE_BDF with mass-matrix reason, while identity control admits it
    stiff_ext_prof = StiffODE(
        coverage = :recommended,
        outputs = (:endpoint,),
        external = :available,
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
    )
    stiff_mm_plan = benchmark_plan(prob_mm_diag, stiff_ext_prof; reference = ref_mm_diag, env = fake_ext_mod)
    @test !(:cvode_bdf in stiff_mm_plan.lanes[1].spec_ids)
    cvode_mm_skip = only([d for d in stiff_mm_plan.skipped if d.spec_id === :cvode_bdf])
    @test !cvode_mm_skip.included
    @test occursin("mass", lowercase(cvode_mm_skip.reason))
    stiff_mm_rep = execute_plan(stiff_mm_plan; verbose = None())
    @test isempty(stiff_mm_rep.failures)
    @test any(wp -> wp.name == "Rodas5P" && isfinite(wp.errors.final[1]), stiff_mm_rep.endpoint.wps)

    stiff_id_plan = benchmark_plan(prob_id, stiff_ext_prof; env = fake_ext_mod)
    @test :cvode_bdf in stiff_id_plan.lanes[1].spec_ids

    # Nonstiff non-identity mass matrix excludes CVODE_Adams and both IRKGL16 fallbacks; identity control admits them
    nonstiff_ext_prof = NonstiffODE(
        coverage = :comprehensive,
        outputs = (:endpoint, :dense),
        external = :available,
        include_simd = true,
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
    )
    ns_mm_plan = benchmark_plan(prob_mm_diag, nonstiff_ext_prof; reference = ref_mm_diag, env = fake_ext_mod)
    for bad_id in (:cvode_adams, :irkgl16, :irkgl16_simd)
        d = only([x for x in ns_mm_plan.dispositions if x.spec_id === bad_id])
        @test !d.included
        @test occursin("mass", lowercase(d.reason))
    end

    # Identity endpoint+dense retains IRKGL16 in endpoint lane and skips it in dense_output lane
    ns_id_plan = benchmark_plan(prob_id, nonstiff_ext_prof; env = fake_ext_mod)
    ep_lane = only([l for l in ns_id_plan.lanes if l.name === :endpoint])
    dense_lane = only([l for l in ns_id_plan.lanes if l.name === :dense_output])
    @test :cvode_adams in ep_lane.spec_ids
    @test :irkgl16 in ep_lane.spec_ids
    @test :irkgl16_simd in ep_lane.spec_ids
    @test !(:irkgl16 in dense_lane.spec_ids)
    @test !(:irkgl16_simd in dense_lane.spec_ids)
    @test any(d -> d.spec_id === :irkgl16 && occursin("dense", lowercase(d.reason)), ns_id_plan.skipped)
    @test any(d -> d.spec_id === :irkgl16_simd && occursin("dense", lowercase(d.reason)), ns_id_plan.skipped)

    # Dense-only profile marks IRKGL16 as included = false in dispositions and produces finite :L2 for compatible solvers
    dense_only_ext = NonstiffODE(
        coverage = :comprehensive,
        outputs = (:dense,),
        external = :available,
        include_simd = true,
        exclude = [:dummy_scimlbase_alg],
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
    )
    ns_dense_only_plan = benchmark_plan(prob_id, dense_only_ext; env = fake_ext_mod)
    for id_sym in (:irkgl16, :irkgl16_simd)
        d = only([x for x in ns_dense_only_plan.dispositions if x.spec_id === id_sym])
        @test !d.included
        @test occursin("dense", lowercase(d.reason))
    end
    ns_dense_only_rep = execute_plan(ns_dense_only_plan; verbose = None())
    @test isempty(ns_dense_only_rep.failures)
    @test any(wp -> wp.name == "Tsit5" && isfinite(wp.errors.L2[1]), ns_dense_only_rep.dense_output.wps)

    # 3. Equivalent identity mass matrix representations select identical nonstiff algorithms and match errors
    id_mats = (I, 1.0I, Diagonal(ones(2)), Matrix{Float64}(I, 2, 2))
    ns_core_prof = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-6],
        reltols = [1.0e-6],
        numruns = 1,
    )
    ref_ids = nothing
    ref_tsit_err = nothing
    for M in id_mats
        pM = ODEProblem(
            ODEFunction(f_lin_iip!; mass_matrix = M, analytic = (u0, p, t) -> [u0[1] * exp(-t), u0[2] * exp(-2.0 * t)]),
            [1.0, 2.0],
            (0.0, 1.0),
        )
        ctxM = benchmark_context(pM, ns_core_prof; env = @__MODULE__)
        @test !ctxM.has_mass_matrix
        @test ctxM.mass_matrix_structure === :none
        plM = benchmark_plan(pM, ns_core_prof; env = @__MODULE__)
        @test !isempty(plM.lanes)
        idsM = plM.lanes[1].spec_ids
        @test :tsit5 in idsM
        if ref_ids === nothing
            ref_ids = idsM
        else
            @test idsM == ref_ids
        end
        repM = execute_plan(plM; verbose = None())
        @test isempty(repM.failures)
        tsit_wp = only([wp for wp in repM.endpoint.wps if wp.name == "Tsit5"])
        @test isfinite(tsit_wp.errors.final[1]) && tsit_wp.errors.final[1] < 1.0e-5
        if ref_tsit_err === nothing
            ref_tsit_err = tsit_wp.errors.final[1]
        else
            @test isapprox(tsit_wp.errors.final[1], ref_tsit_err; rtol = 1.0e-6, atol = 1.0e-12)
        end
    end

    # 4. Dense-only benchmark with dense_reference (no reference) succeeds; nonanalytic static variant missing ref throws at plan time
    prob_nonana = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    ref_dense_only = solve(prob_nonana, Tsit5(); abstol = 1.0e-12, reltol = 1.0e-12)
    rep_dense_kw = autobenchmark(
        prob_nonana,
        NonstiffODE(coverage = :core, outputs = (:dense,), external = :none, abstols = [1.0e-6], reltols = [1.0e-6], numruns = 1);
        dense_reference = ref_dense_only,
        env = @__MODULE__,
        verbose = None(),
    )
    @test isempty(rep_dense_kw.failures)
    tsit_d = only([wp for wp in rep_dense_kw.dense_output.wps if wp.name == "Tsit5"])
    @test isfinite(tsit_d.errors.L2[1]) && tsit_d.errors.L2[1] < 1.0e-5

    prob_nonana_static = ODEProblem((u, p, t) -> SA[-u[1], -2.0 * u[2]], SA[1.0, 2.0], (0.0, 1.0))
    @test_throws ArgumentError benchmark_plan(
        prob_id,
        NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, include_static = true);
        static_prob = prob_nonana_static,
        env = @__MODULE__,
    )

    # 5. Unscheduled OOP-only candidate (MER5v2 with in-place primary + static_prob + include_static=false) is marked skipped
    using OrdinaryDiffEqSIMDRK: MER5v2
    prof_no_static_simd = NonstiffODE(
        coverage = :comprehensive,
        outputs = (:endpoint,),
        external = :none,
        include_static = false,
        include_simd = true,
    )
    pl_no_static = benchmark_plan(prob_id, prof_no_static_simd; static_prob = prob_nonana_static, env = @__MODULE__)
    mer_disp = only([d for d in pl_no_static.dispositions if d.spec_id === :mer5v2])
    @test !mer_disp.included
    @test any(d -> d.spec_id === :mer5v2 && !d.included, pl_no_static.skipped)
    @test !(:mer5v2 in pl_no_static.lanes[1].spec_ids)

    # 6. Budget fields (numruns, maxiters, timeout) affect plan fingerprint
    fp_base = benchmark_plan(prob_id, NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, numruns = 1, maxiters = 10000, timeout = nothing); env = @__MODULE__).fingerprint
    fp_same = benchmark_plan(prob_id, NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, numruns = 1, maxiters = 10000, timeout = nothing); env = @__MODULE__).fingerprint
    fp_runs = benchmark_plan(prob_id, NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, numruns = 12, maxiters = 10000, timeout = nothing); env = @__MODULE__).fingerprint
    fp_iters = benchmark_plan(prob_id, NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, numruns = 1, maxiters = 5000, timeout = nothing); env = @__MODULE__).fingerprint
    fp_tout = benchmark_plan(prob_id, NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, numruns = 1, maxiters = 10000, timeout = 30.0); env = @__MODULE__).fingerprint
    @test fp_base == fp_same
    @test fp_runs != fp_base
    @test fp_iters != fp_base
    @test fp_tout != fp_base
end


@testset "Astra round-5 regressions: explicit identity dense gating, ODEInterface UniformScaling, docstrings, setup ID fingerprint" begin
    using LinearAlgebra: Diagonal, I
    using SciMLLogging: None

    # 1. Explicit identity matrices (Diagonal(ones(2)), Matrix(I, 2, 2)) keep Tsit5 in :endpoint
    #    while skipping incompatible non-mass-matrix dense interpolants so Rodas5P dense succeeds.
    f_id! = (du, u, p, t) -> (du .= -u; nothing)
    ana_id = (u0, p, t) -> u0 .* exp(-t)
    id_mats = (I, 1.0I, Diagonal(ones(2)), Matrix{Float64}(I, 2, 2))
    for M in id_mats
        prob_m = ODEProblem(ODEFunction(f_id!; mass_matrix = M, analytic = ana_id), [1.0, 2.0], (0.0, 1.0))
        prof_both = NonstiffODE(
            coverage = :core,
            outputs = (:endpoint, :dense),
            external = :none,
            abstols = [1.0e-6],
            reltols = [1.0e-6],
            numruns = 1,
        )
        rep_both = autobenchmark(
            prob_m,
            prof_both;
            extra_setups = [Dict{Symbol, Any}(:alg => Rodas5P(), :name => "control", :spec_id => :rodas5p_control)],
            env = @__MODULE__,
            verbose = None(),
        )
        @test isempty(rep_both.failures)
        ep_tsit = only([wp for wp in rep_both.endpoint.wps if wp.name == "Tsit5"])
        @test isfinite(ep_tsit.errors.final[1]) && ep_tsit.errors.final[1] < 1.0e-5
        dense_ctrl = only([wp for wp in rep_both.dense_output.wps if wp.name == "control"])
        @test isfinite(dense_ctrl.errors.L2[1]) && dense_ctrl.errors.L2[1] < 1.0e-5
        @test all(wp -> hasproperty(wp.errors, :L2) && isfinite(wp.errors.L2[1]), rep_both.dense_output.wps)
        if M isa AbstractMatrix
            @test !any(wp -> wp.name == "Tsit5", rep_both.dense_output.wps)
            @test any(d -> d.spec_id === :tsit5 && occursin("differential_vars", d.reason), rep_both.skipped)
        else
            @test any(wp -> wp.name == "Tsit5" && isfinite(wp.errors.L2[1]), rep_both.dense_output.wps)
        end
    end

    # Dense-only reproducer on Diagonal(ones(2)) with Rodas5P control succeeds and skips Tsit5 in dispositions
    prob_diag_id = ODEProblem(
        ODEFunction(f_id!; mass_matrix = Diagonal(ones(2)), analytic = ana_id),
        [1.0, 2.0],
        (0.0, 1.0),
    )
    prof_dense_only = NonstiffODE(
        coverage = :core,
        outputs = (:dense,),
        external = :none,
        abstols = [1.0e-6],
        reltols = [1.0e-6],
        numruns = 1,
    )
    rep_dense_only = autobenchmark(
        prob_diag_id,
        prof_dense_only;
        extra_setups = [Dict{Symbol, Any}(:alg => Rodas5P(), :name => "control", :spec_id => :rodas5p_control)],
        env = @__MODULE__,
        verbose = None(),
    )
    @test isempty(rep_dense_only.failures)
    @test length(rep_dense_only.dense_output.wps) == 1
    @test rep_dense_only.dense_output.wps[1].name == "control"
    @test isfinite(rep_dense_only.dense_output.wps[1].errors.L2[1])
    tsit_disp = only([d for d in rep_dense_only.plan.dispositions if d.spec_id === :tsit5])
    @test !tsit_disp.included

    # 2. Public benchmark_context docstring is attached and describes BenchmarkContext
    bc_doc = string(@doc benchmark_context)
    @test occursin("BenchmarkContext", bc_doc)
    @test occursin("Inspect", bc_doc)

    # 3. Legacy ODEInterfaceDiffEq radau/rodas skip non-unit UniformScaling (2.0I) but admit Diagonal([2.0, 2.0])
    fake_odei_mod = Module(:_FakeODEInterfaceEnv)
    Core.eval(fake_odei_mod, :(using OrdinaryDiffEq))
    Core.eval(
        fake_odei_mod,
        :(
            module ODEInterfaceDiffEq
            struct radau end
            struct rodas end
            end
        ),
    )
    Core.eval(fake_odei_mod, :(using .ODEInterfaceDiffEq: radau, rodas))

    prob_2i = ODEProblem(ODEFunction(f_id!; mass_matrix = 2.0I), [1.0, 2.0], (0.0, 1.0))
    prob_2d = ODEProblem(ODEFunction(f_id!; mass_matrix = Diagonal([2.0, 2.0])), [1.0, 2.0], (0.0, 1.0))
    ref_2i = solve(prob_2i, Rodas5P(); abstol = 1.0e-12, reltol = 1.0e-12)
    ref_2d = solve(prob_2d, Rodas5P(); abstol = 1.0e-12, reltol = 1.0e-12)
    stiff_comp = StiffODE(
        coverage = :comprehensive,
        outputs = (:endpoint,),
        external = :available,
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
    )
    pl_2i = benchmark_plan(prob_2i, stiff_comp; reference = ref_2i, env = fake_odei_mod)
    pl_2d = benchmark_plan(prob_2d, stiff_comp; reference = ref_2d, env = fake_odei_mod)
    @test :rodas5p in pl_2i.lanes[1].spec_ids
    @test :rodas5p in pl_2d.lanes[1].spec_ids
    @test !(:radau in pl_2i.lanes[1].spec_ids)
    @test !(:rodas in pl_2i.lanes[1].spec_ids)
    @test any(d -> d.spec_id === :radau && occursin("UniformScaling", d.reason), pl_2i.skipped)
    @test any(d -> d.spec_id === :rodas && occursin("UniformScaling", d.reason), pl_2i.skipped)
    @test :radau in pl_2d.lanes[1].spec_ids
    @test :rodas in pl_2d.lanes[1].spec_ids

    # 4. BenchmarkPlan docstring documents exact setup fields hashed and changing setup ID changes fingerprint
    bp_doc = string(@doc BenchmarkPlan)
    @test occursin("omitted", bp_doc)
    prob_fp = ODEProblem(ODEFunction(f_id!; analytic = ana_id), [1.0, 2.0], (0.0, 1.0))
    prof_fp = NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, numruns = 1)
    fp_a = benchmark_plan(
        prob_fp,
        prof_fp;
        extra_setups = [Dict{Symbol, Any}(:alg => Tsit5(), :name => "custom", :spec_id => :custom_a)],
        env = @__MODULE__,
    ).fingerprint
    fp_b = benchmark_plan(
        prob_fp,
        prof_fp;
        extra_setups = [Dict{Symbol, Any}(:alg => Tsit5(), :name => "custom", :spec_id => :custom_b)],
        env = @__MODULE__,
    ).fingerprint
    @test fp_a != fp_b
end


@testset "Astra 6.3 round-3 regressions: VCABM/SDC dense on explicit identity & custom supports_mass_matrix=false" begin
    using LinearAlgebra: Diagonal, I
    using OrdinaryDiffEqAdamsBashforthMoulton: VCABM
    using OrdinaryDiffEqSDC: SDC
    using SciMLLogging: None

    # 1. VCABM and SDC dense interpolants accept differential_vars::BitVector on Diagonal(ones(2))
    #    while Tsit5 remains skipped in dense lanes.
    f_decay! = (du, u, p, t) -> (du .= -u; nothing)
    ana_decay = (u0, p, t) -> u0 .* exp(-t)
    p_diag_id = ODEProblem(ODEFunction(f_decay!; mass_matrix = Diagonal(ones(2)), analytic = ana_decay), [1.0, 2.0], (0.0, 1.0))
    p_unif_id = ODEProblem(ODEFunction(f_decay!; mass_matrix = I, analytic = ana_decay), [1.0, 2.0], (0.0, 1.0))

    full_cat = default_catalog(; env = @__MODULE__)
    vcabm_sdc_cat = AlgorithmCatalog(
        [s for s in full_cat.specs if s.id in (:vcabm, :sdc_fe_4_4, :sdc_fe_4_7, :tsit5)]
    )
    prof_dense_sdc = NonstiffODE(
        coverage = :comprehensive,
        include_sdc = true,
        outputs = (:dense,),
        external = :none,
        abstols = [1.0e-6],
        reltols = [1.0e-6],
        numruns = 1,
    )
    rep_diag_sdc = autobenchmark(p_diag_id, prof_dense_sdc; catalog = vcabm_sdc_cat, env = @__MODULE__, verbose = None())
    rep_unif_sdc = autobenchmark(p_unif_id, prof_dense_sdc; catalog = vcabm_sdc_cat, env = @__MODULE__, verbose = None())
    @test rep_diag_sdc.lane_order == [:dense_output]
    @test isempty(rep_diag_sdc.failures)
    diag_dense_ids = Set(rep_diag_sdc.plan.lanes[1].spec_ids)
    @test :vcabm in diag_dense_ids
    @test :sdc_fe_4_4 in diag_dense_ids
    @test :sdc_fe_4_7 in diag_dense_ids
    @test !(:tsit5 in diag_dense_ids)
    for nm in ("VCABM", "SDC-FE (4 nodes, 4 sweeps)", "SDC-FE (4 nodes, 7 sweeps)")
        wp_d = only([wp for wp in rep_diag_sdc.dense_output.wps if wp.name == nm])
        wp_u = only([wp for wp in rep_unif_sdc.dense_output.wps if wp.name == nm])
        @test isfinite(wp_d.errors.L2[1]) && wp_d.errors.L2[1] < 1.0e-3
        @test isapprox(wp_d.errors.L2[1], wp_u.errors.L2[1]; rtol = 1.0e-6, atol = 1.0e-12)
    end

    # 2. Custom AlgorithmSpec declaring supports_mass_matrix = false is excluded on 2.0I and Diagonal([2.0, 2.0])
    #    while remaining eligible on identity mass matrices.
    custom_tsit = AlgorithmSpec(
        id = :custom_tsit_no_mm,
        name = "CustomTsitNoMM",
        factory = (_ctx, _env) -> Tsit5(),
        families = (:explicit_rk,),
        provider = :custom,
        domains = (:nonstiff,),
        coverage = :core,
        supports_dense = true,
        supports_mass_matrix = false,
    )
    custom_cat = AlgorithmCatalog([custom_tsit])
    prof_custom = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :available,
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
    )
    for M_nonid in (2.0I, Diagonal([2.0, 2.0]))
        p_nonid = ODEProblem(ODEFunction(f_decay!; mass_matrix = M_nonid), [1.0, 2.0], (0.0, 1.0))
        ref_nonid = solve(p_nonid, Rodas5P(); abstol = 1.0e-12, reltol = 1.0e-12)
        pl_nonid = benchmark_plan(p_nonid, prof_custom; reference = ref_nonid, catalog = custom_cat, env = @__MODULE__)
        @test isempty(pl_nonid.lanes)
        disp = only([d for d in pl_nonid.dispositions if d.spec_id === :custom_tsit_no_mm])
        @test !disp.included
        @test occursin("mass", lowercase(disp.reason))
    end
    pl_id_ok = benchmark_plan(p_unif_id, prof_custom; catalog = custom_cat, env = @__MODULE__)
    @test length(pl_id_ok.lanes) == 1
    @test pl_id_ok.lanes[1].spec_ids == [:custom_tsit_no_mm]
end


@testset "Static-only spec runs on explicit static variant when primary has mass matrix" begin
    using LinearAlgebra: I
    using StaticArrays: SVector
    using SciMLLogging: None

    exact(u0, p, t) = u0 .* exp(-t)
    primary = ODEProblem(
        ODEFunction((du, u, p, t) -> (du .= -2 .* u; nothing); analytic = exact, mass_matrix = 2.0I),
        [1.0, 2.0],
        (0.0, 1.0),
    )
    static_p = ODEProblem(
        ODEFunction((u, p, t) -> -u; analytic = exact),
        SVector(1.0, 2.0),
        (0.0, 1.0),
    )
    spec = AlgorithmSpec(
        id = :static_only,
        name = "Static Tsit5",
        provider = :custom,
        families = (:explicit_rk,),
        domains = (:nonstiff,),
        factory = (_ctx, _env) -> Tsit5(),
        supports_mass_matrix = false,
        supports_inplace = false,
        supports_static = true,
    )
    profile = NonstiffODE(outputs = (:endpoint,), numruns = 1, abstols = [1.0e-6], reltols = [1.0e-6])
    r = autobenchmark(primary, profile; static_prob = static_p, catalog = AlgorithmCatalog([spec]), verbose = None())
    @test r.lane_order == [:endpoint]
    @test only(only(r.plan.lanes).setups)[:prob_choice] == 2
    @test only(only(r.endpoint.wps).errors.final) < 1.0e-6
end

@testset "Plot plan defaults, ranking, tag conflicts, static/tuning views" begin
    # 1. NonstiffODE defaults: reference_ids limited to (:tsit5, :vern7), include_tuning follows coverage
    p_rec = NonstiffODE(coverage = :recommended)
    p_comp = NonstiffODE(coverage = :comprehensive)
    @test p_rec.reference_ids == (:tsit5, :vern7)
    @test p_rec.include_tuning === false
    @test p_comp.include_tuning === true

    # 2. _build_plot_plan defaults: no :all, default_error_estimate only, best_n = 1, readable titles
    prob = prob_ode_linear
    p_dense = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint, :dense),
        external = :none,
        abstols = [1.0e-4, 1.0e-6],
        reltols = [1.0e-4, 1.0e-6],
        numruns = 1,
    )
    plan_default = benchmark_plan(prob, p_dense; env = @__MODULE__, problem_name = "DefaultsCheck")
    @test all(s -> s.kind !== :all, plan_default.plot_plan.specs)
    @test all(s -> s.best_n == 1, plan_default.plot_plan.specs)
    dense_specs = filter(s -> s.lane === :dense_output, plan_default.plot_plan.specs)
    @test !isempty(dense_specs)
    @test all(s -> s.error_estimate === :L2, dense_specs)
    @test all(s -> s.kind !== :best_of_families, plan_default.plot_plan.specs)

    p_multi = NonstiffODE(
        coverage = :recommended,
        outputs = (:endpoint, :dense),
        external = :none,
        abstols = [1.0e-4, 1.0e-6],
        reltols = [1.0e-4, 1.0e-6],
        numruns = 1,
    )
    plan_multi = benchmark_plan(prob, p_multi; env = @__MODULE__, problem_name = "MultiFamilyCheck")
    multi_dense_specs = filter(s -> s.lane === :dense_output, plan_multi.plot_plan.specs)
    @test any(s -> s.title == "Dense Output: Best of Families (L2)", multi_dense_specs)
    @test any(s -> s.title == "Endpoint: Best of Families (final)", plan_multi.plot_plan.specs)
    bof_spec = only(filter(s -> s.lane === :endpoint && s.kind === :best_of_families, plan_multi.plot_plan.specs))
    @test bof_spec.reference_tags === nothing

    # Opt-in include_all and all_error_estimates restore them
    plan_opt_in = benchmark_plan(
        prob, p_dense; env = @__MODULE__, problem_name = "OptInCheck",
        include_all = true, all_error_estimates = true,
    )
    @test any(s -> s.kind === :all, plan_opt_in.plot_plan.specs)
    dense_errs = unique(s.error_estimate for s in plan_opt_in.plot_plan.specs if s.lane === :dense_output)
    @test Set(dense_errs) == Set([:final, :l2, :L2])

    # 3. _wp_report_rank smooth penalty: fast 7/8 beats 30x slower 8/8; 1-point beats 0-point
    ts_fast = [1.0e-5, 2.0e-5, 3.0e-5, 4.0e-5, 5.0e-5, 6.0e-5, 7.0e-5, NaN]
    ts_slow = fill(3.0e-4, 8)
    ts_degen1 = [1.0e-6; fill(NaN, 7)]
    ts_degen0 = fill(NaN, 8)
    errs = 10.0 .^ range(-3, -10; length = 8)
    abs_t = fill(1.0e-6, 8)
    wp_fast = WorkPrecision(
        prob, abs_t, abs_t, (final = errs,), ts_fast, nothing,
        nothing, "Fast7of8", :final, 8, [:extrapolation]
    )
    wp_slow = WorkPrecision(
        prob, abs_t, abs_t, (final = errs,), ts_slow, nothing,
        nothing, "Slow8of8", :final, 8, [:extrapolation]
    )
    wp_degen1 = WorkPrecision(
        prob, abs_t, abs_t, (final = errs,), ts_degen1, nothing,
        nothing, "Degen1of8", :final, 8, [:extrapolation]
    )
    wp_degen0 = WorkPrecision(
        prob, abs_t, abs_t, (final = errs,), ts_degen0, nothing,
        nothing, "Degen0of8", :final, 8, [:extrapolation]
    )
    @test DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_fast) < DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_slow)
    @test DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_slow) < DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_degen1)
    @test DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_degen1) < DiffEqDevTools.SciMLBenchmarkTools._wp_report_rank(wp_degen0)

    # 4. _combined_tags resolves explicit/implicit and order_* conflicts even when overriding implicit BE
    fe_alg = OrdinaryDiffEqSDC.SDC(sweeper = OrdinaryDiffEqSDC.SDCSweeper.FE, num_nodes = 4, num_sweeps = 4)
    be_alg = OrdinaryDiffEqSDC.SDC(sweeper = OrdinaryDiffEqSDC.SDCSweeper.BE, num_nodes = 4, num_sweeps = 4)
    @test !OrdinaryDiffEqCore.isimplicit(fe_alg)
    @test OrdinaryDiffEqCore.isimplicit(be_alg)
    @test :implicit in auto_tags(be_alg)
    be_auto_orders = filter(t -> startswith(string(t), "order_"), auto_tags(be_alg))
    @test !isempty(be_auto_orders)
    override_order = :order_7 in be_auto_orders ? :order_9 : :order_7
    merged_be = DiffEqDevTools._combined_tags(be_alg, [:explicit, override_order], true)
    @test :explicit in merged_be
    @test :implicit ∉ merged_be
    @test override_order in merged_be
    @test filter(t -> startswith(string(t), "order_"), merged_be) == [override_order]

    # Mock ARKODE order override respects explicit/implicit tableaux
    @test DiffEqDevTools.SciMLBenchmarkTools._known_alg_order(_MockSundials.ARKODE(6, nothing, nothing)) == 6
    @test DiffEqDevTools.SciMLBenchmarkTools._known_alg_order(_MockSundials.ARKODE(4, :DORMAND_PRINCE_7_4_5, nothing)) == 5
    @test DiffEqDevTools.SciMLBenchmarkTools._known_alg_order(_MockSundials.ARKODE(4, nothing, :IMPLICIT_TABLE)) == 5

    # 5. PlotSpec variant tags, tuning lane isolation, static :reference stripping, and plot(spec => subset)
    @test tag_kind(:tuning) === :variant
    @test tag_kind(:extrapolation_tuning) === :variant
    prob_iip = ODEProblem((du, u, p, t) -> (du[1] = -u[1]; nothing), [1.0], (0.0, 0.5))
    prob_s = ODEProblem{false}((u, p, t) -> SA[-u[1]], SA[1.0], (0.0, 0.5))
    sol_iip = solve(prob_iip, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
    sol_s = solve(prob_s, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
    p_static_tune = NonstiffODE(
        coverage = :comprehensive,
        outputs = (:endpoint, :dense),
        external = :none,
        include_static = true,
        include_tuning = true,
        abstols = [1.0e-4, 1.0e-6],
        reltols = [1.0e-4, 1.0e-6],
        numruns = 1,
    )
    plan_st = benchmark_plan(
        prob_iip, p_static_tune;
        static_prob = prob_s,
        reference = [sol_iip, sol_s],
        env = @__MODULE__,
        problem_name = "StaticTuningCheck",
    )
    ep_lane = only(filter(l -> l.name === :endpoint, plan_st.lanes))
    dn_lane = only(filter(l -> l.name === :dense_output, plan_st.lanes))
    # Static variants never inherit :reference
    for s in ep_lane.setups
        if :static in s[:tags]
            @test :reference ∉ s[:tags]
        end
    end
    # Only :tsit5 and :vern7 carry :reference (not :dp5, :vern6, :vern9)
    ref_ids = [s[:spec_id] for s in ep_lane.setups if :reference in s[:tags]]
    @test Set(ref_ids) == Set([:tsit5, :vern7])
    # Tuning variants run on :endpoint only and are not recorded as dense skips
    @test any(s -> :tuning in s[:tags], ep_lane.setups)
    @test all(s -> :tuning ∉ s[:tags], dn_lane.setups)
    @test all(d -> !occursin("serial", lowercase(d.name)) && !occursin("romberg", lowercase(d.name)), plan_st.skipped)
    # Expected views exist
    @test any(s -> s.kind === :static_comparison && s.title == "Endpoint: Static vs Mutable (final)", plan_st.plot_plan.specs)
    @test any(s -> s.kind === :tuning && s.family === :extrapolation && s.title == "Endpoint: Extrapolation Tuning (final)", plan_st.plot_plan.specs)
    # Pair recipe applies title and reference_tags and sensible size
    rep_st = autobenchmark(
        prob_iip, p_static_tune;
        static_prob = prob_s,
        reference = [sol_iip, sol_s],
        env = @__MODULE__,
        problem_name = "StaticTuningRun",
        verbose = None(),
    )
    views_ep = plot_views(rep_st; lanes = (:endpoint,))
    ext_view = only(filter(v -> v.first.kind === :family && v.first.family === :extrapolation, views_ep))
    @test all(wp -> :tuning ∉ wp.tags && :static ∉ wp.tags, ext_view.second.wps)
    plt_ext = plot(ext_view)
    @test plt_ext[1][:title] == ext_view.first.title
    @test plt_ext[:size][1] >= 880
    @test any(s -> s[:linestyle] == :dash, plt_ext.series_list)
    @test any(s -> endswith(s[:label], " (Pareto)") && s[:linestyle] == :dash, plt_ext.series_list)
    # Original report setups are never mutated with internal overlay roles
    @test all(s -> !haskey(s, :_reference_role), rep_st.lanes[:endpoint].setups)
    # In-family curves stay solid and unsuffixed (matched by data, not just label)
    rk_view = only(filter(v -> v.first.kind === :family && v.first.family === :explicit_rk, views_ep))
    rk_wps = [wp for wp in rk_view.second.wps if :explicit_rk in wp.tags && :static ∉ wp.tags && :tuning ∉ wp.tags]
    plt_rk = plot(rk_view)
    for wp in rk_wps
        xs = getproperty(wp.errors, :final)
        ys = wp.times
        matching = filter(s -> s[:x] == xs && s[:y] == ys && s[:label] == wp.name, plt_rk.series_list)
        @test length(matching) == 1
        @test matching[1][:linestyle] != :dash
    end
    bof_view = only(filter(v -> v.first.kind === :best_of_families, views_ep))
    @test all(wp -> :tuning ∉ wp.tags && :static ∉ wp.tags, bof_view.second.wps)
    tune_view = only(filter(v -> v.first.kind === :tuning && v.first.family === :extrapolation, views_ep))
    @test any(wp -> :tuning in wp.tags, tune_view.second.wps)
    @test any(wp -> :extrapolation in wp.tags && :tuning ∉ wp.tags, tune_view.second.wps)
    plt_tune = plot(tune_view)
    @test any(s -> s[:linestyle] == :dash, plt_tune.series_list)
    static_view = only(filter(v -> v.first.kind === :static_comparison, views_ep))
    @test any(wp -> :static in wp.tags, static_view.second.wps)
    @test any(wp -> :static ∉ wp.tags, static_view.second.wps)

    # 5b. Degenerate 1-point solver does not steal a Pareto reference slot & Best-of-Families is Pareto-aware
    tols_p = [1.0e-3, 1.0e-5, 1.0e-7]
    wp_dom_a = WorkPrecision(prob_iip, tols_p, tols_p, (final = [1.0e-4, 1.0e-6, 1.0e-8],), [2.0e-4, 3.0e-4, 4.0e-4], nothing, nothing, "DomA", :final, 3, [:rk])
    wp_dom_b = WorkPrecision(prob_iip, tols_p, tols_p, (final = [1.0e-3, 1.0e-5, 1.0e-7],), [1.5e-4, 2.5e-4, 3.5e-4], nothing, nothing, "DomB", :final, 3, [:rk])
    wp_onept = WorkPrecision(prob_iip, tols_p, tols_p, (final = [1.0e-12, NaN, NaN],), [1.0e-9, NaN, NaN], nothing, nothing, "OnePt", :final, 3, [:rk])
    wp_fast_inacc = WorkPrecision(prob_iip, tols_p, tols_p, (final = [1.0e-1, 1.0e-1, 1.0e-1],), [1.0e-4, 1.0e-4, 1.0e-4], nothing, nothing, "FastInacc", :final, 3, [:rk])
    set_par = WorkPrecisionSet(
        [wp_dom_a, wp_dom_b, wp_onept, wp_fast_inacc], 4, tols_p, tols_p, prob_iip,
        [Dict{Symbol, Any}() for _ in 1:4], ["DomA", "DomB", "OnePt", "FastInacc"],
        :final, 1, [:final],
    )
    par_refs = DiffEqDevTools.SciMLBenchmarkTools._pareto_reference_indices(set_par; error_estimate = :final, max_pareto = 2)
    @test "OnePt" ∉ [set_par.wps[i].name for i in par_refs]
    @test "DomA" in [set_par.wps[i].name for i in par_refs]
    # Explicit Pareto-aware family winner prefers DomB (3 unique strict Pareto pts, faster mean time than DomA)
    # over FastInacc (1 unique stalled Pareto pt) and OnePt (degenerate 1-point curve)
    win_idx = only(DiffEqDevTools.SciMLBenchmarkTools._best_report_pareto_indices(set_par, :rk, 1; error_estimate = :final))
    @test set_par.wps[win_idx].name == "DomB"

    # 5c. Zero-error Pareto overlay regression (exact zero errors remain eligible for Pareto frontier)
    wp_heun = WorkPrecision(
        prob_iip, tols_p, tols_p, (final = [0.03125, 0.0, 0.0],), [1.0e-5, 5.85e-6, 7.0e-6],
        nothing, nothing, "Heun", :final, 3, [:explicit_rk],
    )
    wp_euler = WorkPrecision(
        prob_iip, tols_p, tols_p, (final = [1.0e-3, 5.0e-4, 2.5e-4],), [1.14e-5, 2.2e-5, 4.4e-5],
        nothing, nothing, "Euler", :final, 3, [:explicit_rk],
    )
    wp_imp = WorkPrecision(
        prob_iip, tols_p, tols_p, (final = [2.0e-3, 1.0e-3, 5.0e-4],), [3.0e-5, 6.0e-5, 1.2e-4],
        nothing, nothing, "ImplicitEuler", :final, 3, [:sdirk],
    )
    wp_zero_set = WorkPrecisionSet(
        [wp_heun, wp_euler, wp_imp], 3, tols_p, tols_p, prob_iip,
        [Dict{Symbol, Any}() for _ in 1:3], ["Heun", "Euler", "ImplicitEuler"],
        :final, 1, [:final],
    )
    sdirk_spec = PlotSpec(
        "family_sdirk", "Endpoint: SDIRK (final)", :endpoint, :family, :final,
        :sdirk, [:sdirk], [:reference, :pareto_reference], 1,
    )
    rk_fixed_spec = PlotSpec(
        "family_explicit_rk", "Endpoint: Explicit RK (final)", :endpoint, :family, :final,
        :explicit_rk, [:explicit_rk], [:reference, :pareto_reference], 1,
    )
    zero_plan = BenchmarkPlan(
        "ZeroPareto", prob_iip, p_static_tune,
        benchmark_context(prob_iip, p_static_tune; env = @__MODULE__),
        LaneSpec[], CandidateDisposition[], CandidateDisposition[],
        PlotPlan([sdirk_spec, rk_fixed_spec]),
        (numruns = 1, maxiters = 1000, timeout = nothing), "fp_zero",
    )
    zero_rep = BenchmarkReport(
        zero_plan, Dict(:endpoint => wp_zero_set), [:endpoint],
        BenchmarkFailure[], CandidateDisposition[], Dict{Symbol, Any}(), "fp_zero",
    )
    sdirk_view = only(plot_views(zero_rep; plot_plan = PlotPlan([sdirk_spec])))
    plt_sdirk_v = plot(sdirk_view)
    plt_sdirk_a = plot(autoplot(zero_rep)["family_sdirk"])
    @test any(s -> s[:label] == "Heun (Pareto)" && s[:linestyle] == :dash, plt_sdirk_v.series_list)
    @test all(s -> !startswith(s[:label], "Euler"), plt_sdirk_v.series_list)
    @test any(s -> s[:label] == "ImplicitEuler" && s[:linestyle] != :dash, plt_sdirk_v.series_list)
    # Plain autoplot subset carries _reference_role, so plot(autoplot(...)["family_sdirk"]) matches
    @test any(s -> s[:label] == "Heun (Pareto)" && s[:linestyle] == :dash, plt_sdirk_a.series_list)
    @test all(s -> !startswith(s[:label], "Euler"), plt_sdirk_a.series_list)
    for plt_z in (plt_sdirk_v, plt_sdirk_a)
        @test plt_z[1][:xaxis][:scale] == :identity
        xl = Plots.xlims(plt_z)
        @test all(isfinite, xl) && xl[1] < xl[2]
        @test xl[1] <= 0.0 && xl[2] >= 0.03125
    end
    # Positive-only control keeps default :log10 x-axis; explicit xscale override still wins
    @test plt_ext[1][:xaxis][:scale] == :log10
    plt_sdirk_log = plot(sdirk_view; xscale = :log10)
    @test plt_sdirk_log[1][:xaxis][:scale] == :log10
    # In-family winner stays unsuffixed and solid
    rk_fixed_view = only(plot_views(zero_rep; plot_plan = PlotPlan([rk_fixed_spec])))
    plt_rk_fixed = plot(rk_fixed_view)
    heun_matches = filter(s -> s[:x] == wp_heun.errors.final && s[:y] == wp_heun.times, plt_rk_fixed.series_list)
    @test length(heun_matches) == 1
    @test heun_matches[1][:label] == "Heun"
    @test heun_matches[1][:linestyle] != :dash

    # 5d. Saved report reproducibility: default :best_of_families preserves :time ranking, explicit :best_of_families_pareto uses Pareto
    wp_fast = WorkPrecision(
        prob_iip, tols_p, tols_p, (final = [0.1, 0.01, 0.001],), [1.0, 2.0, 3.0],
        nothing, nothing, "Fast", :final, 3, [:rk],
    )
    wp_wide = WorkPrecision(
        prob_iip, tols_p, tols_p, (final = [0.001, 0.0001, 0.00001],), [2.0, 3.0, 4.0],
        nothing, nothing, "Wide", :final, 3, [:rk],
    )
    fw_set = WorkPrecisionSet(
        [wp_fast, wp_wide], 2, tols_p, tols_p, prob_iip,
        [Dict{Symbol, Any}() for _ in 1:2], ["Fast", "Wide"], :final, 1, [:final],
    )
    fw_time_spec = PlotSpec("best_of_families", "Best (:time)", :endpoint, :best_of_families, :final, nothing, nothing, nothing, 1)
    fw_par_spec = PlotSpec("best_of_families", "Best (:pareto)", :endpoint, :best_of_families_pareto, :final, nothing, nothing, nothing, 1)
    fw_plan = BenchmarkPlan(
        "RankContract", prob_iip, p_static_tune,
        benchmark_context(prob_iip, p_static_tune; env = @__MODULE__),
        LaneSpec[], CandidateDisposition[], CandidateDisposition[],
        PlotPlan([fw_time_spec]),
        (numruns = 1, maxiters = 1000, timeout = nothing), "fp_fw",
    )
    fw_rep = BenchmarkReport(
        fw_plan, Dict(:endpoint => fw_set), [:endpoint],
        BenchmarkFailure[], CandidateDisposition[], Dict{Symbol, Any}(), "fp_fw",
    )
    mktempdir() do d
        path = joinpath(d, "fw.jls")
        save_report(path, fw_rep)
        reloaded = load_report(path; expected_fingerprint = "fp_fw")
        @test autoplot(reloaded)["best_of_families"].names == ["Fast"]
        @test autoplot(reloaded; plot_plan = PlotPlan([fw_par_spec]))["best_of_families"].names == ["Wide"]
    end
    @test_throws ArgumentError benchmark_plan(prob_iip, p_static_tune; best_ranking = :bogus, env = @__MODULE__)
    plan_par = benchmark_plan(
        prob_iip, p_static_tune; static_prob = prob_s, reference = [sol_iip, sol_s],
        best_ranking = :pareto, env = @__MODULE__, problem_name = "ParetoModePlan",
    )
    @test any(s -> s.id == "endpoint_best_of_families" && s.kind === :best_of_families_pareto, plan_par.plot_plan.specs)
    plan_time = benchmark_plan(
        prob_iip, p_static_tune; static_prob = prob_s, reference = [sol_iip, sol_s],
        env = @__MODULE__, problem_name = "TimeModePlan",
    )
    @test any(s -> s.id == "endpoint_best_of_families" && s.kind === :best_of_families, plan_time.plot_plan.specs)

    # 6. Multi-tag :tags PlotSpec preserves intersection semantics & custom-only lane emits fallback :all
    custom_prof = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
        extra_setups = [
            Dict{Symbol, Any}(:alg => Tsit5(), :name => "blue", :tags => [:blue], :auto_tags => false),
            Dict{Symbol, Any}(:alg => Tsit5(), :name => "red", :tags => [:red], :auto_tags => false),
            Dict{Symbol, Any}(:alg => Tsit5(), :name => "both", :tags => [:blue, :red], :auto_tags => false),
        ],
    )
    custom_rep = autobenchmark(
        prob, custom_prof;
        catalog = AlgorithmCatalog(AlgorithmSpec[]),
        env = @__MODULE__,
        problem_name = "CustomOnly",
        verbose = None(),
    )
    fallback_views = plot_views(custom_rep)
    @test length(fallback_views) == 1
    @test fallback_views[1].first.kind === :all
    @test Set(fallback_views[1].second.names) == Set(["blue", "red", "both"])

    inter_spec = PlotSpec("inter", "both", :endpoint, :tags, :final, nothing, [:blue, :red], nothing, 1)
    @test plot_views(custom_rep; plot_plan = PlotPlan([inter_spec]))[1].second.names == ["both"]
    ref_inter_spec = PlotSpec("rinter", "both ref", :endpoint, :tags, :final, nothing, [:none], [:blue, :red], 1)
    @test plot_views(custom_rep; plot_plan = PlotPlan([ref_inter_spec]))[1].second.names == ["both"]

    # 6b. Sole custom setup with [:external, :tuning] falls back to :all instead of emitting 0 views (external-only control kept)
    ext_tune_prof = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
        extra_setups = [
            Dict{Symbol, Any}(:alg => Tsit5(), :name => "ext_tune_only", :tags => [:external, :tuning], :auto_tags => false),
        ],
    )
    ext_tune_rep = autobenchmark(
        prob, ext_tune_prof;
        catalog = AlgorithmCatalog(AlgorithmSpec[]),
        env = @__MODULE__,
        problem_name = "ExtTuneOnly",
        verbose = None(),
    )
    et_views = plot_views(ext_tune_rep)
    @test length(et_views) == 1
    @test et_views[1].first.kind === :all
    @test et_views[1].second.names == ["ext_tune_only"]

    ext_only_prof = NonstiffODE(
        coverage = :core,
        outputs = (:endpoint,),
        external = :none,
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
        extra_setups = [
            Dict{Symbol, Any}(:alg => Tsit5(), :name => "ext_only", :tags => [:external], :auto_tags => false),
        ],
    )
    ext_only_rep = autobenchmark(
        prob, ext_only_prof;
        catalog = AlgorithmCatalog(AlgorithmSpec[]),
        env = @__MODULE__,
        problem_name = "ExtOnly",
        verbose = None(),
    )
    eo_views = plot_views(ext_only_rep)
    @test length(eo_views) == 1
    @test eo_views[1].first.id == "external_baselines"
    @test eo_views[1].second.names == ["ext_only"]

    # 7. Dense-only comprehensive profile skips tuning with endpoint-only reason (no false mass-matrix error)
    p_dense_only = NonstiffODE(
        coverage = :comprehensive,
        outputs = (:dense,),
        external = :none,
        abstols = [1.0e-4],
        reltols = [1.0e-4],
        numruns = 1,
    )
    plan_do = benchmark_plan(prob_iip, p_dense_only; reference = sol_iip, env = @__MODULE__, problem_name = "DenseOnlyTuning")
    tune_skips = filter(d -> occursin("serial", lowercase(d.name)) || occursin("romberg", lowercase(d.name)), plan_do.skipped)
    @test !isempty(tune_skips)
    @test all(d -> occursin("endpoint-only tuning", d.reason), tune_skips)
    @test all(d -> !occursin("mass_matrix", d.reason) && !occursin("mass matrix", d.reason), tune_skips)
end


module _MockDDEEnv
    struct MockMethodOfSteps
        alg::Any
        fpsolve::Any
    end
    MethodOfSteps(alg; fpsolve = nothing) = MockMethodOfSteps(alg, fpsolve)
end

struct _MockFPSolve end
Base.show(io::IO, ::_MockFPSolve) = print(io, "MockFPSolve()")

@testset "Analytic dense_output missing :L2, DDE, and DAE Profiles" begin
    # 1. Analytic WorkPrecisionSet with error_estimates always populates requested fields (no FieldError on :L2)
    wp_set_analytic = WorkPrecisionSet(
        prob_ode_linear,
        [1.0e-4],
        [1.0e-4],
        [Dict{Symbol, Any}(:alg => Tsit5(), :dense => false, :name => "no_dense")];
        error_estimate = :L2,
        error_estimates = [:final, :l2, :L2],
        numruns = 1,
        verbose = None(),
    )
    @test :L2 in propertynames(wp_set_analytic.wps[1].errors)
    @test :l2 in propertynames(wp_set_analytic.wps[1].errors)
    @test :final in propertynames(wp_set_analytic.wps[1].errors)
    dummy_plan = benchmark_plan(
        prob_ode_linear,
        NonstiffODE(coverage = :core, outputs = (:endpoint,), external = :none, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        env = @__MODULE__,
        problem_name = "AnalyticL2Guard",
    )
    failures = DiffEqDevTools.BenchmarkFailure[]
    DiffEqDevTools.SciMLBenchmarkTools._collect_lane_failures!(failures, dummy_plan.lanes[1], wp_set_analytic)
    @test failures isa Vector{DiffEqDevTools.BenchmarkFailure}

    # 2. New co-located alg_specs and optional external DAE specs are discovered
    cat = default_catalog(; env = @__MODULE__)
    ids = Set(s.id for s in cat.specs)
    for expected_id in (
            :bs3, :rk4, :owrenzen3, :owrenzen4, :owrenzen5,
            :rosenbrock32, :rodas4, :rodas5,
            :sdirk2, :kencarp3, :kvaerno4,
            :nordsieckbdf, :dfbdf, :dabdf2, :dimpliciteuler, :dnordsieckbdf,
            :radauiia3, :radauiia9,
            :ida, :daskr, :dassl,
        )
        @test expected_id in ids
    end
    for ext_id in (:ida, :daskr, :dassl)
        ext_spec = only(s for s in cat.specs if s.id === ext_id)
        @test ext_spec.unavailable_reason !== nothing
    end

    # 3. NonstiffDDE & StiffDDE planning with missing and mock MethodOfSteps
    empty_env = Module(:EmptyDDEEnv)
    @test_throws ArgumentError benchmark_plan(
        prob_ode_linear, NonstiffDDE(); reference = solve(prob_ode_linear, Tsit5(), abstol = 1.0e-10, reltol = 1.0e-10),
        env = empty_env,
    )
    @test_throws ArgumentError benchmark_plan(
        prob_ode_linear, StiffDDE(); reference = solve(prob_ode_linear, Tsit5(), abstol = 1.0e-10, reltol = 1.0e-10),
        env = empty_env,
    )

    ref_lin = solve(prob_ode_linear, Tsit5(), abstol = 1.0e-10, reltol = 1.0e-10)
    dde_ns_prof = NonstiffDDE(
        coverage = :comprehensive,
        outputs = (:endpoint,),
        fpsolve = _MockFPSolve(),
        abstols = [1.0e-5],
        reltols = [1.0e-5],
        numruns = 1,
    )
    dde_ns_plan = benchmark_plan(
        prob_ode_linear, dde_ns_prof;
        reference = ref_lin, env = _MockDDEEnv, problem_name = "MockNonstiffDDE",
    )
    @test !isempty(dde_ns_plan.lanes[1].setups)
    @test all(s -> s[:alg] isa _MockDDEEnv.MockMethodOfSteps, dde_ns_plan.lanes[1].setups)
    @test all(s -> s[:alg].fpsolve isa _MockFPSolve, dde_ns_plan.lanes[1].setups)
    @test all(s -> :dde in s[:tags] && :explicit_rk in s[:tags], dde_ns_plan.lanes[1].setups)
    @test :bs3 in dde_ns_plan.lanes[1].spec_ids
    @test :tsit5 in dde_ns_plan.lanes[1].spec_ids
    @test !(:rodas5p in dde_ns_plan.lanes[1].spec_ids)

    dde_st_plan = benchmark_plan(
        prob_ode_linear,
        StiffDDE(coverage = :comprehensive, include_explicit = false, abstols = [1.0e-5], reltols = [1.0e-5], numruns = 1);
        reference = ref_lin, env = _MockDDEEnv, problem_name = "MockStiffDDE",
    )
    @test :rosenbrock23 in dde_st_plan.lanes[1].spec_ids
    @test :rodas5p in dde_st_plan.lanes[1].spec_ids
    @test :trbdf2 in dde_st_plan.lanes[1].spec_ids
    @test !(:tsit5 in dde_st_plan.lanes[1].spec_ids)
    @test !(:fbdf in dde_st_plan.lanes[1].spec_ids)
    @test !(:radauiia5 in dde_st_plan.lanes[1].spec_ids)

    dde_st_exp_plan = benchmark_plan(
        prob_ode_linear,
        StiffDDE(coverage = :comprehensive, include_explicit = true, abstols = [1.0e-5], reltols = [1.0e-5], numruns = 1);
        reference = ref_lin, env = _MockDDEEnv, problem_name = "MockStiffDDEExp",
    )
    @test :tsit5 in dde_st_exp_plan.lanes[1].spec_ids
    @test :rodas5p in dde_st_exp_plan.lanes[1].spec_ids

    # 4. DAE validation, pure DAE, mass-matrix ODE, and paired [mm_prob, dae_prob] execution
    function _lin_dae_mm!(du, u, p, t)
        du[1] = -u[1]
        du[2] = u[1] - u[2]
        return nothing
    end
    M_dae = [1.0 0.0; 0.0 0.0]
    mm_prob = ODEProblem(ODEFunction(_lin_dae_mm!; mass_matrix = M_dae), [1.0, 1.0], (0.0, 1.0))
    function _lin_dae_res!(out, du, u, p, t)
        out[1] = -u[1] - du[1]
        out[2] = u[1] - u[2]
        return nothing
    end
    dae_prob = DAEProblem(_lin_dae_res!, [-1.0, -1.0], [1.0, 1.0], (0.0, 1.0); differential_vars = [true, false])
    dae_ref = solve(mm_prob, Rodas5P(), abstol = 1.0e-11, reltol = 1.0e-11)

    @test_throws ArgumentError benchmark_plan(
        mm_prob, DAE(); static_prob = mm_prob, dae_prob = dae_prob, reference = dae_ref, env = @__MODULE__,
    )
    @test_throws ArgumentError benchmark_plan(
        mm_prob, NonstiffODE(); dae_prob = dae_prob, reference = dae_ref, env = @__MODULE__,
    )
    @test_throws ArgumentError benchmark_plan(
        dae_prob, DAE(); dae_prob = dae_prob, reference = dae_ref, env = @__MODULE__,
    )

    dae_only_plan = benchmark_plan(
        dae_prob, DAE(coverage = :recommended, external = :none, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        reference = dae_ref, env = @__MODULE__, problem_name = "PureDAE",
    )
    @test :dfbdf in dae_only_plan.lanes[1].spec_ids
    @test :dabdf2 in dae_only_plan.lanes[1].spec_ids
    @test all(s -> :dae_residual in s[:tags], dae_only_plan.lanes[1].setups)

    mm_only_plan = benchmark_plan(
        mm_prob, DAE(coverage = :recommended, external = :none, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        reference = dae_ref, env = @__MODULE__, problem_name = "MMOnlyDAE",
    )
    @test :rodas5p in mm_only_plan.lanes[1].spec_ids
    @test :fbdf in mm_only_plan.lanes[1].spec_ids
    @test !(:bs3 in mm_only_plan.lanes[1].spec_ids)
    @test !(:dfbdf in mm_only_plan.lanes[1].spec_ids)
    @test all(s -> :mass_matrix in s[:tags], mm_only_plan.lanes[1].setups)

    dae_paired_prof = DAE(
        coverage = :core,
        external = :none,
        abstols = [1.0e-4, 1.0e-6],
        reltols = [1.0e-4, 1.0e-6],
        numruns = 1,
    )
    dae_rep = autobenchmark(
        mm_prob, dae_paired_prof;
        dae_prob = dae_prob,
        reference = dae_ref,
        env = @__MODULE__,
        best_ranking = :pareto,
        problem_name = "PairedDAE",
        verbose = None(),
    )
    @test dae_rep.plan.prob isa Vector && length(dae_rep.plan.prob) == 2
    mm_setups = filter(s -> :mass_matrix in s[:tags], dae_rep.plan.lanes[1].setups)
    res_setups = filter(s -> :dae_residual in s[:tags], dae_rep.plan.lanes[1].setups)
    @test !isempty(mm_setups) && all(s -> s[:prob_choice] == 1, mm_setups)
    @test !isempty(res_setups) && all(s -> s[:prob_choice] == 2, res_setups)
    dae_views = plot_views(dae_rep)
    @test any(v -> v.first.kind === :best_of_families_pareto, dae_views)

    # 5. save_report / load_report round-trip for NonstiffDDE, StiffDDE, and DAE
    mktempdir() do tmpdir
        # DAE report round-trip
        dae_path = joinpath(tmpdir, "dae_rep.jls")
        save_report(dae_path, dae_rep)
        dae_loaded = load_report(dae_path)
        @test dae_loaded.plan.profile isa DAE
        @test dae_loaded.fingerprint == dae_rep.fingerprint

        # NonstiffDDE & StiffDDE sanitization round-trip (fpsolve converted to String)
        san_ns = DiffEqDevTools.SciMLBenchmarkTools._sanitize_profile(dde_ns_prof)
        @test san_ns isa NonstiffDDE
        @test san_ns.fpsolve isa String
        @test occursin("MockFPSolve", san_ns.fpsolve)

        san_st = DiffEqDevTools.SciMLBenchmarkTools._sanitize_profile(
            StiffDDE(coverage = :core, include_explicit = true, fpsolve = _MockFPSolve())
        )
        @test san_st isa StiffDDE
        @test san_st.include_explicit == true
        @test san_st.fpsolve isa String
    end
end


module _MockDAECallbackEnv
    struct MockIDA end
    struct MockDASKR end
    struct MockDASSL end
    IDA() = MockIDA()
    daskr() = MockDASKR()
    dassl() = MockDASSL()
end

@testset "Astra round 1 regressions: docstring, Rosenbrock32 singular MM, DASKR/DASSL callbacks" begin
    # 1. benchmark_plan docstring restored with prose and dae_prob documentation
    doc_str = string(@doc DiffEqDevTools.benchmark_plan)
    @test occursin("without executing any solves", doc_str)
    @test occursin("dae_prob", doc_str)

    # 2. Rosenbrock32 skipped on singular diagonal mass matrices (StiffODE & DAE) and retained on nonsingular diagonal
    function _rb32_mm!(du, u, p, t)
        du[1] = -u[1]
        du[2] = u[1] - u[2]
        return nothing
    end
    M_sing = [1.0 0.0; 0.0 0.0]
    prob_sing = ODEProblem(ODEFunction(_rb32_mm!; mass_matrix = M_sing), [1.0, 1.0], (0.0, 1.0))
    ref_sing = solve(prob_sing, Rodas5P(), abstol = 1.0e-11, reltol = 1.0e-11)

    stiff_sing_rep = autobenchmark(
        prob_sing,
        StiffODE(coverage = :comprehensive, external = :none, abstols = [1.0e-5], reltols = [1.0e-5], numruns = 1);
        reference = ref_sing, env = @__MODULE__, problem_name = "SingularStiff", verbose = None(),
    )
    @test !(:rosenbrock32 in stiff_sing_rep.plan.lanes[1].spec_ids)
    rb_skip = only(d for d in stiff_sing_rep.plan.skipped if d.spec_id === :rosenbrock32)
    @test occursin("singular mass matrix", lowercase(rb_skip.reason)) || occursin("singular mass matrices", lowercase(rb_skip.reason))
    @test isempty(stiff_sing_rep.failures)

    dae_sing_rep = autobenchmark(
        prob_sing,
        DAE(coverage = :comprehensive, external = :none, abstols = [1.0e-5], reltols = [1.0e-5], numruns = 1);
        reference = ref_sing, env = @__MODULE__, problem_name = "SingularDAE", verbose = None(),
    )
    @test !(:rosenbrock32 in dae_sing_rep.plan.lanes[1].spec_ids)
    @test isempty(dae_sing_rep.failures)

    using LinearAlgebra: Diagonal
    prob_nonsing = ODEProblem(ODEFunction(_rb32_mm!; mass_matrix = Diagonal([2.0, 1.0])), [1.0, 1.0], (0.0, 1.0))
    ref_nonsing = solve(prob_nonsing, Rodas5P(), abstol = 1.0e-11, reltol = 1.0e-11)
    nonsing_plan = benchmark_plan(
        prob_nonsing,
        StiffODE(coverage = :comprehensive, external = :none, abstols = [1.0e-5], reltols = [1.0e-5], numruns = 1);
        reference = ref_nonsing, env = @__MODULE__, problem_name = "NonsingDiag",
    )
    @test :rosenbrock32 in nonsing_plan.lanes[1].spec_ids

    # 3. DASKR and DASSL skipped when residual DAEProblem has callbacks; IDA retained
    function _dae_cb_res!(out, du, u, p, t)
        out[1] = -u[1] - du[1]
        out[2] = u[1] - u[2]
        return nothing
    end
    cb = SciMLBase.DiscreteCallback((u, t, integrator) -> false, integrator -> nothing)
    dae_cb_prob = DAEProblem(_dae_cb_res!, [-1.0, -1.0], [1.0, 1.0], (0.0, 1.0); differential_vars = [true, false], callback = cb)
    cb_plan = benchmark_plan(
        prob_sing,
        DAE(coverage = :comprehensive, external = :available, abstols = [1.0e-5], reltols = [1.0e-5], numruns = 1);
        dae_prob = dae_cb_prob, reference = ref_sing, env = _MockDAECallbackEnv, problem_name = "DAECallbackGuard",
    )
    @test :ida in cb_plan.lanes[1].spec_ids
    @test !(:daskr in cb_plan.lanes[1].spec_ids)
    @test !(:dassl in cb_plan.lanes[1].spec_ids)
    daskr_skip = only(d for d in cb_plan.skipped if d.spec_id === :daskr)
    dassl_skip = only(d for d in cb_plan.skipped if d.spec_id === :dassl)
    @test occursin("callback", lowercase(daskr_skip.reason))
    @test occursin("callback", lowercase(dassl_skip.reason))
end

@testset "SDE catalog isolation from ODE plans" begin
    # Register a third-party SDE spec alongside any loaded StochasticDiffEq specs
    register_catalog_provider!(
        :custom_sde_isolation_test, _env -> [
            AlgorithmSpec(
                id = :mock_thirdparty_sde,
                name = "MockThirdPartySDE",
                factory = (_ctx, _e) -> error("SDE factory must never run for ODE plans"),
                families = (:euler_maruyama,),
                provider = :custom_sde_isolation_test,
                domains = (:nonstiff, :stiff),
                coverage = :core,
                extra = (; noise_types = (:diagonal,)),
            ),
        ]
    )
    try
        cat_all = default_catalog(; env = @__MODULE__)
        unfiltered = catalog_specs(cat_all; domain = :nonstiff, coverage = :core)
        @test any(s -> s.id === :mock_thirdparty_sde, unfiltered)

        prob_lin = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 0.5))
        ref_lin = solve(prob_lin, Tsit5(), abstol = 1.0e-10, reltol = 1.0e-10)

        for prof in (
                NonstiffODE(coverage = :core, external = :available, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1),
                NonstiffODE(coverage = :core, external = :none, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1),
            )
            ode_plan = benchmark_plan(prob_lin, prof; reference = ref_lin, env = @__MODULE__, problem_name = "ODEIsolationNonstiff")
            for lane in ode_plan.lanes
                @test !(:mock_thirdparty_sde in lane.spec_ids)
                @test all(s -> isempty(get(s.extra, :noise_types, ())) && s.provider !== :stochasticdiffeq, filter(x -> x.id in lane.spec_ids, cat_all.specs))
            end
        end

        stiff_plan = benchmark_plan(
            prob_lin,
            StiffODE(coverage = :core, external = :available, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
            reference = ref_lin, env = @__MODULE__, problem_name = "ODEIsolationStiff",
        )
        for lane in stiff_plan.lanes
            @test !(:mock_thirdparty_sde in lane.spec_ids)
            @test all(s -> isempty(get(s.extra, :noise_types, ())) && s.provider !== :stochasticdiffeq, filter(x -> x.id in lane.spec_ids, cat_all.specs))
        end

        # Empty noise_types SDEAlgSpec must be skipped during discovery without breaking ODE plans
        @test !any(s -> s.id === :unavailable_empty_noise_sde, cat_all.specs)

        # Public execute_plan docstring must be attached to execute_plan
        @test occursin("execute_plan(", string(@doc execute_plan))

        # Verify 18-arg positional AlgorithmSpec compatibility and string conversion
        legacy_spec = AlgorithmSpec(
            :legacy_pos_spec,
            SubString("LegacyPosSpec", 1, 13),
            (_ctx, _e) -> Tsit5(),
            (:explicit_rk,),
            :ordinarydiffeq,
            (:nonstiff,),
            :core,
            (),
            (),
            nothing,
            NamedTuple(),
            1,
            true,
            false,
            false,
            true,
            true,
            nothing,
        )
        @test get(legacy_spec.extra, :noise_types, ()) === ()
        @test legacy_spec.name isa String
        @test legacy_spec.name == "LegacyPosSpec"
        @test legacy_spec.supports_dense === true
        @test legacy_spec.id === :legacy_pos_spec
    finally
        unregister_catalog_provider!(:custom_sde_isolation_test)
    end
end

abstract type _MockSpecSuper end
struct _MockSpecSub <: _MockSpecSuper end
_mock_extract_probe(::Type{_MockSpecSub}) = :exact
_mock_extract_probe(::Type{<:_MockSpecSuper}) = :sub
_mock_extract_probe(::_MockSpecSub) = :instance
_mock_extract_probe(::Type{Any}) = :any
_mock_extract_probe(::Type{Union{Int, Float64}}) = :union

@testset "_extract_spec_type" begin
    extracted = Any[DiffEqDevTools.SciMLBenchmarkTools._extract_spec_type(m) for m in methods(_mock_extract_probe)]
    @test _MockSpecSub in extracted
    @test _MockSpecSuper in extracted
    @test count(x -> x === nothing, extracted) == 3
end

module _MockLinsolvePrecondEnv
    struct MockLU end
    struct MockRFLU end
    struct MockKLU end
    struct MockUMFPACK end
    struct MockSupernodalLU end
    struct MockGMRES{P}
        precs::P
    end
    MockGMRES(; precs = nothing) = MockGMRES(precs)


    module LinearSolve
        import ..MockLU, ..MockRFLU, ..MockKLU, ..MockUMFPACK, ..MockSupernodalLU, ..MockGMRES
        LUFactorization() = MockLU()
        RFLUFactorization() = MockRFLU()
        KLUFactorization() = MockKLU()
        UMFPACKFactorization() = MockUMFPACK()
        SupernodalLUFactorization() = MockSupernodalLU()
        KrylovJL_GMRES(; precs = nothing) = MockGMRES(; precs)
    end

    module IncompleteLU
        ilu(W; τ = 0.01) = (:mock_ilu, τ, W)
    end

    module AlgebraicMultigrid
        ruge_stuben(W) = (:mock_rs, W)
        aspreconditioner(ml) = (:mock_amg, ml)
    end

    module SparseArrays
        sparse(W) = W
    end

    module Sundials
        struct CVODE_BDF
            kwargs::Any
        end
        CVODE_BDF(; kwargs...) = CVODE_BDF(NamedTuple(kwargs))
        struct IDA
            kwargs::Any
        end
        IDA(; kwargs...) = IDA(NamedTuple(kwargs))
    end
end
module _MockLinsolveNoSparseArraysEnv
    import .._MockLinsolvePrecondEnv: LinearSolve, IncompleteLU, AlgebraicMultigrid, Sundials
end
function SciMLBase.remake(ls::_MockLinsolvePrecondEnv.MockGMRES; precs = ls.precs)
    return _MockLinsolvePrecondEnv.MockGMRES(precs)
end

struct _MockNoLinsolveAlg <: SciMLBase.AbstractODEAlgorithm end

module _RealLinsolveEnv
    import LinearSolve
    import SparseArrays
end

module _RealF32PrecondEnv
    import LinearSolve
    import SparseArrays
    module IncompleteLU
        ilu(W; τ = 0.01) = error("auto IncompleteLU must not be invoked for Float32")
    end
    module AlgebraicMultigrid
        ruge_stuben(W) = error("auto AlgebraicMultigrid must not be invoked for Float32")
        aspreconditioner(ml) = error("auto AlgebraicMultigrid must not be invoked for Float32")
    end
end

module _MockSparseTypes
    struct SparseMatrixCSC <: AbstractMatrix{Float64}
        n::Int
    end
    Base.size(M::SparseMatrixCSC) = (M.n, M.n)
    Base.getindex(M::SparseMatrixCSC, i::Int, j::Int) = i == j ? 1.0 : 0.0
end

@testset "Automatic linsolve & preconditioner sweeps (StiffODE & DAE)" begin
    # Validation checks
    @test_throws ArgumentError StiffODE(large_threshold = 0)
    @test_throws ArgumentError DAE(large_threshold = -5)
    @test_throws ArgumentError StiffODE(linsolves = :bogus)
    @test_throws ArgumentError DAE(linsolves = 42)
    @test_throws ArgumentError StiffODE(linsolves = ["" => _MockLinsolvePrecondEnv.MockKLU()])
    @test_throws ArgumentError StiffODE(preconditioners = :bogus)
    @test_throws ArgumentError StiffODE(preconditioners = [_MockLinsolvePrecondEnv.MockKLU()])
    @test_throws ArgumentError StiffODE(preconditioners = ["bad" => (; concrete_jac = true)])
    @test_throws ArgumentError StiffODE(preconditioners = ["bad" => (; precs = identity, concrete_jac = "yes")])
    @test_throws ArgumentError StiffODE(preconditioners = ["bad" => (; precs = identity, sundials_prec_side = 1.5)])

    # Default anchors use exact catalog spec IDs
    stiff_default = StiffODE()
    @test stiff_default.linsolves === :auto
    @test stiff_default.preconditioners === :auto
    @test stiff_default.linsolve_anchor_ids === nothing
    @test stiff_default.large_threshold == 100
    dae_default = DAE()
    @test dae_default.linsolves === :auto
    @test dae_default.preconditioners === :auto
    @test dae_default.large_threshold == 100

    # 1. Small dense problem keeps :auto inactive for both StiffODE and DAE
    f_small(du, u, p, t) = (du .= -u)
    prob_small = ODEProblem(f_small, [1.0, 2.0], (0.0, 0.5))
    ref_small = solve(prob_small, Rodas5P(), abstol = 1.0e-10, reltol = 1.0e-10)
    plan_small = benchmark_plan(
        prob_small,
        StiffODE(coverage = :comprehensive, external = :available, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "SmallDense",
    )
    @test all(s -> :linsolve_variant ∉ get(s, :tags, Symbol[]), plan_small.lanes[1].setups)
    @test !any(sp -> sp.id == "endpoint_linsolves_final", plan_small.plot_plan.specs)

    plan_small_dae = benchmark_plan(
        prob_small,
        DAE(coverage = :comprehensive, external = :available, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "SmallDenseDAE",
    )
    @test all(s -> :linsolve_variant ∉ get(s, :tags, Symbol[]), plan_small_dae.lanes[1].setups)
    @test !any(sp -> sp.id == "endpoint_linsolves_final", plan_small_dae.plot_plan.specs)

    # 2. Sparse problem without analytical jac activates :auto and skips Sundials :KLU
    sp_proto = _MockSparseTypes.SparseMatrixCSC(4)
    f_sparse_nojac = ODEFunction(f_small; jac_prototype = sp_proto)
    prob_sparse_nojac = ODEProblem(f_sparse_nojac, ones(4), (0.0, 0.5))
    plan_sparse_nojac = benchmark_plan(
        prob_sparse_nojac,
        StiffODE(coverage = :comprehensive, external = :available, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "SparseNoJac",
    )
    ep_setups = plan_sparse_nojac.lanes[1].setups
    ep_ids = plan_sparse_nojac.lanes[1].spec_ids
    lv_setups = filter(s -> :linsolve_variant in get(s, :tags, Symbol[]), ep_setups)
    @test !isempty(lv_setups)
    @test :fbdf_klu in ep_ids
    @test :fbdf_umfpack in ep_ids
    @test :fbdf_supernodallu in ep_ids
    @test :fbdf_gmres in ep_ids
    @test :fbdf_gmres_ilu in ep_ids
    @test :fbdf_gmres_amg in ep_ids
    @test :kencarp47_klu in ep_ids
    @test :rodas5p_klu in ep_ids
    @test :nordsieckbdf_klu in ep_ids
    # Anchor-only scoping: non-anchor :trbdf2 must NOT be expanded
    @test :trbdf2 in ep_ids
    @test !any(id -> startswith(string(id), "trbdf2_"), ep_ids)
    # Sundials :KLU skipped when prob.f.jac === nothing, :GMRES included
    @test :cvode_bdf_gmres in ep_ids
    @test !(:cvode_bdf_klu in ep_ids)
    @test any(d -> d.spec_id === :cvode_bdf_klu && occursin("jac", lowercase(d.reason)), plan_sparse_nojac.skipped)
    # Preconditioned setups carry :preconditioned and concrete_jac = true
    fbdf_ilu = only(filter(s -> s[:spec_id] === :fbdf_gmres_ilu, ep_setups))
    @test :preconditioned in fbdf_ilu[:tags]
    @test :reference ∉ fbdf_ilu[:tags]
    @test :bdf in fbdf_ilu[:tags]
    @test fbdf_ilu[:alg].concrete_jac === true
    @test fbdf_ilu[:alg].linsolve isa _MockLinsolvePrecondEnv.MockGMRES
    @test fbdf_ilu[:alg].linsolve.precs !== nothing
    @test fbdf_ilu[:name] == "FBDF (GMRES + iLU)"
    # Dedicated PlotSpec view emitted
    ls_spec = only(filter(sp -> sp.id == "endpoint_linsolves_final", plan_sparse_nojac.plot_plan.specs))
    @test ls_spec.title == "Endpoint: Linear Solvers & Preconditioners (final)"
    @test ls_spec.kind === :tags
    @test ls_spec.tags == [:linsolve_variant]
    @test ls_spec.reference_tags !== nothing

    # 3. Sparse problem WITH analytical jac includes Sundials :KLU and preconditioned :GMRES
    dummy_jac(J, u, p, t) = nothing
    dummy_prec(z, r, p, t, y, fy, gamma, delta, lr) = nothing
    dummy_psetup(p, t, u, du, jok, jcurPtr, gamma) = nothing
    f_sparse_jac = ODEFunction(f_small; jac_prototype = sp_proto, jac = dummy_jac)
    prob_sparse_jac = ODEProblem(f_sparse_jac, ones(4), (0.0, 0.5))
    custom_precs = [
        "iLU" => (;
            precs = (A, p) -> (I, I),
            concrete_jac = true,
            sundials_prec = dummy_prec,
            sundials_psetup = dummy_psetup,
            sundials_prec_side = 1,
        ),
    ]
    plan_sparse_jac = benchmark_plan(
        prob_sparse_jac,
        StiffODE(
            coverage = :comprehensive,
            external = :available,
            preconditioners = custom_precs,
            abstols = [1.0e-4],
            reltols = [1.0e-4],
            numruns = 1,
        );
        reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "SparseWithJac",
    )
    j_ids = plan_sparse_jac.lanes[1].spec_ids
    j_setups = plan_sparse_jac.lanes[1].setups
    @test !(:cvode_bdf in j_ids)
    @test :cvode_bdf_klu in j_ids
    @test :cvode_bdf_gmres in j_ids
    @test :cvode_bdf_gmres_ilu in j_ids
    cv_ilu = only(filter(s -> s[:spec_id] === :cvode_bdf_gmres_ilu, j_setups))
    @test cv_ilu[:alg].kwargs.linear_solver === :GMRES
    @test cv_ilu[:alg].kwargs.prec === dummy_prec
    @test cv_ilu[:alg].kwargs.psetup === dummy_psetup
    @test cv_ilu[:alg].kwargs.prec_side == 1
    @test :preconditioned in cv_ilu[:tags]
    @test :fbdf_gmres_ilu in j_ids
    @test !(:fbdf_gmres_amg in j_ids)

    # 4. Large dense problem activates :auto without auto-preconditioners
    prob_large = ODEProblem(f_small, ones(100), (0.0, 0.5))
    plan_large = benchmark_plan(
        prob_large,
        StiffODE(coverage = :core, external = :none, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "LargeDense",
    )
    l_ids = plan_large.lanes[1].spec_ids
    @test :fbdf_lu in l_ids
    @test :fbdf_gmres in l_ids
    @test !(:fbdf_klu in l_ids)
    @test !(:fbdf_gmres_ilu in l_ids)
    @test !(:fbdf_gmres_amg in l_ids)

    # Custom large_threshold lowers activation threshold
    plan_small_threshold = benchmark_plan(
        prob_small,
        StiffODE(coverage = :core, external = :none, large_threshold = 2, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "SmallThreshold",
    )
    @test :fbdf_lu in plan_small_threshold.lanes[1].spec_ids

    # 5. :none / nothing disable sweep even on sparse problems
    for disabled in (:none, nothing)
        plan_off = benchmark_plan(
            prob_sparse_jac,
            StiffODE(coverage = :core, external = :none, linsolves = disabled, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
            reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "Disabled",
        )
        @test all(s -> :linsolve_variant ∉ get(s, :tags, Symbol[]), plan_off.lanes[1].setups)
        @test !any(sp -> sp.id == "endpoint_linsolves_final", plan_off.plot_plan.specs)
    end

    # 6. Explicit linsolves override + custom anchor scoping + callable preconditioner
    plan_explicit = benchmark_plan(
        prob_small,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = ["MyGMRES" => _MockLinsolvePrecondEnv.MockGMRES()],
            preconditioners = ["CustomP" => (A, p) -> (I, I)],
            linsolve_anchor_ids = (:fbdf,),
            abstols = [1.0e-4],
            reltols = [1.0e-4],
            numruns = 1,
        );
        reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "ExplicitOverride",
    )
    ex_ids = plan_explicit.lanes[1].spec_ids
    @test :fbdf_mygmres in ex_ids
    @test :fbdf_mygmres_customp in ex_ids
    @test !any(id -> startswith(string(id), "rodas5p_"), ex_ids)

    # 7. Solver without linsolve field is safely skipped (via isolated catalog)
    no_linsolve_cat = AlgorithmCatalog(
        [
            AlgorithmSpec(
                id = :mock_no_linsolve,
                name = "MockNoLinsolve",
                factory = (_ctx, _env) -> _MockNoLinsolveAlg(),
                families = (:bdf,),
                provider = :ordinarydiffeq,
                domains = (:stiff,),
                coverage = :core,
            ),
        ]
    )
    plan_nolins = benchmark_plan(
        prob_sparse_jac,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolve_anchor_ids = (:mock_no_linsolve,),
            abstols = [1.0e-4],
            reltols = [1.0e-4],
            numruns = 1,
        );
        reference = ref_small, catalog = no_linsolve_cat, env = _MockLinsolvePrecondEnv, problem_name = "NoLinsolveField",
    )
    @test any(d -> d.spec_id === :mock_no_linsolve && occursin("linsolve", lowercase(d.reason)), plan_nolins.skipped)

    # 7b. Unavailable SparseArrays.sparse skips auto preconditioners with dispositions
    plan_no_sa = benchmark_plan(
        prob_sparse_nojac,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolve_anchor_ids = (:fbdf,),
            abstols = [1.0e-4],
            reltols = [1.0e-4],
            numruns = 1,
        );
        reference = ref_small, env = _MockLinsolveNoSparseArraysEnv, problem_name = "SparseNoSparseArrays",
    )
    no_sa_ids = plan_no_sa.lanes[1].spec_ids
    @test :fbdf_gmres in no_sa_ids
    @test !(:fbdf_gmres_ilu in no_sa_ids)
    @test !(:fbdf_gmres_amg in no_sa_ids)
    @test any(d -> d.spec_id === :fbdf_gmres_ilu && occursin("SparseArrays", d.reason), plan_no_sa.skipped)
    @test any(d -> d.spec_id === :fbdf_gmres_amg && occursin("SparseArrays", d.reason), plan_no_sa.skipped)

    # 8. DAE sparse residual activates :auto for :dfbdf and :ida
    res_dae(out, du, u, p, t) = (out .= du .+ u)
    dummy_dae_jac(J, du, u, p, gamma, t) = nothing
    f_dae = DAEFunction(res_dae; jac_prototype = sp_proto, jac = dummy_dae_jac)
    prob_dae_sp = DAEProblem(f_dae, ones(4), ones(4), (0.0, 0.5), differential_vars = trues(4))
    plan_dae_sp = benchmark_plan(
        prob_dae_sp,
        DAE(coverage = :core, external = :available, preconditioners = custom_precs, abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1);
        reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "SparseDAE",
    )
    dae_ids = plan_dae_sp.lanes[1].spec_ids
    @test :dfbdf_klu in dae_ids
    @test :dfbdf_gmres_ilu in dae_ids
    @test :ida_klu in dae_ids
    @test :ida_gmres in dae_ids
    @test :ida_gmres_ilu in dae_ids

    # 9. Fingerprint changes with linsolve / preconditioner settings
    @test plan_sparse_nojac.fingerprint != plan_sparse_jac.fingerprint
    plan_no_prec = benchmark_plan(
        prob_sparse_jac,
        StiffODE(
            coverage = :comprehensive, external = :available, preconditioners = :none,
            abstols = [1.0e-4], reltols = [1.0e-4], numruns = 1,
        );
        reference = ref_small, env = _MockLinsolvePrecondEnv, problem_name = "SparseWithJac",
    )
    @test plan_no_prec.fingerprint != plan_sparse_jac.fingerprint

    # 10. Plot filtering: per-family and external_baselines exclude :linsolve_variant,
    #     linsolves view selects only :linsolve_variant (+ refs), best_of_families includes winners
    tols = [1.0e-4, 1.0e-6]
    wp_anchor = WorkPrecision(
        prob_small, tols, tols, (final = [1.0e-4, 1.0e-6],), [1.0, 2.0], nothing, nothing,
        "FBDF", :final, 2, [:bdf, :ordinarydiffeq, :reference],
    )
    wp_variant = WorkPrecision(
        prob_small, tols, tols, (final = [1.0e-4, 1.0e-6],), [0.1, 0.2], nothing, nothing,
        "FBDF (GMRES + iLU)", :final, 2, [:bdf, :ordinarydiffeq, :linsolve_variant, :preconditioned],
    )
    wp_ext = WorkPrecision(
        prob_small, tols, tols, (final = [1.0e-4, 1.0e-6],), [0.8, 1.6], nothing, nothing,
        "CVODE_BDF", :final, 2, [:bdf, :sundials, :external],
    )
    wp_ext_var = WorkPrecision(
        prob_small, tols, tols, (final = [1.0e-4, 1.0e-6],), [0.5, 1.0], nothing, nothing,
        "CVODE_BDF (KLU)", :final, 2, [:bdf, :sundials, :external, :linsolve_variant],
    )
    synth_set = WorkPrecisionSet(
        [wp_anchor, wp_variant, wp_ext, wp_ext_var], 4, tols, tols, prob_small,
        [Dict{Symbol, Any}() for _ in 1:4],
        ["FBDF", "FBDF (GMRES + iLU)", "CVODE_BDF", "CVODE_BDF (KLU)"],
        :final, 1, [:final],
    )
    spec_fam = PlotSpec("endpoint_family_bdf", "BDF", :endpoint, :family, :final, :bdf, [:bdf], [:reference], 1)
    spec_ext = PlotSpec("endpoint_external", "Ext", :endpoint, :tags, :final, nothing, [:external], [:reference], 1)
    spec_lv = PlotSpec("endpoint_linsolves_final", "LS", :endpoint, :tags, :final, nothing, [:linsolve_variant], [:reference], 1)
    spec_bof = PlotSpec("endpoint_bof", "BOF", :endpoint, :best_of_families_pareto, :final, nothing, nothing, nothing, 1)
    @test DiffEqDevTools.SciMLBenchmarkTools._execute_plot_spec(synth_set, spec_fam).names == ["FBDF", "CVODE_BDF"]
    @test "FBDF (GMRES + iLU)" ∉ DiffEqDevTools.SciMLBenchmarkTools._execute_plot_spec(synth_set, spec_fam).names
    @test "CVODE_BDF (KLU)" ∉ DiffEqDevTools.SciMLBenchmarkTools._execute_plot_spec(synth_set, spec_ext).names
    @test Set(DiffEqDevTools.SciMLBenchmarkTools._execute_plot_spec(synth_set, spec_lv).names) ==
        Set(["FBDF", "FBDF (GMRES + iLU)", "CVODE_BDF (KLU)"])
    @test DiffEqDevTools.SciMLBenchmarkTools._execute_plot_spec(synth_set, spec_bof).names == ["FBDF (GMRES + iLU)"]
end

@testset "Dense/structured prototypes and Float32 sparse linsolve regressions" begin
    using LinearAlgebra: Diagonal, Tridiagonal, mul!, norm

    tol = 1.0e-4

    # 1. Dense Matrix prototype must NOT select sparse-only solvers
    M_dense = [-2.0 1.0 0.0 0.0; 1.0 -20.0 1.0 0.0; 0.0 1.0 -5.0 1.0; 0.0 0.0 1.0 -2.0]
    u0_dense = [1.0, 2.0, 3.0, 4.0]
    ref_dense_end = exp(M_dense * 1.0) * u0_dense
    exact_dense = (u0, p, t) -> exp(M_dense * t) * u0
    prob_dense_proto = ODEProblem(
        ODEFunction((du, u, p, t) -> mul!(du, M_dense, u); jac_prototype = zeros(4, 4), analytic = exact_dense),
        u0_dense,
        (0.0, 1.0),
    )
    dense_bound = 10 * tol * (1 + norm(ref_dense_end, Inf))

    plan_dense_auto = benchmark_plan(
        prob_dense_proto,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = :auto,
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        );
        env = _RealLinsolveEnv,
        problem_name = "DenseProtoAuto",
    )
    d_ids = plan_dense_auto.lanes[1].spec_ids
    @test !(:fbdf_klu in d_ids)
    @test !(:fbdf_umfpack in d_ids)
    @test !(:fbdf_supernodallu in d_ids)
    @test :fbdf_lu in d_ids
    @test :fbdf_gmres in d_ids
    rep_dense_auto = execute_plan(plan_dense_auto; verbose = None())
    @test isempty(rep_dense_auto.failures)
    for wp in rep_dense_auto.endpoint.wps
        @test isfinite(wp.errors.final[1]) && wp.errors.final[1] <= dense_bound
    end
    for s in plan_dense_auto.lanes[1].setups
        sol = solve(prob_dense_proto, s[:alg]; abstol = tol, reltol = tol)
        @test SciMLBase.successful_retcode(sol)
        @test norm(sol.u[end] - ref_dense_end, Inf) <= dense_bound
    end

    plan_dense_none = benchmark_plan(
        prob_dense_proto,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = :none,
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        );
        env = _RealLinsolveEnv,
        problem_name = "DenseProtoNone",
    )
    @test all(s -> :linsolve_variant ∉ get(s, :tags, Symbol[]), plan_dense_none.lanes[1].setups)
    rep_dense_none = execute_plan(plan_dense_none; verbose = None())
    @test isempty(rep_dense_none.failures)
    for wp in rep_dense_none.endpoint.wps
        @test isfinite(wp.errors.final[1]) && wp.errors.final[1] <= dense_bound
    end

    # Structured Tridiagonal and Diagonal prototypes skip sparse-only and dense-LU solvers
    M_tri = Tridiagonal(fill(1.0, 3), [-2.0, -20.0, -5.0, -2.0], fill(1.0, 3))
    ref_tri_end = exp(Matrix(M_tri) * 1.0) * u0_dense
    prob_tri_proto = ODEProblem(
        ODEFunction(
            (du, u, p, t) -> mul!(du, M_tri, u);
            jac_prototype = similar(M_tri),
            analytic = (u0, p, t) -> exp(Matrix(M_tri) * t) * u0,
        ),
        u0_dense,
        (0.0, 1.0),
    )
    plan_tri = benchmark_plan(
        prob_tri_proto,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = :auto,
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        );
        env = _RealLinsolveEnv,
        problem_name = "TriProtoAuto",
    )
    tri_ids = plan_tri.lanes[1].spec_ids
    @test !(:fbdf_klu in tri_ids)
    @test !(:fbdf_umfpack in tri_ids)
    @test !(:fbdf_supernodallu in tri_ids)
    @test !(:fbdf_lu in tri_ids)
    @test :fbdf_gmres in tri_ids
    rep_tri = execute_plan(plan_tri; verbose = None())
    @test isempty(rep_tri.failures)
    tri_bound = 10 * tol * (1 + norm(ref_tri_end, Inf))
    for wp in rep_tri.endpoint.wps
        @test isfinite(wp.errors.final[1]) && wp.errors.final[1] <= tri_bound
    end

    M_diag = Diagonal([-2.0, -20.0, -5.0, -2.0])
    ref_diag_end = exp(Matrix(M_diag) * 1.0) * u0_dense
    prob_diag_proto = ODEProblem(
        ODEFunction(
            (du, u, p, t) -> mul!(du, M_diag, u);
            jac_prototype = similar(M_diag),
            analytic = (u0, p, t) -> exp(Matrix(M_diag) * t) * u0,
        ),
        u0_dense,
        (0.0, 1.0),
    )
    plan_diag = benchmark_plan(
        prob_diag_proto,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = :auto,
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        );
        env = _RealLinsolveEnv,
        problem_name = "DiagProtoAuto",
    )
    @test !(:fbdf_lu in plan_diag.lanes[1].spec_ids)
    @test :fbdf_gmres in plan_diag.lanes[1].spec_ids
    rep_diag = execute_plan(plan_diag; verbose = None())
    @test isempty(rep_diag.failures)
    diag_bound = 10 * tol * (1 + norm(ref_diag_end, Inf))
    for wp in rep_diag.endpoint.wps
        @test isfinite(wp.errors.final[1]) && wp.errors.final[1] <= diag_bound
    end

    # Explicit sparse-only linsolve on dense prototype is skipped with a disposition
    plan_dense_explicit_klu = benchmark_plan(
        prob_dense_proto,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = [LinearSolve.KLUFactorization()],
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        );
        env = _RealLinsolveEnv,
        problem_name = "DenseExplicitKLU",
    )
    @test !(:fbdf_klu in plan_dense_explicit_klu.lanes[1].spec_ids)
    @test any(d -> d.spec_id === :fbdf_klu && occursin("sparse", lowercase(d.reason)), plan_dense_explicit_klu.skipped)

    # 2. Float32 sparse exact-solution regressions + Float64 control
    n = 6
    # Mildly nonsymmetric: Julia 1.10 LTS lacks bunchkaufman! for symmetric SparseMatrixCSC{Float32}.
    M64 = SparseArrays.spdiagm(-1 => fill(1.0, n - 1), 0 => vcat(-2.0, fill(-20.0, n - 2), -2.0), 1 => fill(0.5, n - 1))
    M32 = SparseArrays.SparseMatrixCSC{Float32, Int}(M64)
    u0_32 = Float32.(1:n)
    u0_64 = Float64.(1:n)
    ref_end_64 = exp(Matrix(M64) * 1.0) * u0_64
    exact32 = (u0, p, t) -> Float32.(exp(Matrix(M64) * Float64(t)) * Float64.(u0))
    exact64 = (u0, p, t) -> exp(Matrix(M64) * t) * u0
    bound32 = max(10 * tol, 100 * Float64(eps(Float32))) * (1 + norm(ref_end_64, Inf))
    bound64 = 10 * tol * (1 + norm(ref_end_64, Inf))

    prob32_iip = ODEProblem(
        ODEFunction((du, u, p, t) -> mul!(du, M32, u); jac_prototype = similar(M32), analytic = exact32),
        u0_32,
        (0.0f0, 1.0f0),
    )
    prob32_oop = ODEProblem{false}(
        ODEFunction{false}((u, p, t) -> M32 * u; jac_prototype = similar(M32), analytic = exact32),
        u0_32,
        (0.0f0, 1.0f0),
    )
    prob64_iip = ODEProblem(
        ODEFunction((du, u, p, t) -> mul!(du, M64, u); jac_prototype = similar(M64), analytic = exact64),
        u0_64,
        (0.0, 1.0),
    )

    function _assert_f32_plan_and_exec(prob, prof, env_mod, name; expect_ad::Bool = false)
        plan = benchmark_plan(prob, prof; env = env_mod, problem_name = name)
        ids = plan.lanes[1].spec_ids
        @test !(:fbdf_klu in ids)
        @test !(:fbdf_umfpack in ids)
        @test !(:fbdf_gmres_ilu in ids)
        @test !(:fbdf_gmres_amg in ids)
        @test :fbdf_supernodallu in ids
        @test :fbdf_gmres in ids
        @test any(d -> d.spec_id === :fbdf_gmres_ilu && occursin("Float32", d.reason), plan.skipped)
        @test any(d -> d.spec_id === :fbdf_gmres_amg && occursin("Float32", d.reason), plan.skipped)
        rep = execute_plan(plan; verbose = None())
        @test isempty(rep.failures)
        for wp in rep.endpoint.wps
            @test isfinite(wp.errors.final[1]) && wp.errors.final[1] <= bound32
        end
        for s in plan.lanes[1].setups
            sol = solve(prob, s[:alg]; abstol = tol, reltol = tol)
            @test SciMLBase.successful_retcode(sol)
            @test sol.retcode !== SciMLBase.ReturnCode.Unstable
            @test norm(Float64.(sol.u[end]) - ref_end_64, Inf) <= bound32
        end
        if expect_ad
            @test :autodiff_variants in rep.lane_order
            for wp in rep.autodiff_variants.wps
                @test isfinite(wp.errors.final[1]) && wp.errors.final[1] <= bound32
            end
            ad_lane = only(l for l in plan.lanes if l.name === :autodiff_variants)
            for s in ad_lane.setups
                sol = solve(prob, s[:alg]; abstol = tol, reltol = tol)
                @test SciMLBase.successful_retcode(sol)
                @test sol.retcode !== SciMLBase.ReturnCode.Unstable
                @test norm(Float64.(sol.u[end]) - ref_end_64, Inf) <= bound32
            end
        end
        return plan, rep
    end

    # 2a. Default :auto on Float32 sparse in-place
    plan_f32_auto, _ = _assert_f32_plan_and_exec(
        prob32_iip,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = :auto,
            preconditioners = :auto,
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        ),
        _RealF32PrecondEnv,
        "Float32SparseAuto",
    )
    @test any(d -> d.spec_id === :fbdf_klu && occursin("Float32", d.reason), plan_f32_auto.skipped)
    @test any(d -> d.spec_id === :fbdf_umfpack && occursin("Float32", d.reason), plan_f32_auto.skipped)

    # 2b. Explicit compatible solvers + auto preconditioners on Float32 sparse in-place
    _assert_f32_plan_and_exec(
        prob32_iip,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = [
                "SupernodalLU" => LinearSolve.SupernodalLUFactorization(),
                "GMRES" => LinearSolve.KrylovJL_GMRES(),
            ],
            preconditioners = :auto,
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        ),
        _RealF32PrecondEnv,
        "Float32SparseExplicitAutoPrec",
    )

    # 2c. Out-of-place Float32 sparse with default :auto
    _assert_f32_plan_and_exec(
        prob32_oop,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = :auto,
            preconditioners = :auto,
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        ),
        _RealF32PrecondEnv,
        "Float32SparseOOP",
    )

    # 2d. Existing AD path on Float32 sparse
    _assert_f32_plan_and_exec(
        prob32_iip,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = :auto,
            preconditioners = :auto,
            ad_backends = [AutoForwardDiff(), AutoFiniteDiff()],
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        ),
        _RealF32PrecondEnv,
        "Float32SparseAD",
        expect_ad = true,
    )

    # 2e. Float64 sparse control retains KLU, UMFPACK, SupernodalLU, and GMRES
    plan_f64 = benchmark_plan(
        prob64_iip,
        StiffODE(
            coverage = :core,
            external = :none,
            linsolves = :auto,
            preconditioners = :none,
            linsolve_anchor_ids = (:fbdf,),
            exclude = [:rosenbrock23, :trbdf2],
            abstols = [tol],
            reltols = [tol],
            numruns = 1,
        );
        env = _RealLinsolveEnv,
        problem_name = "Float64SparseControl",
    )
    f64_ids = plan_f64.lanes[1].spec_ids
    @test :fbdf_klu in f64_ids
    @test :fbdf_umfpack in f64_ids
    @test :fbdf_supernodallu in f64_ids
    @test :fbdf_gmres in f64_ids
    rep_f64 = execute_plan(plan_f64; verbose = None())
    @test isempty(rep_f64.failures)
    for wp in rep_f64.endpoint.wps
        @test isfinite(wp.errors.final[1]) && wp.errors.final[1] <= bound64
    end
end

@testset "Sparse stiff plot plan excludes :linsolve_variant from external_baselines and family counts" begin
    # Lane with 2 Rosenbrock base setups (incl. :reference), 1 FBDF base setup,
    # 1 FBDF (KLU) :linsolve_variant, and 1 CVODE_BDF (KLU) :external :linsolve_variant.
    setups = Dict{Symbol, Any}[
        Dict(:alg => Rosenbrock23(), :name => "Rosenbrock23", :tags => [:rosenbrock, :reference]),
        Dict(:alg => Rodas5P(), :name => "Rodas5P", :tags => [:rosenbrock]),
        Dict(:alg => FBDF(), :name => "FBDF", :tags => [:bdf]),
        Dict(:alg => FBDF(), :name => "FBDF (KLU)", :tags => [:bdf, :linsolve_variant]),
        Dict(:alg => FBDF(), :name => "CVODE_BDF (KLU)", :tags => [:bdf, :external, :linsolve_variant]),
    ]
    spec_ids = [:rosenbrock23, :rodas5p, :fbdf, :fbdf_klu, :cvode_bdf_klu]
    lane = LaneSpec(
        :endpoint, setups, spec_ids, [1.0e-4], [1.0e-4], [:final], :final, NamedTuple(), nothing
    )
    lanes = [lane]
    filtered = DiffEqDevTools._filter_linsolve_variants(lanes)
    @test length(lane.setups) == 5 # original lane not mutated
    @test length(filtered[1].setups) == 3
    @test filtered[1].spec_ids == [:rosenbrock23, :rodas5p, :fbdf]

    pp = DiffEqDevTools._append_linsolve_plot_specs(
        DiffEqDevTools._build_plot_plan(filtered), lanes
    )
    ids = Set(sp.id for sp in pp.specs)
    @test "external_baselines" ∉ ids
    @test "family_bdf" ∉ ids
    @test "family_rosenbrock" in ids
    @test "best_of_families" in ids
    @test "endpoint_linsolves_final" in ids
end
