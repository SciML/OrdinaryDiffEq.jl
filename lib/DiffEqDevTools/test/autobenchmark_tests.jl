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
