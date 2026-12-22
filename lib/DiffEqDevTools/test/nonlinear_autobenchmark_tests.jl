using DiffEqDevTools, NonlinearSolve, StaticArrays, Plots, Test

ENV["GKSwstype"] = "100"

@testset "Nonlinear catalog discovery" begin
    cat = default_catalog(; env = @__MODULE__)
    ids = Set(s.id for s in cat.specs)

    @test :newton_raphson in ids
    @test :trust_region in ids
    @test :levenberg_marquardt in ids
    @test :gauss_newton in ids
    @test :bounded_trust_region in ids
    @test :broyden in ids
    @test :dfsane in ids
    @test :simple_newton_raphson in ids
    @test :simple_trust_region in ids
    @test :brent in ids
    @test :bisection in ids
    @test :itp in ids
    @test :muller in ids

    # Native nonlinear providers remain available with external = :none.
    native_nl = catalog_specs(cat; domain = :nonlinear, coverage = :recommended, external = :none)
    @test any(s -> s.id === :newton_raphson, native_nl)
    @test any(s -> s.id === :simple_newton_raphson, native_nl)
    @test all(s -> :external ∉ s.tags, native_nl)

    # External wrapper specs are selected by external = :only and excluded by external = :none.
    ext_nl = catalog_specs(cat; domain = :nonlinear, coverage = :comprehensive, external = :only)
    @test all(s -> :external in s.tags, ext_nl)

    # Interval specs are native under external = :none.
    native_int = catalog_specs(cat; domain = :interval_nonlinear, coverage = :core, external = :none)
    @test any(s -> s.id === :brent, native_int)
    @test any(s -> s.id === :bisection, native_int)
    @test any(s -> s.id === :itp, native_int)

    # Nonlinear specs carry capability metadata in extra.
    btr = only(s for s in cat.specs if s.id === :bounded_trust_region)
    @test btr.extra.spec_kind === :nonlinear
    @test btr.extra.bounds === true
    @test btr.extra.nlls === true
    @test btr.extra.sparse_jac === true
    @test btr.extra.krylov === true

    nr = only(s for s in cat.specs if s.id === :newton_raphson)
    @test nr.provider === :nonlinearsolve
    @test nr.extra.bounds === false
    @test nr.extra.sparse_jac === true
    @test nr.extra.krylov === true

    muller = only(s for s in cat.specs if s.id === :muller)
    @test muller.extra.bracketing === false

    # Backward-compatible 18-argument positional AlgorithmSpec constructor.
    dummy_factory = (_ctx, _env) -> NewtonRaphson()
    spec_kw = AlgorithmSpec(;
        id = :compat_spec,
        name = "CompatSpec",
        factory = dummy_factory,
        families = (:newton,),
        provider = :custom,
        domains = (:nonlinear,),
        coverage = :core,
        roles = (),
        tags = (:custom,),
        applicable = nothing,
        solve_kwargs = NamedTuple(),
        supports_dense = false,
        supports_inplace = true,
        supports_static = false,
        supports_autodiff = true,
        supports_mass_matrix = false,
        supports_differential_vars_dense = false,
        unavailable_reason = nothing,
    )
    spec_pos = AlgorithmSpec(
        :compat_spec,
        "CompatSpec",
        dummy_factory,
        (:newton,),
        :custom,
        (:nonlinear,),
        :core,
        (),
        (:custom,),
        nothing,
        NamedTuple(),
        false,
        true,
        false,
        true,
        false,
        false,
        nothing,
    )
    for fn in fieldnames(AlgorithmSpec)
        @test getfield(spec_pos, fn) == getfield(spec_kw, fn)
    end
    @test spec_pos.extra == NamedTuple()

    # Tag classification recognizes nonlinear families, providers, and domains.
    @test tag_kind(:newton) === :family
    @test tag_kind(:trust_region) === :family
    @test tag_kind(:least_squares) === :family
    @test tag_kind(:quasi_newton) === :family
    @test tag_kind(:spectral) === :family
    @test tag_kind(:bracketing) === :family
    @test tag_kind(:bounded) === :family
    @test tag_kind(:nonlinearsolve) === :provider
    @test tag_kind(:simplenonlinearsolve) === :provider
    @test tag_kind(:bracketingnonlinearsolve) === :provider
    @test tag_kind(:nonlinear) === :domain
    @test tag_kind(:nlls) === :domain
    @test tag_kind(:interval_nonlinear) === :domain

    # benchmark_plan docstring stays attached.
    @test occursin("benchmark_plan(", string(@doc benchmark_plan))
end

@testset "Nonlinear applicability callbacks (0/1/2-arg)" begin
    calls = Ref((0, 0, 0))
    app0 = () -> (calls[] = (calls[][1] + 1, calls[][2], calls[][3]); false)
    app1 = (_ctx) -> (calls[] = (calls[][1], calls[][2] + 1, calls[][3]); false)
    app2 = (_ctx, _env) -> (calls[] = (calls[][1], calls[][2], calls[][3] + 1); false)
    specs = [
        AlgorithmSpec(
            id = :cb0, name = "CB0", factory = (_c, _e) -> NewtonRaphson(),
            domains = (:nonlinear,), provider = :nonlinearsolve, coverage = :core,
            applicable = DiffEqDevTools._wrap_applicable(app0, true, true),
            extra = (spec_kind = :nonlinear,),
        ),
        AlgorithmSpec(
            id = :cb1, name = "CB1", factory = (_c, _e) -> NewtonRaphson(),
            domains = (:nonlinear,), provider = :nonlinearsolve, coverage = :core,
            applicable = DiffEqDevTools._wrap_applicable(app1, true, true),
            extra = (spec_kind = :nonlinear,),
        ),
        AlgorithmSpec(
            id = :cb2, name = "CB2", factory = (_c, _e) -> NewtonRaphson(),
            domains = (:nonlinear,), provider = :nonlinearsolve, coverage = :core,
            applicable = DiffEqDevTools._wrap_applicable(app2, true, true),
            extra = (spec_kind = :nonlinear,),
        ),
    ]
    prob = NonlinearProblem((u, p) -> u .- p, [0.0, 0.0], [1.0, 2.0])
    prof = NonlinearRootfind(coverage = :core, external = :none, abstols = [1.0e-8], reltols = [1.0e-8], numruns = 1)
    plan = benchmark_plan(prob, prof; catalog = AlgorithmCatalog(specs), env = @__MODULE__)
    @test isempty(plan.lanes)
    @test calls[] == (1, 1, 1)
    @test Set(d.spec_id for d in plan.skipped) == Set([:cb0, :cb1, :cb2])
end

@testset "NonlinearRootfind profile" begin
    f(u, p) = 3u .^ 3 .+ 2u .^ 2 .+ u .- p
    prob = NonlinearProblem(f, [1.0, 6.0], [1.0, 3.0])
    sprob = NonlinearProblem(f, @SVector([1.0, 6.0]), @SVector([1.0, 3.0]))
    ref = solve(prob, NewtonRaphson(); abstol = 1.0e-15, reltol = 1.0e-15)

    # Standard unbounded plan excludes bounded solvers by default.
    prof = NonlinearRootfind(
        coverage = :core,
        external = :none,
        abstols = [1.0e-6, 1.0e-9],
        reltols = [1.0e-6, 1.0e-9],
        numruns = 2,
    )
    plan = benchmark_plan(prob, prof; env = @__MODULE__, reference = ref)
    ep = only(plan.lanes)
    @test ep.name === :endpoint
    @test :newton_raphson in ep.spec_ids
    @test :trust_region in ep.spec_ids
    @test :bounded_trust_region ∉ ep.spec_ids

    # Shared raw vector, solution, and nested pair references preserve full state vector
    # with static_prob enabled AND with include_static = false (regression for P0 #1).
    f_lin(u, p) = u .- p
    p_lin = NonlinearProblem(f_lin, zeros(2), [3.0, 4.0])
    ps_lin = NonlinearProblem(f_lin, @SVector(zeros(2)), @SVector([3.0, 4.0]))
    ref_lin_sol = solve(p_lin, NewtonRaphson(); abstol = 1.0e-15, reltol = 1.0e-15)
    for r in ([3.0, 4.0], ref_lin_sol, [[3.0, 4.0], @SVector([3.0, 4.0])])
        rep_pair = autobenchmark(
            p_lin,
            NonlinearRootfind(
                coverage = :core, external = :none, include_static = true,
                abstols = [1.0e-12], reltols = [1.0e-12], numruns = 1,
            );
            env = @__MODULE__, static_prob = ps_lin, reference = r,
        )
        @test Set(only(rep_pair.plan.lanes).spec_ids) ==
            Set([:newton_raphson, :trust_region, :newton_raphson_static, :trust_region_static])
        for wp in rep_pair.endpoint.wps
            @test isapprox(wp.errors.l2[1], 0.0; atol = 1.0e-10)
            @test isapprox(wp.errors.l∞[1], 0.0; atol = 1.0e-10)
        end

        rep_nostatic = autobenchmark(
            p_lin,
            NonlinearRootfind(
                coverage = :core, external = :none, include_static = false,
                abstols = [1.0e-12], reltols = [1.0e-12], numruns = 1,
            );
            env = @__MODULE__, static_prob = ps_lin, reference = r,
        )
        @test Set(only(rep_nostatic.plan.lanes).spec_ids) ==
            Set([:newton_raphson, :trust_region])
        for wp in rep_nostatic.endpoint.wps
            @test isapprox(wp.errors.l2[1], 0.0; atol = 1.0e-10)
            @test isapprox(wp.errors.l∞[1], 0.0; atol = 1.0e-10)
        end
    end

    # Direct WorkPrecisionSet with paired [prob, static_prob] and raw vector reference.
    wp_pair_direct = WorkPrecisionSet(
        [p_lin, ps_lin], [1.0e-12], [1.0e-12],
        [
            Dict(:alg => NewtonRaphson(), :prob_choice => 1),
            Dict(:alg => NewtonRaphson(), :prob_choice => 2),
        ];
        numruns = 1, appxsol = [3.0, 4.0], error_estimates = [:l2, :l∞],
    )
    for wp in wp_pair_direct.wps
        @test isapprox(wp.errors.l2[1], 0.0; atol = 1.0e-10)
        @test isapprox(wp.errors.l∞[1], 0.0; atol = 1.0e-10)
    end

    # Incompatible nested reference on single problem throws eagerly.
    @test_throws ArgumentError benchmark_plan(
        p_lin, prof; env = @__MODULE__, reference = [[3.0, 4.0], @SVector([3.0, 4.0])]
    )

    # Sparse/Krylov filtering.
    prof_kry = NonlinearRootfind(
        coverage = :recommended,
        external = :none,
        require_sparse_jac = true,
        require_krylov = true,
        abstols = [1.0e-6],
        reltols = [1.0e-6],
        numruns = 1,
    )
    plan_kry = benchmark_plan(prob, prof_kry; env = @__MODULE__)
    ep_kry = only(plan_kry.lanes)
    @test :newton_raphson in ep_kry.spec_ids
    @test :trust_region in ep_kry.spec_ids
    @test :broyden ∉ ep_kry.spec_ids
    @test :dfsane ∉ ep_kry.spec_ids

    # Derivative-free (require_autodiff = false) and extra_setups.
    prof_df = NonlinearRootfind(
        coverage = :recommended,
        external = :none,
        require_autodiff = false,
        extra_setups = [Dict{Symbol, Any}(:alg => NewtonRaphson(), :name => "CustomNR")],
        abstols = [1.0e-6],
        reltols = [1.0e-6],
        numruns = 1,
    )
    plan_df = benchmark_plan(prob, prof_df; env = @__MODULE__)
    ep_df = only(plan_df.lanes)
    @test :broyden in ep_df.spec_ids
    @test :dfsane in ep_df.spec_ids
    @test :newton_raphson ∉ ep_df.spec_ids
    @test :extra_1 in ep_df.spec_ids

    # Bounded problem automatically selects bounded solvers and skips unbounded ones.
    bprob = NonlinearProblem(f, [0.5, 0.5], [1.0, 3.0]; lb = [0.0, 0.0], ub = [10.0, 10.0])
    prof_b = NonlinearRootfind(
        coverage = :recommended,
        external = :none,
        abstols = [1.0e-6, 1.0e-9],
        reltols = [1.0e-6, 1.0e-9],
        numruns = 2,
    )
    plan_b = benchmark_plan(bprob, prof_b; env = @__MODULE__)
    ep_b = only(plan_b.lanes)
    @test :bounded_trust_region in ep_b.spec_ids
    @test :trust_region_reflective in ep_b.spec_ids
    @test :newton_raphson ∉ ep_b.spec_ids
    @test plan_b.fingerprint != plan.fingerprint
    rep_b = execute_plan(plan_b)
    @test all(isfinite, rep_b.endpoint.wps[1].errors.l∞)

    # include_bounded = true on unbounded problem includes both.
    prof_ib = NonlinearRootfind(
        coverage = :recommended,
        external = :none,
        include_bounded = true,
        abstols = [1.0e-6],
        reltols = [1.0e-6],
        numruns = 1,
    )
    plan_ib = benchmark_plan(prob, prof_ib; env = @__MODULE__)
    @test :newton_raphson in only(plan_ib.lanes).spec_ids
    @test :bounded_trust_region in only(plan_ib.lanes).spec_ids

    # Validation guards: only :endpoint output allowed.
    @test_throws ArgumentError NonlinearRootfind(outputs = (:dense_output,))
    @test_throws ArgumentError NonlinearRootfind(outputs = (:timeseries,))
    @test_throws ArgumentError NonlinearRootfind(outputs = (:unknown_lane,))
    @test_throws ArgumentError NonlinearLeastSquares(outputs = (:timeseries,))
    @test_throws ArgumentError IntervalNonlinear(outputs = (:unknown_lane,))
    @test length(benchmark_plan(prob, NonlinearRootfind(coverage = :core, external = :none, outputs = (:endpoint,)); env = @__MODULE__).lanes) == 1
    @test_throws ErrorException NonlinearRootfind(error_estimates = (:final,))
    @test_throws ArgumentError benchmark_plan(prob, prof; env = @__MODULE__, dae_prob = prob)
    @test_throws ArgumentError benchmark_plan(prob, prof; env = @__MODULE__, dense_reference = ref)

    # Pareto plot_views and persistence round-trip.
    rep = autobenchmark(
        prob,
        NonlinearRootfind(
            coverage = :core,
            external = :none,
            abstols = [1.0e-5, 1.0e-8],
            reltols = [1.0e-5, 1.0e-8],
            numruns = 2,
            reference_ids = (:newton_raphson,),
        );
        env = @__MODULE__,
        reference = ref,
        best_ranking = :pareto,
        all_error_estimates = true,
    )
    views = plot_views(rep)
    @test !isempty(views)
    @test any(p -> p.first.kind === :best_of_families_pareto, views)
    for (_, sub) in views
        @test_nowarn plot(sub)
    end
    mktempdir() do dir
        path = joinpath(dir, "nl_report.jls")
        save_report(path, rep)
        loaded = load_report(path; expected_fingerprint = rep.fingerprint)
        @test loaded.fingerprint == rep.fingerprint
        @test loaded.plan.profile isa NonlinearRootfind
        @test loaded.endpoint.N == rep.endpoint.N
        @test available_errors(loaded.endpoint) == available_errors(rep.endpoint)
    end

    # Works on a classic Rosenbrock residual problem.
    f_rosen(u, p) = [1.0 - u[1], 10.0 * (u[2] - u[1]^2)]
    prob_rosen = NonlinearProblem(f_rosen, [-1.2, 1.0])
    plan_rosen = benchmark_plan(prob_rosen, prof; env = @__MODULE__)
    @test :newton_raphson in only(plan_rosen.lanes).spec_ids
end

@testset "NonlinearLeastSquares profile & fingerprint error source" begin
    fnlls(u, p) = [u[1]^2 - p[1], u[2]^2 - p[2], u[1] + u[2] - 1.0]
    prob = NonlinearLeastSquaresProblem(fnlls, [1.0, 1.0], [1.0, 2.0])
    prof = NonlinearLeastSquares(
        coverage = :recommended,
        external = :none,
        abstols = [1.0e-5, 1.0e-8],
        reltols = [1.0e-5, 1.0e-8],
        numruns = 2,
        exclude = [:simple_newton_raphson],
    )
    plan = benchmark_plan(prob, prof; env = @__MODULE__)
    ep = only(plan.lanes)
    @test :trust_region in ep.spec_ids
    @test :levenberg_marquardt in ep.spec_ids
    @test :gauss_newton in ep.spec_ids
    @test :simple_newton_raphson ∉ ep.spec_ids
    @test :newton_raphson ∉ ep.spec_ids
    @test ep.default_error_estimate === :l2

    rep = execute_plan(plan)
    @test rep.endpoint.error_estimate === :l2
    @test available_errors(rep.endpoint) == [:l2, :l∞]
    @test any(wp -> all(isfinite, wp.errors.l2), rep.endpoint.wps)
    mktempdir() do dir
        path = joinpath(dir, "nlls_report.jls")
        save_report(path, rep)
        loaded = load_report(path; expected_fingerprint = rep.fingerprint)
        @test loaded.plan.profile isa NonlinearLeastSquares
        @test loaded.fingerprint == rep.fingerprint
    end

    # Residual norm (sqrt(2)) vs reference error (0) must have distinct fingerprints
    # and be rejected by default in diff_reports (regression for P0 #3).
    p_ls = NonlinearLeastSquaresProblem((u, p) -> [u[1] - 1.0, u[1] - 3.0], [0.0])
    prof_ls = NonlinearLeastSquares(
        coverage = :core, external = :none,
        abstols = [1.0e-8], reltols = [1.0e-8], numruns = 1,
    )
    plan_res_1 = benchmark_plan(p_ls, prof_ls; env = @__MODULE__)
    plan_res_2 = benchmark_plan(p_ls, prof_ls; env = @__MODULE__)
    plan_ref = benchmark_plan(p_ls, prof_ls; env = @__MODULE__, reference = [2.0])
    @test plan_res_1.fingerprint == plan_res_2.fingerprint
    @test plan_res_1.fingerprint != plan_ref.fingerprint

    rep_res = execute_plan(plan_res_1)
    rep_ref = execute_plan(plan_ref)
    @test isapprox(rep_res.endpoint.wps[1].errors.l2[1], sqrt(2.0); atol = 1.0e-6)
    @test isapprox(rep_ref.endpoint.wps[1].errors.l2[1], 0.0; atol = 1.0e-6)
    @test_throws ArgumentError diff_reports(rep_res, rep_ref)
end

@testset "IntervalNonlinear profile" begin
    prob = IntervalNonlinearProblem((u, p) -> u * sin(u) - p, (0.0, 2.0), 0.5)
    ref = solve(prob, Brent(); abstol = 1.0e-15, reltol = 1.0e-15)

    prof_core = IntervalNonlinear(
        coverage = :core,
        external = :none,
        abstols = [1.0e-6, 1.0e-10],
        reltols = [1.0e-6, 1.0e-10],
        numruns = 2,
    )
    plan_core = benchmark_plan(prob, prof_core; env = @__MODULE__, reference = ref)
    ep_core = only(plan_core.lanes)
    @test :brent in ep_core.spec_ids
    @test :bisection in ep_core.spec_ids
    @test :itp in ep_core.spec_ids
    @test :muller ∉ ep_core.spec_ids

    # require_bracketing = false at comprehensive coverage includes :muller;
    # require_bracketing = true skips it with a disposition record.
    prof_comp_brack = IntervalNonlinear(
        coverage = :comprehensive,
        external = :none,
        require_bracketing = true,
        abstols = [1.0e-6],
        reltols = [1.0e-6],
        numruns = 1,
    )
    plan_comp_brack = benchmark_plan(prob, prof_comp_brack; env = @__MODULE__, reference = ref)
    @test :muller ∉ only(plan_comp_brack.lanes).spec_ids
    @test any(d -> d.spec_id === :muller && !d.included, plan_comp_brack.skipped)

    prof_comp = IntervalNonlinear(
        coverage = :comprehensive,
        external = :none,
        require_bracketing = false,
        abstols = [1.0e-6],
        reltols = [1.0e-6],
        numruns = 1,
    )
    plan_comp = benchmark_plan(prob, prof_comp; env = @__MODULE__, reference = ref)
    @test :muller in only(plan_comp.lanes).spec_ids
    @test plan_comp.fingerprint != plan_core.fingerprint

    rep = execute_plan(plan_core)
    @test available_errors(rep.endpoint) == [:l2, :l∞]
    @test all(wp -> all(wp.errors.l∞ .< 1.0e-5), rep.endpoint.wps)
    @test !isempty(plot_views(rep))
    mktempdir() do dir
        path = joinpath(dir, "int_report.jls")
        save_report(path, rep)
        loaded = load_report(path; expected_fingerprint = rep.fingerprint)
        @test loaded.plan.profile isa IntervalNonlinear
        @test loaded.fingerprint == rep.fingerprint
    end

    # Failed interval solves must be recorded as failures, never :ok or Pareto winners
    # (regression for P0 #2).
    p_sq = IntervalNonlinearProblem((u, p) -> u^2 - p, (1.0, 2.0), 2.0)
    rep_fail = autobenchmark(
        p_sq,
        IntervalNonlinear(
            coverage = :core, external = :none,
            abstols = [1.0e-8], reltols = [1.0e-8],
            maxiters = 1, numruns = 1,
        );
        env = @__MODULE__,
    )
    @test length(rep_fail.failures) == 3
    tbl = report_table(rep_fail)
    @test !isempty(tbl.status)
    @test all(s -> s !== :ok, tbl.status)
    @test isempty(pareto_frontier(rep_fail.endpoint))
end
