using DiffEqDevTools
using LinearAlgebra
using Random
using SciMLBase
using Test

const _HAS_LINEARSOLVE = Base.find_package("LinearSolve") !== nothing &&
    Base.find_package("SparseArrays") !== nothing

@testset "Linear tag taxonomy and profile construction" begin
    @test tag_kind(:lu) === :family
    @test tag_kind(:qr) === :family
    @test tag_kind(:cholesky) === :family
    @test tag_kind(:sparse_lu) === :family
    @test tag_kind(:sparse_cholesky) === :family
    @test tag_kind(:krylov) === :family
    @test tag_kind(:linearsolve) === :provider
    @test tag_kind(:pardiso) === :provider
    @test tag_kind(:factorize) === :variant
    @test tag_kind(:resolve) === :variant
    @test tag_kind(:cache_reuse) === :variant
    @test tag_kind(:direct) === :variant
    @test tag_kind(:iterative) === :variant
    @test tag_kind(:spd) === :variant
    @test tag_kind(:rectangular) === :variant

    p_dense = DenseLinearSolve()
    @test p_dense isa AbstractBenchmarkProfile
    @test p_dense.coverage === :recommended
    @test p_dense.outputs == (:factorize,)
    @test p_dense.include_iterative == false
    @test p_dense.include_cache_reuse == false
    @test_throws ArgumentError DenseLinearSolve(coverage = :invalid)

    p_sparse = SparseLinearSolve()
    @test p_sparse isa AbstractBenchmarkProfile
    @test p_sparse.coverage === :recommended
    @test p_sparse.outputs == (:factorize,)
    @test p_sparse.include_iterative == false
    @test p_sparse.include_cache_reuse == false
    @test_throws ArgumentError SparseLinearSolve(coverage = :invalid)

    A = rand(MersenneTwister(1), 6, 6) + 6I
    b = rand(MersenneTwister(2), 6)
    prob = LinearProblem(A, b)
    ctx = benchmark_context(prob, p_dense)
    @test ctx.domain === :linear
    @test ctx.state_dim == 6
    @test ctx.jacobian_structure === :dense

    @test_throws ArgumentError benchmark_plan(prob, p_dense; static_prob = prob)
    @test_throws ArgumentError benchmark_plan(prob, p_dense; dae_prob = prob)
end

@testset "Synthetic LinearAlgSpec catalog isolation" begin
    ode_spec = AlgorithmSpec(
        id = :fake_ode,
        name = "FakeODE",
        factory = (_ctx, _env) -> nothing,
        families = (:explicit_rk,),
        provider = :ordinarydiffeq,
        domains = (:nonstiff,),
        coverage = :core,
    )
    dense_spec = AlgorithmSpec(
        id = :fake_dense_lu,
        name = "FakeDenseLU",
        factory = (_ctx, _env) -> nothing,
        families = (:lu,),
        provider = :linearsolve,
        domains = (:linear,),
        coverage = :core,
        extra = (
            linear_alg = true,
            dense = true,
            sparse = false,
            iterative = false,
            spd_only = false,
            rectangular = false,
            gpu = false,
            distributed = false,
        ),
    )
    sparse_spec = AlgorithmSpec(
        id = :fake_sparse_lu,
        name = "FakeSparseLU",
        factory = (_ctx, _env) -> nothing,
        families = (:sparse_lu,),
        provider = :linearsolve,
        domains = (:linear,),
        coverage = :core,
        extra = (
            linear_alg = true,
            dense = false,
            sparse = true,
            iterative = false,
            spd_only = false,
            rectangular = false,
            gpu = false,
            distributed = false,
        ),
    )
    ext_linear_spec = AlgorithmSpec(
        id = :fake_ext_sparse,
        name = "FakeExtSparse",
        factory = (_ctx, _env) -> nothing,
        families = (:sparse_lu,),
        provider = :pardiso,
        domains = (:linear,),
        coverage = :core,
        tags = (:external,),
        extra = (
            linear_alg = true,
            dense = false,
            sparse = true,
            iterative = false,
            spd_only = false,
            rectangular = false,
            gpu = false,
            distributed = false,
        ),
    )
    cat = AlgorithmCatalog([ode_spec, dense_spec, sparse_spec, ext_linear_spec])

    @test [s.id for s in catalog_specs(cat; domain = :nonstiff)] == [:fake_ode]
    @test isempty(catalog_specs(cat; domain = :stiff))
    @test isempty(catalog_specs(cat; domain = :dae))
    @test Set(s.id for s in catalog_specs(cat; domain = :linear, external = :none)) ==
        Set([:fake_dense_lu, :fake_sparse_lu])
    @test [s.id for s in catalog_specs(cat; domain = :linear, external = :only)] ==
        [:fake_ext_sparse]
    @test length(catalog_specs(cat; domain = :linear, external = :available)) == 3

    A = rand(MersenneTwister(3), 5, 5) + 5I
    b = rand(MersenneTwister(4), 5)
    prob = LinearProblem(A, b)
    plan = benchmark_plan(prob, DenseLinearSolve(coverage = :core); catalog = cat)
    @test length(plan.lanes) == 1
    @test plan.lanes[1].name === :factorize
    @test plan.lanes[1].spec_ids == [:fake_dense_lu]
    @test any(d -> d.spec_id === :fake_sparse_lu && !d.included, plan.skipped)
    @test !any(d -> d.spec_id === :fake_ode, plan.dispositions)
end

if _HAS_LINEARSOLVE
    @eval using LinearSolve
    @eval using SparseArrays

    @testset "Live LinearSolve discovery and ODE catalog isolation" begin
        cat = default_catalog()
        lin_specs = catalog_specs(cat; domain = :linear, coverage = :comprehensive)
        lin_ids = Set(s.id for s in lin_specs)
        @test :default_linear_solver in lin_ids
        @test :lu in lin_ids
        @test :qr in lin_ids
        @test :cholesky in lin_ids
        @test :umfpack in lin_ids
        @test :klu in lin_ids
        @test :cholmod in lin_ids
        @test :krylov_gmres in lin_ids

        # ODE/DDE/DAE domains must never include linear specs
        for dom in (:nonstiff, :stiff, :dae)
            dom_ids = Set(s.id for s in catalog_specs(cat; domain = dom, coverage = :comprehensive))
            @test isempty(intersect(dom_ids, lin_ids))
        end

        # Verify built-in provider handling for external = :none
        core_lin_ids = Set(
            s.id for s in catalog_specs(cat; domain = :linear, coverage = :core, external = :none)
        )
        @test :lu in core_lin_ids
        @test :umfpack in core_lin_ids
        @test :krylov_gmres in core_lin_ids
    end

    @testset "DenseLinearSolve square SPD vs general and rectangular" begin
        rng = MersenneTwister(42)
        M = randn(rng, 16, 16)
        A_spd = M * M' + 16I
        b = randn(rng, 16)
        A_spd_orig = copy(A_spd)
        b_orig = copy(b)
        prob_spd = LinearProblem(A_spd, b)

        plan_spd = benchmark_plan(
            prob_spd,
            DenseLinearSolve(
                coverage = :recommended,
                include_iterative = false,
                include_cache_reuse = true,
                abstols = [1.0e-4, 1.0e-8],
                numruns = 2,
            );
            problem_name = "DenseSPD",
            best_ranking = :pareto,
        )
        @test [l.name for l in plan_spd.lanes] == [:factorize, :resolve]
        @test :cholesky in plan_spd.lanes[1].spec_ids
        @test :lu in plan_spd.lanes[1].spec_ids
        @test :default_linear_solver in plan_spd.lanes[1].spec_ids
        @test !(:umfpack in plan_spd.lanes[1].spec_ids)
        @test !(:krylov_gmres in plan_spd.lanes[1].spec_ids)

        # Non-SPD matrix must exclude spd_only solvers like :cholesky
        A_gen = randn(rng, 16, 16) + 4I
        A_gen[1, 2] += 10.0
        prob_gen = LinearProblem(A_gen, copy(b))
        plan_gen = benchmark_plan(prob_gen, DenseLinearSolve(coverage = :recommended))
        @test !(:cholesky in plan_gen.lanes[1].spec_ids)
        @test any(d -> d.spec_id === :cholesky && !d.included, plan_gen.skipped)

        # Rectangular least-squares matrix must keep only rectangular-capable solvers
        A_rect = randn(rng, 18, 8)
        b_rect = randn(rng, 18)
        prob_rect = LinearProblem(A_rect, b_rect)
        plan_rect = benchmark_plan(
            prob_rect,
            DenseLinearSolve(coverage = :comprehensive, include_iterative = true),
        )
        rect_ids = Set(plan_rect.lanes[1].spec_ids)
        @test :qr in rect_ids
        @test :svd in rect_ids
        @test :krylov_lsmr in rect_ids
        @test !(:lu in rect_ids)
        @test !(:cholesky in rect_ids)

        # Execute SPD plan (both factorize and cache-reuse resolve lanes)
        report = execute_plan(plan_spd)
        @test report.lane_order == [:factorize, :resolve]
        @test A_spd == A_spd_orig
        @test b == b_orig
        for lname in (:factorize, :resolve)
            wp_set = report.lanes[lname]
            @test :relres in available_errors(wp_set)
            @test :l2 in available_errors(wp_set)
            for wp in wp_set.wps
                @test all(isfinite, wp.errors.relres)
                @test all(<(1.0e-10), wp.errors.relres)
                @test all(t -> isfinite(t) && t > 0, wp.times)
            end
        end

        # Verify Pareto plot views work with :relres
        views = plot_views(report)
        @test !isempty(views)
        @test any(p -> p.first.kind === :best_of_families_pareto, views)
        @test any(p -> p.first.lane === :resolve, views)
        for (spec, subset) in views
            @test subset isa WorkPrecisionSet
            @test subset.error_estimate === spec.error_estimate
        end

        # Verify save_report / load_report round-trip
        mktempdir() do dir
            path = joinpath(dir, "dense_linear_report.jls")
            save_report(path, report)
            loaded = load_report(path)
            @test loaded.plan.profile isa DenseLinearSolve
            @test loaded.lane_order == [:factorize, :resolve]
            @test loaded.fingerprint == report.fingerprint
            @test loaded.lanes[:factorize].names == report.lanes[:factorize].names
            @test loaded.lanes[:factorize].wps[1].errors.relres ==
                report.lanes[:factorize].wps[1].errors.relres
            @test loaded.plan.prob == (; size = (16, 16))
        end

        # Verify direct-solver failure (Cholesky on negative-definite matrix) yields NaN cleanly
        prob_neg = LinearProblem(Matrix(-2.0I, 6, 6), ones(6))
        wp_fail = WorkPrecision(
            prob_neg, CholeskyFactorization(), [1.0e-4, 1.0e-8], [1.0e-4, 1.0e-8];
            name = "FailChol", numruns = 2,
        )
        @test all(isnan, wp_fail.errors.relres)
        @test all(isnan, wp_fail.times)
        @test_throws ArgumentError WorkPrecision(
            prob_spd, LUFactorization(), [1.0e-6], [1.0e-6]; error_estimate = :final,
        )
    end

    @testset "SparseLinearSolve direct, iterative, cache reuse, and persistence" begin
        rng = MersenneTwister(99)
        n = 30
        # Build SPD tridiagonal-like sparse matrix
        S = spdiagm(-1 => fill(-1.0, n - 1), 0 => fill(4.0, n), 1 => fill(-1.0, n - 1))
        b = randn(rng, n)
        S_orig = copy(S)
        b_orig = copy(b)
        prob_sp = LinearProblem(S, b)

        ctx = benchmark_context(prob_sp, SparseLinearSolve())
        @test ctx.domain === :linear
        @test ctx.jacobian_structure === :sparse

        # Non-SPD sparse skips CHOLMOD
        S_nonsym = copy(S)
        S_nonsym[1, 2] = 0.5
        plan_nonsym = benchmark_plan(
            LinearProblem(S_nonsym, copy(b)),
            SparseLinearSolve(coverage = :recommended),
        )
        @test !(:cholmod in plan_nonsym.lanes[1].spec_ids)
        @test any(d -> d.spec_id === :cholmod && !d.included, plan_nonsym.skipped)

        # Full autobenchmark with iterative + cache reuse + explicit extra setup
        report = autobenchmark(
            prob_sp,
            SparseLinearSolve(
                coverage = :core,
                include_iterative = true,
                include_cache_reuse = true,
                abstols = [1.0e-4, 1.0e-8],
                numruns = 2,
                exclude = [:default_linear_solver],
                extra_setups = [
                    Dict{Symbol, Any}(
                        :alg => UMFPACKFactorization(),
                        :name => "CustomUMFPACK",
                        :tags => [:sparse_lu, :reference],
                    ),
                ],
            );
            problem_name = "SparseSPD",
            best_ranking = :pareto,
        )
        @test S == S_orig
        @test b == b_orig
        @test report.lane_order == [:factorize, :resolve]
        fac_ids = Set(report.plan.lanes[1].spec_ids)
        @test :umfpack in fac_ids
        @test :klu in fac_ids
        @test :krylov_gmres in fac_ids
        @test !(:default_linear_solver in fac_ids)
        @test !(:lu in fac_ids)
        @test "CustomUMFPACK" in report.lanes[:factorize].names

        for lname in (:factorize, :resolve)
            wp_set = report.lanes[lname]
            for wp in wp_set.wps
                @test all(isfinite, wp.errors.relres)
                @test all(<(1.0e-3), wp.errors.relres)
                @test all(t -> isfinite(t) && t > 0, wp.times)
            end
        end

        views = plot_views(report)
        @test any(p -> p.first.kind === :best_of_families_pareto, views)

        mktempdir() do dir
            path = joinpath(dir, "sparse_linear_report.jls")
            save_report(path, report)
            loaded = load_report(path)
            @test loaded.plan.profile isa SparseLinearSolve
            @test loaded.lane_order == [:factorize, :resolve]
            @test loaded.fingerprint == report.fingerprint
            @test loaded.plan.prob == (; size = (n, n))
        end

        # Verify summary markdown works on linear report
        md = report_summary_markdown(report)
        @test occursin("SparseSPD", md)
        @test occursin(":factorize", md)
        @test occursin(":resolve", md)
    end
else
    @info "LinearSolve/SparseArrays not installed in test env; skipping live LinearSolve tests."
end
