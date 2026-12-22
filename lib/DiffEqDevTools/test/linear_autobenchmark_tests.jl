using DiffEqDevTools
using LinearAlgebra
using Random
using SciMLBase
using Test

const _HAS_LINEARSOLVE = Base.find_package("LinearSolve") !== nothing &&
    Base.find_package("SparseArrays") !== nothing

# Custom AbstractMatrix wrapper preserving type on copy/deepcopy (for P0 #4 regression test)
struct WrappedDiagMatrix{T} <: AbstractMatrix{T}
    data::Matrix{T}
end
Base.size(M::WrappedDiagMatrix) = size(M.data)
Base.getindex(M::WrappedDiagMatrix, i::Int, j::Int) = M.data[i, j]
Base.copy(M::WrappedDiagMatrix) = WrappedDiagMatrix(copy(M.data))

# Recording linear algorithm to verify dispatch preservation (P0 #5 regression test)
struct RecordingLinearAlg <: SciMLBase.AbstractLinearAlgorithm
    seen::Vector{Tuple{Bool, DataType}}
end
function SciMLBase.solve(prob::SciMLBase.LinearProblem, alg::RecordingLinearAlg; kwargs...)
    push!(alg.seen, (SciMLBase.isinplace(prob), typeof(prob.A)))
    u = Matrix(prob.A) \ prob.b
    return SciMLBase.build_linear_solution(alg, u, nothing, nothing; retcode = ReturnCode.Success)
end
function SciMLBase.init(prob::SciMLBase.LinearProblem, alg::RecordingLinearAlg; kwargs...)
    return (prob = prob, alg = alg, b = prob.b)
end

@testset "Linear tag taxonomy, options, and AlgorithmSpec compatibility" begin
    @test tag_kind(:lu) === :family
    @test tag_kind(:qr) === :family
    @test tag_kind(:cholesky) === :family
    @test tag_kind(:sparse_lu) === :family
    @test tag_kind(:sparse_cholesky) === :family
    @test tag_kind(:krylov) === :family
    @test tag_kind(:linearsolve) === :provider
    @test tag_kind(:pardiso) === :provider
    @test tag_kind(:linear_solver) === :domain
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
    @test p_dense.reference_ids == (:default_linear_solver, :lu, :qr)
    @test_throws ArgumentError DenseLinearSolve(coverage = :invalid)
    @test_throws ArgumentError DenseLinearSolve(external = :invalid)
    @test_throws ArgumentError DenseLinearSolve(outputs = (:bogus,))
    @test_throws ArgumentError DenseLinearSolve(abstols = [1.0e-4, 1.0e-6], reltols = [1.0e-4])
    @test_throws ArgumentError DenseLinearSolve(numruns = 0)

    p_sparse = SparseLinearSolve()
    @test p_sparse isa AbstractBenchmarkProfile
    @test p_sparse.coverage === :recommended
    @test p_sparse.outputs == (:factorize,)
    @test p_sparse.include_iterative == false
    @test p_sparse.include_cache_reuse == false
    @test p_sparse.reference_ids == (:default_linear_solver, :umfpack, :klu)
    @test_throws ArgumentError SparseLinearSolve(coverage = :invalid)
    @test_throws ArgumentError SparseLinearSolve(outputs = (:bogus,))

    # One-sided tolerance override produces paired defaults
    abs_o, rel_o = DiffEqDevTools._default_tolerances(DenseLinearSolve(reltols = [1.0e-6]))
    @test abs_o == [1.0e-6]
    @test rel_o == [1.0e-6]
    abs_o2, rel_o2 = DiffEqDevTools._default_tolerances(DenseLinearSolve(abstols = [1.0e-5, 1.0e-7]))
    @test abs_o2 == [1.0e-5, 1.0e-7]
    @test rel_o2 == [1.0e-5, 1.0e-7]

    # Backward-compatible 18-arg positional AlgorithmSpec constructor with convertible types
    spec_str = AlgorithmSpec(
        :pos_lu, "LU", (_ctx, _env) -> nothing, (:lu,), :linearsolve, (:linear,),
        :core, (), (), nothing, NamedTuple(), true, true, false, false, false, false, nothing,
    )
    spec_sub = AlgorithmSpec(
        :pos_lu, SubString("LUtest", 1, 2), (_ctx, _env) -> nothing, (:lu,), :linearsolve, (:linear,),
        :core, (), (), nothing, NamedTuple(), true, true, false, false, false, false, nothing,
    )
    @test spec_str.name == "LU"
    @test spec_sub.name == "LU"
    @test spec_str.extra == NamedTuple()
    @test spec_sub.extra == NamedTuple()

    A = rand(MersenneTwister(1), 6, 6) + 6I
    b = rand(MersenneTwister(2), 6)
    prob = LinearProblem(A, b)
    ctx = benchmark_context(prob, p_dense)
    @test ctx.domain === :linear
    @test ctx.state_dim == 6
    @test ctx.jacobian_structure === :dense

    @test_throws ArgumentError benchmark_plan(prob, p_dense; static_prob = prob)
    @test_throws ArgumentError benchmark_plan(prob, p_dense; dae_prob = prob)

    # Inferred Float64 timing helper
    t_inf = @inferred DiffEqDevTools._measure_min_time(() -> 0.01, 2, 1.0)
    @test t_inf === 0.01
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
    dense_qr_spec = AlgorithmSpec(
        id = :fake_dense_qr,
        name = "FakeDenseQR",
        factory = (_ctx, _env) -> nothing,
        families = (:qr,),
        provider = :linearsolve,
        domains = (:linear,),
        coverage = :core,
        extra = (
            linear_alg = true,
            dense = true,
            sparse = false,
            iterative = false,
            spd_only = false,
            rectangular = true,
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
    cat = AlgorithmCatalog([ode_spec, dense_spec, dense_qr_spec, sparse_spec, ext_linear_spec])

    @test [s.id for s in catalog_specs(cat; domain = :nonstiff)] == [:fake_ode]
    @test isempty(catalog_specs(cat; domain = :stiff))
    @test isempty(catalog_specs(cat; domain = :dae))
    @test Set(s.id for s in catalog_specs(cat; domain = :linear, external = :none)) ==
        Set([:fake_dense_lu, :fake_dense_qr, :fake_sparse_lu])
    @test [s.id for s in catalog_specs(cat; domain = :linear, external = :only)] ==
        [:fake_ext_sparse]
    @test length(catalog_specs(cat; domain = :linear, external = :available)) == 4

    A = rand(MersenneTwister(3), 5, 5) + 5I
    b = rand(MersenneTwister(4), 5)
    prob = LinearProblem(A, b)
    plan = benchmark_plan(prob, DenseLinearSolve(coverage = :core); catalog = cat)
    @test length(plan.lanes) == 1
    @test plan.lanes[1].name === :factorize
    @test Set(plan.lanes[1].spec_ids) == Set([:fake_dense_lu, :fake_dense_qr])
    @test any(d -> d.spec_id === :fake_sparse_lu && !d.included, plan.skipped)
    @test !any(d -> d.spec_id === :fake_ode, plan.dispositions)

    # :linear domain tag must NOT leak into setup tags and create a bogus family_linear plot
    for s in plan.lanes[1].setups
        @test :linear ∉ s[:tags]
        @test :linear_solver in s[:tags]
    end
    plot_ids = Set(ps.id for ps in plan.plot_plan.specs)
    @test "family_lu" in plot_ids
    @test "family_qr" in plot_ids
    @test !("family_linear" in plot_ids)

    # Dispatch preservation regression: LinearProblem{false}(Transpose(A), b)
    At = transpose(Matrix(Diagonal(1.0:6.0)))
    bt = ones(6)
    prob_oop = LinearProblem{false}(At, bt)
    rec = RecordingLinearAlg(Tuple{Bool, DataType}[])
    wp_rec = WorkPrecision(prob_oop, rec, [1.0e-4], [1.0e-4]; numruns = 1)
    @test all(x -> x == (false, typeof(At)), rec.seen)
    @test all(<(1.0e-12), wp_rec.errors.relres)

    # Copy preserves wrapper and isolates backing storage
    p_copy = DiffEqDevTools._copy_linear_problem(prob_oop)
    @test SciMLBase.isinplace(p_copy) == false
    @test p_copy.A isa Transpose
    @test parent(p_copy.A) !== parent(prob_oop.A)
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

        for dom in (:nonstiff, :stiff, :dae)
            dom_ids = Set(s.id for s in catalog_specs(cat; domain = dom, coverage = :comprehensive))
            @test isempty(intersect(dom_ids, lin_ids))
        end

        core_lin_ids = Set(
            s.id for s in catalog_specs(cat; domain = :linear, coverage = :core, external = :none)
        )
        @test :lu in core_lin_ids
        @test :umfpack in core_lin_ids
        @test :krylov_gmres in core_lin_ids
    end

    @testset "Astra round-1 regression tests (P0s & P2s)" begin
        # P0 #1: Float32 small nonzero RHS relres must NOT understate 100% error
        Af = Float32[2 1; 1 3]
        bf = fill(1.0f-12, 2)
        prob_f32 = LinearProblem(Af, bf)
        indep_f32 = solve(prob_f32, KrylovJL_GMRES(); abstol = 1.0e-4, reltol = 1.0e-4)
        expected_f32 = Float64(norm(Af * indep_f32.u - bf) / norm(bf))
        wp_f32 = WorkPrecision(
            prob_f32, KrylovJL_GMRES(), [1.0e-4], [1.0e-4]; numruns = 1, name = "GMRES-F32",
        )
        @test wp_f32.errors.relres[1] ≈ expected_f32 rtol = 1.0e-6
        @test wp_f32.errors.relres[1] ≈ 1.0 rtol = 1.0e-6

        # Unit-scale Float32 control
        bf_unit = Float32[1.0, 2.0]
        prob_f32_u = LinearProblem(Af, bf_unit)
        indep_u = solve(prob_f32_u, KrylovJL_GMRES(); abstol = 1.0e-4, reltol = 1.0e-4)
        expected_u = Float64(norm(Af * indep_u.u - bf_unit) / norm(bf_unit))
        wp_u = WorkPrecision(prob_f32_u, KrylovJL_GMRES(), [1.0e-4], [1.0e-4]; numruns = 1)
        @test wp_u.errors.relres[1] ≈ expected_u rtol = 1.0e-6

        # Exact zero RHS reports absolute residual
        errs_zero = DiffEqDevTools._linear_errors(Af, Float32[0, 0], Float32[0, 0], [:relres])
        @test errs_zero[:relres] == 0.0
        errs_zero_nz = DiffEqDevTools._linear_errors(Af, Float32[1, 0], Float32[0, 0], [:relres])
        @test errs_zero_nz[:relres] ≈ Float64(norm(Af * Float32[1, 0]))

        # P0 #2: Resolve lane does not reuse original system's reference
        A_id = Matrix(1.0I, 2, 2)
        b_id = [1.0, 2.0]
        rep_id = autobenchmark(
            LinearProblem(A_id, b_id),
            DenseLinearSolve(coverage = :core, include_cache_reuse = true, numruns = 1);
            reference = copy(b_id),
        )
        for wp in rep_id.lanes[:factorize].wps
            @test all(==(0.0), wp.errors.relres)
            @test all(==(0.0), wp.errors.l2)
        end
        for wp in rep_id.lanes[:resolve].wps
            @test all(==(0.0), wp.errors.relres)
            @test all(==(0.0), wp.errors.l2)
        end
        # Non-identity control with exact reference for factorize
        A_ctrl = [2.0 1.0; 1.0 3.0]
        b_ctrl = [1.0, 2.0]
        rep_ctrl = autobenchmark(
            LinearProblem(A_ctrl, b_ctrl),
            DenseLinearSolve(coverage = :core, include_cache_reuse = true, numruns = 1);
            reference = A_ctrl \ b_ctrl,
        )
        for wp in rep_ctrl.lanes[:factorize].wps
            @test all(<(1.0e-13), wp.errors.l2)
        end
        for wp in rep_ctrl.lanes[:resolve].wps
            @test all(<(1.0e-13), wp.errors.relres)
            @test all(<(1.0e-13), wp.errors.l2)
        end

        # P0 #3: Warm-started cache reuse restores original RHS state and snapshots stats
        A_ws = Matrix(Diagonal(1.0:8.0))
        b_ws = ones(8)
        alg_ws = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.Previous)
        b_target = DiffEqDevTools._derive_resolve_rhs(b_ws)
        c_ref = init(LinearProblem(copy(A_ws), copy(b_ws)), alg_ws; abstol = 1.0e-10, reltol = 1.0e-10)
        solve!(c_ref)
        c_ref.b = copy(b_target)
        s_ref = solve!(c_ref)
        wp_ws = WorkPrecision(
            LinearProblem(A_ws, b_ws), alg_ws, [1.0e-10], [1.0e-10];
            cache_reuse = true, numruns = 2,
        )
        @test wp_ws.stats[1].niter == s_ref.stats.niter
        @test wp_ws.stats[1].niter > 0
        @test wp_ws.errors.relres[1] ≈ Float64(norm(A_ws * s_ref.u - b_target) / norm(b_target)) rtol = 1.0e-6

        # P0 #4: Unresolved default polyalgorithm (alg === nothing) evaluates every tolerance
        Aw = WrappedDiagMatrix(Matrix(Diagonal(1.0:20.0)))
        bw = ones(20)
        tols = [1.0e-2, 1.0e-10]
        s_loose = solve(LinearProblem(copy(Aw), copy(bw)), nothing; abstol = tols[1], reltol = tols[1])
        s_tight = solve(LinearProblem(copy(Aw), copy(bw)), nothing; abstol = tols[2], reltol = tols[2])
        wp_def = WorkPrecision(LinearProblem(Aw, bw), nothing, tols, tols; numruns = 1)
        @test wp_def.errors.relres[1] ≈ Float64(norm(Aw * s_loose.u - bw) / norm(bw)) rtol = 1.0e-6
        @test wp_def.errors.relres[2] ≈ Float64(norm(Aw * s_tight.u - bw) / norm(bw)) rtol = 1.0e-6
        @test wp_def.errors.relres[2] < wp_def.errors.relres[1]

        # Default polyalgorithm is not tagged :direct
        plan_def = benchmark_plan(LinearProblem(Aw, bw), DenseLinearSolve(coverage = :core))
        def_idx = findfirst(==(:default_linear_solver), plan_def.lanes[1].spec_ids)
        @test def_idx !== nothing
        @test :direct ∉ plan_def.lanes[1].setups[def_idx][:tags]
        @test :polyalgorithm in plan_def.lanes[1].setups[def_idx][:tags]

        # P2: WorkPrecisionSet defaults to :relres for LinearProblem
        wps_def = WorkPrecisionSet(
            LinearProblem(A_ctrl, b_ctrl), [1.0e-4, 1.0e-8], [1.0e-4, 1.0e-8],
            [Dict{Symbol, Any}(:alg => LUFactorization(), :name => "LU")];
            numruns = 1,
        )
        @test wps_def.error_estimate === :relres
        @test all(<(1.0e-13), wps_def.wps[1].errors.relres)

        # P2: Invalid metric throws ArgumentError even when solver fails
        prob_neg = LinearProblem(Matrix(-2.0I, 6, 6), ones(6))
        @test_throws ArgumentError WorkPrecision(
            prob_neg, CholeskyFactorization(), [1.0e-4], [1.0e-4]; error_estimate = :bad_metric,
        )
        @test_throws ArgumentError WorkPrecision(
            prob_neg, LUFactorization(), [1.0e-4, 1.0e-8], [1.0e-4],
        )

        # P2: Wrapped sparse matrix detected as :sparse; >256 SPD cutoff reports unchecked reason
        S_wrap = Symmetric(sparse(Matrix(1.0I, 2, 2)))
        @test benchmark_context(LinearProblem(S_wrap, ones(2)), SparseLinearSolve()).jacobian_structure === :sparse
        big_id = Matrix(1.0I, 257, 257)
        plan_big_unk = benchmark_plan(LinearProblem(big_id, ones(257)), DenseLinearSolve(coverage = :recommended))
        @test !(:cholesky in plan_big_unk.lanes[1].spec_ids)
        @test any(d -> d.spec_id === :cholesky && occursin("256", d.reason), plan_big_unk.skipped)
        plan_big_spd = benchmark_plan(LinearProblem(big_id, ones(257)), DenseLinearSolve(coverage = :recommended, spd = true))
        @test :cholesky in plan_big_spd.lanes[1].spec_ids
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

        A_gen = randn(rng, 16, 16) + 4I
        A_gen[1, 2] += 10.0
        prob_gen = LinearProblem(A_gen, copy(b))
        plan_gen = benchmark_plan(prob_gen, DenseLinearSolve(coverage = :recommended))
        @test !(:cholesky in plan_gen.lanes[1].spec_ids)
        @test any(d -> d.spec_id === :cholesky && !d.included, plan_gen.skipped)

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

        views = plot_views(report)
        @test !isempty(views)
        @test any(p -> p.first.kind === :best_of_families_pareto, views)
        @test any(p -> p.first.lane === :resolve, views)
        @test !any(p -> p.first.id == "family_linear", views)
        for (spec, subset) in views
            @test subset isa WorkPrecisionSet
            @test subset.error_estimate === spec.error_estimate
        end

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
        S = spdiagm(-1 => fill(-1.0, n - 1), 0 => fill(4.0, n), 1 => fill(-1.0, n - 1))
        b = randn(rng, n)
        S_orig = copy(S)
        b_orig = copy(b)
        prob_sp = LinearProblem(S, b)

        ctx = benchmark_context(prob_sp, SparseLinearSolve())
        @test ctx.domain === :linear
        @test ctx.jacobian_structure === :sparse

        S_nonsym = copy(S)
        S_nonsym[1, 2] = 0.5
        plan_nonsym = benchmark_plan(
            LinearProblem(S_nonsym, copy(b)),
            SparseLinearSolve(coverage = :recommended),
        )
        @test !(:cholmod in plan_nonsym.lanes[1].spec_ids)
        @test any(d -> d.spec_id === :cholmod && !d.included, plan_nonsym.skipped)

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

        md = report_summary_markdown(report)
        @test occursin("SparseSPD", md)
        @test occursin(":factorize", md)
        @test occursin(":resolve", md)
    end
else
    @info "LinearSolve/SparseArrays not installed in test env; skipping live LinearSolve tests."
end
