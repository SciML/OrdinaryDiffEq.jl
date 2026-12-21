using DiffEqDevTools
using SciMLBase
using ADTypes
using Plots
using Test

# --- Mock Optimization algorithms & specs (run without Optimization.jl installed) ---

struct _MockLocalGradAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockLocalHessAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockLocalDFAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockLocalBoundedOnlyAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockLocalNoBoundsAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockLocalConsAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockLocalFailAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockLocalMaxItersAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockLocalNaNObjAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockLocalKwargAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockGlobalAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockGlobalBoundedAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockGlobalFailAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockMisDomainOptAlg <: SciMLBase.AbstractOptimizationAlgorithm end
struct _MockFakeAD <: ADTypes.AbstractADType end

SciMLBase.allowsbounds(::_MockLocalGradAlg) = true
SciMLBase.requiresgradient(::_MockLocalGradAlg) = true
SciMLBase.allowsbounds(::_MockLocalHessAlg) = true
SciMLBase.requiresgradient(::_MockLocalHessAlg) = true
SciMLBase.requireshessian(::_MockLocalHessAlg) = true
SciMLBase.allowsbounds(::_MockLocalDFAlg) = true
SciMLBase.allowsbounds(::_MockLocalBoundedOnlyAlg) = true
SciMLBase.requiresbounds(::_MockLocalBoundedOnlyAlg) = true
SciMLBase.allowsbounds(::_MockLocalNoBoundsAlg) = false
SciMLBase.allowsbounds(::_MockLocalConsAlg) = true
SciMLBase.allowsconstraints(::_MockLocalConsAlg) = true
SciMLBase.requiresgradient(::_MockLocalConsAlg) = true
SciMLBase.allowsbounds(::_MockLocalFailAlg) = true
SciMLBase.allowsbounds(::_MockLocalMaxItersAlg) = true
SciMLBase.allowsbounds(::_MockLocalNaNObjAlg) = true
SciMLBase.allowsbounds(::_MockLocalKwargAlg) = true
SciMLBase.allowsbounds(::_MockGlobalAlg) = true
SciMLBase.allowsbounds(::_MockGlobalBoundedAlg) = true
SciMLBase.requiresbounds(::_MockGlobalBoundedAlg) = true
SciMLBase.allowsbounds(::_MockGlobalFailAlg) = true
SciMLBase.allowsbounds(::_MockMisDomainOptAlg) = true

const _OPT_KWARG_SEEN = Ref{Any}(nothing)

SciMLBase.alg_spec(::Type{<:_MockLocalGradAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_local_grad,
    name = "MockLocalGrad",
    provider = :mock_opt,
    families = (:quasi_newton,),
    coverage = :core,
    roles = (:reference,),
)
SciMLBase.alg_spec(::Type{<:_MockLocalHessAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_local_hess,
    name = "MockLocalHess",
    provider = :mock_opt,
    families = (:newton,),
    coverage = :recommended,
)
SciMLBase.alg_spec(::Type{<:_MockLocalDFAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_local_df,
    name = "MockLocalDF",
    provider = :mock_opt,
    families = (:simplex,),
    coverage = :core,
    derivative_free = true,
)
SciMLBase.alg_spec(::Type{<:_MockLocalBoundedOnlyAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_bounded_only,
    name = "MockBoundedOnly",
    provider = :mock_opt,
    families = (:trust_region,),
    coverage = :recommended,
)
SciMLBase.alg_spec(::Type{<:_MockLocalNoBoundsAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_no_bounds,
    name = "MockNoBounds",
    provider = :mock_opt,
    families = (:conjugate_gradient,),
    coverage = :recommended,
)
SciMLBase.alg_spec(::Type{<:_MockLocalConsAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_cons,
    name = "MockCons",
    provider = :mock_opt,
    families = (:interior_point,),
    coverage = :recommended,
)
SciMLBase.alg_spec(::Type{<:_MockLocalFailAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_fail,
    name = "MockFail",
    provider = :mock_opt,
    families = (:first_order,),
    coverage = :comprehensive,
)
SciMLBase.alg_spec(::Type{<:_MockLocalMaxItersAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_maxiters,
    name = "MockMaxIters",
    provider = :mock_opt,
    families = (:first_order,),
    coverage = :comprehensive,
)
SciMLBase.alg_spec(::Type{<:_MockLocalNaNObjAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_nanobj,
    name = "MockNaNObj",
    provider = :mock_opt,
    families = (:first_order,),
    coverage = :comprehensive,
)
SciMLBase.alg_spec(::Type{<:_MockLocalKwargAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_kwarg,
    name = "MockKwarg",
    provider = :mock_opt,
    families = (:quasi_newton,),
    coverage = :comprehensive,
    solve_kwargs = (; custom_opt_kw = 42),
)
SciMLBase.alg_spec(::Type{<:_MockGlobalAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_global,
    name = "MockGlobal",
    provider = :mock_opt,
    families = (:evolutionary,),
    coverage = :recommended,
    global_opt = true,
    derivative_free = true,
    stochastic = true,
    fixed_budget = true,
)
SciMLBase.alg_spec(::Type{<:_MockGlobalBoundedAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_global_bounded,
    name = "MockGlobalBounded",
    provider = :mock_opt,
    families = (:metaheuristic,),
    coverage = :recommended,
    global_opt = true,
    derivative_free = true,
    stochastic = true,
    fixed_budget = true,
)
SciMLBase.alg_spec(::Type{<:_MockGlobalFailAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_global_fail,
    name = "MockGlobalFail",
    provider = :mock_opt,
    families = (:swarm,),
    coverage = :comprehensive,
    global_opt = true,
    derivative_free = true,
    stochastic = true,
    fixed_budget = true,
)
# Intentionally carries :nonstiff domain to verify ODE profiles ignore OptimizationAlgSpecs
SciMLBase.alg_spec(::Type{<:_MockMisDomainOptAlg}) = SciMLBase.OptimizationAlgSpec(
    id = :mock_opt_misdomain,
    name = "MockMisDomainOpt",
    provider = :mock_opt,
    families = (:quasi_newton,),
    domains = (:nonstiff, :optimization),
    coverage = :core,
)

function _mock_opt_sol(prob, alg, u, obj, retcode; fevals = 10)
    stats = SciMLBase.OptimizationStats(; iterations = 5, time = 1.0e-4, fevals = fevals)
    return SciMLBase.build_solution(SciMLBase.DefaultOptimizationCache(prob.f, prob.p), alg, u, obj; retcode, stats)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalGradAlg; abstol = 1.0e-6, reltol = 1.0e-6, kwargs...)
    tol = min(Float64(abstol), Float64(reltol))
    u = [1.0, 1.0]
    obj = max(tol * 0.5, 0.0)
    return _mock_opt_sol(prob, alg, u, obj, SciMLBase.ReturnCode.Success; fevals = round(Int, -10 * log10(max(tol, 1.0e-12))))
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalHessAlg; abstol = 1.0e-6, reltol = 1.0e-6, kwargs...)
    tol = min(Float64(abstol), Float64(reltol))
    return _mock_opt_sol(prob, alg, [1.0, 1.0], tol * 0.25, SciMLBase.ReturnCode.Success; fevals = 8)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalDFAlg; abstol = 1.0e-6, reltol = 1.0e-6, kwargs...)
    tol = min(Float64(abstol), Float64(reltol))
    return _mock_opt_sol(prob, alg, [1.0, 1.0], tol * 2.0, SciMLBase.ReturnCode.Success; fevals = 50)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalBoundedOnlyAlg; abstol = 1.0e-6, reltol = 1.0e-6, kwargs...)
    return _mock_opt_sol(prob, alg, [1.0, 1.0], min(Float64(abstol), Float64(reltol)), SciMLBase.ReturnCode.Success)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalNoBoundsAlg; abstol = 1.0e-6, reltol = 1.0e-6, kwargs...)
    return _mock_opt_sol(prob, alg, [1.0, 1.0], min(Float64(abstol), Float64(reltol)), SciMLBase.ReturnCode.Success)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalConsAlg; abstol = 1.0e-6, reltol = 1.0e-6, kwargs...)
    return _mock_opt_sol(prob, alg, [0.5, 0.5], 0.25 + min(Float64(abstol), Float64(reltol)), SciMLBase.ReturnCode.Success)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalFailAlg; kwargs...)
    # Deliberately return objective = 0.0 with Failure retcode to prove failed solves never win!
    return _mock_opt_sol(prob, alg, [0.0, 0.0], 0.0, SciMLBase.ReturnCode.Failure)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalMaxItersAlg; kwargs...)
    return _mock_opt_sol(prob, alg, [0.9, 0.9], 0.05, SciMLBase.ReturnCode.MaxIters)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalNaNObjAlg; kwargs...)
    return _mock_opt_sol(prob, alg, [NaN, NaN], NaN, SciMLBase.ReturnCode.Success)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockLocalKwargAlg; custom_opt_kw = nothing, abstol = 1.0e-6, reltol = 1.0e-6, kwargs...)
    _OPT_KWARG_SEEN[] = custom_opt_kw
    return _mock_opt_sol(prob, alg, [1.0, 1.0], min(Float64(abstol), Float64(reltol)), SciMLBase.ReturnCode.Success)
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockGlobalAlg; maxiters = 100, kwargs...)
    obj = 1.0 / max(Int(maxiters), 1)
    return _mock_opt_sol(prob, alg, [1.0, 1.0], obj, SciMLBase.ReturnCode.MaxIters; fevals = Int(maxiters))
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockGlobalBoundedAlg; maxiters = 100, kwargs...)
    obj = 0.5 / max(Int(maxiters), 1)
    return _mock_opt_sol(prob, alg, [1.0, 1.0], obj, SciMLBase.ReturnCode.MaxIters; fevals = Int(maxiters))
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockGlobalFailAlg; maxiters = 100, kwargs...)
    return _mock_opt_sol(prob, alg, [0.0, 0.0], 0.0, SciMLBase.ReturnCode.Failure; fevals = Int(maxiters))
end

function SciMLBase.solve(prob::SciMLBase.OptimizationProblem, alg::_MockMisDomainOptAlg; kwargs...)
    return _mock_opt_sol(prob, alg, [1.0, 1.0], 1.0e-6, SciMLBase.ReturnCode.Success)
end

_mock_rosenbrock(x, p) = (p[1] - x[1])^2 + p[2] * (x[2] - x[1]^2)^2

@testset "Optimization tags" begin
    @test tag_kind(:quasi_newton) === :family
    @test tag_kind(:simplex) === :family
    @test tag_kind(:metaheuristic) === :family
    @test tag_kind(:swarm) === :family
    @test tag_kind(:interior_point) === :family
    @test tag_kind(:evolutionary) === :family
    @test tag_kind(:global_opt) === :trait
    @test tag_kind(:derivative_free) === :trait
    @test tag_kind(:stochastic) === :trait
    @test tag_kind(:fixed_budget) === :trait
    @test tag_kind(:optim) === :provider
    @test tag_kind(:blackboxoptim) === :provider
    @test tag_kind(:optimization) === :domain
    @test tag_kind(:objective_gap) === :variant
    @test tag_kind(:bounded) === :variant
end

@testset "Mock OptimizationAlgSpec discovery, filtering, and ODE isolation" begin
    cat = default_catalog(; env = @__MODULE__)
    mock_ids = Set(s.id for s in cat.specs)
    @test :mock_opt_local_grad in mock_ids
    @test :mock_opt_global in mock_ids
    @test :mock_opt_misdomain in mock_ids

    # ODE profile must NEVER pick up an OptimizationAlgSpec even with :nonstiff domain
    ode_f(u, p, t) = -u
    ode_prob = SciMLBase.ODEProblem(ode_f, [1.0], (0.0, 1.0))
    ode_plan = benchmark_plan(ode_prob, NonstiffODE(; coverage = :core, external = :available); catalog = cat, reference = 1.0, env = @__MODULE__)
    @test !any(d.spec_id === :mock_opt_misdomain for d in ode_plan.dispositions)

    opt_f_noad = SciMLBase.OptimizationFunction(_mock_rosenbrock)
    opt_f_grad = SciMLBase.OptimizationFunction(_mock_rosenbrock, _MockFakeAD())
    prob_u_noad = SciMLBase.OptimizationProblem(opt_f_noad, zeros(2), [1.0, 100.0])
    prob_u = SciMLBase.OptimizationProblem(opt_f_grad, zeros(2), [1.0, 100.0])
    prob_b = SciMLBase.OptimizationProblem(opt_f_grad, zeros(2), [1.0, 100.0]; lb = [-2.0, -2.0], ub = [2.0, 2.0])
    prob_inf_b = SciMLBase.OptimizationProblem(opt_f_grad, zeros(2), [1.0, 100.0]; lb = [-Inf, -Inf], ub = [Inf, Inf])
    cons_fn(res, x, p) = (res[1] = x[1]^2 + x[2]^2; nothing)
    opt_f_cons = SciMLBase.OptimizationFunction(_mock_rosenbrock, _MockFakeAD(); cons = cons_fn)
    prob_c = SciMLBase.OptimizationProblem(opt_f_cons, [0.5, 0.5], [1.0, 100.0]; lcons = [0.5], ucons = [0.5])

    # Passing OptimizationProblem to ODE profile errors cleanly
    @test_throws ArgumentError benchmark_plan(prob_u, NonstiffODE())

    # Unbounded with NoAD: gradient/Hessian solvers skipped, derivative-free included
    plan_noad = benchmark_plan(
        prob_u_noad,
        LocalOptimization(; coverage = :recommended, numruns = 2);
        catalog = cat,
        env = @__MODULE__,
    )
    inc_noad = Set(d.spec_id for d in plan_noad.dispositions if d.included)
    @test :mock_opt_local_df in inc_noad
    @test :mock_opt_local_grad ∉ inc_noad
    @test :mock_opt_local_hess ∉ inc_noad
    @test :mock_opt_global ∉ inc_noad
    @test :mock_opt_bounded_only ∉ inc_noad
    @test plan_noad.lanes[1].default_error_estimate === :objective

    # Unbounded with AD: gradient/Hessian/no_bounds included, bounded_only skipped
    plan_u = benchmark_plan(
        prob_u,
        LocalOptimization(; coverage = :recommended, numruns = 2, exclude = [:mock_opt_misdomain]);
        catalog = cat,
        env = @__MODULE__,
    )
    inc_u = Set(d.spec_id for d in plan_u.dispositions if d.included)
    @test :mock_opt_local_grad in inc_u
    @test :mock_opt_local_hess in inc_u
    @test :mock_opt_no_bounds in inc_u
    @test :mock_opt_bounded_only ∉ inc_u
    @test :mock_opt_global ∉ inc_u

    # Infinite bounds count as unbounded
    plan_inf_b = benchmark_plan(
        prob_inf_b,
        LocalOptimization(; coverage = :recommended, numruns = 2);
        catalog = cat,
        env = @__MODULE__,
    )
    inc_inf_b = Set(d.spec_id for d in plan_inf_b.dispositions if d.included)
    @test :mock_opt_bounded_only ∉ inc_inf_b
    @test :mock_opt_no_bounds in inc_inf_b

    # Finite box bounds: bounded_only included, no_bounds skipped
    plan_b = benchmark_plan(
        prob_b,
        LocalOptimization(; coverage = :recommended, numruns = 2);
        catalog = cat,
        env = @__MODULE__,
    )
    inc_b = Set(d.spec_id for d in plan_b.dispositions if d.included)
    @test :mock_opt_bounded_only in inc_b
    @test :mock_opt_no_bounds ∉ inc_b

    # Nonlinear constraints: only allowsconstraints solvers included
    plan_c = benchmark_plan(
        prob_c,
        LocalOptimization(; coverage = :recommended, numruns = 2);
        catalog = cat,
        env = @__MODULE__,
    )
    inc_c = Set(d.spec_id for d in plan_c.dispositions if d.included)
    @test inc_c == Set([:mock_opt_cons])

    # LocalOptimization include_derivative_free = false & include_global = true
    plan_flags = benchmark_plan(
        prob_b,
        LocalOptimization(;
            coverage = :recommended,
            include_derivative_free = false,
            include_global = true,
            include_stochastic = true,
            include_fixed_budget = true,
            numruns = 2,
        );
        catalog = cat,
        env = @__MODULE__,
    )
    inc_flags = Set(d.spec_id for d in plan_flags.dispositions if d.included)
    @test :mock_opt_local_df ∉ inc_flags
    @test :mock_opt_global ∉ inc_flags # also marked derivative_free=true
    @test :mock_opt_local_grad in inc_flags

    # GlobalOptimization filtering
    plan_g_u = benchmark_plan(
        prob_u,
        GlobalOptimization(; coverage = :recommended, budgets = [20, 50], numruns = 2, opt_value = 0.0);
        catalog = cat,
        env = @__MODULE__,
    )
    inc_g_u = Set(d.spec_id for d in plan_g_u.dispositions if d.included)
    @test :mock_opt_global in inc_g_u
    @test :mock_opt_global_bounded ∉ inc_g_u
    @test :mock_opt_local_grad ∉ inc_g_u
    @test plan_g_u.lanes[1].default_error_estimate === :objective_gap
    @test plan_g_u.lanes[1].error_estimates == [:objective, :objective_gap]
end

@testset "Mock execution, retcodes, solve_kwargs, pareto views, and persistence" begin
    cat = default_catalog(; env = @__MODULE__)
    opt_f = SciMLBase.OptimizationFunction(_mock_rosenbrock, _MockFakeAD())
    prob = SciMLBase.OptimizationProblem(opt_f, zeros(2), [1.0, 100.0]; lb = [-2.0, -2.0], ub = [2.0, 2.0])

    # Explicit :objective_gap without opt_value throws
    @test_throws ArgumentError WorkPrecision(prob, _MockLocalGradAlg(), [1.0e-3], [1.0e-3]; error_estimate = :objective_gap, numruns = 1)

    # solve_kwargs passthrough (non-allowedkeywords kwarg reaches solver!)
    _OPT_KWARG_SEEN[] = nothing
    plan_local = benchmark_plan(
        prob,
        LocalOptimization(;
            coverage = :comprehensive,
            abstols = [1.0e-3, 1.0e-6],
            reltols = [1.0e-3, 1.0e-6],
            numruns = 2,
            opt_value = 0.0,
            exclude = [:mock_opt_misdomain],
        );
        catalog = cat,
        env = @__MODULE__,
        best_ranking = :pareto,
    )
    report_local = execute_plan(plan_local)
    @test _OPT_KWARG_SEEN[] == 42
    @test report_local.optimization.error_estimate === :objective_gap

    by_name = Dict(wp.name => wp for wp in report_local.optimization.wps)
    @test all(isnan, by_name["MockFail"].errors.objective_gap)
    @test all(isnan, by_name["MockFail"].times)
    @test all(isnan, by_name["MockMaxIters"].errors.objective_gap)
    @test all(isnan, by_name["MockNaNObj"].errors.objective_gap)
    @test all(isfinite, by_name["MockLocalGrad"].errors.objective_gap)
    @test all(>(0), by_name["MockLocalGrad"].times)
    @test !isempty(report_local.failures)

    # Pareto frontier never picks MockFail despite its fake 0.0 objective
    ps = pareto_summary(report_local; lane = :optimization)
    @test "MockFail" ∉ ps.winning_algorithms
    @test "MockMaxIters" ∉ ps.winning_algorithms
    @test "MockNaNObj" ∉ ps.winning_algorithms

    # plot_views with best_ranking = :pareto emits :best_of_families_pareto
    views = plot_views(report_local)
    @test any(spec.kind === :best_of_families_pareto for (spec, _) in views)
    @test !isempty(views)

    # Persistence round-trip (LocalOptimization)
    mktempdir() do dir
        path = joinpath(dir, "local_opt.jls")
        save_report(path, report_local)
        loaded = load_report(path)
        @test loaded.fingerprint == report_local.fingerprint
        @test loaded.plan.profile isa LocalOptimization
        @test loaded.plan.profile.opt_value == 0.0
        tbl = report_table(loaded)
        @test length(tbl.problem) > 0
        @test :objective_gap in tbl.error_metric
        @test occursin("MockFail", failure_table(loaded))
        @test !isempty(report_summary_markdown(loaded))
    end

    # GlobalOptimization execution: MaxIters accepted with finite objective, Failure rejected
    plan_global = benchmark_plan(
        prob,
        GlobalOptimization(;
            coverage = :comprehensive,
            budgets = [10, 50, 100],
            numruns = 2,
            opt_value = 0.0,
        );
        catalog = cat,
        env = @__MODULE__,
        best_ranking = :pareto,
    )
    report_global = execute_plan(plan_global)
    g_by_name = Dict(wp.name => wp for wp in report_global.optimization.wps)
    @test g_by_name["MockGlobal"].errors.objective_gap ≈ [1 / 10, 1 / 50, 1 / 100]
    @test g_by_name["MockGlobalBounded"].errors.objective_gap ≈ [0.5 / 10, 0.5 / 50, 0.5 / 100]
    @test all(isnan, g_by_name["MockGlobalFail"].errors.objective_gap)
    @test all(isnan, g_by_name["MockGlobalFail"].times)
    @test g_by_name["MockGlobal"].dts == [10, 50, 100]

    g_ps = pareto_summary(report_global; lane = :optimization)
    @test "MockGlobalFail" ∉ g_ps.winning_algorithms

    mktempdir() do dir
        path = joinpath(dir, "global_opt.jls")
        save_report(path, report_global)
        loaded = load_report(path)
        @test loaded.fingerprint == report_global.fingerprint
        @test loaded.plan.profile isa GlobalOptimization
        @test loaded.plan.profile.budgets == [10, 50, 100]
    end
end

# --- Optional live OptimizationOptimJL integration testset ---
const _HAS_LIVE_OPT = all(
    pkg -> Base.find_package(pkg) !== nothing,
    ("Optimization", "OptimizationOptimJL", "ForwardDiff", "ADTypes"),
)

if _HAS_LIVE_OPT
    using Optimization
    using OptimizationOptimJL
    using ForwardDiff

    @testset "Live OptimizationOptimJL integration" begin
        rosenbrock(x, p) = (p[1] - x[1])^2 + p[2] * (x[2] - x[1]^2)^2
        x0 = zeros(2)
        p = [1.0, 100.0]
        f = OptimizationFunction(rosenbrock, ADTypes.AutoForwardDiff())
        prob_u = OptimizationProblem(f, x0, p)
        prob_b = OptimizationProblem(f, x0, p; lb = [-2.0, -2.0], ub = [2.0, 2.0])
        cons = (res, x, p) -> (res .= [x[1]^2 + x[2]^2]; nothing)
        f_cons = OptimizationFunction(rosenbrock, ADTypes.AutoForwardDiff(); cons = cons)
        prob_c = OptimizationProblem(f_cons, [0.5, 0.5], p; lcons = [0.5], ucons = [0.5])

        all_cat = default_catalog(; env = @__MODULE__)
        ids = Set(s.id for s in all_cat.specs)
        cat = AlgorithmCatalog([s for s in all_cat.specs if s.provider === :optim])
        @test :optim_lbfgs in ids
        @test :optim_bfgs in ids
        @test :optim_nelder_mead in ids
        @test :optim_samin in ids
        @test :optim_particle_swarm in ids
        @test :optim_simulated_annealing in ids
        @test :optim_ipnewton in ids

        # LocalOptimization on unbounded 2D Rosenbrock
        local_plan = benchmark_plan(
            prob_u,
            LocalOptimization(;
                coverage = :core,
                abstols = [1.0e-3, 1.0e-6],
                reltols = [1.0e-3, 1.0e-6],
                numruns = 2,
                opt_value = 0.0,
                exclude = [:mock_opt_misdomain],
            );
            catalog = cat,
            env = @__MODULE__,
            problem_name = "Rosenbrock2D-Local",
            best_ranking = :pareto,
        )
        local_rep = execute_plan(local_plan)
        l_names = Set(wp.name for wp in local_rep.optimization.wps)
        @test "LBFGS" in l_names
        @test "BFGS" in l_names
        @test "NelderMead" in l_names
        @test any(wp -> wp.name == "LBFGS" && all(isfinite, wp.errors.objective_gap), local_rep.optimization.wps)
        l_views = plot_views(local_rep)
        @test any(spec.kind === :best_of_families_pareto for (spec, _) in l_views)
        plt = plot(first(l_views))
        @test plt !== nothing

        # GlobalOptimization bounded vs unbounded filtering
        gb_plan = benchmark_plan(
            prob_b,
            GlobalOptimization(;
                coverage = :recommended,
                budgets = [200, 1000],
                numruns = 1,
                opt_value = 0.0,
            );
            catalog = cat,
            env = @__MODULE__,
            problem_name = "Rosenbrock2D-Global-Bounded",
            best_ranking = :pareto,
        )
        gb_inc = Set(d.spec_id for d in gb_plan.dispositions if d.included)
        @test :optim_samin in gb_inc
        @test :optim_particle_swarm in gb_inc
        @test :optim_simulated_annealing ∉ gb_inc
        gb_rep = execute_plan(gb_plan)
        @test any(wp -> wp.name == "SAMIN" && all(isfinite, wp.errors.objective_gap), gb_rep.optimization.wps)

        gu_plan = benchmark_plan(
            prob_u,
            GlobalOptimization(;
                coverage = :recommended,
                budgets = [200, 1000],
                numruns = 1,
                opt_value = 0.0,
            );
            catalog = cat,
            env = @__MODULE__,
        )
        gu_inc = Set(d.spec_id for d in gu_plan.dispositions if d.included)
        @test :optim_simulated_annealing in gu_inc
        @test :optim_samin ∉ gu_inc

        # Constrained Rosenbrock selects IPNewton only among Optim specs
        c_plan = benchmark_plan(
            prob_c,
            LocalOptimization(; coverage = :recommended, numruns = 1);
            catalog = cat,
            env = @__MODULE__,
        )
        c_inc = Set(d.spec_id for d in c_plan.dispositions if d.included && d.provider === :optim)
        @test c_inc == Set([:optim_ipnewton])

        # Persistence round-trip on live report
        mktempdir() do dir
            path = joinpath(dir, "live_rosenbrock.jls")
            save_report(path, gb_rep)
            loaded = load_report(path)
            @test loaded.fingerprint == gb_rep.fingerprint
            @test loaded.plan.profile isa GlobalOptimization
        end
    end
end
