"""
    LocalOptimization(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:objective,), external = :available,
        include_derivative_free = true, include_global = false,
        include_stochastic = false, include_fixed_budget = false,
        abstols = nothing, reltols = nothing, maxiters = 1000,
        numruns = 20, timeout = nothing, opt_value = nothing,
        reference_ids = (:optim_lbfgs, :optim_bfgs),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for local continuous optimization problems
(`SciMLBase.AbstractOptimizationProblem`). Discovers co-located
`SciMLBase.OptimizationAlgSpec` entries via [`default_catalog`](@ref), filters them by
capability flags (`global_opt`, `derivative_free`, `stochastic`, `fixed_budget`), box
bounds (`lb`/`ub`), nonlinear constraints (`cons`/`lcons`/`ucons`), and gradient/Hessian
availability, and sweeps solver tolerances `(abstol, reltol)`.

When `opt_value` is supplied (either on the profile or via `reference` in
[`benchmark_plan`](@ref)), the default error metric is `:objective_gap`
(`abs(sol.objective - opt_value)`); otherwise it is `:objective` (`abs(sol.objective)`).
Non-successful solves (including `MaxIters` unless a setup explicitly sets
`allow_maxiters_retcode = true` or `fixed_budget = true`), non-finite objectives, and
timeouts are recorded as `NaN`.
"""
struct LocalOptimization <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_derivative_free::Bool
    include_global::Bool
    include_stochastic::Bool
    include_fixed_budget::Bool
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    maxiters::Int
    numruns::Int
    timeout::Union{Nothing, Float64}
    opt_value::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function LocalOptimization(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:objective,),
        external::Symbol = :available,
        include_derivative_free::Bool = true,
        include_global::Bool = false,
        include_stochastic::Bool = false,
        include_fixed_budget::Bool = false,
        abstols = nothing,
        reltols = nothing,
        maxiters::Int = 1000,
        numruns::Int = 20,
        timeout = nothing,
        opt_value = nothing,
        reference_ids = (:optim_lbfgs, :optim_bfgs),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    external in (:available, :only, :none) || throw(
        ArgumentError("Unknown external policy :$external; expected :available, :only, or :none")
    )
    maxiters > 0 || throw(ArgumentError("`maxiters` must be positive, got $maxiters"))
    numruns > 0 || throw(ArgumentError("`numruns` must be positive, got $numruns"))
    if abstols !== nothing && reltols !== nothing && length(abstols) != length(reltols)
        throw(ArgumentError("`abstols` and `reltols` must have the same length"))
    end
    return LocalOptimization(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        include_derivative_free,
        include_global,
        include_stochastic,
        include_fixed_budget,
        abstols === nothing ? nothing : Float64.(collect(abstols)),
        reltols === nothing ? nothing : Float64.(collect(reltols)),
        maxiters,
        numruns,
        timeout === nothing ? nothing : Float64(timeout),
        opt_value === nothing ? nothing : Float64(opt_value),
        Tuple{Vararg{Symbol}}(reference_ids),
        Symbol.(collect(exclude)),
        [Dict{Symbol, Any}(s) for s in extra_setups],
    )
end

_profile_domain(::LocalOptimization) = :optimization

"""
    GlobalOptimization(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:objective,), external = :available,
        include_local = false, include_derivative_free = true,
        include_stochastic = true, include_fixed_budget = true,
        budgets = nothing, abstols = nothing, reltols = nothing,
        maxiters = 5000, numruns = 5, timeout = nothing, opt_value = nothing,
        reference_ids = (:optim_samin, :optim_particle_swarm, :bbo_adaptive_de_rand_1_bin),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for global and fixed-budget optimization problems
(`SciMLBase.AbstractOptimizationProblem`). Sweeps `maxiters` evaluation/iteration budgets
(`budgets` when provided, otherwise derived from `accuracies`) and records runtime versus
`:objective_gap` (when `opt_value` or `reference` is given) or `:objective`.

Because fixed-budget global optimizers routinely terminate at the requested budget with
`ReturnCode.MaxIters` or `ReturnCode.MaxTime`, the global budget lane accepts those
retcodes when `sol.objective` is a finite `Real`. All other non-success retcodes (such as
`Failure`, `Infeasible`, `Unbounded`, or `Default`), non-finite objectives, and timeouts
are recorded as `NaN`.
"""
struct GlobalOptimization <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_local::Bool
    include_derivative_free::Bool
    include_stochastic::Bool
    include_fixed_budget::Bool
    budgets::Union{Nothing, Vector{Int}}
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    maxiters::Int
    numruns::Int
    timeout::Union{Nothing, Float64}
    opt_value::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function GlobalOptimization(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:objective,),
        external::Symbol = :available,
        include_local::Bool = false,
        include_derivative_free::Bool = true,
        include_stochastic::Bool = true,
        include_fixed_budget::Bool = true,
        budgets = nothing,
        abstols = nothing,
        reltols = nothing,
        maxiters::Int = 5000,
        numruns::Int = 5,
        timeout = nothing,
        opt_value = nothing,
        reference_ids = (:optim_samin, :optim_particle_swarm, :bbo_adaptive_de_rand_1_bin),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    external in (:available, :only, :none) || throw(
        ArgumentError("Unknown external policy :$external; expected :available, :only, or :none")
    )
    maxiters > 0 || throw(ArgumentError("`maxiters` must be positive, got $maxiters"))
    numruns > 0 || throw(ArgumentError("`numruns` must be positive, got $numruns"))
    parsed_budgets = budgets === nothing ? nothing : Int.(collect(budgets))
    if parsed_budgets !== nothing
        isempty(parsed_budgets) && throw(ArgumentError("`budgets` must not be empty"))
        all(>(0), parsed_budgets) || throw(ArgumentError("All entries in `budgets` must be positive"))
    end
    if abstols !== nothing && reltols !== nothing && length(abstols) != length(reltols)
        throw(ArgumentError("`abstols` and `reltols` must have the same length"))
    end
    if parsed_budgets !== nothing && abstols !== nothing && length(abstols) != length(parsed_budgets)
        throw(ArgumentError("`abstols` length must match `budgets` length"))
    end
    return GlobalOptimization(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        include_local,
        include_derivative_free,
        include_stochastic,
        include_fixed_budget,
        parsed_budgets,
        abstols === nothing ? nothing : Float64.(collect(abstols)),
        reltols === nothing ? nothing : Float64.(collect(reltols)),
        maxiters,
        numruns,
        timeout === nothing ? nothing : Float64(timeout),
        opt_value === nothing ? nothing : Float64(opt_value),
        Tuple{Vararg{Symbol}}(reference_ids),
        Symbol.(collect(exclude)),
        [Dict{Symbol, Any}(s) for s in extra_setups],
    )
end

_profile_domain(::GlobalOptimization) = :optimization

function _default_tolerances(profile::LocalOptimization)
    abstols = profile.abstols !== nothing ? copy(profile.abstols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (6:12)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (2:5)) : (1.0 ./ 10.0 .^ (3:8)))
        )
    reltols = profile.reltols !== nothing ? copy(profile.reltols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (6:12)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (2:5)) : (1.0 ./ 10.0 .^ (3:8)))
        )
    length(abstols) == length(reltols) || throw(
        ArgumentError("`abstols` (length $(length(abstols))) and `reltols` (length $(length(reltols))) must match")
    )
    return abstols, reltols
end

function _default_budgets(profile::GlobalOptimization)
    if profile.budgets !== nothing
        return copy(profile.budgets)
    end
    return if :high in profile.accuracies
        [500, 1500, 5000, 15000]
    elseif :low in profile.accuracies
        [50, 100, 250]
    else
        [100, 300, 1000, 3000]
    end
end

function _default_tolerances(profile::GlobalOptimization)
    budgets = _default_budgets(profile)
    n = length(budgets)
    abstols = profile.abstols !== nothing ? copy(profile.abstols) : fill(NaN, n)
    reltols = profile.reltols !== nothing ? copy(profile.reltols) : fill(NaN, n)
    length(abstols) == n || throw(ArgumentError("`abstols` length ($(length(abstols))) must match `budgets` length ($n)"))
    length(reltols) == n || throw(ArgumentError("`reltols` length ($(length(reltols))) must match `budgets` length ($n)"))
    return abstols, reltols
end

function _has_finite_bound(b)
    b === nothing && return false
    return any(isfinite, b)
end

function _optimization_problem_info(prob::SciMLBase.AbstractOptimizationProblem)
    f = prob.f
    has_bounds = (hasproperty(prob, :lb) && _has_finite_bound(prob.lb)) ||
        (hasproperty(prob, :ub) && _has_finite_bound(prob.ub))
    has_cons = (hasproperty(f, :cons) && f.cons !== nothing) ||
        (hasproperty(prob, :lcons) && _has_finite_bound(prob.lcons)) ||
        (hasproperty(prob, :ucons) && _has_finite_bound(prob.ucons))
    has_ad = hasproperty(f, :adtype) && f.adtype !== nothing && nameof(typeof(f.adtype)) !== :NoAD
    has_grad = (hasproperty(f, :grad) && f.grad !== nothing) ||
        (hasproperty(f, :fg) && f.fg !== nothing) ||
        has_ad
    has_hess = (hasproperty(f, :hess) && f.hess !== nothing) ||
        (hasproperty(f, :fgh) && f.fgh !== nothing) ||
        has_ad
    return (; has_bounds, has_cons, has_ad, has_grad, has_hess)
end

function benchmark_context(
        prob::SciMLBase.AbstractOptimizationProblem,
        profile::AbstractBenchmarkProfile;
        env::Module = Main,
        static_prob = nothing,
        dense_output::Bool = false,
        accuracy_regime::Symbol = isempty(profile.accuracies) ? :standard : first(profile.accuracies),
    )
    info = _optimization_problem_info(prob)
    state_dim = prob.u0 === nothing ? 0 : length(prob.u0)
    jac_struct = info.has_hess ? :hessian : (info.has_grad ? :gradient : :none)
    return BenchmarkContext(
        _profile_domain(profile),
        state_dim,
        false,
        static_prob !== nothing,
        false,
        info.has_grad,
        false,
        :none,
        :uniform_scaling,
        false,
        jac_struct,
        :cpu,
        dense_output,
        accuracy_regime,
        _detect_providers(env),
    )
end

function _resolve_opt_value(reference, profile_opt_value)
    reference === nothing && return profile_opt_value
    reference isa Real && return Float64(reference)
    if hasproperty(reference, :objective) && reference.objective isa Real
        return Float64(reference.objective)
    end
    throw(
        ArgumentError(
            "Optimization `reference` must be `nothing`, a real scalar objective value, " *
                "or a solution object with a real `.objective` field; got $(typeof(reference))."
        )
    )
end

function _opt_spec_meta(spec::AlgorithmSpec)
    return (
        global_opt = Bool(get(spec.extra, :global_opt, false)),
        derivative_free = Bool(get(spec.extra, :derivative_free, false)),
        stochastic = Bool(get(spec.extra, :stochastic, false)),
        fixed_budget = Bool(get(spec.extra, :fixed_budget, false)),
    )
end

function _evaluate_opt_spec(
        spec::AlgorithmSpec,
        profile::Union{LocalOptimization, GlobalOptimization},
        ctx::BenchmarkContext,
        info,
        env::Module,
        exclude_set::Set{Symbol},
    )
    spec.id in exclude_set && return (false, "excluded by profile/caller", nothing)
    spec.unavailable_reason !== nothing && return (false, spec.unavailable_reason, nothing)
    meta = _opt_spec_meta(spec)

    if profile isa LocalOptimization
        !profile.include_global && meta.global_opt &&
            return (false, "global optimization solvers disabled on LocalOptimization profile", nothing)
        !profile.include_derivative_free && meta.derivative_free &&
            return (false, "derivative-free solvers disabled on LocalOptimization profile", nothing)
        !profile.include_stochastic && meta.stochastic &&
            return (false, "stochastic solvers disabled on LocalOptimization profile", nothing)
        !profile.include_fixed_budget && meta.fixed_budget &&
            return (false, "fixed-budget solvers disabled on LocalOptimization profile", nothing)
    else
        !profile.include_local && !meta.global_opt &&
            return (false, "local optimization solvers disabled on GlobalOptimization profile", nothing)
        !profile.include_derivative_free && meta.derivative_free &&
            return (false, "derivative-free solvers disabled on GlobalOptimization profile", nothing)
        !profile.include_stochastic && meta.stochastic &&
            return (false, "stochastic solvers disabled on GlobalOptimization profile", nothing)
        !profile.include_fixed_budget && meta.fixed_budget &&
            return (false, "fixed-budget solvers disabled on GlobalOptimization profile", nothing)
    end

    if spec.applicable !== nothing
        res = applicable(spec.applicable, ctx, env) ? spec.applicable(ctx, env) : spec.applicable(ctx)
        if res isa Tuple
            res[1] || return (false, String(res[2]), nothing)
        elseif res isa Bool
            res || return (false, "inapplicable to benchmark context", nothing)
        end
    end

    alg = spec.factory(ctx, env)
    if info.has_bounds && !SciMLBase.allowsbounds(alg)
        return (false, "algorithm does not support box bounds (lb/ub)", nothing)
    end
    if !info.has_bounds && SciMLBase.requiresbounds(alg)
        return (false, "algorithm requires finite box bounds (lb/ub)", nothing)
    end
    if info.has_cons && !SciMLBase.allowsconstraints(alg)
        return (false, "algorithm does not support nonlinear constraints", nothing)
    end
    if !info.has_cons && SciMLBase.requiresconstraints(alg)
        return (false, "algorithm requires nonlinear constraints", nothing)
    end
    if !meta.derivative_free && SciMLBase.requiresgradient(alg) && !info.has_grad
        return (false, "algorithm requires objective gradients or an AD backend", nothing)
    end
    if !meta.derivative_free && SciMLBase.requireshessian(alg) && !info.has_hess
        return (false, "algorithm requires objective Hessians or an AD backend", nothing)
    end
    return (true, "included", alg)
end

function _opt_spec_to_setup(
        spec::AlgorithmSpec,
        alg,
        profile::Union{LocalOptimization, GlobalOptimization},
        info,
    )
    meta = _opt_spec_meta(spec)
    tags = Symbol[]
    append!(tags, spec.families)
    push!(tags, spec.provider)
    append!(tags, spec.domains)
    append!(tags, spec.roles)
    profile isa GlobalOptimization ? push!(tags, :global_optimization) : push!(tags, :local_optimization)
    meta.global_opt && push!(tags, :global_opt)
    meta.derivative_free && push!(tags, :derivative_free)
    meta.stochastic && push!(tags, :stochastic)
    meta.fixed_budget && push!(tags, :fixed_budget)
    info.has_bounds && push!(tags, :bounded)
    info.has_cons && push!(tags, :constrained)
    (!info.has_bounds && !info.has_cons) && push!(tags, :unconstrained)
    if spec.id in profile.reference_ids && :reference ∉ tags
        push!(tags, :reference)
    end
    append!(tags, spec.tags)
    unique!(tags)
    entry = Dict{Symbol, Any}(
        :alg => alg,
        :tags => tags,
        :spec_id => spec.id,
        :name => spec.name,
        :auto_tags => false,
        :allow_maxiters_retcode => (profile isa GlobalOptimization) || meta.fixed_budget,
    )
    for (k, v) in pairs(spec.solve_kwargs)
        entry[k] = v
    end
    return entry
end

function _opt_plan_fingerprint(
        problem_name::String,
        profile::Union{LocalOptimization, GlobalOptimization},
        ctx::BenchmarkContext,
        info,
        opt_value::Union{Nothing, Float64},
        lanes::Vector{LaneSpec},
        budget::NamedTuple,
    )
    io = IOBuffer()
    println(io, "problem=", problem_name)
    println(io, "profile=", nameof(typeof(profile)), "|coverage=", profile.coverage, "|external=", profile.external)
    if profile isa LocalOptimization
        println(
            io, "opt=local|df=", profile.include_derivative_free,
            "|global=", profile.include_global,
            "|stoch=", profile.include_stochastic,
            "|fb=", profile.include_fixed_budget,
            "|opt_value=", opt_value,
        )
    else
        println(
            io, "opt=global|local=", profile.include_local,
            "|df=", profile.include_derivative_free,
            "|stoch=", profile.include_stochastic,
            "|fb=", profile.include_fixed_budget,
            "|budgets=", _default_budgets(profile),
            "|opt_value=", opt_value,
        )
    end
    println(
        io, "dim=", ctx.state_dim, "|bounds=", info.has_bounds,
        "|cons=", info.has_cons, "|grad=", info.has_grad, "|hess=", info.has_hess,
    )
    println(io, "budget=numruns=", budget.numruns, "|maxiters=", budget.maxiters, "|timeout=", budget.timeout)
    for lane in lanes
        println(io, "lane=", lane.name, "|abstols=", lane.abstols, "|reltols=", lane.reltols, "|errs=", lane.error_estimates)
        println(io, "  lane_dts=", get(lane.solve_kwargs, :dts, nothing))
        for (s, sid) in zip(lane.setups, lane.spec_ids)
            println(io, "  spec=", sid, "|name=", get(s, :name, ""), "|tags=", get(s, :tags, Symbol[]))
        end
    end
    return bytes2hex(sha256(take!(io)))
end

function benchmark_plan(
        prob::SciMLBase.AbstractOptimizationProblem,
        profile::Union{LocalOptimization, GlobalOptimization};
        reference = nothing,
        dense_reference = nothing,
        catalog::Union{Nothing, AlgorithmCatalog} = nothing,
        env::Module = Main,
        problem_name::AbstractString = "Optimization",
        static_prob = nothing,
        dae_prob = nothing,
        extra_setups = nothing,
        exclude = nothing,
        best_n::Int = 1,
        include_all::Bool = false,
        all_error_estimates::Bool = false,
        best_ranking::Symbol = :time,
    )
    static_prob !== nothing && throw(ArgumentError("`static_prob` is not supported for optimization profiles."))
    dae_prob !== nothing && throw(ArgumentError("`dae_prob` is not supported for optimization profiles."))

    opt_value = _resolve_opt_value(reference, profile.opt_value)
    info = _optimization_problem_info(prob)
    ctx = benchmark_context(prob, profile; env)
    cat = catalog === nothing ? default_catalog(; env) : catalog

    exclude_set = Set{Symbol}(profile.exclude)
    exclude !== nothing && union!(exclude_set, exclude)

    abstols, reltols = _default_tolerances(profile)
    dispositions = CandidateDisposition[]
    skipped = CandidateDisposition[]
    setups = Dict{Symbol, Any}[]
    spec_ids = Symbol[]

    candidates = [
        spec for spec in catalog_specs(cat; domain = nothing, coverage = profile.coverage, external = profile.external)
            if get(spec.extra, :spec_kind, :ode) === :optimization &&
            (isempty(spec.domains) || :optimization in spec.domains)
    ]

    for spec in candidates
        ok, reason, alg = _evaluate_opt_spec(spec, profile, ctx, info, env, exclude_set)
        if !ok
            disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, reason)
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        end
        push!(setups, _opt_spec_to_setup(spec, alg, profile, info))
        push!(spec_ids, spec.id)
        push!(dispositions, CandidateDisposition(spec.id, spec.name, spec.provider, true, "included"))
    end

    all_extras = vcat(
        profile.extra_setups,
        extra_setups === nothing ? Dict{Symbol, Any}[] : [Dict{Symbol, Any}(s) for s in extra_setups],
    )
    for (idx, extra) in enumerate(all_extras)
        s = Dict{Symbol, Any}(extra)
        target_lanes = pop!(s, :lanes, nothing)
        sid = Symbol(get(s, :spec_id, Symbol("extra_", idx)))
        s[:spec_id] = sid
        get!(s, :auto_tags, false)
        get!(s, :allow_maxiters_retcode, profile isa GlobalOptimization)
        if target_lanes === nothing || :optimization in target_lanes || :objective in target_lanes
            push!(setups, s)
            push!(spec_ids, sid)
            push!(dispositions, CandidateDisposition(sid, String(_setup_name(s)), :user, true, "explicit override setup"))
        else
            edisp = CandidateDisposition(sid, String(_setup_name(s)), :user, false, "explicit override setup targets no requested lane")
            push!(dispositions, edisp)
            push!(skipped, edisp)
        end
    end

    error_estimates = opt_value === nothing ? [:objective] : [:objective, :objective_gap]
    default_err = opt_value === nothing ? :objective : :objective_gap
    lane_solve_kwargs = if profile isa GlobalOptimization
        (dts = _default_budgets(profile), allow_maxiters_retcode = true)
    else
        (allow_maxiters_retcode = false,)
    end

    lanes = LaneSpec[]
    if !isempty(setups)
        push!(
            lanes,
            LaneSpec(
                :optimization,
                setups,
                spec_ids,
                abstols,
                reltols,
                error_estimates,
                default_err,
                lane_solve_kwargs,
                opt_value,
            ),
        )
    end

    plot_plan = _build_plot_plan(lanes; best_n, include_all, all_error_estimates, best_ranking)
    budget_maxiters = profile isa GlobalOptimization ? maximum(_default_budgets(profile)) : profile.maxiters
    budget = (numruns = profile.numruns, maxiters = budget_maxiters, timeout = profile.timeout)
    fingerprint = _opt_plan_fingerprint(String(problem_name), profile, ctx, info, opt_value, lanes, budget)
    return BenchmarkPlan(
        String(problem_name),
        prob,
        profile,
        ctx,
        lanes,
        dispositions,
        skipped,
        plot_plan,
        budget,
        fingerprint,
    )
end

const _OPT_SETUP_META_KEYS = (
    :alg, :tags, :spec_id, :name, :abstols, :reltols, :dts,
    :auto_tags, :lanes, :_reference_role, :allow_maxiters_retcode,
)

function _opt_solve_kwargs(raw_kwargs, abstol, reltol, dt_budget)
    out = Dict{Symbol, Any}()
    for (k, v) in pairs(raw_kwargs)
        k in (:prob_choice, :allow_maxiters_retcode, :error_estimates, :error_estimate, :timeseries_errors, :dense_errors) && continue
        out[k] = v
    end
    if dt_budget !== nothing
        out[:maxiters] = Int(dt_budget)
        if abstol isa Real && isfinite(abstol)
            out[:abstol] = abstol
        end
        if reltol isa Real && isfinite(reltol)
            out[:reltol] = reltol
        end
    else
        if abstol isa Real && isfinite(abstol)
            out[:abstol] = abstol
        end
        if reltol isa Real && isfinite(reltol)
            out[:reltol] = reltol
        end
    end
    return NamedTuple(out)
end

function _opt_error_dict(obj::Float64, opt_value::Union{Nothing, Float64}, requested_errors)
    d = Dict{Symbol, Float64}()
    for err in requested_errors
        if err === :objective
            d[err] = abs(obj)
        elseif err === :objective_gap
            opt_value === nothing && throw(
                ArgumentError("Error estimate `:objective_gap` requires `appxsol` / `opt_value`.")
            )
            d[err] = abs(obj - opt_value)
        else
            throw(ArgumentError("Unsupported optimization error estimate :$err; expected :objective or :objective_gap."))
        end
    end
    return d
end

function WorkPrecision(
        prob::SciMLBase.AbstractOptimizationProblem,
        alg,
        abstols,
        reltols,
        dts = nothing;
        name = nothing,
        appxsol = nothing,
        error_estimate = nothing,
        error_estimates = nothing,
        numruns = 20,
        seconds = 2,
        timeout = nothing,
        allow_maxiters_retcode::Bool = false,
        tags::Vector{Symbol} = Symbol[],
        auto_tags::Bool = false,
        kwargs...,
    )
    opt_value = _resolve_opt_value(appxsol, nothing)
    default_metric = error_estimate === nothing ? (opt_value === nothing ? :objective : :objective_gap) : Symbol(error_estimate)
    requested_errors = error_estimates === nothing ? Symbol[default_metric] : Symbol.(collect(error_estimates))
    if :objective_gap in requested_errors && opt_value === nothing
        throw(ArgumentError("Error estimate `:objective_gap` requires `appxsol` / `opt_value`."))
    end
    for err in requested_errors
        err in (:objective, :objective_gap) || throw(
            ArgumentError("Unsupported optimization error estimate :$err; expected :objective or :objective_gap.")
        )
    end

    N = length(abstols)
    length(reltols) == N || throw(ArgumentError("`abstols` and `reltols` must have the same length"))
    if dts !== nothing && length(dts) != N
        throw(ArgumentError("`dts` (budget sweep) length ($(length(dts))) must match `abstols` length ($N)"))
    end

    errors = Vector{Dict{Symbol, Float64}}(undef, N)
    times = Vector{Float64}(undef, N)
    stats = Vector{Any}(undef, N)
    wp_name = name === nothing ? _default_name(alg) : String(name)

    for i in 1:N
        dt_budget = dts === nothing ? nothing : dts[i]
        solve_kw = _opt_solve_kwargs(kwargs, abstols[i], reltols[i], dt_budget)
        t_start = time()
        sol = solve(prob, alg; solve_kw...)
        stats[i] = hasproperty(sol, :stats) ? sol.stats : nothing

        point_label = dt_budget === nothing ? abstols[i] : dt_budget
        if _timed_out(timeout, time() - t_start, wp_name, point_label)
            errors[i] = Dict{Symbol, Float64}(e => NaN for e in requested_errors)
            times[i] = NaN
            continue
        end

        rc = hasproperty(sol, :retcode) ? sol.retcode : ReturnCode.Default
        ok_rc = SciMLBase.successful_retcode(rc) ||
            (allow_maxiters_retcode && (rc === ReturnCode.MaxIters || rc === ReturnCode.MaxTime))
        obj = hasproperty(sol, :objective) ? sol.objective : NaN

        if ok_rc && obj isa Real && isfinite(obj)
            errors[i] = _opt_error_dict(Float64(obj), opt_value, requested_errors)
            benchmark_f = let prob = prob, alg = alg, solve_kw = solve_kw
                () -> @elapsed solve(prob, alg; solve_kw...)
            end
            benchmark_f() # pre-compile
            b_t = benchmark_f()
            if b_t > seconds || numruns <= 1
                times[i] = b_t
            else
                times[i] = mapreduce(_ -> benchmark_f(), min, 2:numruns; init = b_t)
            end
        else
            errors[i] = Dict{Symbol, Float64}(e => NaN for e in requested_errors)
            times[i] = NaN
        end
    end

    return WorkPrecision(
        prob,
        Float64.(collect(abstols)),
        Float64.(collect(reltols)),
        _dicts_to_structarray(errors),
        times,
        dts === nothing ? nothing : collect(dts),
        stats,
        wp_name,
        default_metric,
        N,
        _combined_tags(alg, tags, auto_tags),
    )
end

function WorkPrecisionSet(
        prob::SciMLBase.AbstractOptimizationProblem,
        abstols,
        reltols,
        setups;
        print_names = false,
        names = nothing,
        appxsol = nothing,
        error_estimate = nothing,
        error_estimates = nothing,
        test_dt = nothing,
        dts = nothing,
        timeout = nothing,
        allow_maxiters_retcode::Bool = false,
        kwargs...,
    )
    N = length(setups)
    @assert names === nothing || length(setups) == length(names)
    wps = Vector{WorkPrecision}(undef, N)
    if names === nothing
        names = [_setup_name(setup) for setup in setups]
    end

    opt_value = _resolve_opt_value(appxsol, nothing)
    default_metric = error_estimate === nothing ? (opt_value === nothing ? :objective : :objective_gap) : Symbol(error_estimate)
    active = error_estimates === nothing ? Symbol[default_metric] : Symbol.(collect(error_estimates))
    shared_dts = dts === nothing ? test_dt : dts

    for i in 1:N
        print_names && println(names[i])
        _abstols = get(setups[i], :abstols, abstols)
        _reltols = get(setups[i], :reltols, reltols)
        _dts = get(setups[i], :dts, shared_dts)
        _allow_maxiters = Bool(get(setups[i], :allow_maxiters_retcode, allow_maxiters_retcode))
        setup_solve_kw = Dict{Symbol, Any}(
            k => v for (k, v) in pairs(setups[i]) if !(k in _OPT_SETUP_META_KEYS)
        )
        wps[i] = WorkPrecision(
            prob,
            setups[i][:alg],
            _abstols,
            _reltols,
            _dts;
            appxsol = opt_value,
            error_estimate = default_metric,
            error_estimates = active,
            timeout,
            allow_maxiters_retcode = _allow_maxiters,
            tags = _setup_tags(setups[i]),
            auto_tags = get(setups[i], :auto_tags, false),
            name = names[i],
            kwargs...,
            setup_solve_kw...,
        )
    end

    return WorkPrecisionSet(
        wps, N, abstols, reltols, prob, setups, names, default_metric,
        get(kwargs, :numruns, nothing), active,
    )
end
