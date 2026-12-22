function _validate_nonlinear_error_estimates(error_estimates, default_error_estimate::Symbol)
    errs = _nonlinear_requested_errors(default_error_estimate, error_estimates)
    return Tuple{Vararg{Symbol}}(errs)
end

function _validate_nonlinear_outputs(outputs)
    outs = Tuple{Vararg{Symbol}}(outputs)
    for o in outs
        o === :endpoint || throw(
            ArgumentError(
                lazy"Unsupported nonlinear output lane :$o; only :endpoint is supported."
            )
        )
    end
    return outs
end

"""
    NonlinearRootfind(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :available, include_static = true,
        include_bounded = false, require_bounds = false, require_sparse_jac = false,
        require_krylov = false, require_autodiff = nothing,
        error_estimates = (:l2, :l∞), default_error_estimate = :l∞,
        abstols = nothing, reltols = nothing, numruns = 20, maxiters = 1000,
        timeout = nothing, reference_ids = (:newton_raphson, :trust_region),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for `NonlinearProblem` rootfinding benchmarks.
Discovers co-located `SciMLBase.NonlinearAlgSpec` entries in the `:nonlinear` domain from
loaded metadata-capable solver packages (for example `NonlinearSolve` releases that define
`SciMLBase.alg_spec`).

Only `:endpoint` is supported in `outputs`. Without `reference`, errors are measured from
the residual norm (`sol.resid`); with `reference`, errors are measured from the state
difference against that reference.

When the benchmarked problem defines box bounds (`lb` or `ub` not `nothing`), only
solvers declaring `bounds = true` are included. On unbounded problems, bounded solvers are
skipped unless `include_bounded = true` or `require_bounds = true`.
"""
struct NonlinearRootfind <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_static::Bool
    include_bounded::Bool
    require_bounds::Bool
    require_sparse_jac::Bool
    require_krylov::Bool
    require_autodiff::Union{Nothing, Bool}
    error_estimates::Tuple{Vararg{Symbol}}
    default_error_estimate::Symbol
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function NonlinearRootfind(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :available,
        include_static::Bool = true,
        include_bounded::Bool = false,
        require_bounds::Bool = false,
        require_sparse_jac::Bool = false,
        require_krylov::Bool = false,
        require_autodiff::Union{Nothing, Bool} = nothing,
        error_estimates = (:l2, :l∞),
        default_error_estimate::Symbol = :l∞,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 1000,
        timeout = nothing,
        reference_ids = (:newton_raphson, :trust_region),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError(lazy"Unknown coverage :$coverage"))
    outs = _validate_nonlinear_outputs(outputs)
    errs = _validate_nonlinear_error_estimates(error_estimates, default_error_estimate)
    return NonlinearRootfind(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        outs,
        external,
        include_static,
        include_bounded,
        require_bounds,
        require_sparse_jac,
        require_krylov,
        require_autodiff,
        errs,
        default_error_estimate,
        abstols === nothing ? nothing : Float64.(collect(abstols)),
        reltols === nothing ? nothing : Float64.(collect(reltols)),
        numruns,
        maxiters,
        timeout === nothing ? nothing : Float64(timeout),
        Tuple{Vararg{Symbol}}(reference_ids),
        Symbol.(collect(exclude)),
        [Dict{Symbol, Any}(s) for s in extra_setups],
    )
end

_profile_domain(::NonlinearRootfind) = :nonlinear

"""
    NonlinearLeastSquares(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :available, include_static = true,
        include_bounded = false, require_bounds = false, require_sparse_jac = false,
        require_krylov = false, require_autodiff = nothing,
        error_estimates = (:l2, :l∞), default_error_estimate = :l2,
        abstols = nothing, reltols = nothing, numruns = 20, maxiters = 1000,
        timeout = nothing,
        reference_ids = (:trust_region, :levenberg_marquardt, :gauss_newton),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for `NonlinearLeastSquaresProblem` benchmarks.
Selects co-located `SciMLBase.NonlinearAlgSpec` entries marked with `:nlls` in `domains`
or `nlls = true` from loaded metadata-capable solver packages (for example
`NonlinearSolve` releases that define `SciMLBase.alg_spec`).

Only `:endpoint` is supported in `outputs`. Without `reference`, errors are measured from
the residual norm (`sol.resid`); with `reference`, errors are measured from the state
difference against that reference.
"""
struct NonlinearLeastSquares <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_static::Bool
    include_bounded::Bool
    require_bounds::Bool
    require_sparse_jac::Bool
    require_krylov::Bool
    require_autodiff::Union{Nothing, Bool}
    error_estimates::Tuple{Vararg{Symbol}}
    default_error_estimate::Symbol
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function NonlinearLeastSquares(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :available,
        include_static::Bool = true,
        include_bounded::Bool = false,
        require_bounds::Bool = false,
        require_sparse_jac::Bool = false,
        require_krylov::Bool = false,
        require_autodiff::Union{Nothing, Bool} = nothing,
        error_estimates = (:l2, :l∞),
        default_error_estimate::Symbol = :l2,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 1000,
        timeout = nothing,
        reference_ids = (:trust_region, :levenberg_marquardt, :gauss_newton),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError(lazy"Unknown coverage :$coverage"))
    outs = _validate_nonlinear_outputs(outputs)
    errs = _validate_nonlinear_error_estimates(error_estimates, default_error_estimate)
    return NonlinearLeastSquares(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        outs,
        external,
        include_static,
        include_bounded,
        require_bounds,
        require_sparse_jac,
        require_krylov,
        require_autodiff,
        errs,
        default_error_estimate,
        abstols === nothing ? nothing : Float64.(collect(abstols)),
        reltols === nothing ? nothing : Float64.(collect(reltols)),
        numruns,
        maxiters,
        timeout === nothing ? nothing : Float64(timeout),
        Tuple{Vararg{Symbol}}(reference_ids),
        Symbol.(collect(exclude)),
        [Dict{Symbol, Any}(s) for s in extra_setups],
    )
end

_profile_domain(::NonlinearLeastSquares) = :nlls

"""
    IntervalNonlinear(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :available, require_bracketing = true,
        require_autodiff = nothing, error_estimates = (:l2, :l∞),
        default_error_estimate = :l∞, abstols = nothing, reltols = nothing,
        numruns = 20, maxiters = 1000, timeout = nothing,
        reference_ids = (:brent, :bisection, :itp),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for 1D `IntervalNonlinearProblem` rootfinding benchmarks.
Discovers co-located `SciMLBase.NonlinearAlgSpec` entries in the `:interval_nonlinear`
domain from loaded metadata-capable solver packages (for example
`BracketingNonlinearSolve` releases that define `SciMLBase.alg_spec`). Set
`require_bracketing = false` to also include non-bracketing interval solvers such as
`Muller`.

Only `:endpoint` is supported in `outputs`. Without `reference`, errors are measured from
the residual norm (`sol.resid`); with `reference`, errors are measured from the state
difference against that reference.
"""
struct IntervalNonlinear <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    require_bracketing::Bool
    require_autodiff::Union{Nothing, Bool}
    error_estimates::Tuple{Vararg{Symbol}}
    default_error_estimate::Symbol
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function IntervalNonlinear(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :available,
        require_bracketing::Bool = true,
        require_autodiff::Union{Nothing, Bool} = nothing,
        error_estimates = (:l2, :l∞),
        default_error_estimate::Symbol = :l∞,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 1000,
        timeout = nothing,
        reference_ids = (:brent, :bisection, :itp),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError(lazy"Unknown coverage :$coverage"))
    outs = _validate_nonlinear_outputs(outputs)
    errs = _validate_nonlinear_error_estimates(error_estimates, default_error_estimate)
    return IntervalNonlinear(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        outs,
        external,
        require_bracketing,
        require_autodiff,
        errs,
        default_error_estimate,
        abstols === nothing ? nothing : Float64.(collect(abstols)),
        reltols === nothing ? nothing : Float64.(collect(reltols)),
        numruns,
        maxiters,
        timeout === nothing ? nothing : Float64(timeout),
        Tuple{Vararg{Symbol}}(reference_ids),
        Symbol.(collect(exclude)),
        [Dict{Symbol, Any}(s) for s in extra_setups],
    )
end

_profile_domain(::IntervalNonlinear) = :interval_nonlinear

const _AbstractNonlinearProfile = Union{NonlinearRootfind, NonlinearLeastSquares, IntervalNonlinear}

function _default_tolerances(profile::Union{NonlinearRootfind, NonlinearLeastSquares})
    tols = :high in profile.accuracies ? (1.0 ./ 10.0 .^ (6:12)) :
        (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (2:6)) : (1.0 ./ 10.0 .^ (4:10)))
    abstols = profile.abstols !== nothing ? copy(profile.abstols) : copy(tols)
    reltols = profile.reltols !== nothing ? copy(profile.reltols) : copy(tols)
    return abstols, reltols
end

function _default_tolerances(profile::IntervalNonlinear)
    tols = :high in profile.accuracies ? (1.0 ./ 10.0 .^ (8:14)) :
        (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (3:7)) : (1.0 ./ 10.0 .^ (5:11)))
    abstols = profile.abstols !== nothing ? copy(profile.abstols) : copy(tols)
    reltols = profile.reltols !== nothing ? copy(profile.reltols) : copy(tols)
    return abstols, reltols
end

function _is_bounded_problem(prob)
    has_lb = hasproperty(prob, :lb) && prob.lb !== nothing
    has_ub = hasproperty(prob, :ub) && prob.ub !== nothing
    return has_lb || has_ub
end

function _nonlinear_filter_reason(
        spec::AlgorithmSpec,
        profile::_AbstractNonlinearProfile,
        prob_bounded::Bool,
    )
    if profile isa IntervalNonlinear
        if profile.require_bracketing && !get(spec.extra, :bracketing, false)
            return "non-bracketing interval solver skipped (set require_bracketing = false to include)"
        end
    else
        is_bounded_alg = get(spec.extra, :bounds, false) === true
        if prob_bounded || profile.require_bounds
            is_bounded_alg || return "algorithm does not declare box-bound support (bounds = true)"
        elseif !profile.include_bounded && is_bounded_alg
            return "bounded solver skipped on unbounded problem (set include_bounded = true to include)"
        end
        if profile.require_sparse_jac && get(spec.extra, :sparse_jac, false) !== true
            return "algorithm does not declare sparse Jacobian support"
        end
        if profile.require_krylov && get(spec.extra, :krylov, false) !== true
            return "algorithm does not declare Krylov/Jacobian-free support"
        end
    end
    if profile.require_autodiff === true && spec.supports_autodiff !== true
        return "algorithm does not declare autodiff support"
    elseif profile.require_autodiff === false && spec.supports_autodiff === true
        return "autodiff solver skipped (require_autodiff = false selects derivative-free solvers)"
    end
    return nothing
end

function _nonlinear_candidate_specs(cat::AlgorithmCatalog, profile::_AbstractNonlinearProfile)
    domain = _profile_domain(profile)
    specs = catalog_specs(cat; domain = domain, coverage = profile.coverage, external = profile.external)
    if profile isa NonlinearLeastSquares
        seen = Set(s.id for s in specs)
        for s in catalog_specs(cat; domain = nothing, coverage = profile.coverage, external = profile.external)
            s.id in seen && continue
            get(s.extra, :spec_kind, :ode) === :nonlinear || continue
            get(s.extra, :nlls, false) === true || continue
            push!(seen, s.id)
            push!(specs, s)
        end
    end
    return specs
end

function _nonlinear_error_source_tag(bench_prob, norm_ref, setup)
    r = if bench_prob isa AbstractArray
        pc = Int(get(setup, :prob_choice, 1))
        norm_ref[pc]
    else
        norm_ref
    end
    return r === nothing ? "residual" : "reference"
end

function _nonlinear_plan_fingerprint(
        problem_name::String,
        profile::_AbstractNonlinearProfile,
        ctx::BenchmarkContext,
        bench_prob,
        lanes::Vector{LaneSpec},
        budget::NamedTuple,
        prob_bounded::Bool,
    )
    io = IOBuffer()
    println(io, "problem=", problem_name)
    println(io, "profile=", nameof(typeof(profile)), "|coverage=", profile.coverage, "|external=", profile.external)
    if profile isa IntervalNonlinear
        println(
            io, "nl=bracketing=", profile.require_bracketing,
            "|autodiff=", profile.require_autodiff,
        )
    else
        println(
            io, "nl=bounded=", prob_bounded,
            "|include_bounded=", profile.include_bounded,
            "|require_bounds=", profile.require_bounds,
            "|sparse_jac=", profile.require_sparse_jac,
            "|krylov=", profile.require_krylov,
            "|autodiff=", profile.require_autodiff,
        )
    end
    println(io, "dim=", ctx.state_dim, "|iip=", ctx.isinplace, "|static=", ctx.has_static_variant)
    println(io, "budget=numruns=", budget.numruns, "|maxiters=", budget.maxiters, "|timeout=", budget.timeout)
    for lane in lanes
        norm_ref = _normalize_nonlinear_appxsol(bench_prob, lane.reference)
        lane_mode = if bench_prob isa AbstractArray
            join((r === nothing ? "residual" : "reference" for r in norm_ref), ",")
        else
            norm_ref === nothing ? "residual" : "reference"
        end
        println(
            io, "lane=", lane.name,
            "|error_source=", lane_mode,
            "|abstols=", join(lane.abstols, ","),
            "|reltols=", join(lane.reltols, ","),
            "|errors=", join(lane.error_estimates, ","),
            "|default=", lane.default_error_estimate,
        )
        for (sid, s) in zip(lane.spec_ids, lane.setups)
            err_src = _nonlinear_error_source_tag(bench_prob, norm_ref, s)
            println(
                io, "  setup=", sid,
                "|name=", _setup_name(s),
                "|error_source=", err_src,
                "|tags=", join(sort!(_setup_tags(s)), ","),
            )
        end
    end
    return bytes2hex(sha256(take!(io)))
end

function benchmark_plan(
        prob,
        profile::_AbstractNonlinearProfile;
        reference = nothing,
        dense_reference = nothing,
        catalog::Union{Nothing, AlgorithmCatalog} = nothing,
        env::Module = Main,
        problem_name::AbstractString = string(nameof(typeof(profile))),
        static_prob = nothing,
        dae_prob = nothing,
        extra_setups = nothing,
        exclude = nothing,
        best_n::Int = 1,
        include_all::Bool = false,
        all_error_estimates::Bool = false,
        best_ranking::Symbol = :time,
    )
    if dae_prob !== nothing
        throw(ArgumentError("`dae_prob` is only supported for the `DAE` benchmark profile."))
    end
    if static_prob !== nothing && profile isa IntervalNonlinear
        throw(ArgumentError("`static_prob` is not supported for the `IntervalNonlinear` benchmark profile."))
    end
    if dense_reference !== nothing
        throw(ArgumentError("`dense_reference` is not supported for nonlinear benchmark profiles."))
    end

    bench_prob = static_prob !== nothing ? [prob, static_prob] : prob
    # Validate reference shape eagerly before building lanes or executing solves.
    _normalize_nonlinear_appxsol(bench_prob, reference)

    ctx = benchmark_context(prob, profile; env, static_prob)
    cat = catalog === nothing ? default_catalog(; env) : catalog
    candidates = _nonlinear_candidate_specs(cat, profile)
    prob_bounded = _is_bounded_problem(prob)

    exclude_set = Set{Symbol}(profile.exclude)
    exclude !== nothing && union!(exclude_set, exclude)

    abstols, reltols = _default_tolerances(profile)
    dispositions = CandidateDisposition[]
    skipped = CandidateDisposition[]
    endpoint_setups = Dict{Symbol, Any}[]
    endpoint_ids = Symbol[]
    profile_include_static = hasproperty(profile, :include_static) && profile.include_static

    for spec in candidates
        if get(spec.extra, :spec_kind, :ode) !== :nonlinear &&
                _profile_domain(profile) ∉ spec.domains
            continue
        end
        filter_reason = _nonlinear_filter_reason(spec, profile, prob_bounded)
        if filter_reason !== nothing
            disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, filter_reason)
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        end

        ok, reason = _evaluate_spec(spec, ctx, env, exclude_set)
        if !ok
            disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, reason)
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        end

        run_primary = spec.supports_inplace || !ctx.isinplace
        run_static = static_prob !== nothing && profile_include_static && spec.supports_static
        if !run_primary && !run_static
            disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, "algorithm does not support the problem shape")
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        end

        disp = CandidateDisposition(spec.id, spec.name, spec.provider, true, reason)
        push!(dispositions, disp)

        if run_primary
            s = _spec_to_setup(spec, ctx, env, profile)
            push!(endpoint_setups, s)
            push!(endpoint_ids, spec.id)
        end
        if run_static
            s = _spec_to_setup(
                spec, ctx, env, profile;
                prob_choice = 2, name_suffix = "Static", extra_tags = [:static]
            )
            push!(endpoint_setups, s)
            push!(endpoint_ids, Symbol(spec.id, :_static))
        end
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
        if target_lanes === nothing || :endpoint in target_lanes
            push!(endpoint_setups, s)
            push!(endpoint_ids, sid)
            push!(dispositions, CandidateDisposition(sid, String(_setup_name(s)), :user, true, "explicit override setup"))
        else
            edisp = CandidateDisposition(sid, String(_setup_name(s)), :user, false, "explicit override setup targets no requested lane")
            push!(dispositions, edisp)
            push!(skipped, edisp)
        end
    end

    lanes = LaneSpec[]
    if !isempty(endpoint_setups)
        push!(
            lanes,
            LaneSpec(
                :endpoint,
                endpoint_setups,
                endpoint_ids,
                abstols,
                reltols,
                collect(profile.error_estimates),
                profile.default_error_estimate,
                NamedTuple(),
                reference,
            ),
        )
    end

    plot_plan = _build_plot_plan(lanes; best_n, include_all, all_error_estimates, best_ranking)
    budget = (numruns = profile.numruns, maxiters = profile.maxiters, timeout = profile.timeout)
    fingerprint = _nonlinear_plan_fingerprint(String(problem_name), profile, ctx, bench_prob, lanes, budget, prob_bounded)
    return BenchmarkPlan(
        String(problem_name),
        bench_prob,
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
