"""
    BenchmarkFailure

Record of a tolerance point that failed or timed out during [`execute_plan`](@ref).
"""
struct BenchmarkFailure
    lane::Symbol
    algorithm_id::Symbol
    algorithm_name::String
    abstol::Float64
    reltol::Float64
    status::Symbol
    detail::String
end

"""
    BenchmarkReport

Self-contained execution result returned by [`execute_plan`](@ref) and [`autobenchmark`](@ref).
Access individual executed lanes as properties (e.g. `report.endpoint`, `report.dense_output`)
or inspect `report.failures`, `report.skipped`, `report.metadata`, and `report.plan`.
"""
struct BenchmarkReport
    plan::BenchmarkPlan
    lanes::Dict{Symbol, WorkPrecisionSet}
    lane_order::Vector{Symbol}
    failures::Vector{BenchmarkFailure}
    skipped::Vector{CandidateDisposition}
    metadata::Dict{Symbol, Any}
    fingerprint::String
end

function Base.getproperty(report::BenchmarkReport, name::Symbol)
    if name in (:plan, :lanes, :lane_order, :failures, :skipped, :metadata, :fingerprint)
        return getfield(report, name)
    end
    lanes = getfield(report, :lanes)
    haskey(lanes, name) && return lanes[name]
    throw(KeyError(name))
end

function Base.propertynames(report::BenchmarkReport, private::Bool = false)
    return (fieldnames(BenchmarkReport)..., getfield(report, :lane_order)...)
end

function Base.show(io::IO, report::BenchmarkReport)
    println(
        io, "BenchmarkReport(\"", report.plan.problem_name,
        "\", lanes=", report.lane_order,
        ", failures=", length(report.failures),
        ", skipped=", length(report.skipped),
        ", fingerprint=", report.fingerprint[1:min(12, end)], "...)"
    )
    for lname in report.lane_order
        wp_set = report.lanes[lname]
        println(io, "  :", lname, " -> ", wp_set.N, " series (default :", wp_set.error_estimate, ")")
    end
    return nothing
end

function _collect_metadata(plan::BenchmarkPlan)
    pkg_ver = string(Base.pkgversion(@__MODULE__))
    return Dict{String, Any}(
        "julia_version" => string(VERSION),
        "os" => string(Sys.KERNEL),
        "arch" => string(Sys.ARCH),
        "cpu_threads" => Sys.CPU_THREADS,
        "julia_threads" => Threads.nthreads(),
        "diffeqdevtools_version" => pkg_ver,
        "timestamp_utc" => string(now(UTC)),
        "budget" => Dict{String, Any}(
            "numruns" => plan.budget.numruns,
            "maxiters" => plan.budget.maxiters,
            "timeout" => plan.budget.timeout,
        ),
        "providers" => String.(plan.context.providers),
        "domain" => string(plan.context.domain),
    )
end

function _collect_lane_failures!(failures::Vector{BenchmarkFailure}, lane::LaneSpec, wp_set::WorkPrecisionSet)
    for (idx, wp) in enumerate(wp_set.wps)
        sid = idx <= length(lane.spec_ids) ? lane.spec_ids[idx] : Symbol(wp.name)
        errs = getproperty(wp.errors, wp.error_estimate)
        for j in eachindex(wp.times)
            t = wp.times[j]
            e = errs[j]
            if isnan(t) || !isfinite(e)
                abstol = j <= length(wp.abstols) ? Float64(wp.abstols[j]) : NaN
                reltol = j <= length(wp.reltols) ? Float64(wp.reltols[j]) : NaN
                status = isnan(t) && isnan(e) ? :failed_or_timed_out : :nonfinite_error
                push!(
                    failures,
                    BenchmarkFailure(
                        lane.name,
                        sid,
                        wp.name,
                        abstol,
                        reltol,
                        status,
                        "Non-finite result (time=$(t), $(wp.error_estimate)=$(e))",
                    ),
                )
            end
        end
    end
    return failures
end

function _build_lane_appxsol(prob, ref)
    if prob isa AbstractArray
        if ref === nothing || ref isa SciMLBase.AbstractTimeseriesSolution || !(ref isa AbstractArray)
            return [ref for _ in eachindex(prob)]
        end
        length(ref) == length(prob) || throw(
            ArgumentError(
                "Expected `reference` vector length ($(length(ref))) to match problem vector length ($(length(prob)))."
            )
        )
        return ref
    end
    return ref
end

"""
    execute_plan(plan::BenchmarkPlan; verbose = nothing) -> BenchmarkReport

Execute all [`LaneSpec`](@ref)s in `plan` via `WorkPrecisionSet`, collecting failures and
provenance metadata into a [`BenchmarkReport`](@ref).
"""
function _ensemble_alg(parallel_type::Symbol)
    parallel_type === :threads && return SciMLBase.EnsembleThreads()
    parallel_type === :none && return SciMLBase.EnsembleSerial()
    throw(ArgumentError(lazy"Unknown parallel_type :$parallel_type; expected :none or :threads"))
end

function execute_plan(plan::BenchmarkPlan; verbose = nothing)
    lane_results = Dict{Symbol, WorkPrecisionSet}()
    lane_order = Symbol[]
    failures = BenchmarkFailure[]

    for lane in plan.lanes
        wp_set = if plan.prob isa AbstractRODEProblem
            test_dt = get(lane.solve_kwargs, :test_dt, nothing)
            if lane.default_error_estimate in WEAK_ERRORS &&
                    get(lane.solve_kwargs, :expected_value, nothing) !== nothing
                ens_prob = EnsembleProblem(plan.prob; output_func = (sol, i) -> (sol[end], false))
                ens_kwargs = Dict{Symbol, Any}()
                for (k, v) in pairs(lane.solve_kwargs)
                    k in (:test_dt, :numruns_error, :parallel_type, :trajectories) && continue
                    ens_kwargs[k] = v
                end
                ens_kwargs[:trajectories] = get(lane.solve_kwargs, :numruns_error, 20)
                ens_kwargs[:ensemblealg] = _ensemble_alg(get(lane.solve_kwargs, :parallel_type, :none))
                ens_kwargs[:numruns] = plan.budget.numruns
                ens_kwargs[:maxiters] = plan.budget.maxiters
                plan.budget.timeout !== nothing && (ens_kwargs[:timeout] = plan.budget.timeout)
                verbose !== nothing && (ens_kwargs[:verbose] = verbose)
                WorkPrecisionSet(
                    ens_prob,
                    lane.abstols,
                    lane.reltols,
                    lane.setups,
                    test_dt;
                    error_estimates = lane.error_estimates,
                    error_estimate = lane.default_error_estimate,
                    pairs(ens_kwargs)...,
                )
            else
                rode_kwargs = Dict{Symbol, Any}()
                for (k, v) in pairs(lane.solve_kwargs)
                    k in (:test_dt, :trajectories, :expected_value) && continue
                    rode_kwargs[k] = v
                end
                rode_kwargs[:numruns] = plan.budget.numruns
                rode_kwargs[:maxiters] = plan.budget.maxiters
                plan.budget.timeout !== nothing && (rode_kwargs[:timeout] = plan.budget.timeout)
                verbose !== nothing && (rode_kwargs[:verbose] = verbose)
                WorkPrecisionSet(
                    plan.prob,
                    lane.abstols,
                    lane.reltols,
                    lane.setups,
                    test_dt;
                    error_estimates = lane.error_estimates,
                    error_estimate = lane.default_error_estimate,
                    pairs(rode_kwargs)...,
                )
            end
        elseif plan.prob isa AbstractEnsembleProblem
            test_dt = get(lane.solve_kwargs, :test_dt, nothing)
            ens_kwargs = Dict{Symbol, Any}()
            for (k, v) in pairs(lane.solve_kwargs)
                k in (:test_dt, :numruns_error, :parallel_type) && continue
                ens_kwargs[k] = v
            end
            ens_kwargs[:ensemblealg] = _ensemble_alg(get(lane.solve_kwargs, :parallel_type, :none))
            ens_kwargs[:numruns] = plan.budget.numruns
            ens_kwargs[:maxiters] = plan.budget.maxiters
            plan.budget.timeout !== nothing && (ens_kwargs[:timeout] = plan.budget.timeout)
            verbose !== nothing && (ens_kwargs[:verbose] = verbose)
            WorkPrecisionSet(
                plan.prob,
                lane.abstols,
                lane.reltols,
                lane.setups,
                test_dt;
                error_estimates = lane.error_estimates,
                error_estimate = lane.default_error_estimate,
                pairs(ens_kwargs)...,
            )
        else
            appxsol = _build_lane_appxsol(plan.prob, lane.reference)
            extra_kwargs = Dict{Symbol, Any}(pairs(lane.solve_kwargs))
            extra_kwargs[:numruns] = plan.budget.numruns
            extra_kwargs[:maxiters] = plan.budget.maxiters
            plan.budget.timeout !== nothing && (extra_kwargs[:timeout] = plan.budget.timeout)
            verbose !== nothing && (extra_kwargs[:verbose] = verbose)
            appxsol !== nothing && (extra_kwargs[:appxsol] = appxsol)

            WorkPrecisionSet(
                plan.prob,
                lane.abstols,
                lane.reltols,
                lane.setups;
                error_estimates = lane.error_estimates,
                error_estimate = lane.default_error_estimate,
                pairs(extra_kwargs)...,
            )
        end
        lane_results[lane.name] = wp_set
        push!(lane_order, lane.name)
        _collect_lane_failures!(failures, lane, wp_set)
    end

    meta = Dict{Symbol, Any}(Symbol(k) => v for (k, v) in _collect_metadata(plan))
    return BenchmarkReport(
        plan,
        lane_results,
        lane_order,
        failures,
        copy(plan.skipped),
        meta,
        plan.fingerprint,
    )
end

"""
    autobenchmark(prob, profile::AbstractBenchmarkProfile; verbose = nothing, kwargs...)
        -> BenchmarkReport

One-call benchmark entrypoint: builds a [`benchmark_plan`](@ref) for `prob` and `profile`
and executes it into a [`BenchmarkReport`](@ref).
"""
function autobenchmark(prob, profile::AbstractBenchmarkProfile; verbose = nothing, kwargs...)
    plan = benchmark_plan(prob, profile; kwargs...)
    return execute_plan(plan; verbose)
end

function _pareto_reference_indices(
        wp_set::WorkPrecisionSet;
        error_estimate::Union{Nothing, Symbol} = nothing,
        max_pareto::Int = 2,
    )
    max_pareto <= 0 && return Int[]
    pool = findall(wp -> :static ∉ wp.tags && :tuning ∉ wp.tags, wp_set.wps)
    isempty(pool) && (pool = collect(eachindex(wp_set.wps)))
    isempty(pool) && return Int[]
    multi = filter(i -> _valid_nonnegative_count(wp_set.wps[i]; error_estimate) >= 2, pool)
    !isempty(multi) && (pool = multi)
    pool_set = _subset_wps(wp_set, pool; error_estimate)
    seen = Dict{Int, Set{Tuple{Float64, Float64}}}()
    for pt in pareto_frontier(pool_set; error_estimate, rtol = 0.0)
        push!(get!(seen, pt.index, Set{Tuple{Float64, Float64}}()), (pt.error, pt.time))
    end
    isempty(seen) && return Int[]
    ranked = sort!(
        collect(keys(seen));
        by = i -> begin
            tier = _pareto_eligibility_tier(pool_set.wps[i]; error_estimate)
            r = _wp_report_rank(pool_set.wps[i]; error_estimate)
            (tier, -length(seen[i]), r[2], i)
        end,
    )
    return [pool[i] for i in ranked[1:min(max_pareto, length(ranked))]]
end

function _subset_wps_with_roles(
        wp_set::WorkPrecisionSet,
        indices::Vector{Int},
        role_by_orig_idx::Dict{Int, Symbol};
        error_estimate::Union{Nothing, Symbol} = nothing,
    )
    sub = _subset_wps(wp_set, indices; error_estimate)
    if sub.setups isa AbstractVector
        new_setups = similar(sub.setups, Any)
        for (pos, orig_idx) in enumerate(indices)
            orig = sub.setups[pos]
            d = orig isa AbstractDict ? Dict{Symbol, Any}(Symbol(k) => v for (k, v) in pairs(orig)) :
                Dict{Symbol, Any}()
            if haskey(role_by_orig_idx, orig_idx)
                d[:_reference_role] = role_by_orig_idx[orig_idx]
            else
                delete!(d, :_reference_role)
            end
            new_setups[pos] = d
        end
        return WorkPrecisionSet(
            sub.wps, sub.N, sub.abstols, sub.reltols, sub.prob,
            new_setups, sub.names, sub.error_estimate, sub.numruns,
            sub.active_error_estimates,
        )
    end
    return sub
end

function _split_overlay_reference_tags(reference_tags)
    reference_tags === nothing && return false, Symbol[]
    ts = _as_tags(reference_tags)
    want_pareto = :pareto_reference in ts
    std_tags = filter(t -> t !== :pareto_reference, ts)
    return want_pareto, std_tags
end

function _execute_overlay_spec(
        wp_set::WorkPrecisionSet,
        spec::PlotSpec,
        main_indices::Vector{Int};
        std_match_all::Bool = false,
        empty_returns_empty::Bool = false,
    )
    if empty_returns_empty && isempty(main_indices)
        return _subset_wps(wp_set, Int[]; error_estimate = spec.error_estimate)
    end
    want_pareto, std_ref_tags = _split_overlay_reference_tags(spec.reference_tags)
    std_ref_indices = if isempty(std_ref_tags)
        Int[]
    elseif std_match_all
        findall(wp -> _has_all_tags(wp, std_ref_tags) && :static ∉ wp.tags && :tuning ∉ wp.tags, wp_set.wps)
    else
        findall(wp -> _has_any_tag(wp, std_ref_tags) && :static ∉ wp.tags && :tuning ∉ wp.tags, wp_set.wps)
    end
    pareto_ref_indices = (want_pareto && !isempty(main_indices)) ?
        _pareto_reference_indices(wp_set; error_estimate = spec.error_estimate, max_pareto = 2) :
        Int[]
    main_set = Set(main_indices)
    role_by_orig_idx = Dict{Int, Symbol}()
    for i in std_ref_indices
        i in main_set && continue
        role_by_orig_idx[i] = :standard
    end
    for i in pareto_ref_indices
        i in main_set && continue
        role_by_orig_idx[i] = :pareto
    end
    all_indices = sort!(union(main_indices, std_ref_indices, pareto_ref_indices))
    if isempty(role_by_orig_idx)
        return _subset_wps(wp_set, all_indices; error_estimate = spec.error_estimate)
    end
    return _subset_wps_with_roles(wp_set, all_indices, role_by_orig_idx; error_estimate = spec.error_estimate)
end

function _execute_plot_spec(wp_set::WorkPrecisionSet, spec::PlotSpec)
    if spec.kind === :all
        return _subset_wps(wp_set, collect(eachindex(wp_set.wps)); error_estimate = spec.error_estimate)
    elseif spec.kind === :best_of_families || spec.kind === :best_of_families_pareto
        primary_indices = findall(wp -> :tuning ∉ wp.tags && :static ∉ wp.tags, wp_set.wps)
        primary_set = _subset_wps(wp_set, primary_indices; error_estimate = spec.error_estimate)
        fams = _auto_detect_families(primary_set)
        isempty(fams) && return _subset_wps(wp_set, Int[]; error_estimate = spec.error_estimate)
        best_local = if spec.kind === :best_of_families_pareto
            _best_report_pareto_family_indices(
                primary_set, fams, spec.best_n; error_estimate = spec.error_estimate
            )
        else
            _best_report_family_indices(
                primary_set, fams, spec.best_n; error_estimate = spec.error_estimate
            )
        end
        best = [primary_indices[i] for i in best_local]
        _, std_ref_tags = _split_overlay_reference_tags(spec.reference_tags)
        ref_indices = isempty(std_ref_tags) ? Int[] :
            findall(wp -> _has_any_tag(wp, std_ref_tags), wp_set.wps)
        return _subset_wps(
            wp_set, sort!(union(best, ref_indices)); error_estimate = spec.error_estimate
        )
    elseif spec.kind === :family && spec.family !== nothing
        main_indices = findall(wp -> spec.family in wp.tags && :tuning ∉ wp.tags && :static ∉ wp.tags, wp_set.wps)
        return _execute_overlay_spec(
            wp_set, spec, main_indices; std_match_all = false, empty_returns_empty = true
        )
    elseif spec.kind === :tags && spec.tags !== nothing
        main_tags = _as_tags(spec.tags)
        main_indices = findall(wp -> _has_all_tags(wp, main_tags) && :tuning ∉ wp.tags, wp_set.wps)
        return _execute_overlay_spec(
            wp_set, spec, main_indices; std_match_all = true, empty_returns_empty = false
        )
    elseif spec.kind === :static_comparison
        static_idxs = findall(wp -> :static in wp.tags, wp_set.wps)
        base_names = Set(replace(wp_set.wps[i].name, r" Static$" => "") for i in static_idxs)
        base_idxs = findall(wp -> :static ∉ wp.tags && wp.name in base_names, wp_set.wps)
        return _subset_wps(
            wp_set, sort!(union(static_idxs, base_idxs)); error_estimate = spec.error_estimate
        )
    elseif spec.kind === :tuning && spec.family !== nothing
        main_indices = findall(
            wp -> spec.family in wp.tags && :static ∉ wp.tags &&
                (:tuning in wp.tags || :ordinarydiffeq in wp.tags),
            wp_set.wps,
        )
        return _execute_overlay_spec(
            wp_set, spec, main_indices; std_match_all = false, empty_returns_empty = true
        )
    end
    throw(ArgumentError("Unsupported PlotSpec kind :$(spec.kind)"))
end

"""
    plot_views(report::BenchmarkReport; lanes = nothing,
        plot_plan::PlotPlan = report.plan.plot_plan) -> Vector{Pair{PlotSpec, WorkPrecisionSet}}

Materialize every [`PlotSpec`](@ref) in `plot_plan` against the executed results in `report`
without re-running any solver.
"""
function plot_views(
        report::BenchmarkReport;
        lanes = nothing,
        plot_plan::PlotPlan = report.plan.plot_plan,
    )
    lane_filter = lanes === nothing ? nothing : Set{Symbol}(lanes)
    views = Pair{PlotSpec, WorkPrecisionSet}[]
    for spec in plot_plan.specs
        lane_filter !== nothing && spec.lane ∉ lane_filter && continue
        haskey(report.lanes, spec.lane) || continue
        wp_set = report.lanes[spec.lane]
        spec.error_estimate in available_errors(wp_set) || continue
        subset = _execute_plot_spec(wp_set, spec)
        length(subset) == 0 && continue
        push!(views, spec => subset)
    end
    return views
end

"""
    autoplot(report::BenchmarkReport; lanes = nothing,
        plot_plan::PlotPlan = report.plan.plot_plan) -> Dict{String, WorkPrecisionSet}

Execute `plot_plan` on `report` without re-solving, returning a dictionary keyed by
`spec.id` whose values plot directly with `plot(subset)`.
"""
function autoplot(
        report::BenchmarkReport;
        lanes = nothing,
        plot_plan::PlotPlan = report.plan.plot_plan,
    )
    views = plot_views(report; lanes, plot_plan)
    return Dict{String, WorkPrecisionSet}(spec.id => subset for (spec, subset) in views)
end

"""
    failure_table(report::BenchmarkReport) -> String

Format all failed or timed-out tolerance points in `report` as a Markdown table.
"""
function failure_table(report::BenchmarkReport)
    isempty(report.failures) && return "_No solver failures or timeouts recorded._\n"
    io = IOBuffer()
    println(io, "| Lane | Algorithm | abstol | reltol | Status | Detail |")
    println(io, "|:--|:--|--:|--:|:--|:--|")
    for f in report.failures
        println(
            io,
            "| ", f.lane, " | ", f.algorithm_name, " | ",
            @sprintf("%.3g", f.abstol), " | ", @sprintf("%.3g", f.reltol),
            " | ", f.status, " | ", f.detail, " |",
        )
    end
    return String(take!(io))
end

"""
    exclusion_table(report::BenchmarkReport) -> String

Format all skipped or unavailable candidate configurations in `report` as a Markdown table.
"""
function exclusion_table(report::BenchmarkReport)
    isempty(report.skipped) && return "_No candidate algorithms skipped._\n"
    io = IOBuffer()
    println(io, "| Candidate | Provider | Reason |")
    println(io, "|:--|:--|:--|")
    for disp in report.skipped
        println(io, "| ", disp.name, " | ", disp.provider, " | ", disp.reason, " |")
    end
    return String(take!(io))
end

"""
    report_summary_markdown(report::BenchmarkReport; error_floor = 0.0) -> String

Render a concise Markdown overview of `report`, including lane tables, failures, and
skipped candidates.
"""
function report_summary_markdown(report::BenchmarkReport; error_floor::Real = 0.0)
    io = IOBuffer()
    println(io, "# Benchmark Report: ", report.plan.problem_name)
    println(io)
    for lname in report.lane_order
        wp_set = report.lanes[lname]
        println(io, "## Lane: `:", lname, "` (`:", wp_set.error_estimate, "`)")
        println(io)
        println(io, "| Algorithm | Usable points | Best error | Min time (s) | Tags |")
        println(io, "|:--|:--|--:|--:|:--|")
        for wp in wp_set.wps
            errs = getproperty(wp.errors, wp_set.error_estimate)
            usable = findall(i -> isfinite(errs[i]) && errs[i] >= error_floor && isfinite(wp.times[i]) && wp.times[i] > 0, eachindex(wp.times))
            if isempty(usable)
                println(io, "| ", wp.name, " | 0/", wp.N, " | — | — | ", join(wp.tags, ", "), " |")
            else
                best_i = usable[argmin(errs[usable])]
                min_time = minimum(wp.times[usable])
                println(
                    io,
                    "| ", wp.name, " | ", length(usable), "/", wp.N, " | ",
                    @sprintf("%.3g", errs[best_i]), " | ", @sprintf("%.3g", min_time),
                    " | ", join(wp.tags, ", "), " |",
                )
            end
        end
        println(io)
    end
    println(io, "## Failures and Timeouts")
    println(io)
    println(io, failure_table(report))
    println(io, "## Skipped / Unavailable Candidates")
    println(io)
    println(io, exclusion_table(report))
    return String(take!(io))
end

@recipe function f(view::Pair{PlotSpec, WorkPrecisionSet})
    spec, subset = view
    title --> spec.title
    if spec.reference_tags !== nothing && spec.kind ∉ (:family, :tags, :tuning)
        _, std_ref_tags = _split_overlay_reference_tags(spec.reference_tags)
        if !isempty(std_ref_tags)
            reference_tags --> std_ref_tags
        end
    end
    return subset
end
