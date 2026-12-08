"""
    pareto_frontier(wp_set::WorkPrecisionSet; error_estimate = nothing, rtol = 0.05)

Compute the non-dominated error-vs-time Pareto frontier across all valid points in
`wp_set`. Points are sorted by `(error, time)` and returned as a vector of `NamedTuple`s
with fields `(; algorithm_name, index, abstol, reltol, error, time, is_strict_pareto,
tags)`. When `rtol > 0`, near-Pareto points whose time is within `(1 + rtol)` of the best
strict Pareto time at or below the same error are also included with
`is_strict_pareto = false`.
"""
function pareto_frontier(
        wp_set::WorkPrecisionSet;
        error_estimate::Union{Nothing, Symbol} = nothing,
        rtol::Real = 0.05
    )
    rtol >= 0 || throw(ArgumentError("rtol must be non-negative, got $rtol"))
    metric = something(error_estimate, Symbol(wp_set.error_estimate))

    raw = NamedTuple{
        (:algorithm_name, :index, :abstol, :reltol, :error, :time, :tags),
        Tuple{String, Int, Float64, Float64, Float64, Float64, Vector{Symbol}},
    }[]

    for (idx, wp) in enumerate(wp_set.wps)
        metric in propertynames(wp.errors) || throw(
            ArgumentError(
                "Error estimate :$metric is not available in WorkPrecision $(wp.name); " *
                    "available estimates: $(propertynames(wp.errors))"
            )
        )
        errs = getproperty(wp.errors, metric)
        n = min(length(errs), length(wp.times), length(wp.abstols), length(wp.reltols))
        for j in 1:n
            e = Float64(errs[j])
            t = Float64(wp.times[j])
            (isnan(e) || isnan(t) || !isfinite(e) || !isfinite(t) || e <= 0 || t <= 0) &&
                continue
            push!(
                raw,
                (
                    algorithm_name = String(wp.name),
                    index = idx,
                    abstol = Float64(wp.abstols[j]),
                    reltol = Float64(wp.reltols[j]),
                    error = e,
                    time = t,
                    tags = copy(wp.tags),
                ),
            )
        end
    end

    sort!(raw; by = p -> (p.error, p.time, p.algorithm_name))
    strict_flags = Vector{Bool}(undef, length(raw))
    for i in eachindex(raw)
        pi = raw[i]
        dominated = false
        for j in eachindex(raw)
            i == j && continue
            pj = raw[j]
            if pj.error <= pi.error && pj.time <= pi.time &&
                    (pj.error < pi.error || pj.time < pi.time)
                dominated = true
                break
            end
        end
        strict_flags[i] = !dominated
    end

    strict_pts = [raw[i] for i in eachindex(raw) if strict_flags[i]]
    out = NamedTuple{
        (:algorithm_name, :index, :abstol, :reltol, :error, :time, :is_strict_pareto, :tags),
        Tuple{String, Int, Float64, Float64, Float64, Float64, Bool, Vector{Symbol}},
    }[]

    for i in eachindex(raw)
        p = raw[i]
        is_strict = strict_flags[i]
        include_pt = is_strict
        if !is_strict && rtol > 0 && !isempty(strict_pts)
            best_t = Inf
            for s in strict_pts
                if s.error <= p.error && s.time < best_t
                    best_t = s.time
                end
            end
            if isfinite(best_t) && p.time <= best_t * (1 + rtol)
                include_pt = true
            end
        end
        include_pt || continue
        push!(
            out,
            (
                algorithm_name = p.algorithm_name,
                index = p.index,
                abstol = p.abstol,
                reltol = p.reltol,
                error = p.error,
                time = p.time,
                is_strict_pareto = is_strict,
                tags = p.tags,
            ),
        )
    end
    return out
end

"""
    pareto_summary(report::BenchmarkReport; lane = nothing, error_estimate = nothing,
        rtol = 0.05) -> NamedTuple

Summarize the Pareto frontier for `lane` (defaulting to the first lane in `report`) as
`(; problem, lane, error_estimate, frontier, winning_algorithms, counts)`.
"""
function pareto_summary(
        report::BenchmarkReport;
        lane::Union{Nothing, Symbol} = nothing,
        error_estimate::Union{Nothing, Symbol} = nothing,
        rtol::Real = 0.05
    )
    target_lane = if lane === nothing
        isempty(report.lane_order) && throw(ArgumentError("Report has no executed lanes."))
        first(report.lane_order)
    else
        lane
    end
    lanes_dict = getfield(report, :lanes)
    haskey(lanes_dict, target_lane) ||
        throw(ArgumentError("Lane :$target_lane not found in report."))
    wp_set = lanes_dict[target_lane]
    metric = something(error_estimate, Symbol(wp_set.error_estimate))
    frontier = pareto_frontier(wp_set; error_estimate = metric, rtol = rtol)

    counts = Dict{String, Int}()
    strict_counts = Dict{String, Int}()
    for p in frontier
        counts[p.algorithm_name] = get(counts, p.algorithm_name, 0) + 1
        if p.is_strict_pareto
            strict_counts[p.algorithm_name] = get(strict_counts, p.algorithm_name, 0) + 1
        end
    end
    winners = sort!(
        collect(keys(strict_counts));
        by = a -> (-strict_counts[a], -get(counts, a, 0), a),
    )
    return (
        problem = report.plan.problem_name,
        lane = target_lane,
        error_estimate = metric,
        frontier = frontier,
        winning_algorithms = winners,
        counts = counts,
    )
end

function _interp_time_at_error(
        wp::WorkPrecision, target_error::Float64;
        error_estimate::Union{Nothing, Symbol} = nothing
    )
    pts = _wp_points(wp; error_estimate)
    isempty(pts) && return Inf
    lx = log10(target_error)
    for (x, y) in pts
        abs(x - lx) <= 1.0e-12 && return 10.0^y
    end
    (lx < pts[1][1] || lx > pts[end][1]) && return Inf
    for i in 2:length(pts)
        x1, y1 = pts[i - 1]
        x2, y2 = pts[i]
        if x1 <= lx <= x2
            x1 == x2 && return 10.0^min(y1, y2)
            frac = (lx - x1) / (x2 - x1)
            return 10.0^(y1 + frac * (y2 - y1))
        end
    end
    return Inf
end

"""
    rank_methods(wp_set::WorkPrecisionSet; ranking = :coverage_area,
        target_error = nothing, error_estimate = nothing) -> Vector{NamedTuple}

Rank the solvers in `wp_set` according to `ranking`:
- `:coverage_area`: ascending [`wp_area`](@ref) (lower area is better).
- `:pareto`: descending count of strict Pareto-optimal points from
  [`pareto_frontier`](@ref), tie-broken by ascending `wp_area`.
- `:time_at_error`: ascending log-log interpolated runtime at `target_error` (requires a
  positive `target_error`).

Returns a sorted vector of `NamedTuple`s with fields
`(; rank, name, index, score, area, pareto_points, time_at_target, tags)`.
"""
function rank_methods(
        wp_set::WorkPrecisionSet;
        ranking::Symbol = :coverage_area,
        target_error::Union{Nothing, Real} = nothing,
        error_estimate::Union{Nothing, Symbol} = nothing
    )
    ranking in (:coverage_area, :pareto, :time_at_error) || throw(
        ArgumentError(
            "Unknown ranking mode :$ranking; expected :coverage_area, :pareto, or :time_at_error."
        )
    )
    if ranking === :time_at_error
        target_error === nothing &&
            throw(ArgumentError("target_error is required when ranking = :time_at_error."))
        target_error > 0 ||
            throw(ArgumentError("target_error must be positive, got $target_error."))
    elseif target_error !== nothing && target_error <= 0
        throw(ArgumentError("target_error must be positive, got $target_error."))
    end

    metric = something(error_estimate, Symbol(wp_set.error_estimate))
    strict_pts = pareto_frontier(wp_set; error_estimate = metric, rtol = 0.0)

    raw = NamedTuple[]
    for (idx, wp) in enumerate(wp_set.wps)
        area = wp_area(wp; error_estimate = metric)
        pcount = count(p -> p.index == idx && p.is_strict_pareto, strict_pts)
        t_target = target_error === nothing ? NaN :
            _interp_time_at_error(wp, Float64(target_error); error_estimate = metric)
        score = if ranking === :coverage_area
            area
        elseif ranking === :pareto
            -Float64(pcount)
        else
            t_target
        end
        push!(
            raw,
            (
                name = String(wp.name),
                index = idx,
                score = Float64(score),
                area = Float64(area),
                pareto_points = pcount,
                time_at_target = Float64(t_target),
                tags = copy(wp.tags),
            ),
        )
    end

    if ranking === :coverage_area
        sort!(raw; by = r -> (r.area, -r.pareto_points, r.name))
    elseif ranking === :pareto
        sort!(raw; by = r -> (-r.pareto_points, r.area, r.name))
    else
        sort!(raw; by = r -> (r.time_at_target, r.area, r.name))
    end

    return [
        (
            rank = r_idx,
            name = row.name,
            index = row.index,
            score = row.score,
            area = row.area,
            pareto_points = row.pareto_points,
            time_at_target = row.time_at_target,
            tags = row.tags,
        )
            for (r_idx, row) in enumerate(raw)
    ]
end

"""
    summarize_reports(reports::AbstractVector{<:BenchmarkReport};
        lane = :endpoint, error_estimate = nothing) -> Vector{NamedTuple}

Aggregate method performance across multiple [`BenchmarkReport`](@ref) results for `lane`.
Returns a sorted vector of `NamedTuple`s with fields
`(; algorithm_name, problems_run, wins, pareto_appearances, mean_rank, median_area,
failure_count)`.
"""
function summarize_reports(
        reports::AbstractVector{<:BenchmarkReport};
        lane::Symbol = :endpoint,
        error_estimate::Union{Nothing, Symbol} = nothing
    )
    ranks_by_alg = Dict{String, Vector{Int}}()
    areas_by_alg = Dict{String, Vector{Float64}}()
    wins_by_alg = Dict{String, Int}()
    pareto_by_alg = Dict{String, Int}()
    fails_by_alg = Dict{String, Int}()
    problems_by_alg = Dict{String, Set{String}}()

    for rep in reports
        prob_name = rep.plan.problem_name
        lanes_dict = getfield(rep, :lanes)
        if haskey(lanes_dict, lane)
            wp_set = lanes_dict[lane]
            metric = something(error_estimate, Symbol(wp_set.error_estimate))
            ranked = rank_methods(wp_set; ranking = :coverage_area, error_estimate = metric)
            ps = pareto_summary(rep; lane = lane, error_estimate = metric, rtol = 0.0)
            frontier_algs = Set(p.algorithm_name for p in ps.frontier if p.is_strict_pareto)
            winner = isempty(ranked) || !isfinite(ranked[1].area) ? nothing : ranked[1].name

            for r in ranked
                aname = r.name
                push!(get!(problems_by_alg, aname, Set{String}()), prob_name)
                push!(get!(ranks_by_alg, aname, Int[]), r.rank)
                if isfinite(r.area)
                    push!(get!(areas_by_alg, aname, Float64[]), r.area)
                end
                if winner !== nothing && aname == winner
                    wins_by_alg[aname] = get(wins_by_alg, aname, 0) + 1
                end
                if aname in frontier_algs
                    pareto_by_alg[aname] = get(pareto_by_alg, aname, 0) + 1
                end
            end
        end

        for f in rep.failures
            f.lane == lane || continue
            fails_by_alg[f.algorithm_name] = get(fails_by_alg, f.algorithm_name, 0) + 1
            get!(ranks_by_alg, f.algorithm_name, Int[])
            get!(problems_by_alg, f.algorithm_name, Set{String}())
        end
    end

    algs = sort!(collect(keys(ranks_by_alg)))
    rows = [
        begin
            rs = ranks_by_alg[alg]
            as = get(areas_by_alg, alg, Float64[])
            (
                algorithm_name = alg,
                problems_run = length(get(problems_by_alg, alg, Set{String}())),
                wins = get(wins_by_alg, alg, 0),
                pareto_appearances = get(pareto_by_alg, alg, 0),
                mean_rank = isempty(rs) ? Inf : Float64(mean(rs)),
                median_area = isempty(as) ? Inf : Float64(median(as)),
                failure_count = get(fails_by_alg, alg, 0),
            )
        end
            for alg in algs
    ]
    return sort!(rows; by = r -> (-r.wins, r.mean_rank, r.median_area, r.algorithm_name))
end

"""
    ReportDiff

Structured comparison between a baseline and current [`BenchmarkReport`](@ref) produced
by [`diff_reports`](@ref).
"""
struct ReportDiff
    baseline_problem::String
    current_problem::String
    baseline_fingerprint::String
    current_fingerprint::String
    provenance_match::Bool
    lane_diffs::Dict{Symbol, Any}
    regressions::Vector{NamedTuple}
    improvements::Vector{NamedTuple}
    unchanged::Vector{NamedTuple}
    added_algorithms::Vector{Tuple{Symbol, String}}
    removed_algorithms::Vector{Tuple{Symbol, String}}
    new_failures::Vector{BenchmarkFailure}
    resolved_failures::Vector{BenchmarkFailure}
end

function Base.show(io::IO, d::ReportDiff)
    println(
        io, "ReportDiff(\"", d.baseline_problem, "\" vs \"", d.current_problem,
        "\", provenance_match=", d.provenance_match, ")"
    )
    println(
        io, "  regressions=", length(d.regressions),
        ", improvements=", length(d.improvements),
        ", unchanged=", length(d.unchanged)
    )
    return print(
        io, "  added=", length(d.added_algorithms),
        ", removed=", length(d.removed_algorithms),
        ", new_failures=", length(d.new_failures),
        ", resolved_failures=", length(d.resolved_failures)
    )
end

function _failure_key(f::BenchmarkFailure)
    return (f.lane, f.algorithm_id, f.abstol, f.reltol)
end

"""
    diff_reports(baseline::BenchmarkReport, current::BenchmarkReport;
        time_rtol = 0.2, error_rtol = 0.5,
        allow_provenance_mismatch::Bool = false) -> ReportDiff

Compare `current` against `baseline` across matching lanes, algorithms, and tolerance
points. By default requires matching `problem_name` and `fingerprint` (set
`allow_provenance_mismatch = true` to override with a warning). Classifies changes where
runtime or error shifts beyond `time_rtol` or `error_rtol` into `regressions`,
`improvements`, or `unchanged`.
"""
function diff_reports(
        baseline::BenchmarkReport,
        current::BenchmarkReport;
        time_rtol::Real = 0.2,
        error_rtol::Real = 0.5,
        allow_provenance_mismatch::Bool = false
    )
    time_rtol >= 0 || throw(ArgumentError("time_rtol must be non-negative, got $time_rtol"))
    error_rtol >= 0 || throw(ArgumentError("error_rtol must be non-negative, got $error_rtol"))

    same_problem = baseline.plan.problem_name == current.plan.problem_name
    same_fp = baseline.fingerprint == current.fingerprint
    prov_match = same_problem && same_fp
    if !prov_match
        msg = "Report provenance mismatch: baseline ('$(baseline.plan.problem_name)', " *
            "$(baseline.fingerprint)) vs current ('$(current.plan.problem_name)', " *
            "$(current.fingerprint))."
        allow_provenance_mismatch ? @warn(msg) : throw(ArgumentError(msg))
    end

    base_lanes = getfield(baseline, :lanes)
    curr_lanes = getfield(current, :lanes)
    all_lanes = unique(vcat(baseline.lane_order, current.lane_order))

    lane_diffs = Dict{Symbol, Any}()
    regressions = NamedTuple[]
    improvements = NamedTuple[]
    unchanged = NamedTuple[]
    added_algs = Tuple{Symbol, String}[]
    removed_algs = Tuple{Symbol, String}[]

    for lname in all_lanes
        in_base = haskey(base_lanes, lname)
        in_curr = haskey(curr_lanes, lname)
        if !in_base && in_curr
            for wp in curr_lanes[lname].wps
                push!(added_algs, (lname, String(wp.name)))
            end
            lane_diffs[lname] = (status = :added_lane,)
            continue
        elseif in_base && !in_curr
            for wp in base_lanes[lname].wps
                push!(removed_algs, (lname, String(wp.name)))
            end
            lane_diffs[lname] = (status = :removed_lane,)
            continue
        end

        bwps = base_lanes[lname]
        cwps = curr_lanes[lname]
        bmap = Dict{String, WorkPrecision}(String(wp.name) => wp for wp in bwps.wps)
        cmap = Dict{String, WorkPrecision}(String(wp.name) => wp for wp in cwps.wps)

        l_reg = NamedTuple[]
        l_imp = NamedTuple[]
        l_unc = NamedTuple[]

        for name in sort!(collect(setdiff(keys(cmap), keys(bmap))))
            push!(added_algs, (lname, name))
        end
        for name in sort!(collect(setdiff(keys(bmap), keys(cmap))))
            push!(removed_algs, (lname, name))
        end

        metric = Symbol(cwps.error_estimate)
        for name in sort!(collect(intersect(keys(bmap), keys(cmap))))
            bwp = bmap[name]
            cwp = cmap[name]
            (metric in propertynames(bwp.errors) && metric in propertynames(cwp.errors)) ||
                continue
            berrs = getproperty(bwp.errors, metric)
            cerrs = getproperty(cwp.errors, metric)

            bpts = Dict{Tuple{Float64, Float64}, Tuple{Float64, Float64}}(
                (Float64(bwp.abstols[j]), Float64(bwp.reltols[j])) =>
                    (Float64(berrs[j]), Float64(bwp.times[j]))
                    for j in 1:min(length(bwp.abstols), length(bwp.reltols), length(berrs), length(bwp.times))
            )

            for j in 1:min(length(cwp.abstols), length(cwp.reltols), length(cerrs), length(cwp.times))
                tol_key = (Float64(cwp.abstols[j]), Float64(cwp.reltols[j]))
                haskey(bpts, tol_key) || continue
                be, bt = bpts[tol_key]
                ce = Float64(cerrs[j])
                ct = Float64(cwp.times[j])
                if !(
                        isfinite(be) && be > 0 && isfinite(bt) && bt > 0 &&
                            isfinite(ce) && ce > 0 && isfinite(ct) && ct > 0
                    )
                    continue
                end
                t_ratio = ct / bt
                e_ratio = ce / be
                rec = (
                    lane = lname,
                    algorithm_name = name,
                    abstol = tol_key[1],
                    reltol = tol_key[2],
                    error_metric = metric,
                    baseline_error = be,
                    current_error = ce,
                    error_ratio = e_ratio,
                    baseline_time = bt,
                    current_time = ct,
                    time_ratio = t_ratio,
                )
                is_reg = (t_ratio > 1 + time_rtol) || (e_ratio > 1 + error_rtol)
                is_imp = !is_reg && ((t_ratio < 1 / (1 + time_rtol)) || (e_ratio < 1 / (1 + error_rtol)))
                if is_reg
                    push!(regressions, rec)
                    push!(l_reg, rec)
                elseif is_imp
                    push!(improvements, rec)
                    push!(l_imp, rec)
                else
                    push!(unchanged, rec)
                    push!(l_unc, rec)
                end
            end
        end

        lane_diffs[lname] = (
            status = :compared,
            regressions = length(l_reg),
            improvements = length(l_imp),
            unchanged = length(l_unc),
        )
    end

    bfail_keys = Set(_failure_key(f) for f in baseline.failures)
    cfail_keys = Set(_failure_key(f) for f in current.failures)
    new_failures = [f for f in current.failures if !(_failure_key(f) in bfail_keys)]
    resolved_failures = [f for f in baseline.failures if !(_failure_key(f) in cfail_keys)]

    return ReportDiff(
        baseline.plan.problem_name,
        current.plan.problem_name,
        baseline.fingerprint,
        current.fingerprint,
        prov_match,
        lane_diffs,
        regressions,
        improvements,
        unchanged,
        added_algs,
        removed_algs,
        new_failures,
        resolved_failures,
    )
end
