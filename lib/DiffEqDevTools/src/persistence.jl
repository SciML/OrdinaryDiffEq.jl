const _REPORT_FORMAT_VERSION = 1

function _sanitize_single_prob(p)
    p === nothing && return nothing
    if p isa NamedTuple
        return haskey(p, :tspan) ? (; tspan = p.tspan) : (;)
    end
    return hasproperty(p, :tspan) ? (; tspan = getproperty(p, :tspan)) : nothing
end

function _sanitize_prob(prob)
    prob === nothing && return nothing
    if prob isa AbstractArray
        return [_sanitize_single_prob(p) for p in prob]
    end
    return _sanitize_single_prob(prob)
end

function _sanitize_meta_value(v)
    if v === nothing || v isa Bool || v isa Number || v isa Symbol || v isa AbstractString
        return v
    elseif v isa AbstractDict
        entries = Pair{Any, Any}[
            (
                (k isa Symbol || k isa AbstractString || k isa Number || k isa Bool) ? k : string(k)
            ) => _sanitize_meta_value(val)
                for (k, val) in pairs(v)
        ]
        if isempty(entries)
            return v isa AbstractDict{Symbol} ? Dict{Symbol, Any}() :
                v isa AbstractDict{String} ? Dict{String, Any}() : Dict{Any, Any}()
        elseif all(pair -> pair.first isa Symbol, entries)
            return Dict{Symbol, Any}(pair.first => pair.second for pair in entries)
        elseif all(pair -> pair.first isa String, entries)
            return Dict{String, Any}(pair.first => pair.second for pair in entries)
        end
        return Dict{Any, Any}(entries)

    elseif v isa Tuple
        return Tuple(_sanitize_meta_value(x) for x in v)
    elseif v isa NamedTuple
        ks = keys(v)
        return NamedTuple{ks}(Tuple(_sanitize_meta_value(getfield(v, k)) for k in ks))
    elseif v isa AbstractVector
        return [_sanitize_meta_value(x) for x in v]
    else
        return string(v)
    end
end

function _sanitize_setup(d::AbstractDict)
    out = Dict{Symbol, Any}()
    for (k, v) in pairs(d)
        ks = Symbol(k)
        ks === :alg && continue
        if v === nothing || v isa Bool || v isa Number || v isa Symbol || v isa AbstractString
            out[ks] = v
        elseif v isa AbstractVector && all(x -> x isa Symbol || x isa AbstractString, v)
            out[ks] = [x isa Symbol ? x : Symbol(x) for x in v]
        elseif v isa Tuple && all(x -> x isa Symbol || x isa AbstractString, v)
            out[ks] = Tuple(x isa Symbol ? x : Symbol(x) for x in v)
        elseif v isa AbstractVector && all(x -> x isa Number || x isa Bool, v)
            out[ks] = collect(v)
        elseif v isa Tuple && all(x -> x isa Number || x isa Bool, v)
            out[ks] = v
        end
    end
    return out
end

function _stat_int_or_nothing(s, field::Symbol)
    hasproperty(s, field) || return nothing
    val = getproperty(s, field)
    val === nothing && return nothing
    val isa Integer && return Int(val)
    return nothing
end

function _sanitize_one_stat(s)
    ks = Symbol[]
    vs = Any[]
    for k in propertynames(s)
        val = getproperty(s, k)
        if val === nothing || val isa Number || val isa Bool
            push!(ks, k)
            push!(vs, val)
        end
    end
    return NamedTuple{Tuple(ks)}(Tuple(vs))
end

function _sanitize_stats(stats)
    stats === nothing && return nothing
    if stats isa AbstractVector
        return [s === nothing ? nothing : _sanitize_one_stat(s) for s in stats]
    end
    return nothing
end

function _sanitize_errors(errors)
    ks = propertynames(errors)
    isempty(ks) && return errors
    cols = Tuple(Float64.(collect(getproperty(errors, k))) for k in ks)
    return StructArray(NamedTuple{ks}(cols))
end

function _sanitize_wp(wp::WorkPrecision)
    return WorkPrecision(
        _sanitize_prob(wp.prob),
        Float64.(collect(wp.abstols)),
        Float64.(collect(wp.reltols)),
        _sanitize_errors(wp.errors),
        Float64.(collect(wp.times)),
        wp.dts === nothing ? nothing : collect(wp.dts),
        _sanitize_stats(wp.stats),
        String(wp.name),
        Symbol(wp.error_estimate),
        Int(wp.N),
        Symbol.(collect(wp.tags)),
    )
end

function _sanitize_wp_set(wps::WorkPrecisionSet)
    return WorkPrecisionSet(
        [_sanitize_wp(wp) for wp in wps.wps],
        Int(wps.N),
        Float64.(collect(wps.abstols)),
        Float64.(collect(wps.reltols)),
        _sanitize_prob(wps.prob),
        Dict{Symbol, Any}[_sanitize_setup(s) for s in wps.setups],
        String.(collect(wps.names)),
        Symbol(wps.error_estimate),
        wps.numruns,
        Symbol.(collect(wps.active_error_estimates)),
    )
end

function _sanitize_profile(profile::NonstiffODE)
    return NonstiffODE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        include_simd = profile.include_simd,
        include_sdc = profile.include_sdc,
        include_tuning = profile.include_tuning,
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function _sanitize_ad_backends(ad_backends)
    ad_backends === nothing && return nothing
    if ad_backends isa AbstractVector || ad_backends isa Tuple
        return Tuple(b isa Symbol ? b : Symbol(string(b)) for b in ad_backends)
    end
    return Symbol(string(ad_backends))
end

function _sanitize_profile(profile::StiffODE)
    return StiffODE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        ad_backends = _sanitize_ad_backends(profile.ad_backends),
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function _sanitize_profile(profile::NonstiffDDE)
    return NonstiffDDE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        fpsolve = profile.fpsolve === nothing ? nothing : string(profile.fpsolve),
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function _sanitize_profile(profile::StiffDDE)
    return StiffDDE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        include_explicit = profile.include_explicit,
        fpsolve = profile.fpsolve === nothing ? nothing : string(profile.fpsolve),
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function _sanitize_profile(profile::DAE)
    return DAE(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_mass_matrix = profile.include_mass_matrix,
        include_dae_residual = profile.include_dae_residual,
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function _sanitize_profile(profile::NonlinearRootfind)
    return NonlinearRootfind(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        include_bounded = profile.include_bounded,
        require_bounds = profile.require_bounds,
        require_sparse_jac = profile.require_sparse_jac,
        require_krylov = profile.require_krylov,
        require_autodiff = profile.require_autodiff,
        error_estimates = profile.error_estimates,
        default_error_estimate = profile.default_error_estimate,
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function _sanitize_profile(profile::NonlinearLeastSquares)
    return NonlinearLeastSquares(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        include_static = profile.include_static,
        include_bounded = profile.include_bounded,
        require_bounds = profile.require_bounds,
        require_sparse_jac = profile.require_sparse_jac,
        require_krylov = profile.require_krylov,
        require_autodiff = profile.require_autodiff,
        error_estimates = profile.error_estimates,
        default_error_estimate = profile.default_error_estimate,
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

function _sanitize_profile(profile::IntervalNonlinear)
    return IntervalNonlinear(;
        coverage = profile.coverage,
        accuracies = profile.accuracies,
        outputs = profile.outputs,
        external = profile.external,
        require_bracketing = profile.require_bracketing,
        require_autodiff = profile.require_autodiff,
        error_estimates = profile.error_estimates,
        default_error_estimate = profile.default_error_estimate,
        abstols = profile.abstols === nothing ? nothing : Float64.(profile.abstols),
        reltols = profile.reltols === nothing ? nothing : Float64.(profile.reltols),
        numruns = profile.numruns,
        maxiters = profile.maxiters,
        timeout = profile.timeout,
        reference_ids = profile.reference_ids,
        exclude = copy(profile.exclude),
        extra_setups = Dict{Symbol, Any}[_sanitize_setup(s) for s in profile.extra_setups],
    )
end

_sanitize_profile(profile::AbstractBenchmarkProfile) = profile

function _sanitize_lane(lane::LaneSpec)
    return LaneSpec(
        lane.name,
        Dict{Symbol, Any}[_sanitize_setup(s) for s in lane.setups],
        copy(lane.spec_ids),
        Float64.(collect(lane.abstols)),
        Float64.(collect(lane.reltols)),
        Symbol.(collect(lane.error_estimates)),
        lane.default_error_estimate,
        NamedTuple(),
        nothing,
    )
end

function _sanitize_plan(plan::BenchmarkPlan)
    return BenchmarkPlan(
        String(plan.problem_name),
        _sanitize_prob(plan.prob),
        _sanitize_profile(plan.profile),
        plan.context,
        LaneSpec[_sanitize_lane(l) for l in plan.lanes],
        copy(plan.dispositions),
        copy(plan.skipped),
        plan.plot_plan,
        plan.budget,
        String(plan.fingerprint),
    )
end

function _sanitize_report(report::BenchmarkReport)
    clean_lanes = Dict{Symbol, WorkPrecisionSet}(
        k => _sanitize_wp_set(v) for (k, v) in pairs(getfield(report, :lanes))
    )
    return BenchmarkReport(
        _sanitize_plan(report.plan),
        clean_lanes,
        copy(report.lane_order),
        copy(report.failures),
        copy(report.skipped),
        _sanitize_meta_value(report.metadata),
        String(report.fingerprint),
    )
end

"""
    save_report(path::AbstractString, report::BenchmarkReport) -> String

Serialize a sanitized, closure-free copy of `report` to `path` using `Serialization`.
strips anonymous RHS functions, live algorithm structs, and reference solution
objects so the saved artifact loads cleanly across Julia sessions while preserving all
errors, timings, solver statistics, tags, plot plans, and fingerprints. Returns `String(path)`.
"""
function save_report(path::AbstractString, report::BenchmarkReport)
    clean = _sanitize_report(report)
    payload = (
        format_version = _REPORT_FORMAT_VERSION,
        fingerprint = clean.fingerprint,
        report = clean,
    )
    dir = dirname(abspath(String(path)))
    isempty(dir) || mkpath(dir)
    open(String(path), "w") do io
        serialize(io, payload)
    end
    return String(path)
end

"""
    load_report(path::AbstractString; expected_fingerprint = nothing,
        allow_stale::Bool = false) -> BenchmarkReport

Load a [`BenchmarkReport`](@ref) previously written by [`save_report`](@ref). Validates
the on-disk format version and, when `expected_fingerprint` is supplied, checks that
`report.fingerprint == expected_fingerprint`. Throws an `ArgumentError` on mismatch
unless `allow_stale = true`, in which case a warning is logged instead.
Only load files from a trusted source. Julia deserializes the file before checking its
format version or fingerprint.
"""
function load_report(
        path::AbstractString;
        expected_fingerprint::Union{Nothing, AbstractString} = nothing,
        allow_stale::Bool = false
    )
    p = String(path)
    isfile(p) || throw(ArgumentError("Report file does not exist: $p"))
    payload = open(deserialize, p)
    if !(
            payload isa NamedTuple && haskey(payload, :format_version) &&
                haskey(payload, :report) && payload.report isa BenchmarkReport
        )
        throw(ArgumentError("File '$p' is not a valid serialized BenchmarkReport payload."))
    end
    if payload.format_version != _REPORT_FORMAT_VERSION
        msg = "Saved report '$p' has format version $(payload.format_version), " *
            "expected $_REPORT_FORMAT_VERSION."
        allow_stale ? @warn(msg) : throw(ArgumentError(msg))
    end
    report = payload.report
    if expected_fingerprint !== nothing && report.fingerprint != expected_fingerprint
        msg = "Saved report '$p' fingerprint $(report.fingerprint) does not match " *
            "expected fingerprint $expected_fingerprint."
        allow_stale ? @warn(msg) : throw(ArgumentError(msg))
    end
    return report
end

function _first_tag_of_kind(tags::Vector{Symbol}, kind::Symbol)
    for t in tags
        tag_kind(t) === kind && return t
    end
    return nothing
end

function _setup_tags_vec(d::AbstractDict)
    haskey(d, :tags) || return nothing
    raw = d[:tags]
    (raw isa AbstractVector || raw isa Tuple) || return nothing
    return Symbol[Symbol(t) for t in raw]
end

function _match_lane_entry(
        lane_spec::LaneSpec,
        used_lane_idxs::Union{Nothing, Set{Int}},
        setup_sid::Union{Nothing, Symbol},
        setup_name::String,
        setup_prob_choice,
        setup_tags::Union{Nothing, Vector{Symbol}};
        check_sid::Bool,
        check_name::Bool,
        check_prob::Bool,
        check_tags::Bool
    )
    n = min(length(lane_spec.setups), length(lane_spec.spec_ids))
    for j in 1:n
        used_lane_idxs !== nothing && (j in used_lane_idxs) && continue
        lsetup = lane_spec.setups[j]
        lsid = lane_spec.spec_ids[j]
        if check_sid
            lsetup_sid = (lsetup isa AbstractDict && haskey(lsetup, :spec_id)) ? Symbol(lsetup[:spec_id]) : lsid
            (lsetup_sid == setup_sid || lsid == setup_sid) || continue
        end
        if check_name
            (lsetup isa AbstractDict && haskey(lsetup, :name) && String(lsetup[:name]) == setup_name) || continue
        end
        if check_prob
            lprob = lsetup isa AbstractDict ? get(lsetup, :prob_choice, nothing) : nothing
            lprob == setup_prob_choice || continue
        end
        if check_tags
            ltags = lsetup isa AbstractDict ? _setup_tags_vec(lsetup) : nothing
            (ltags !== nothing && ltags == setup_tags) || continue
        end
        return j
    end
    return nothing
end

function _find_spec_id(
        lane_spec::Union{Nothing, LaneSpec},
        wp_set::WorkPrecisionSet,
        i::Int,
        name::String;
        used_lane_idxs::Union{Nothing, Set{Int}} = nothing
    )
    setup = (i <= length(wp_set.setups) && wp_set.setups[i] isa AbstractDict) ? wp_set.setups[i] : nothing
    setup_sid = (setup !== nothing && haskey(setup, :spec_id)) ? Symbol(setup[:spec_id]) : nothing
    setup_name = (setup !== nothing && haskey(setup, :name)) ? String(setup[:name]) : name
    setup_prob_choice = setup !== nothing ? get(setup, :prob_choice, nothing) : nothing
    setup_tags = setup !== nothing ? _setup_tags_vec(setup) : nothing

    if lane_spec !== nothing
        matched_j = nothing
        if setup_sid !== nothing
            if setup_tags !== nothing
                matched_j = _match_lane_entry(
                    lane_spec, used_lane_idxs, setup_sid, setup_name, setup_prob_choice, setup_tags;
                    check_sid = true, check_name = true, check_prob = true, check_tags = true
                )
            end
            if matched_j === nothing
                matched_j = _match_lane_entry(
                    lane_spec, used_lane_idxs, setup_sid, setup_name, setup_prob_choice, setup_tags;
                    check_sid = true, check_name = true, check_prob = true, check_tags = false
                )
            end
            if matched_j === nothing
                matched_j = _match_lane_entry(
                    lane_spec, used_lane_idxs, setup_sid, setup_name, setup_prob_choice, setup_tags;
                    check_sid = true, check_name = false, check_prob = true, check_tags = false
                )
            end
            if matched_j === nothing
                matched_j = _match_lane_entry(
                    lane_spec, used_lane_idxs, setup_sid, setup_name, setup_prob_choice, setup_tags;
                    check_sid = true, check_name = false, check_prob = false, check_tags = false
                )
            end
            if matched_j !== nothing
                used_lane_idxs !== nothing && push!(used_lane_idxs, matched_j)
                return lane_spec.spec_ids[matched_j]
            end
            return setup_sid
        end

        if i <= length(lane_spec.setups) && i <= length(lane_spec.spec_ids) &&
                (used_lane_idxs === nothing || !(i in used_lane_idxs))
            lsetup = lane_spec.setups[i]
            lname_ok = !(lsetup isa AbstractDict && haskey(lsetup, :name)) ||
                String(lsetup[:name]) == setup_name
            lprob_ok = !(lsetup isa AbstractDict) ||
                get(lsetup, :prob_choice, nothing) == setup_prob_choice
            if lname_ok && lprob_ok
                used_lane_idxs !== nothing && push!(used_lane_idxs, i)
                return lane_spec.spec_ids[i]
            end
        end

        matched_j = _match_lane_entry(
            lane_spec, used_lane_idxs, nothing, setup_name, setup_prob_choice, setup_tags;
            check_sid = false, check_name = true, check_prob = true, check_tags = false
        )
        if matched_j === nothing
            matched_j = _match_lane_entry(
                lane_spec, used_lane_idxs, nothing, setup_name, setup_prob_choice, setup_tags;
                check_sid = false, check_name = true, check_prob = false, check_tags = false
            )
        end
        if matched_j !== nothing
            used_lane_idxs !== nothing && push!(used_lane_idxs, matched_j)
            return lane_spec.spec_ids[matched_j]
        end

        if length(wp_set.wps) == length(lane_spec.spec_ids) && i <= length(lane_spec.spec_ids) &&
                (used_lane_idxs === nothing || !(i in used_lane_idxs))
            used_lane_idxs !== nothing && push!(used_lane_idxs, i)
            return lane_spec.spec_ids[i]
        end
    end

    return setup_sid !== nothing ? setup_sid : Symbol(name)
end

function _empty_report_table()
    return (
        problem = String[],
        lane = Symbol[],
        algorithm_id = Symbol[],
        algorithm_name = String[],
        family = Union{Nothing, Symbol}[],
        provider = Union{Nothing, Symbol}[],
        variant = Union{Nothing, Symbol}[],
        abstol = Float64[],
        reltol = Float64[],
        error_metric = Symbol[],
        error = Float64[],
        time = Float64[],
        nf = Union{Nothing, Int}[],
        naccept = Union{Nothing, Int}[],
        status = Symbol[],
        tags = Vector{Symbol}[],
    )
end

function _append_report_rows!(tbl, report::BenchmarkReport, lane::Union{Nothing, Symbol})
    problem = report.plan.problem_name
    lanes_dict = getfield(report, :lanes)
    target_lanes = if lane === nothing
        report.lane_order
    elseif haskey(lanes_dict, lane)
        Symbol[lane]
    else
        throw(ArgumentError("Lane :$lane not found in report for '$problem'."))
    end

    lane_specs = Dict{Symbol, LaneSpec}(l.name => l for l in report.plan.lanes)
    series_tags = Dict{Tuple{Symbol, Symbol, String}, Vector{Symbol}}()

    for lname in target_lanes
        wp_set = lanes_dict[lname]
        lspec = get(lane_specs, lname, nothing)
        metrics = isempty(wp_set.active_error_estimates) ? Symbol[Symbol(wp_set.error_estimate)] :
            wp_set.active_error_estimates

        used_lane_idxs = Set{Int}()
        for (i, wp) in enumerate(wp_set.wps)
            alg_name = String(wp.name)
            alg_id = _find_spec_id(lspec, wp_set, i, alg_name; used_lane_idxs = used_lane_idxs)
            wp_tags = Symbol.(collect(wp.tags))
            series_tags[(lname, alg_id, alg_name)] = wp_tags
            fam = _first_tag_of_kind(wp_tags, :family)
            prov = _first_tag_of_kind(wp_tags, :provider)
            var = _first_tag_of_kind(wp_tags, :variant)

            ntol = min(length(wp.abstols), length(wp.reltols), length(wp.times))
            for m in metrics
                m in propertynames(wp.errors) || continue
                errs = getproperty(wp.errors, m)
                nrow = min(ntol, length(errs))
                for j in 1:nrow
                    err_val = Float64(errs[j])
                    t_val = Float64(wp.times[j])
                    nf_val = (wp.stats === nothing || j > length(wp.stats) || wp.stats[j] === nothing) ?
                        nothing : _stat_int_or_nothing(wp.stats[j], :nf)
                    nacc_val = (wp.stats === nothing || j > length(wp.stats) || wp.stats[j] === nothing) ?
                        nothing : _stat_int_or_nothing(wp.stats[j], :naccept)
                    st = (isfinite(err_val) && err_val >= 0 && isfinite(t_val) && t_val >= 0) ?
                        :ok : :failed

                    push!(tbl.problem, problem)
                    push!(tbl.lane, lname)
                    push!(tbl.algorithm_id, alg_id)
                    push!(tbl.algorithm_name, alg_name)
                    push!(tbl.family, fam)
                    push!(tbl.provider, prov)
                    push!(tbl.variant, var)
                    push!(tbl.abstol, Float64(wp.abstols[j]))
                    push!(tbl.reltol, Float64(wp.reltols[j]))
                    push!(tbl.error_metric, Symbol(m))
                    push!(tbl.error, err_val)
                    push!(tbl.time, t_val)
                    push!(tbl.nf, nf_val)
                    push!(tbl.naccept, nacc_val)
                    push!(tbl.status, st)
                    push!(tbl.tags, copy(wp_tags))
                end
            end
        end
    end

    for f in report.failures
        lane !== nothing && f.lane != lane && continue
        lspec = get(lane_specs, f.lane, nothing)
        default_metric = lspec === nothing ? :unknown : lspec.default_error_estimate
        ftags = get(series_tags, (f.lane, f.algorithm_id, f.algorithm_name), Symbol[])
        push!(tbl.problem, problem)
        push!(tbl.lane, f.lane)
        push!(tbl.algorithm_id, f.algorithm_id)
        push!(tbl.algorithm_name, f.algorithm_name)
        push!(tbl.family, _first_tag_of_kind(ftags, :family))
        push!(tbl.provider, _first_tag_of_kind(ftags, :provider))
        push!(tbl.variant, _first_tag_of_kind(ftags, :variant))
        push!(tbl.abstol, f.abstol)
        push!(tbl.reltol, f.reltol)
        push!(tbl.error_metric, default_metric)
        push!(tbl.error, NaN)
        push!(tbl.time, NaN)
        push!(tbl.nf, nothing)
        push!(tbl.naccept, nothing)
        push!(tbl.status, f.status)
        push!(tbl.tags, copy(ftags))
    end
    return tbl
end

"""
    report_table(report::BenchmarkReport; lane = nothing) -> NamedTuple
    report_table(reports::AbstractVector{<:BenchmarkReport}; lane = nothing) -> NamedTuple

Flatten one or more [`BenchmarkReport`](@ref) values into a Tables.jl-compatible column
`NamedTuple` with columns `(; problem, lane, algorithm_id, algorithm_name, family,
provider, variant, abstol, reltol, error_metric, error, time, nf, naccept, status, tags)`.
Both measured tolerance runs and recorded [`BenchmarkFailure`](@ref) entries are included.
"""
function report_table(report::BenchmarkReport; lane::Union{Nothing, Symbol} = nothing)
    tbl = _empty_report_table()
    _append_report_rows!(tbl, report, lane)
    return tbl
end

function report_table(
        reports::AbstractVector{<:BenchmarkReport};
        lane::Union{Nothing, Symbol} = nothing
    )
    tbl = _empty_report_table()
    for rep in reports
        _append_report_rows!(tbl, rep, lane)
    end
    return tbl
end

# Preserve readability of format-1 saved reports written before `include_tuning::Bool` was
# inserted into `NonstiffODE` (between `include_sdc` and `abstols`).
function Serialization.deserialize(s::Serialization.AbstractSerializer, ::Type{NonstiffODE})
    coverage = Serialization.deserialize(s)
    accuracies = Serialization.deserialize(s)
    outputs = Serialization.deserialize(s)
    external = Serialization.deserialize(s)
    include_static = Serialization.deserialize(s)
    include_simd = Serialization.deserialize(s)
    include_sdc = Serialization.deserialize(s)
    next_val = Serialization.deserialize(s)
    if next_val isa Bool
        include_tuning = next_val
        abstols = Serialization.deserialize(s)
    else
        include_tuning = false
        abstols = next_val
    end
    reltols = Serialization.deserialize(s)
    numruns = Serialization.deserialize(s)
    maxiters = Serialization.deserialize(s)
    timeout = Serialization.deserialize(s)
    reference_ids = Serialization.deserialize(s)
    exclude = Serialization.deserialize(s)
    extra_setups = Serialization.deserialize(s)
    return NonstiffODE(
        coverage, accuracies, outputs, external,
        include_static, include_simd, include_sdc, include_tuning,
        abstols, reltols, numruns, maxiters, timeout,
        reference_ids, exclude, extra_setups,
    )
end
