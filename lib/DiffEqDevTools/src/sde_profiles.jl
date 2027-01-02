const _VALID_SDE_NOISE_TYPES = (:diagonal, :additive, :commutative, :non_diagonal, :scalar)
const _VALID_SDE_ERROR_MODES = (:strong, :weak)
const _VALID_SDE_INTERPRETATIONS = (:ito, :stratonovich)
const _VALID_SDE_STRONG_OUTPUTS = (:endpoint, :l2, :timeseries)
const _VALID_SDE_WEAK_OUTPUTS = (:endpoint,)

function _validate_sde_profile_args(
        coverage::Symbol,
        outputs::Tuple{Vararg{Symbol}},
        noise_type::Symbol,
        error_mode::Symbol,
        interpretation::Symbol,
        parallel_type::Symbol,
        numruns_error::Int,
        trajectories::Int,
        test_dt,
        abstols,
        reltols,
        dts,
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError(lazy"Unknown coverage :$coverage"))
    (noise_type === :auto || noise_type in _VALID_SDE_NOISE_TYPES) || throw(
        ArgumentError(lazy"Unknown noise_type :$noise_type; expected :auto or one of $(_VALID_SDE_NOISE_TYPES)")
    )
    error_mode in _VALID_SDE_ERROR_MODES || throw(
        ArgumentError(lazy"Unknown error_mode :$error_mode; expected :strong or :weak")
    )
    valid_outputs = error_mode === :strong ? _VALID_SDE_STRONG_OUTPUTS : _VALID_SDE_WEAK_OUTPUTS
    for output in outputs
        output in valid_outputs || throw(
            ArgumentError(
                lazy"Unknown output :$output for error_mode = :$error_mode; expected one of $valid_outputs"
            )
        )
    end
    interpretation in _VALID_SDE_INTERPRETATIONS || throw(
        ArgumentError(lazy"Unknown interpretation :$interpretation; expected :ito or :stratonovich")
    )
    parallel_type in (:none, :threads) || throw(
        ArgumentError(lazy"Unknown parallel_type :$parallel_type; expected :none or :threads")
    )
    numruns_error > 0 || throw(ArgumentError(lazy"numruns_error must be positive, got $numruns_error"))
    trajectories > 0 || throw(ArgumentError(lazy"trajectories must be positive, got $trajectories"))
    if test_dt !== nothing && !(test_dt > 0)
        throw(ArgumentError(lazy"test_dt must be positive, got $test_dt"))
    end
    if abstols !== nothing && reltols !== nothing && length(abstols) != length(reltols)
        throw(
            ArgumentError(
                lazy"abstols length ($(length(abstols))) must match reltols length ($(length(reltols)))."
            )
        )
    end
    if dts !== nothing && abstols !== nothing && length(dts) != length(abstols)
        throw(
            ArgumentError(
                lazy"dts length ($(length(dts))) must match abstols length ($(length(abstols)))."
            )
        )
    end
    if dts !== nothing && reltols !== nothing && length(dts) != length(reltols)
        throw(
            ArgumentError(
                lazy"dts length ($(length(dts))) must match reltols length ($(length(reltols)))."
            )
        )
    end
    return nothing
end

function _normalize_sde_profile_args(
        coverage::Symbol,
        accuracies,
        outputs,
        external::Symbol,
        noise_type::Symbol,
        error_mode::Symbol,
        interpretation::Symbol,
        include_fixed_step::Bool,
        dts,
        test_dt,
        appxsol_setup,
        expected_value,
        numruns_error::Int,
        trajectories::Int,
        parallel_type::Symbol,
        abstols,
        reltols,
        numruns::Int,
        maxiters::Int,
        timeout,
        reference_ids,
        exclude,
        extra_setups,
    )
    dts_vec = dts === nothing ? nothing : Float64.(collect(dts))
    abstols_vec = abstols === nothing ? nothing : Float64.(collect(abstols))
    reltols_vec = reltols === nothing ? nothing : Float64.(collect(reltols))
    tdt = test_dt === nothing ? nothing : Float64(test_dt)
    outputs_tup = Tuple{Vararg{Symbol}}(outputs)
    _validate_sde_profile_args(
        coverage, outputs_tup, noise_type, error_mode, interpretation, parallel_type,
        numruns_error, trajectories, tdt, abstols_vec, reltols_vec, dts_vec,
    )
    outputs_norm = error_mode === :strong ?
        Tuple{Vararg{Symbol}}(unique(o === :timeseries ? :l2 : o for o in outputs_tup)) :
        outputs_tup
    return (
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        outputs_norm,
        external,
        noise_type,
        error_mode,
        interpretation,
        include_fixed_step,
        dts_vec,
        tdt,
        appxsol_setup === nothing ? nothing : Dict{Symbol, Any}(Symbol(k) => v for (k, v) in pairs(appxsol_setup)),
        expected_value === nothing ? nothing : deepcopy(expected_value),
        numruns_error,
        trajectories,
        parallel_type,
        abstols_vec,
        reltols_vec,
        numruns,
        maxiters,
        timeout === nothing ? nothing : Float64(timeout),
        Tuple{Vararg{Symbol}}(reference_ids),
        Symbol.(collect(exclude)),
        [Dict{Symbol, Any}(s) for s in extra_setups],
    )
end

"""
    NonstiffSDE(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :available, noise_type = :auto,
        error_mode = :strong, interpretation = :ito, include_fixed_step = true,
        dts = nothing, test_dt = nothing, appxsol_setup = nothing,
        expected_value = nothing, numruns_error = 20, trajectories = 1000,
        parallel_type = :none, abstols = nothing, reltols = nothing,
        numruns = 5, maxiters = 100000, timeout = nothing,
        reference_ids = error_mode === :weak ? (:em, :dri1) : (:sriw1, :sosri, :sosra),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for non-stiff stochastic differential equation (`SDEProblem`)
and weak `EnsembleProblem` benchmarks.

When `noise_type = :auto` (default), `SciMLBase.is_diagonal_noise` selects `:diagonal`
or `:non_diagonal`. Independently of `noise_type` (including explicit `noise_type = :additive`),
diagonal-only solvers (tagged `:diagonal_only`) are skipped on non-diagonal diffusion layouts.
Fixed-step solvers (tagged `:fixed_step`) require explicit `dts` and are skipped when
`!include_fixed_step || dts === nothing`.

For `parallel_type`, `:none` maps to `SciMLBase.EnsembleSerial()` and `:threads` maps to
`SciMLBase.EnsembleThreads()` on all ensemble solves. Strong benchmarks (`error_mode = :strong`) accept `outputs` containing `:endpoint` and
`:l2` (`:timeseries` aliases `:l2`), creating a `:strong` lane with `default_err = :final`
and `save_everystep = false` and/or an `:l2` lane with `default_err = :l2` and
`save_everystep = true`. Weak benchmarks accept `outputs = (:endpoint,)` and set
`save_everystep = false`. Direct `SDEProblem` benchmarks with `error_mode = :strong`
require an analytic solution or `appxsol_setup` (with `test_dt` when
non-analytic). Direct weak benchmarks with `expected_value` evaluate the norm of the mean endpoint minus
the target via an endpoint-reducing ensemble using `numruns_error` trajectories (preserving
full vector endpoints via `sol.u[end]`, propagating `NaN` for failed solves so they are
recorded in `failures`, and snapshotting mutable targets). `expected_value` must match the
endpoint shape (or the `output_func` return shape for `EnsembleProblem`; for scalar
observations, a length-one array target is unwrapped to its scalar element). Without
`expected_value`, direct weak runs require an analytic solution or `appxsol_setup` (with
`test_dt` when non-analytic). `EnsembleProblem` benchmarks require `error_mode = :weak` and
either `expected_value` or `appxsol_setup`, even when the wrapped problem has an analytic
solution.
"""
struct NonstiffSDE <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    noise_type::Symbol
    error_mode::Symbol
    interpretation::Symbol
    include_fixed_step::Bool
    dts::Union{Nothing, Vector{Float64}}
    test_dt::Union{Nothing, Float64}
    appxsol_setup::Union{Nothing, Dict{Symbol, Any}}
    expected_value::Any
    numruns_error::Int
    trajectories::Int
    parallel_type::Symbol
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function NonstiffSDE(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :available,
        noise_type::Symbol = :auto,
        error_mode::Symbol = :strong,
        interpretation::Symbol = :ito,
        include_fixed_step::Bool = true,
        dts = nothing,
        test_dt = nothing,
        appxsol_setup = nothing,
        expected_value = nothing,
        numruns_error::Int = 20,
        trajectories::Int = 1000,
        parallel_type::Symbol = :none,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 5,
        maxiters::Int = 100000,
        timeout = nothing,
        reference_ids = error_mode === :weak ? (:em, :dri1) : (:sriw1, :sosri, :sosra),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    norm = _normalize_sde_profile_args(
        coverage, accuracies, outputs, external, noise_type, error_mode, interpretation,
        include_fixed_step, dts, test_dt, appxsol_setup, expected_value,
        numruns_error, trajectories, parallel_type, abstols, reltols,
        numruns, maxiters, timeout, reference_ids, exclude, extra_setups,
    )
    return NonstiffSDE(norm...)
end

SciMLBenchmarkTools._profile_domain(profile::NonstiffSDE) = profile.error_mode === :weak ? :weak : :nonstiff

"""
    StiffSDE(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :available, noise_type = :auto,
        error_mode = :strong, interpretation = :ito, include_fixed_step = true,
        include_explicit = false, dts = nothing, test_dt = nothing,
        appxsol_setup = nothing, expected_value = nothing,
        numruns_error = 20, trajectories = 1000, parallel_type = :none,
        abstols = nothing, reltols = nothing, numruns = 5, maxiters = 100000,
        timeout = nothing, reference_ids = (:implicit_em, :skencarp, :srock1),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for stiff stochastic differential equation (`SDEProblem`)
and weak `EnsembleProblem` benchmarks. Set `include_explicit = true` to include non-stiff
explicit SDE methods in the comparison alongside implicit and stabilized SROCK solvers.

When `noise_type = :auto` (default), `SciMLBase.is_diagonal_noise` selects `:diagonal`
or `:non_diagonal`. Independently of `noise_type` (including explicit `noise_type = :additive`),
diagonal-only solvers (tagged `:diagonal_only`) are skipped on non-diagonal diffusion layouts.
For `parallel_type`, `:none` maps to `SciMLBase.EnsembleSerial()` and `:threads` maps to
`SciMLBase.EnsembleThreads()` on all ensemble solves. Reference requirements match
[`NonstiffSDE`](@ref): direct strong runs require an analytic solution or `appxsol_setup`
(with `test_dt` when non-analytic); direct weak runs honor `expected_value` (matching endpoint shape, with length-one arrays
accepted for scalar observations, mutable targets snapshotted, and failed solves propagated
as `NaN` into `failures`) via an endpoint-reducing
ensemble with `numruns_error` trajectories; `EnsembleProblem` runs require
`error_mode = :weak` and either `expected_value` or `appxsol_setup`, even when the wrapped
problem is analytic.
"""
struct StiffSDE <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    noise_type::Symbol
    error_mode::Symbol
    interpretation::Symbol
    include_fixed_step::Bool
    include_explicit::Bool
    dts::Union{Nothing, Vector{Float64}}
    test_dt::Union{Nothing, Float64}
    appxsol_setup::Union{Nothing, Dict{Symbol, Any}}
    expected_value::Any
    numruns_error::Int
    trajectories::Int
    parallel_type::Symbol
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function StiffSDE(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :available,
        noise_type::Symbol = :auto,
        error_mode::Symbol = :strong,
        interpretation::Symbol = :ito,
        include_fixed_step::Bool = true,
        include_explicit::Bool = false,
        dts = nothing,
        test_dt = nothing,
        appxsol_setup = nothing,
        expected_value = nothing,
        numruns_error::Int = 20,
        trajectories::Int = 1000,
        parallel_type::Symbol = :none,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 5,
        maxiters::Int = 100000,
        timeout = nothing,
        reference_ids = (:implicit_em, :skencarp, :srock1),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    norm = _normalize_sde_profile_args(
        coverage, accuracies, outputs, external, noise_type, error_mode, interpretation,
        include_fixed_step, dts, test_dt, appxsol_setup, expected_value,
        numruns_error, trajectories, parallel_type, abstols, reltols,
        numruns, maxiters, timeout, reference_ids, exclude, extra_setups,
    )
    return StiffSDE(norm[1:8]..., include_explicit, norm[9:end]...)
end

SciMLBenchmarkTools._profile_domain(::StiffSDE) = :stiff

function _default_tolerances(profile::Union{NonstiffSDE, StiffSDE})
    if profile.abstols !== nothing && profile.reltols !== nothing
        return copy(profile.abstols), copy(profile.reltols)
    end
    default_tols = if profile.dts !== nothing
        n = length(profile.dts)
        n == 1 ? [1.0e-2] : (1.0 ./ 10.0 .^ range(2, 4; length = n))
    elseif :high in profile.accuracies
        1.0 ./ 10.0 .^ (3:6)
    elseif :low in profile.accuracies
        1.0 ./ 10.0 .^ (1:3)
    else
        1.0 ./ 10.0 .^ (2:4)
    end
    abstols = profile.abstols !== nothing ? copy(profile.abstols) : copy(default_tols)
    reltols = profile.reltols !== nothing ? copy(profile.reltols) : copy(default_tols)
    if length(abstols) != length(reltols)
        throw(
            ArgumentError(
                lazy"abstols length ($(length(abstols))) must match reltols length ($(length(reltols)))."
            )
        )
    end
    return abstols, reltols
end

function _sde_is_diagonal(base_prob)
    if base_prob isa AbstractSDEProblem
        return SciMLBase.is_diagonal_noise(base_prob)
    end
    return !(hasproperty(base_prob, :noise_rate_prototype) && base_prob.noise_rate_prototype !== nothing)
end

function _resolve_sde_noise_type(prob, profile::Union{NonstiffSDE, StiffSDE})
    profile.noise_type !== :auto && return profile.noise_type
    base_prob = prob isa AbstractEnsembleProblem ? prob.prob : prob
    return _sde_is_diagonal(base_prob) ? :diagonal : :non_diagonal
end

function _sde_lane_solve_kwargs(profile::Union{NonstiffSDE, StiffSDE}; save_everystep::Bool = false)
    base = (
        numruns_error = profile.numruns_error,
        trajectories = profile.trajectories,
        parallel_type = profile.parallel_type,
        save_everystep = save_everystep,
    )
    with_dt = profile.test_dt === nothing ? base : merge((test_dt = profile.test_dt,), base)
    with_appx = profile.appxsol_setup === nothing ? with_dt :
        merge((appxsol_setup = deepcopy(profile.appxsol_setup),), with_dt)
    return profile.expected_value === nothing ? with_appx :
        merge((expected_value = deepcopy(profile.expected_value),), with_appx)
end

function SciMLBenchmarkTools.benchmark_plan(prob, profile::Union{NonstiffSDE, StiffSDE}; kwargs...)
    throw(
        ArgumentError(
            lazy"$(nameof(typeof(profile))) requires an `AbstractRODEProblem` (e.g. `SDEProblem`) or `AbstractEnsembleProblem`, got `$(typeof(prob))`."
        )
    )
end

function _snapshot_sde_profile(profile::P) where {P <: Union{NonstiffSDE, StiffSDE}}
    profile.expected_value === nothing && return profile
    vals = map(fieldnames(P)) do f
        v = getfield(profile, f)
        f === :expected_value ? deepcopy(v) : v
    end
    return P(vals...)
end

function SciMLBenchmarkTools.benchmark_plan(
        prob::Union{AbstractRODEProblem, AbstractEnsembleProblem},
        profile::Union{NonstiffSDE, StiffSDE};
        reference = nothing,
        dense_reference = nothing,
        catalog::Union{Nothing, AlgorithmCatalog} = nothing,
        env::Module = Main,
        problem_name::AbstractString = "SDE",
        static_prob = nothing,
        dae_prob = nothing,
        extra_setups = nothing,
        exclude = nothing,
        best_n::Int = 1,
        include_all::Bool = false,
        all_error_estimates::Bool = false,
        best_ranking::Symbol = :time,
        rng = nothing,
        rng_func = nothing,
    )
    static_prob !== nothing && throw(ArgumentError(lazy"`static_prob` is not supported for $(nameof(typeof(profile)))."))
    dae_prob !== nothing && throw(ArgumentError("`dae_prob` is only supported for the `DAE` benchmark profile."))
    profile = _snapshot_sde_profile(profile)
    base_prob = prob isa AbstractEnsembleProblem ? prob.prob : prob
    has_analytic = SciMLBase.has_analytic(base_prob.f)
    if prob isa AbstractEnsembleProblem
        base_prob isa AbstractRODEProblem || throw(
            ArgumentError(
                lazy"$(nameof(typeof(profile))) requires an `EnsembleProblem` wrapping an `AbstractRODEProblem`, got `$(typeof(base_prob))`."
            )
        )
        profile.error_mode === :weak || throw(
            ArgumentError(
                lazy"$(nameof(typeof(profile))) on an `AbstractEnsembleProblem` requires `error_mode = :weak`."
            )
        )
        (profile.appxsol_setup !== nothing || profile.expected_value !== nothing) || throw(
            ArgumentError(
                lazy"$(nameof(typeof(profile))) on an `AbstractEnsembleProblem` requires `appxsol_setup` or `expected_value`."
            )
        )
    elseif profile.error_mode === :strong
        (has_analytic || profile.appxsol_setup !== nothing) || throw(
            ArgumentError(
                lazy"$(nameof(typeof(profile))) with `error_mode = :strong` requires `has_analytic(prob.f)` or `appxsol_setup`; `expected_value` alone cannot serve as a pathwise reference."
            )
        )
        if !has_analytic && profile.appxsol_setup !== nothing && profile.test_dt === nothing
            throw(
                ArgumentError(
                    lazy"$(nameof(typeof(profile))) requires `test_dt` when `!has_analytic(prob.f)` and `appxsol_setup` is provided."
                )
            )
        end
    else
        (has_analytic || profile.appxsol_setup !== nothing || profile.expected_value !== nothing) || throw(
            ArgumentError(
                lazy"$(nameof(typeof(profile))) requires `appxsol_setup` or `expected_value` when `!has_analytic(prob.f)`."
            )
        )
        if !has_analytic && profile.expected_value === nothing &&
                profile.appxsol_setup !== nothing && profile.test_dt === nothing
            throw(
                ArgumentError(
                    lazy"$(nameof(typeof(profile))) requires `test_dt` when `!has_analytic(prob.f)` and `appxsol_setup` is provided without `expected_value`."
                )
            )
        end
    end

    ctx = benchmark_context(prob, profile; env, static_prob = nothing)
    cat = catalog === nothing ? default_catalog(; env) : catalog
    is_diag_noise = _sde_is_diagonal(base_prob)
    noise_type = _resolve_sde_noise_type(prob, profile)

    candidates = AlgorithmSpec[]
    domain = SciMLBenchmarkTools._profile_domain(profile)
    raw = catalog_specs(cat; domain, coverage = profile.coverage, external = profile.external, internal_providers = (:ordinarydiffeq, :stochasticdiffeq), noise_type)
    append!(candidates, raw)
    if profile isa StiffSDE && profile.include_explicit
        seen_ids = Set(s.id for s in raw)
        for spec in catalog_specs(
                cat; domain = :nonstiff, coverage = profile.coverage,
                external = profile.external, internal_providers = (:ordinarydiffeq, :stochasticdiffeq), noise_type,
            )
            spec.id in seen_ids && continue
            push!(seen_ids, spec.id)
            push!(candidates, spec)
        end
    end

    exclude_set = Set{Symbol}(profile.exclude)
    exclude !== nothing && union!(exclude_set, exclude)

    abstols, reltols = _default_tolerances(profile)
    if profile.dts !== nothing && length(profile.dts) != length(abstols)
        throw(
            ArgumentError(
                lazy"dts length ($(length(profile.dts))) must match abstols length ($(length(abstols)))."
            )
        )
    end

    dispositions = CandidateDisposition[]
    skipped = CandidateDisposition[]
    lane_setups = Dict{Symbol, Any}[]
    lane_ids = Symbol[]

    for spec in candidates
        is_strat = :stratonovich in spec.tags
        if profile.interpretation === :stratonovich && !is_strat
            disp = CandidateDisposition(
                spec.id, spec.name, spec.provider, false,
                "interpretation :stratonovich skips non-Stratonovich specification",
            )
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        elseif profile.interpretation === :ito && is_strat
            disp = CandidateDisposition(
                spec.id, spec.name, spec.provider, false,
                "interpretation :ito skips Stratonovich specification",
            )
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        end

        if !is_diag_noise && :diagonal_only in spec.tags
            disp = CandidateDisposition(
                spec.id, spec.name, spec.provider, false,
                "algorithm requires diagonal noise layout",
            )
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        end

        is_fixed = :fixed_step in spec.tags
        if is_fixed && !profile.include_fixed_step
            disp = CandidateDisposition(
                spec.id, spec.name, spec.provider, false,
                "fixed-step solver disabled by include_fixed_step = false",
            )
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        end
        if is_fixed && profile.dts === nothing
            disp = CandidateDisposition(
                spec.id, spec.name, spec.provider, false,
                "fixed-step solver requires explicit dts in profile",
            )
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

        setup = _spec_to_setup(spec, ctx, env, profile)
        if is_fixed
            setup[:dts] = copy(profile.dts)
            setup[:adaptive] = false
        end
        push!(lane_setups, setup)
        push!(lane_ids, spec.id)
        push!(dispositions, CandidateDisposition(spec.id, spec.name, spec.provider, true, "included"))
    end

    all_extras = vcat(
        profile.extra_setups,
        extra_setups === nothing ? Dict{Symbol, Any}[] : [Dict{Symbol, Any}(s) for s in extra_setups],
    )
    for (idx, extra) in enumerate(all_extras)
        s = Dict{Symbol, Any}(extra)
        pop!(s, :lanes, nothing)
        sid = Symbol(get(s, :spec_id, Symbol("extra_", idx)))
        s[:spec_id] = sid
        push!(lane_setups, s)
        push!(lane_ids, sid)
        push!(dispositions, CandidateDisposition(sid, String(_setup_name(s)), :user, true, "explicit override setup"))
    end

    rng_kwargs = merge(
        rng === nothing ? (;) : (; rng),
        rng_func === nothing ? (;) : (; rng_func),
    )
    lanes = LaneSpec[]
    if !isempty(lane_setups)
        if profile.error_mode === :weak
            push!(
                lanes,
                LaneSpec(
                    :weak,
                    lane_setups,
                    lane_ids,
                    abstols,
                    reltols,
                    [:weak_final],
                    :weak_final,
                    merge(_sde_lane_solve_kwargs(profile; save_everystep = false), rng_kwargs),
                    reference,
                ),
            )
        else
            want_endpoint = :endpoint in profile.outputs || isempty(profile.outputs)
            want_l2 = :l2 in profile.outputs || :timeseries in profile.outputs
            if want_endpoint
                push!(
                    lanes,
                    LaneSpec(
                        :strong,
                        lane_setups,
                        lane_ids,
                        abstols,
                        reltols,
                        [:final],
                        :final,
                        merge(_sde_lane_solve_kwargs(profile; save_everystep = false), rng_kwargs),
                        reference,
                    ),
                )
            end
            if want_l2
                push!(
                    lanes,
                    LaneSpec(
                        :l2,
                        want_endpoint ? [copy(s) for s in lane_setups] : lane_setups,
                        want_endpoint ? copy(lane_ids) : lane_ids,
                        want_endpoint ? copy(abstols) : abstols,
                        want_endpoint ? copy(reltols) : reltols,
                        [:l2],
                        :l2,
                        merge(_sde_lane_solve_kwargs(profile; save_everystep = true), rng_kwargs),
                        reference,
                    ),
                )
            end
        end
    end

    plot_plan = _build_plot_plan(lanes; best_n, include_all, all_error_estimates, best_ranking)
    budget = (numruns = profile.numruns, maxiters = profile.maxiters, timeout = profile.timeout)
    extra_meta = _de_fingerprint_extra_meta(profile, false)
    fingerprint = _plan_fingerprint(String(problem_name), profile, ctx, lanes, budget; extra_meta = extra_meta)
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

function SciMLBenchmarkTools.benchmark_context(
        prob::Union{SciMLBase.AbstractDEProblem, SciMLBase.AbstractEnsembleProblem},
        profile::Union{NonstiffSDE, StiffSDE};
        kwargs...,
    )
    return _de_benchmark_context(prob, profile; kwargs...)
end
