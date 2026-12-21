const _VALID_SDE_NOISE_TYPES = (:diagonal, :additive, :commutative, :non_diagonal, :scalar)
const _VALID_SDE_ERROR_MODES = (:strong, :weak)
const _VALID_SDE_INTERPRETATIONS = (:ito, :stratonovich)

function _validate_sde_profile_args(
        coverage::Symbol,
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
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    (noise_type === :auto || noise_type in _VALID_SDE_NOISE_TYPES) || throw(
        ArgumentError("Unknown noise_type :$noise_type; expected :auto or one of $(_VALID_SDE_NOISE_TYPES)")
    )
    error_mode in _VALID_SDE_ERROR_MODES || throw(
        ArgumentError("Unknown error_mode :$error_mode; expected :strong or :weak")
    )
    interpretation in _VALID_SDE_INTERPRETATIONS || throw(
        ArgumentError("Unknown interpretation :$interpretation; expected :ito or :stratonovich")
    )
    parallel_type in (:none, :threads) || throw(
        ArgumentError("Unknown parallel_type :$parallel_type; expected :none or :threads")
    )
    numruns_error > 0 || throw(ArgumentError("numruns_error must be positive, got $numruns_error"))
    trajectories > 0 || throw(ArgumentError("trajectories must be positive, got $trajectories"))
    if test_dt !== nothing && !(test_dt > 0)
        throw(ArgumentError("test_dt must be positive, got $test_dt"))
    end
    if abstols !== nothing && reltols !== nothing && length(abstols) != length(reltols)
        throw(
            ArgumentError(
                "abstols length ($(length(abstols))) must match reltols length ($(length(reltols)))."
            )
        )
    end
    if dts !== nothing && abstols !== nothing && length(dts) != length(abstols)
        throw(
            ArgumentError(
                "dts length ($(length(dts))) must match abstols length ($(length(abstols)))."
            )
        )
    end
    if dts !== nothing && reltols !== nothing && length(dts) != length(reltols)
        throw(
            ArgumentError(
                "dts length ($(length(dts))) must match reltols length ($(length(reltols)))."
            )
        )
    end
    return nothing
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

When `noise_type = :auto` (default), problems with `noise_rate_prototype !== nothing`
resolve to `:non_diagonal` and all others resolve to `:diagonal`. Fixed-step solvers
(tagged `:fixed_step`) require explicit `dts` and are skipped when
`!include_fixed_step || dts === nothing`. For problems without an analytic solution,
either `appxsol_setup` or `expected_value` must be provided.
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
    dts_vec = dts === nothing ? nothing : Float64.(collect(dts))
    abstols_vec = abstols === nothing ? nothing : Float64.(collect(abstols))
    reltols_vec = reltols === nothing ? nothing : Float64.(collect(reltols))
    tdt = test_dt === nothing ? nothing : Float64(test_dt)
    _validate_sde_profile_args(
        coverage, noise_type, error_mode, interpretation, parallel_type,
        numruns_error, trajectories, tdt, abstols_vec, reltols_vec, dts_vec,
    )
    return NonstiffSDE(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        noise_type,
        error_mode,
        interpretation,
        include_fixed_step,
        dts_vec,
        tdt,
        appxsol_setup === nothing ? nothing : Dict{Symbol, Any}(Symbol(k) => v for (k, v) in pairs(appxsol_setup)),
        expected_value,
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

_profile_domain(profile::NonstiffSDE) = profile.error_mode === :weak ? :weak : :nonstiff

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
benchmarks. Set `include_explicit = true` to include non-stiff explicit SDE methods in the
comparison alongside implicit and stabilized SROCK solvers.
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
    dts_vec = dts === nothing ? nothing : Float64.(collect(dts))
    abstols_vec = abstols === nothing ? nothing : Float64.(collect(abstols))
    reltols_vec = reltols === nothing ? nothing : Float64.(collect(reltols))
    tdt = test_dt === nothing ? nothing : Float64(test_dt)
    _validate_sde_profile_args(
        coverage, noise_type, error_mode, interpretation, parallel_type,
        numruns_error, trajectories, tdt, abstols_vec, reltols_vec, dts_vec,
    )
    return StiffSDE(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        noise_type,
        error_mode,
        interpretation,
        include_fixed_step,
        include_explicit,
        dts_vec,
        tdt,
        appxsol_setup === nothing ? nothing : Dict{Symbol, Any}(Symbol(k) => v for (k, v) in pairs(appxsol_setup)),
        expected_value,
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

_profile_domain(::StiffSDE) = :stiff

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
                "abstols length ($(length(abstols))) must match reltols length ($(length(reltols)))."
            )
        )
    end
    return abstols, reltols
end

function _resolve_sde_noise_type(prob, profile::Union{NonstiffSDE, StiffSDE})
    profile.noise_type !== :auto && return profile.noise_type
    base_prob = prob isa AbstractEnsembleProblem ? prob.prob : prob
    if hasproperty(base_prob, :noise_rate_prototype) && base_prob.noise_rate_prototype !== nothing
        return :non_diagonal
    end
    return :diagonal
end

function _sde_lane_solve_kwargs(profile::Union{NonstiffSDE, StiffSDE})
    ks = Symbol[]
    vs = Any[]
    if profile.test_dt !== nothing
        push!(ks, :test_dt)
        push!(vs, profile.test_dt)
    end
    if profile.appxsol_setup !== nothing
        push!(ks, :appxsol_setup)
        push!(vs, deepcopy(profile.appxsol_setup))
    end
    if profile.expected_value !== nothing
        push!(ks, :expected_value)
        push!(vs, profile.expected_value)
    end
    push!(ks, :numruns_error)
    push!(vs, profile.numruns_error)
    push!(ks, :trajectories)
    push!(vs, profile.trajectories)
    push!(ks, :parallel_type)
    push!(vs, profile.parallel_type)
    return NamedTuple{Tuple(ks)}(Tuple(vs))
end

function benchmark_plan(prob, profile::Union{NonstiffSDE, StiffSDE}; kwargs...)
    throw(
        ArgumentError(
            "$(nameof(typeof(profile))) requires an `AbstractRODEProblem` (e.g. `SDEProblem`) or `AbstractEnsembleProblem`, got `$(typeof(prob))`."
        )
    )
end

function benchmark_plan(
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
    )
    static_prob !== nothing && throw(ArgumentError("`static_prob` is not supported for $(nameof(typeof(profile)))."))
    dae_prob !== nothing && throw(ArgumentError("`dae_prob` is only supported for the `DAE` benchmark profile."))
    base_prob = prob isa AbstractEnsembleProblem ? prob.prob : prob
    if prob isa AbstractEnsembleProblem
        base_prob isa AbstractRODEProblem || throw(
            ArgumentError(
                "$(nameof(typeof(profile))) requires an `EnsembleProblem` wrapping an `AbstractRODEProblem`, got `$(typeof(base_prob))`."
            )
        )
        profile.error_mode === :weak || throw(
            ArgumentError(
                "$(nameof(typeof(profile))) on an `AbstractEnsembleProblem` requires `error_mode = :weak`."
            )
        )
    end
    if !SciMLBase.has_analytic(base_prob.f) &&
            profile.appxsol_setup === nothing && profile.expected_value === nothing
        throw(
            ArgumentError(
                "$(nameof(typeof(profile))) requires `appxsol_setup` or `expected_value` when `!has_analytic(prob.f)`."
            )
        )
    end
    if prob isa AbstractRODEProblem && !SciMLBase.has_analytic(base_prob.f) &&
            profile.appxsol_setup !== nothing && profile.test_dt === nothing
        throw(
            ArgumentError(
                "$(nameof(typeof(profile))) requires `test_dt` when `!has_analytic(prob.f)` and `appxsol_setup` is provided."
            )
        )
    end

    ctx = benchmark_context(prob, profile; env, static_prob = nothing)
    cat = catalog === nothing ? default_catalog(; env) : catalog
    noise_type = _resolve_sde_noise_type(prob, profile)

    candidates = AlgorithmSpec[]
    domain = _profile_domain(profile)
    raw = catalog_specs(cat; domain, coverage = profile.coverage, external = profile.external, noise_type)
    append!(candidates, raw)
    if profile isa StiffSDE && profile.include_explicit
        seen_ids = Set(s.id for s in raw)
        for spec in catalog_specs(
                cat; domain = :nonstiff, coverage = profile.coverage,
                external = profile.external, noise_type,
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
                "dts length ($(length(profile.dts))) must match abstols length ($(length(abstols)))."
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

    lane_name = profile.error_mode === :weak ? :weak : :strong
    default_err = profile.error_mode === :weak ? :weak_final : :final
    lanes = LaneSpec[]
    if !isempty(lane_setups)
        push!(
            lanes,
            LaneSpec(
                lane_name,
                lane_setups,
                lane_ids,
                abstols,
                reltols,
                [default_err],
                default_err,
                _sde_lane_solve_kwargs(profile),
                reference,
            ),
        )
    end

    plot_plan = _build_plot_plan(lanes; best_n, include_all, all_error_estimates, best_ranking)
    budget = (numruns = profile.numruns, maxiters = profile.maxiters, timeout = profile.timeout)
    fingerprint = _plan_fingerprint(String(problem_name), profile, ctx, lanes, budget)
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
