"""
    DenseLinearSolve(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:factorize,), external = :available,
        include_iterative = false, include_cache_reuse = false,
        include_gpu = false, include_distributed = false,
        spd = nothing, rectangular = nothing,
        abstols = nothing, reltols = nothing,
        numruns = 20, maxiters = 1000, timeout = nothing,
        reference_ids = (:default_linear_solver, :lu, :qr),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for dense `SciMLBase.LinearProblem` benchmarks.

Discovers solvers registered via `SciMLBase.LinearAlgSpec` (such as those provided by
`LinearSolve.jl`) with `dense = true`. By default only CPU direct solvers are enabled;
set `include_iterative = true` to include Krylov/iterative solvers, `include_cache_reuse = true`
to add a `:resolve` lane measuring warm `init`/`solve!` cache reuse on a mutated RHS,
`include_gpu = true` to include GPU-offload solvers, and `include_distributed = true` to
include MPI/distributed solvers.

`spd` and `rectangular` are auto-detected from `prob.A` when left as `nothing`.
"""
struct DenseLinearSolve <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_iterative::Bool
    include_cache_reuse::Bool
    include_gpu::Bool
    include_distributed::Bool
    spd::Union{Nothing, Bool}
    rectangular::Union{Nothing, Bool}
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function DenseLinearSolve(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:factorize,),
        external::Symbol = :available,
        include_iterative::Bool = false,
        include_cache_reuse::Bool = false,
        include_gpu::Bool = false,
        include_distributed::Bool = false,
        spd::Union{Nothing, Bool} = nothing,
        rectangular::Union{Nothing, Bool} = nothing,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 1000,
        timeout = nothing,
        reference_ids = (:default_linear_solver, :lu, :qr),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    return DenseLinearSolve(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        include_iterative,
        include_cache_reuse,
        include_gpu,
        include_distributed,
        spd,
        rectangular,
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

"""
    SparseLinearSolve(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:factorize,), external = :available,
        include_iterative = false, include_cache_reuse = false,
        include_gpu = false, include_distributed = false,
        spd = nothing, rectangular = nothing,
        abstols = nothing, reltols = nothing,
        numruns = 20, maxiters = 1000, timeout = nothing,
        reference_ids = (:default_linear_solver, :umfpack, :klu),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for sparse `SciMLBase.LinearProblem` benchmarks.

Discovers solvers registered via `SciMLBase.LinearAlgSpec` (such as those provided by
`LinearSolve.jl`) with `sparse = true`. By default only CPU direct sparse solvers are
enabled; set `include_iterative = true` to include Krylov/iterative solvers,
`include_cache_reuse = true` to add a `:resolve` lane measuring warm `init`/`solve!` cache
reuse on a mutated RHS, `include_gpu = true` to include GPU-offload solvers, and
`include_distributed = true` to include MPI/distributed solvers.

`spd` and `rectangular` are auto-detected from `prob.A` when left as `nothing`.
"""
struct SparseLinearSolve <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_iterative::Bool
    include_cache_reuse::Bool
    include_gpu::Bool
    include_distributed::Bool
    spd::Union{Nothing, Bool}
    rectangular::Union{Nothing, Bool}
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function SparseLinearSolve(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:factorize,),
        external::Symbol = :available,
        include_iterative::Bool = false,
        include_cache_reuse::Bool = false,
        include_gpu::Bool = false,
        include_distributed::Bool = false,
        spd::Union{Nothing, Bool} = nothing,
        rectangular::Union{Nothing, Bool} = nothing,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 1000,
        timeout = nothing,
        reference_ids = (:default_linear_solver, :umfpack, :klu),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    return SparseLinearSolve(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        include_iterative,
        include_cache_reuse,
        include_gpu,
        include_distributed,
        spd,
        rectangular,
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

const _LinearBenchmarkProfile = Union{DenseLinearSolve, SparseLinearSolve}

_profile_domain(::_LinearBenchmarkProfile) = :linear

function _default_tolerances(profile::_LinearBenchmarkProfile)
    default_tols = if :high in profile.accuracies
        1.0 ./ 10.0 .^ (8:2:12)
    elseif :low in profile.accuracies
        1.0 ./ 10.0 .^ (3:5)
    else
        1.0 ./ 10.0 .^ (4:2:10)
    end
    abstols = profile.abstols !== nothing ? copy(profile.abstols) : copy(default_tols)
    reltols = profile.reltols !== nothing ? copy(profile.reltols) : copy(default_tols)
    return abstols, reltols
end

function _is_sparse_matrix(A)
    tname = nameof(typeof(A))
    return tname === :SparseMatrixCSC || tname === :SparseMatrixCSR ||
        (hasproperty(A, :nzval) && hasproperty(A, :rowval) && hasproperty(A, :colptr))
end

function _is_rectangular_matrix(A)
    A isa AbstractMatrix || return false
    return size(A, 1) != size(A, 2)
end

function _is_spd_matrix(A; max_check_dim::Int = 256)
    A isa AbstractMatrix || return false
    size(A, 1) == size(A, 2) || return false
    size(A, 1) <= max_check_dim || return false
    return try
        LinearAlgebra.isposdef(A)
    catch
        false
    end
end

function _linear_relres(A, u, b)
    u === nothing && return NaN
    b === nothing && return NaN
    try
        r = A * u - b
        all(isfinite, r) || return NaN
        T = real(float(eltype(b)))
        denom = max(Float64(norm(b)), Float64(eps(T)))
        return Float64(norm(r) / denom)
    catch
        return NaN
    end
end

function _linear_errors(A, u, b, requested_errors; appxsol = nothing)
    out = Dict{Symbol, Float64}()
    resid = try
        u === nothing ? nothing : (A * u - b)
    catch
        nothing
    end
    relres_val = if resid !== nothing && all(isfinite, resid)
        T = real(float(eltype(b)))
        denom = max(Float64(norm(b)), Float64(eps(T)))
        Float64(norm(resid) / denom)
    else
        NaN
    end
    for err in requested_errors
        if err === :relres
            out[err] = relres_val
        elseif err === :l2
            if appxsol !== nothing && u !== nothing
                out[err] = try
                    v = Float64(norm(u .- appxsol, 2))
                    isfinite(v) ? v : NaN
                catch
                    NaN
                end
            else
                out[err] = (resid !== nothing && all(isfinite, resid)) ? Float64(norm(resid, 2)) : NaN
            end
        elseif err === :linf || err === :l∞
            if appxsol !== nothing && u !== nothing
                out[err] = try
                    v = Float64(norm(u .- appxsol, Inf))
                    isfinite(v) ? v : NaN
                catch
                    NaN
                end
            else
                out[err] = (resid !== nothing && all(isfinite, resid)) ? Float64(norm(resid, Inf)) : NaN
            end
        else
            throw(ArgumentError("Unsupported linear error estimate :$err; expected :relres, :l2, :l∞, or :linf."))
        end
    end
    return out
end

function _copy_linear_problem(prob::SciMLBase.LinearProblem; b = nothing)
    A_copy = prob.A isa AbstractArray ? copy(prob.A) : prob.A
    b_src = b === nothing ? prob.b : b
    b_copy = b_src isa AbstractArray ? copy(b_src) : b_src
    u0_copy = prob.u0 isa AbstractArray ? copy(prob.u0) : prob.u0
    return SciMLBase.LinearProblem(A_copy, b_copy, prob.p; u0 = u0_copy, prob.kwargs...)
end

function _derive_resolve_rhs(b)
    b_out = copy(b)
    n = length(b_out)
    T = real(float(eltype(b_out)))
    for i in eachindex(b_out)
        src = b[end - (i - firstindex(b))]
        shift = (isodd(i) ? one(T) : -one(T)) * T(0.5) * max(abs(src), one(T))
        b_out[i] = src + shift
    end
    if n > 0 && norm(b_out) == 0
        b_out[firstindex(b_out)] = one(eltype(b_out))
    end
    return b_out
end

function _is_direct_linear_alg(alg)
    alg === nothing && return true
    (isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :LinearAlgSpec)) || return false
    raw = try
        SciMLBase.alg_spec(alg)
    catch
        return false
    end
    raw === nothing && return false
    if raw isa SciMLBase.LinearAlgSpec
        return !raw.iterative
    elseif raw isa Tuple
        return !isempty(raw) && all(e -> e isa SciMLBase.LinearAlgSpec && !e.iterative, raw)
    end
    return false
end

function _nan_linear_errors(requested_errors)
    return Dict{Symbol, Float64}(err => NaN for err in requested_errors)
end

function _write_profile_fingerprint_extra(io::IO, profile::_LinearBenchmarkProfile)
    return println(
        io,
        "linear=iter=", profile.include_iterative,
        "|cache_reuse=", profile.include_cache_reuse,
        "|gpu=", profile.include_gpu,
        "|dist=", profile.include_distributed,
        "|spd=", profile.spd,
        "|rect=", profile.rectangular,
    )
end

function benchmark_context(
        prob::SciMLBase.LinearProblem,
        profile::AbstractBenchmarkProfile;
        env::Module = Main,
        static_prob = nothing,
        dense_output::Bool = false,
        accuracy_regime::Symbol = isempty(profile.accuracies) ? :standard : first(profile.accuracies),
    )
    state_dim = prob.A isa AbstractMatrix ? size(prob.A, 1) : length(prob.b)
    iip = SciMLBase.isinplace(prob)
    mat_struct = _is_sparse_matrix(prob.A) ? :sparse : :dense
    return BenchmarkContext(
        _profile_domain(profile),
        state_dim,
        iip,
        static_prob !== nothing,
        false,
        false,
        false,
        :none,
        :uniform_scaling,
        false,
        mat_struct,
        :cpu,
        dense_output,
        accuracy_regime,
        _detect_providers(env),
    )
end

function WorkPrecision(
        prob::SciMLBase.LinearProblem, alg, abstols, reltols, dts = nothing;
        name = nothing, appxsol = nothing, error_estimate = :relres,
        error_estimates = nothing,
        numruns = 20, seconds = 2, timeout = nothing,
        timeseries_errors = nothing, dense_errors = nothing,
        cache_reuse::Bool = false, resolve_b = nothing,
        tags::Vector{Symbol} = Symbol[], auto_tags::Bool = true, kwargs...
    )
    N = length(abstols)
    errors = Vector{Dict{Symbol, Float64}}(undef, N)
    times = Vector{Float64}(undef, N)
    stats = Vector{Any}(undef, N)
    if name === nothing
        name = alg === nothing ? "Default" : "WP-LinearAlg"
    end

    _prob = if haskey(kwargs, :prob_choice)
        prob[kwargs[:prob_choice]]
    elseif prob isa AbstractArray
        prob[1]
    else
        prob
    end
    solve_kwargs = NamedTuple(p for p in pairs(kwargs) if p.first !== :prob_choice)

    requested_errors = error_estimates === nothing ? Symbol[error_estimate] : Symbol.(collect(error_estimates))
    is_direct = _is_direct_linear_alg(alg)
    A_ref = _prob.A
    b_target = cache_reuse ? (resolve_b === nothing ? _derive_resolve_rhs(_prob.b) : resolve_b) : _prob.b
    b_ref = b_target isa AbstractArray ? copy(b_target) : b_target
    run_count = is_direct ? min(1, N) : N

    for i in 1:run_count
        t_start = time()
        sol = nothing
        cur_stats = nothing
        elapsed = NaN
        err_dict = _nan_linear_errors(requested_errors)
        failed = false

        if cache_reuse
            cache = try
                c = init(
                    _copy_linear_problem(_prob), alg;
                    solve_kwargs..., abstol = abstols[i], reltol = reltols[i],
                )
                solve!(c)
                c
            catch
                failed = true
                nothing
            end
            if !failed && cache !== nothing && !_timed_out(timeout, time() - t_start, name, abstols[i])
                try
                    b_buf = b_ref isa AbstractArray ? copy(b_ref) : b_ref
                    cache.b = b_buf
                    sol = solve!(cache)
                    cur_stats = hasproperty(sol, :stats) ? sol.stats : nothing
                catch
                    failed = true
                end
                if !failed && sol !== nothing && !_timed_out(timeout, time() - t_start, name, abstols[i]) &&
                        SciMLBase.successful_retcode(sol)
                    err_dict = _linear_errors(A_ref, sol.u, b_ref, requested_errors; appxsol)
                    b_buf = b_ref isa AbstractArray ? similar(b_ref) : b_ref
                    benchmark_f = () -> begin
                        if b_ref isa AbstractArray
                            copyto!(b_buf, b_ref)
                            cache.b = b_buf
                        else
                            cache.b = b_ref
                        end
                        return @elapsed solve!(cache)
                    end
                    try
                        benchmark_f() # pre-compile / warm
                        b_t = benchmark_f()
                        if b_t > seconds || numruns <= 1
                            elapsed = b_t
                        else
                            elapsed = mapreduce(_ -> benchmark_f(), min, 2:numruns; init = b_t)
                        end
                    catch
                        elapsed = NaN
                        err_dict = _nan_linear_errors(requested_errors)
                    end
                end
            end
        else
            try
                sol = solve(
                    _copy_linear_problem(_prob), alg;
                    solve_kwargs..., abstol = abstols[i], reltol = reltols[i],
                )
                cur_stats = hasproperty(sol, :stats) ? sol.stats : nothing
            catch
                failed = true
            end
            if !failed && sol !== nothing && !_timed_out(timeout, time() - t_start, name, abstols[i]) &&
                    SciMLBase.successful_retcode(sol)
                err_dict = _linear_errors(A_ref, sol.u, b_ref, requested_errors; appxsol)
                benchmark_f = () -> begin
                    p = _copy_linear_problem(_prob)
                    return @elapsed solve(
                        p, alg;
                        solve_kwargs..., abstol = abstols[i], reltol = reltols[i],
                    )
                end
                try
                    benchmark_f() # pre-compile
                    b_t = benchmark_f()
                    if b_t > seconds || numruns <= 1
                        elapsed = b_t
                    else
                        elapsed = mapreduce(_ -> benchmark_f(), min, 2:numruns; init = b_t)
                    end
                catch
                    elapsed = NaN
                    err_dict = _nan_linear_errors(requested_errors)
                end
            end
        end

        stats[i] = cur_stats
        errors[i] = err_dict
        times[i] = elapsed
    end

    if is_direct && run_count == 1 && N > 1
        for i in 2:N
            stats[i] = stats[1]
            errors[i] = copy(errors[1])
            times[i] = times[1]
        end
    end

    return WorkPrecision(
        prob, abstols, reltols, _dicts_to_structarray(errors),
        times, dts, stats, name, error_estimate, N,
        _combined_tags(alg, tags, auto_tags),
    )
end

function benchmark_plan(
        prob::SciMLBase.LinearProblem,
        profile::_LinearBenchmarkProfile;
        reference = nothing,
        dense_reference = nothing,
        catalog::Union{Nothing, AlgorithmCatalog} = nothing,
        env::Module = Main,
        problem_name::AbstractString = (profile isa SparseLinearSolve ? "SparseLinear" : "DenseLinear"),
        static_prob = nothing,
        dae_prob = nothing,
        extra_setups = nothing,
        exclude = nothing,
        best_n::Int = 1,
        include_all::Bool = false,
        all_error_estimates::Bool = false,
        best_ranking::Symbol = :time,
    )
    static_prob !== nothing && throw(ArgumentError("`static_prob` is not supported for linear solver profiles."))
    dae_prob !== nothing && throw(ArgumentError("`dae_prob` is not supported for linear solver profiles."))

    ctx = benchmark_context(prob, profile; env)
    cat = catalog === nothing ? default_catalog(; env) : catalog
    candidates = catalog_specs(cat; domain = :linear, coverage = profile.coverage, external = profile.external)

    is_sparse_profile = profile isa SparseLinearSolve
    is_spd = profile.spd === nothing ? _is_spd_matrix(prob.A) : profile.spd
    is_rect = profile.rectangular === nothing ? _is_rectangular_matrix(prob.A) : profile.rectangular

    exclude_set = Set{Symbol}(profile.exclude)
    exclude !== nothing && union!(exclude_set, exclude)

    abstols, reltols = _default_tolerances(profile)
    dispositions = CandidateDisposition[]
    skipped = CandidateDisposition[]

    want_factorize = :factorize in profile.outputs || :endpoint in profile.outputs || isempty(profile.outputs)
    want_resolve = profile.include_cache_reuse || :resolve in profile.outputs || :cache_reuse in profile.outputs

    factorize_setups = Dict{Symbol, Any}[]
    factorize_ids = Symbol[]
    resolve_setups = Dict{Symbol, Any}[]
    resolve_ids = Symbol[]

    for spec in candidates
        supports_dense = get(spec.extra, :dense, spec.supports_dense)
        supports_sparse = get(spec.extra, :sparse, :sparse in spec.tags)
        is_iterative = get(spec.extra, :iterative, :iterative in spec.tags)
        is_polyalgorithm = :polyalgorithm in spec.families
        spd_only = get(spec.extra, :spd_only, :spd in spec.tags)
        supports_rect = get(spec.extra, :rectangular, :rectangular in spec.tags)
        is_gpu_offload = :gpu_offload in spec.families || :gpu in spec.tags
        is_distributed = get(spec.extra, :distributed, :distributed in spec.families || :mpi in spec.tags)

        skip_reason = if is_sparse_profile && !supports_sparse
            "dense-only solver skipped on SparseLinearSolve profile"
        elseif !is_sparse_profile && !supports_dense
            "sparse-only solver skipped on DenseLinearSolve profile"
        elseif is_iterative && !is_polyalgorithm && !profile.include_iterative
            "iterative solver disabled (set include_iterative = true)"
        elseif spd_only && !is_spd
            "SPD-only solver skipped for non-SPD matrix"
        elseif is_rect && !supports_rect
            "solver does not support rectangular systems"
        elseif is_gpu_offload && !profile.include_gpu
            "GPU offload solver disabled (set include_gpu = true)"
        elseif is_distributed && !profile.include_distributed
            "distributed solver disabled (set include_distributed = true)"
        else
            nothing
        end

        if skip_reason !== nothing
            disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, skip_reason)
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

        extra_tags = Symbol[(is_iterative && !is_polyalgorithm) ? :iterative : :direct]
        is_sparse_profile ? push!(extra_tags, :sparse) : push!(extra_tags, :dense)
        spd_only && push!(extra_tags, :spd)
        supports_rect && is_rect && push!(extra_tags, :rectangular)

        disp = CandidateDisposition(spec.id, spec.name, spec.provider, true, reason)
        push!(dispositions, disp)

        if want_factorize
            s = _spec_to_setup(spec, ctx, env, profile; extra_tags = vcat(extra_tags, [:factorize]))
            push!(factorize_setups, s)
            push!(factorize_ids, spec.id)
        end
        if want_resolve
            s = _spec_to_setup(spec, ctx, env, profile; extra_tags = vcat(extra_tags, [:resolve, :cache_reuse]))
            push!(resolve_setups, s)
            push!(resolve_ids, spec.id)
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
        in_fac = target_lanes === nothing || :factorize in target_lanes || :endpoint in target_lanes
        in_res = target_lanes === nothing || :resolve in target_lanes || :cache_reuse in target_lanes
        emitted = false
        if want_factorize && in_fac
            push!(factorize_setups, s)
            push!(factorize_ids, sid)
            emitted = true
        end
        if want_resolve && in_res
            push!(resolve_setups, deepcopy(s))
            push!(resolve_ids, sid)
            emitted = true
        end
        if emitted
            push!(dispositions, CandidateDisposition(sid, String(_setup_name(s)), :user, true, "explicit override setup"))
        else
            edisp = CandidateDisposition(sid, String(_setup_name(s)), :user, false, "explicit override setup targets no requested lane")
            push!(dispositions, edisp)
            push!(skipped, edisp)
        end
    end

    lanes = LaneSpec[]
    if want_factorize && !isempty(factorize_setups)
        push!(
            lanes,
            LaneSpec(
                :factorize,
                factorize_setups,
                factorize_ids,
                abstols,
                reltols,
                [:relres, :l2],
                :relres,
                (cache_reuse = false,),
                reference,
            ),
        )
    end
    if want_resolve && !isempty(resolve_setups)
        push!(
            lanes,
            LaneSpec(
                :resolve,
                resolve_setups,
                resolve_ids,
                abstols,
                reltols,
                [:relres, :l2],
                :relres,
                (cache_reuse = true,),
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
