const _LINEAR_VALID_OUTPUTS = (:factorize, :endpoint, :resolve, :cache_reuse)
const _LINEAR_VALID_ERRORS = (:relres, :l2, :linf, :l∞)
const _LINEAR_SPD_MAX_CHECK_DIM = 256

function _normalize_linear_profile_kwargs(;
        coverage::Symbol,
        accuracies,
        outputs,
        external::Symbol,
        include_iterative::Bool,
        include_cache_reuse::Bool,
        include_gpu::Bool,
        include_distributed::Bool,
        spd::Union{Nothing, Bool},
        rectangular::Union{Nothing, Bool},
        abstols,
        reltols,
        numruns::Int,
        maxiters::Int,
        timeout,
        reference_ids,
        exclude,
        extra_setups,
    )
    haskey(_COVERAGE_ORDER, coverage) ||
        throw(ArgumentError("Unknown coverage :$coverage"))
    external in (:available, :only, :none) ||
        throw(ArgumentError("Unknown external policy :$external"))
    out_tuple = Tuple{Vararg{Symbol}}(outputs)
    for out in out_tuple
        out in _LINEAR_VALID_OUTPUTS || throw(
            ArgumentError(
                "Unknown linear output :$out; expected one of $_LINEAR_VALID_OUTPUTS."
            )
        )
    end
    abs_vec = abstols === nothing ? nothing : Float64.(collect(abstols))
    rel_vec = reltols === nothing ? nothing : Float64.(collect(reltols))
    if abs_vec !== nothing && rel_vec !== nothing && length(abs_vec) != length(rel_vec)
        throw(
            ArgumentError(
                "Expected `abstols` (length $(length(abs_vec))) and `reltols` (length $(length(rel_vec))) to have equal length."
            )
        )
    end
    numruns >= 1 || throw(ArgumentError("`numruns` must be at least 1, got $numruns."))
    return (
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        out_tuple,
        external,
        include_iterative,
        include_cache_reuse,
        include_gpu,
        include_distributed,
        spd,
        rectangular,
        abs_vec,
        rel_vec,
        numruns,
        maxiters,
        timeout === nothing ? nothing : Float64(timeout),
        Tuple{Vararg{Symbol}}(reference_ids),
        Symbol.(collect(exclude)),
        [Dict{Symbol, Any}(s) for s in extra_setups],
    )
end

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
`LinearSolve.jl`) with `dense = true`. By default only CPU direct solvers and
`:polyalgorithm` defaults are enabled; set `include_iterative = true` to include
Krylov/iterative solvers, `include_cache_reuse = true` to add a `:resolve` lane measuring
warm `init`/`solve!` cache reuse on a mutated RHS, `include_gpu = true` to include
GPU-offload solvers, and `include_distributed = true` to include MPI/distributed solvers.

Accepted `outputs` entries are `:factorize` (alias `:endpoint`) and `:resolve` (alias
`:cache_reuse`). Accepted error estimates are `:relres`, `:l2`, `:linf`, and `:l∞`.
For `:relres`, nonzero right-hand sides report `norm(A * u - b) / norm(b)` computed in
the working precision; an exact zero right-hand side reports the absolute residual
`norm(A * u)`. Any `reference` passed to [`benchmark_plan`](@ref) is attached to the
`:factorize` lane only; the `:resolve` lane solves a derived RHS and reports residual
norms unless a caller invokes [`WorkPrecision`](@ref) directly with matching `resolve_b`
and `appxsol`.

`rectangular` is auto-detected from `prob.A` when left as `nothing`. `spd` is
auto-detected via `LinearAlgebra.isposdef` for square matrices up to `256 × 256`;
larger matrices are left unchecked (skipping `spd_only` solvers) unless `spd = true`
is passed explicitly.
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
    fields = _normalize_linear_profile_kwargs(;
        coverage, accuracies, outputs, external,
        include_iterative, include_cache_reuse, include_gpu, include_distributed,
        spd, rectangular, abstols, reltols, numruns, maxiters, timeout,
        reference_ids, exclude, extra_setups,
    )
    return DenseLinearSolve(fields...)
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
`LinearSolve.jl`) with `sparse = true`. By default only CPU direct sparse solvers and
`:polyalgorithm` defaults are enabled; set `include_iterative = true` to include
Krylov/iterative solvers, `include_cache_reuse = true` to add a `:resolve` lane measuring
warm `init`/`solve!` cache reuse on a mutated RHS, `include_gpu = true` to include
GPU-offload solvers, and `include_distributed = true` to include MPI/distributed solvers.

Accepted `outputs` entries are `:factorize` (alias `:endpoint`) and `:resolve` (alias
`:cache_reuse`). Accepted error estimates are `:relres`, `:l2`, `:linf`, and `:l∞`.
For `:relres`, nonzero right-hand sides report `norm(A * u - b) / norm(b)` computed in
the working precision; an exact zero right-hand side reports the absolute residual
`norm(A * u)`. Any `reference` passed to [`benchmark_plan`](@ref) is attached to the
`:factorize` lane only; the `:resolve` lane solves a derived RHS and reports residual
norms unless a caller invokes [`WorkPrecision`](@ref) directly with matching `resolve_b`
and `appxsol`.

`rectangular` is auto-detected from `prob.A` when left as `nothing`. `spd` is
auto-detected via `LinearAlgebra.isposdef` for square matrices up to `256 × 256`;
larger matrices are left unchecked (skipping `spd_only` solvers) unless `spd = true`
is passed explicitly.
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
    fields = _normalize_linear_profile_kwargs(;
        coverage, accuracies, outputs, external,
        include_iterative, include_cache_reuse, include_gpu, include_distributed,
        spd, rectangular, abstols, reltols, numruns, maxiters, timeout,
        reference_ids, exclude, extra_setups,
    )
    return SparseLinearSolve(fields...)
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
    if profile.abstols !== nothing && profile.reltols !== nothing
        abstols = copy(profile.abstols)
        reltols = copy(profile.reltols)
    elseif profile.abstols !== nothing
        abstols = copy(profile.abstols)
        reltols = copy(profile.abstols)
    elseif profile.reltols !== nothing
        abstols = copy(profile.reltols)
        reltols = copy(profile.reltols)
    else
        abstols = copy(default_tols)
        reltols = copy(default_tols)
    end
    length(abstols) == length(reltols) || throw(
        ArgumentError(
            "Expected `abstols` (length $(length(abstols))) and `reltols` (length $(length(reltols))) to have equal length."
        )
    )
    return abstols, reltols
end

function _is_sparse_matrix(A)
    cur = A
    seen = 0
    while seen < 8
        tname = nameof(typeof(cur))
        if tname === :SparseMatrixCSC || tname === :SparseMatrixCSR ||
                (hasproperty(cur, :nzval) && hasproperty(cur, :rowval) && hasproperty(cur, :colptr))
            return true
        end
        cur isa AbstractMatrix || return false
        p = try
            parent(cur)
        catch
            return false
        end
        p === cur && return false
        cur = p
        seen += 1
    end
    return false
end

function _is_rectangular_matrix(A)
    A isa AbstractMatrix || return false
    return size(A, 1) != size(A, 2)
end

function _spd_status(A; max_check_dim::Int = _LINEAR_SPD_MAX_CHECK_DIM)
    A isa AbstractMatrix || return :false
    size(A, 1) == size(A, 2) || return :false
    size(A, 1) <= max_check_dim || return :unknown
    return try
        LinearAlgebra.isposdef(A) ? :true : :false
    catch
        :false
    end
end

function _validate_linear_errors(requested_errors)
    for err in requested_errors
        err in _LINEAR_VALID_ERRORS || throw(
            ArgumentError(
                "Unsupported linear error estimate :$err; expected :relres, :l2, :l∞, or :linf."
            )
        )
    end
    return nothing
end

function _linear_errors(A, u, b, requested_errors; appxsol = nothing)
    _validate_linear_errors(requested_errors)
    out = Dict{Symbol, Float64}()
    resid = try
        u === nothing ? nothing : (A * u - b)
    catch
        nothing
    end
    relres_val = if resid !== nothing && all(isfinite, resid)
        bnorm = norm(b)
        rnorm = norm(resid)
        Float64(iszero(bnorm) ? rnorm : rnorm / bnorm)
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
        end
    end
    return out
end

function _copy_linear_problem(prob::SciMLBase.LinearProblem; b = nothing)
    iip = SciMLBase.isinplace(prob)
    A_copy = prob.A isa AbstractArray ? deepcopy(prob.A) : prob.A
    b_src = b === nothing ? prob.b : b
    b_copy = b_src isa AbstractArray ? deepcopy(b_src) : b_src
    u0_copy = prob.u0 isa AbstractArray ? deepcopy(prob.u0) : prob.u0
    p_copy = prob.p isa AbstractArray ? deepcopy(prob.p) : prob.p
    return SciMLBase.LinearProblem{iip}(
        A_copy, b_copy, p_copy; u0 = u0_copy, f = prob.f, prob.kwargs...
    )
end

function _derive_resolve_rhs(b)
    b_out = deepcopy(b)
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
    alg === nothing && return false
    (isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :LinearAlgSpec)) || return false
    raw = try
        SciMLBase.alg_spec(alg)
    catch
        return false
    end
    raw === nothing && return false
    if raw isa SciMLBase.LinearAlgSpec
        return !raw.iterative && :polyalgorithm ∉ raw.families
    elseif raw isa Tuple
        return !isempty(raw) && all(
            e -> e isa SciMLBase.LinearAlgSpec && !e.iterative && :polyalgorithm ∉ e.families,
            raw,
        )
    end
    return false
end

function _nan_linear_errors(requested_errors)
    return Dict{Symbol, Float64}(err => NaN for err in requested_errors)
end

function _snapshot_linear_stats(s)
    s === nothing && return nothing
    isbitstype(typeof(s)) && return s
    return try
        deepcopy(s)
    catch
        s
    end
end

function _measure_min_time(f::F, numruns::Int, seconds::Real)::Float64 where {F}
    f() # warm-up / compile
    b_t = Float64(f())
    if b_t > seconds || numruns <= 1
        return b_t
    end
    for _ in 2:numruns
        t = Float64(f())
        t < b_t && (b_t = t)
    end
    return b_t
end

function _time_factorize_point(
        prob::SciMLBase.LinearProblem,
        alg,
        A_ref,
        b_ref,
        abstol::Float64,
        reltol::Float64,
        requested_errors::Vector{Symbol},
        appxsol,
        numruns::Int,
        seconds::Real,
        timeout,
        name,
        solve_kwargs::NamedTuple,
    )
    t_start = time()
    sol = try
        solve(
            _copy_linear_problem(prob), alg;
            solve_kwargs..., abstol = abstol, reltol = reltol,
        )
    catch
        return (NaN, _nan_linear_errors(requested_errors), nothing)
    end
    cur_stats = _snapshot_linear_stats(hasproperty(sol, :stats) ? sol.stats : nothing)
    if _timed_out(timeout, time() - t_start, name, abstol) ||
            !SciMLBase.successful_retcode(sol)
        return (NaN, _nan_linear_errors(requested_errors), cur_stats)
    end
    err_dict = _linear_errors(A_ref, sol.u, b_ref, requested_errors; appxsol)
    ok_flag = Ref(true)
    elapsed = try
        _measure_min_time(numruns, seconds) do
            p = _copy_linear_problem(prob)
            t = @elapsed s_trial = solve(
                p, alg;
                solve_kwargs..., abstol = abstol, reltol = reltol,
            )
            SciMLBase.successful_retcode(s_trial) || (ok_flag[] = false)
            return t
        end
    catch
        ok_flag[] = false
        NaN
    end
    if !ok_flag[] || !isfinite(elapsed)
        return (NaN, _nan_linear_errors(requested_errors), cur_stats)
    end
    return (elapsed, err_dict, cur_stats)
end

function _prepare_warm_cache(
        prob::SciMLBase.LinearProblem,
        alg,
        abstol::Float64,
        reltol::Float64,
        solve_kwargs::NamedTuple,
    )
    cache = init(
        _copy_linear_problem(prob), alg;
        solve_kwargs..., abstol = abstol, reltol = reltol,
    )
    solve!(cache)
    return cache
end

function _time_cache_reuse_point(
        prob::SciMLBase.LinearProblem,
        alg,
        A_ref,
        b_ref,
        abstol::Float64,
        reltol::Float64,
        requested_errors::Vector{Symbol},
        appxsol,
        numruns::Int,
        seconds::Real,
        timeout,
        name,
        solve_kwargs::NamedTuple,
    )
    t_start = time()
    sol = nothing
    cur_stats = nothing
    try
        c0 = _prepare_warm_cache(prob, alg, abstol, reltol, solve_kwargs)
        _timed_out(timeout, time() - t_start, name, abstol) &&
            return (NaN, _nan_linear_errors(requested_errors), nothing)
        c0.b = b_ref isa AbstractArray ? deepcopy(b_ref) : b_ref
        sol = solve!(c0)
        cur_stats = _snapshot_linear_stats(hasproperty(sol, :stats) ? sol.stats : nothing)
    catch
        return (NaN, _nan_linear_errors(requested_errors), cur_stats)
    end
    if sol === nothing || _timed_out(timeout, time() - t_start, name, abstol) ||
            !SciMLBase.successful_retcode(sol)
        return (NaN, _nan_linear_errors(requested_errors), cur_stats)
    end
    err_dict = _linear_errors(A_ref, sol.u, b_ref, requested_errors; appxsol)
    ok_flag = Ref(true)
    elapsed = try
        _measure_min_time(numruns, seconds) do
            cache = _prepare_warm_cache(prob, alg, abstol, reltol, solve_kwargs)
            cache.b = b_ref isa AbstractArray ? deepcopy(b_ref) : b_ref
            t = @elapsed s_trial = solve!(cache)
            SciMLBase.successful_retcode(s_trial) || (ok_flag[] = false)
            return t
        end
    catch
        ok_flag[] = false
        NaN
    end
    if !ok_flag[] || !isfinite(elapsed)
        return (NaN, _nan_linear_errors(requested_errors), cur_stats)
    end
    return (elapsed, err_dict, cur_stats)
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
    length(abstols) == length(reltols) || throw(
        ArgumentError(
            "Expected `abstols` (length $(length(abstols))) and `reltols` (length $(length(reltols))) to have equal length."
        )
    )
    requested_errors = error_estimates === nothing ? Symbol[error_estimate] : Symbol.(collect(error_estimates))
    _validate_linear_errors(requested_errors)
    error_estimate in requested_errors || throw(
        ArgumentError(
            "Primary `error_estimate = :$error_estimate` must be included in `error_estimates = $requested_errors`."
        )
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

    is_direct = _is_direct_linear_alg(alg)
    A_ref = _prob.A
    b_target = cache_reuse ? (resolve_b === nothing ? _derive_resolve_rhs(_prob.b) : resolve_b) : _prob.b
    b_ref = b_target isa AbstractArray ? deepcopy(b_target) : b_target
    run_count = is_direct ? min(1, N) : N

    for i in 1:run_count
        abstol_i = Float64(abstols[i])
        reltol_i = Float64(reltols[i])
        elapsed, err_dict, cur_stats = if cache_reuse
            _time_cache_reuse_point(
                _prob, alg, A_ref, b_ref, abstol_i, reltol_i, requested_errors,
                appxsol, numruns, seconds, timeout, name, solve_kwargs,
            )
        else
            _time_factorize_point(
                _prob, alg, A_ref, b_ref, abstol_i, reltol_i, requested_errors,
                appxsol, numruns, seconds, timeout, name, solve_kwargs,
            )
        end
        times[i] = elapsed
        errors[i] = err_dict
        stats[i] = cur_stats
    end

    if is_direct && run_count == 1 && N > 1
        for i in 2:N
            stats[i] = _snapshot_linear_stats(stats[1])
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

function _linear_spec_to_setup(
        spec::AlgorithmSpec, ctx::BenchmarkContext, env::Module,
        profile::_LinearBenchmarkProfile;
        extra_tags::Vector{Symbol} = Symbol[],
    )
    entry = _spec_to_setup(spec, ctx, env, profile; extra_tags)
    tags = entry[:tags]::Vector{Symbol}
    # Keep :linear reserved for the existing algorithm family tag so autoplot/plot_views
    # do not emit a bogus all-solvers `family_linear` view.
    filter!(t -> t !== :linear, tags)
    :linear_solver in tags || push!(tags, :linear_solver)
    return entry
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
    spd_state = profile.spd === nothing ? _spd_status(prob.A) : (profile.spd ? :true : :false)
    is_spd = spd_state === :true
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
            if spd_state === :unknown
                "SPD-only solver skipped: matrix definiteness not auto-checked above $(_LINEAR_SPD_MAX_CHECK_DIM)×$(_LINEAR_SPD_MAX_CHECK_DIM) (set spd = true to include)"
            else
                "SPD-only solver skipped for non-SPD matrix"
            end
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

        extra_tags = if is_polyalgorithm
            Symbol[]
        else
            Symbol[is_iterative ? :iterative : :direct]
        end
        is_sparse_profile ? push!(extra_tags, :sparse) : push!(extra_tags, :dense)
        spd_only && push!(extra_tags, :spd)
        supports_rect && is_rect && push!(extra_tags, :rectangular)

        disp = CandidateDisposition(spec.id, spec.name, spec.provider, true, reason)
        push!(dispositions, disp)

        if want_factorize
            s = _linear_spec_to_setup(spec, ctx, env, profile; extra_tags = vcat(extra_tags, [:factorize]))
            push!(factorize_setups, s)
            push!(factorize_ids, spec.id)
        end
        if want_resolve
            s = _linear_spec_to_setup(spec, ctx, env, profile; extra_tags = vcat(extra_tags, [:resolve, :cache_reuse]))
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
        # Do not attach the original system's `reference` to `:resolve`, which solves a
        # derived RHS; passing `nothing` ensures residual-based metrics match the solved RHS.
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
                nothing,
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
