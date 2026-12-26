"""
    BenchmarkContext

Structured summary of the problem and environment properties used by [`benchmark_plan`](@ref)
to select and configure compatible solvers.
"""
struct BenchmarkContext
    domain::Symbol
    state_dim::Int
    isinplace::Bool
    has_static_variant::Bool
    has_analytic::Bool
    has_jac::Bool
    has_mass_matrix::Bool
    mass_matrix_structure::Symbol
    mass_matrix_representation::Symbol
    has_callbacks::Bool
    jacobian_structure::Symbol
    device::Symbol
    dense_output::Bool
    accuracy_regime::Symbol
    providers::Vector{Symbol}
end

"""
    AbstractBenchmarkProfile

Supertype for declarative benchmark profiles such as [`NonstiffODE`](@ref) and
[`StiffODE`](@ref).
"""
abstract type AbstractBenchmarkProfile end

_profile_domain(::AbstractBenchmarkProfile) = :ode

"""
    NonstiffODE(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :available, include_static = true,
        include_simd = false, include_sdc = false,
        include_tuning = (coverage === :comprehensive),
        abstols = nothing, reltols = nothing,
        numruns = 20, maxiters = 10000, timeout = nothing,
        reference_ids = (:tsit5, :vern7),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for non-stiff initial-value ODE problems.
Tuning variants enabled by `include_tuning` run on the `:endpoint` lane only.
"""
struct NonstiffODE <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_static::Bool
    include_simd::Bool
    include_sdc::Bool
    include_tuning::Bool
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function NonstiffODE(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :available,
        include_static::Bool = true,
        include_simd::Bool = false,
        include_sdc::Bool = false,
        include_tuning::Bool = (coverage === :comprehensive),
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 10000,
        timeout = nothing,
        reference_ids = (:tsit5, :vern7),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    return NonstiffODE(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        include_static,
        include_simd,
        include_sdc,
        include_tuning,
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

_profile_domain(::NonstiffODE) = :nonstiff

const _DEFAULT_STIFF_LINSOLVE_ANCHORS = (:fbdf, :kencarp47, :rodas5p, :nordsieckbdf, :cvode_bdf)
const _DEFAULT_DAE_LINSOLVE_ANCHORS = (:fbdf, :rodas5p, :dfbdf, :ida)
const _SPARSE_ONLY_LINSOLVES = (
    :KLUFactorization,
    :UMFPACKFactorization,
    :SupernodalLUFactorization,
    :SparspakFactorization,
    :MKLPardisoFactorize,
)
const _FLOAT64_ONLY_LINSOLVES = (
    :KLUFactorization,
    :UMFPACKFactorization,
    :MKLPardisoFactorize,
)

function _validate_large_threshold(large_threshold::Int)
    large_threshold > 0 || throw(
        ArgumentError(lazy"large_threshold must be positive, got $large_threshold")
    )
    return large_threshold
end

function _validate_linsolves(linsolves)
    (linsolves === :auto || linsolves === :none || linsolves === nothing) && return linsolves
    if linsolves isa Symbol
        throw(
            ArgumentError(
                lazy"Unknown linsolves setting :$linsolves; expected :auto, :none, nothing, or a vector/tuple of linear solvers"
            )
        )
    end
    linsolves isa Union{AbstractVector, Tuple} || throw(
        ArgumentError(
            lazy"linsolves must be :auto, :none, nothing, or a vector/tuple of linear solvers, got $(typeof(linsolves))"
        )
    )
    for item in linsolves
        if item isa Pair
            k = first(item)
            (k isa AbstractString || k isa Symbol) && !isempty(strip(String(k))) || throw(
                ArgumentError(
                    lazy"linsolves Pair keys must be non-empty strings or symbols, got $(repr(k))"
                )
            )
        end
    end
    return linsolves
end

function _validate_preconditioners(preconditioners)
    (preconditioners === :auto || preconditioners === :none || preconditioners === nothing) && return preconditioners
    if preconditioners isa Symbol
        throw(
            ArgumentError(
                lazy"Unknown preconditioners setting :$preconditioners; expected :auto, :none, nothing, or a vector/tuple of Pair entries"
            )
        )
    end
    preconditioners isa Union{AbstractVector, Tuple} || throw(
        ArgumentError(
            lazy"preconditioners must be :auto, :none, nothing, or a vector/tuple of Pair entries, got $(typeof(preconditioners))"
        )
    )
    for item in preconditioners
        item isa Pair || throw(
            ArgumentError(
                lazy"preconditioners entries must be Pair(label => spec), got $(typeof(item))"
            )
        )
        k = first(item)
        (k isa AbstractString || k isa Symbol) && !isempty(strip(String(k))) || throw(
            ArgumentError(
                lazy"preconditioners Pair keys must be non-empty strings or symbols, got $(repr(k))"
            )
        )
        v = last(item)
        if v isa NamedTuple
            (haskey(v, :precs) || haskey(v, :sundials_prec) || haskey(v, :sundials_psetup)) || throw(
                ArgumentError(
                    lazy"preconditioner NamedTuple for $(repr(k)) must specify at least one of :precs, :sundials_prec, or :sundials_psetup"
                )
            )
            if haskey(v, :concrete_jac) && !(v.concrete_jac isa Bool)
                throw(
                    ArgumentError(
                        lazy"preconditioner :concrete_jac for $(repr(k)) must be a Bool, got $(typeof(v.concrete_jac))"
                    )
                )
            end
            if haskey(v, :sundials_prec_side) && !(v.sundials_prec_side isa Integer)
                throw(
                    ArgumentError(
                        lazy"preconditioner :sundials_prec_side for $(repr(k)) must be an Integer, got $(typeof(v.sundials_prec_side))"
                    )
                )
            end
        end
    end
    return preconditioners
end

function _validate_linsolve_anchor_ids(anchor_ids)
    anchor_ids === nothing && return nothing
    return Tuple{Vararg{Symbol}}(anchor_ids)
end

"""
    StiffODE(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :available, include_static = false,
        ad_backends = nothing, abstols = nothing, reltols = nothing, numruns = 20,
        maxiters = 10000, timeout = nothing,
        reference_ids = (:rosenbrock23, :rodas5p, :trbdf2, :fbdf),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[],
        linsolves = :auto, preconditioners = :auto,
        linsolve_anchor_ids = nothing, large_threshold = 100)

Declarative benchmark profile for stiff initial-value ODE problems.

When `linsolves = :auto`, linear-solver and preconditioner variants are automatically
expanded for sparse (`SparseMatrixCSC`) or structured/dense Jacobian prototypes or
problems with `state_dim >= large_threshold` across `linsolve_anchor_ids` (defaulting to
`(:fbdf, :kencarp47, :rodas5p, :nordsieckbdf, :cvode_bdf)`). Sparse direct factorizations
and sparse auto-preconditioners are restricted to actual `SparseMatrixCSC` prototypes;
dense `Matrix` prototypes discover dense-compatible `LU`/`RFLU`/Krylov solvers, structured
non-dense matrix prototypes discover Krylov solvers, and non-`Float64` problems (such as
`Float32`) filter out unsupported 64-bit-only direct solvers and unvalidated auto
preconditioners with skipped dispositions. Auto preconditioners also require
`SparseArrays.sparse` to be bound in `env`. Pass `linsolves = :none` or `nothing` to
disable the sweep, or supply an explicit collection of linear solvers (or
`label => solver` pairs) and `preconditioners` (`label => (A, p) -> (Pl, Pr)` or
`label => (; precs, concrete_jac, sundials_prec, sundials_psetup, sundials_prec_side)`).
"""
struct StiffODE <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_static::Bool
    ad_backends::Any
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
    linsolves::Any
    preconditioners::Any
    linsolve_anchor_ids::Union{Nothing, Tuple{Vararg{Symbol}}}
    large_threshold::Int
end

function StiffODE(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :available,
        include_static::Bool = false,
        ad_backends = nothing,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 10000,
        timeout = nothing,
        reference_ids = (:rosenbrock23, :rodas5p, :trbdf2, :fbdf),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
        linsolves = :auto,
        preconditioners = :auto,
        linsolve_anchor_ids = nothing,
        large_threshold::Int = 100,
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    _validate_linsolves(linsolves)
    _validate_preconditioners(preconditioners)
    _validate_large_threshold(large_threshold)
    anchors = _validate_linsolve_anchor_ids(linsolve_anchor_ids)
    return StiffODE(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        include_static,
        ad_backends,
        abstols === nothing ? nothing : Float64.(collect(abstols)),
        reltols === nothing ? nothing : Float64.(collect(reltols)),
        numruns,
        maxiters,
        timeout === nothing ? nothing : Float64(timeout),
        Tuple{Vararg{Symbol}}(reference_ids),
        Symbol.(collect(exclude)),
        [Dict{Symbol, Any}(s) for s in extra_setups],
        linsolves,
        preconditioners,
        anchors,
        large_threshold,
    )
end

_profile_domain(::StiffODE) = :stiff

"""
    NonstiffDDE(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :none, include_static = false,
        fpsolve = nothing, abstols = nothing, reltols = nothing,
        numruns = 20, maxiters = 10000, timeout = nothing,
        reference_ids = (:tsit5, :vern7),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for non-stiff delay differential equation problems.
Loaded `OrdinaryDiffEq` explicit RK solvers are wrapped with `DelayDiffEq.MethodOfSteps`.
"""
struct NonstiffDDE <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_static::Bool
    fpsolve::Any
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function NonstiffDDE(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :none,
        include_static::Bool = false,
        fpsolve = nothing,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 10000,
        timeout = nothing,
        reference_ids = (:tsit5, :vern7),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    return NonstiffDDE(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        include_static,
        fpsolve,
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

_profile_domain(::NonstiffDDE) = :nonstiff

"""
    StiffDDE(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :none, include_static = false,
        include_explicit = false, fpsolve = nothing, abstols = nothing,
        reltols = nothing, numruns = 20, maxiters = 10000, timeout = nothing,
        reference_ids = (:rosenbrock23, :rodas5p, :trbdf2),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[])

Declarative benchmark profile for stiff delay differential equation problems.
Loaded `OrdinaryDiffEq` Rosenbrock and SDIRK/ESDIRK solvers (plus explicit RK solvers when
`include_explicit = true`) are wrapped with `DelayDiffEq.MethodOfSteps`.
"""
struct StiffDDE <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_static::Bool
    include_explicit::Bool
    fpsolve::Any
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
end

function StiffDDE(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :none,
        include_static::Bool = false,
        include_explicit::Bool = false,
        fpsolve = nothing,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 10000,
        timeout = nothing,
        reference_ids = (:rosenbrock23, :rodas5p, :trbdf2),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    return StiffDDE(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        include_static,
        include_explicit,
        fpsolve,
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

_profile_domain(::StiffDDE) = :stiff

"""
    DAE(; coverage = :recommended, accuracies = (:standard,),
        outputs = (:endpoint,), external = :available,
        include_mass_matrix = true, include_dae_residual = true,
        abstols = nothing, reltols = nothing, numruns = 20,
        maxiters = 10000, timeout = nothing,
        reference_ids = (:rodas5p, :fbdf, :dfbdf, :ida),
        exclude = Symbol[], extra_setups = Dict{Symbol, Any}[],
        linsolves = :auto, preconditioners = :auto,
        linsolve_anchor_ids = nothing, large_threshold = 100)

Declarative benchmark profile for differential-algebraic equation problems, supporting
mass-matrix `ODEProblem`s, fully implicit `DAEProblem`s, and paired `[mm_prob, dae_prob]`
comparisons via `dae_prob`.

Optional `DASKR` and `DASSL` residual solvers are automatically skipped when the residual
`DAEProblem` carries callbacks, while `Sundials.IDA` remains eligible.

When `linsolves = :auto`, linear-solver and preconditioner variants are automatically
expanded for sparse (`SparseMatrixCSC`) or structured/dense Jacobian prototypes or
problems with `state_dim >= large_threshold` across `linsolve_anchor_ids` (defaulting to
`(:fbdf, :rodas5p, :dfbdf, :ida)`). Sparse direct factorizations and sparse
auto-preconditioners are restricted to actual `SparseMatrixCSC` prototypes; dense `Matrix`
prototypes discover dense-compatible `LU`/`RFLU`/Krylov solvers, structured non-dense
matrix prototypes discover Krylov solvers, and non-`Float64` problems (such as `Float32`)
filter out unsupported 64-bit-only direct solvers and unvalidated auto preconditioners
with skipped dispositions. Auto preconditioners also require `SparseArrays.sparse` to be
bound in `env`.
"""
struct DAE <: AbstractBenchmarkProfile
    coverage::Symbol
    accuracies::Tuple{Vararg{Symbol}}
    outputs::Tuple{Vararg{Symbol}}
    external::Symbol
    include_mass_matrix::Bool
    include_dae_residual::Bool
    abstols::Union{Nothing, Vector{Float64}}
    reltols::Union{Nothing, Vector{Float64}}
    numruns::Int
    maxiters::Int
    timeout::Union{Nothing, Float64}
    reference_ids::Tuple{Vararg{Symbol}}
    exclude::Vector{Symbol}
    extra_setups::Vector{Dict{Symbol, Any}}
    linsolves::Any
    preconditioners::Any
    linsolve_anchor_ids::Union{Nothing, Tuple{Vararg{Symbol}}}
    large_threshold::Int
end

function DAE(;
        coverage::Symbol = :recommended,
        accuracies = (:standard,),
        outputs = (:endpoint,),
        external::Symbol = :available,
        include_mass_matrix::Bool = true,
        include_dae_residual::Bool = true,
        abstols = nothing,
        reltols = nothing,
        numruns::Int = 20,
        maxiters::Int = 10000,
        timeout = nothing,
        reference_ids = (:rodas5p, :fbdf, :dfbdf, :ida),
        exclude = Symbol[],
        extra_setups = Dict{Symbol, Any}[],
        linsolves = :auto,
        preconditioners = :auto,
        linsolve_anchor_ids = nothing,
        large_threshold::Int = 100,
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(ArgumentError("Unknown coverage :$coverage"))
    _validate_linsolves(linsolves)
    _validate_preconditioners(preconditioners)
    _validate_large_threshold(large_threshold)
    anchors = _validate_linsolve_anchor_ids(linsolve_anchor_ids)
    return DAE(
        coverage,
        Tuple{Vararg{Symbol}}(accuracies),
        Tuple{Vararg{Symbol}}(outputs),
        external,
        include_mass_matrix,
        include_dae_residual,
        abstols === nothing ? nothing : Float64.(collect(abstols)),
        reltols === nothing ? nothing : Float64.(collect(reltols)),
        numruns,
        maxiters,
        timeout === nothing ? nothing : Float64(timeout),
        Tuple{Vararg{Symbol}}(reference_ids),
        Symbol.(collect(exclude)),
        [Dict{Symbol, Any}(s) for s in extra_setups],
        linsolves,
        preconditioners,
        anchors,
        large_threshold,
    )
end

_profile_domain(::DAE) = :dae

function _detect_providers(env::Module)
    providers = Symbol[]
    (
        isdefined(env, :OrdinaryDiffEq) || isdefined(env, :OrdinaryDiffEqCore) ||
            isdefined(env, :Tsit5) || isdefined(env, :Rosenbrock23)
    ) && push!(providers, :ordinarydiffeq)
    (
        isdefined(env, :ODEInterfaceDiffEq) || isdefined(env, :dopri5) ||
            isdefined(env, :radau)
    ) && push!(providers, :odeinterface)
    (
        isdefined(env, :Sundials) || isdefined(env, :CVODE_BDF) ||
            isdefined(env, :CVODE_Adams) || isdefined(env, :IDA)
    ) && push!(providers, :sundials)
    (isdefined(env, :DASKR) || isdefined(env, :daskr)) && push!(providers, :daskr)
    (isdefined(env, :DASSL) || isdefined(env, :dassl)) && push!(providers, :dassl)
    (isdefined(env, :DelayDiffEq) || isdefined(env, :MethodOfSteps)) && push!(providers, :delaydiffeq)
    (
        isdefined(env, :StochasticDiffEq) || isdefined(env, :StochasticDiffEqCore) ||
            isdefined(env, :EM) || isdefined(env, :SRIW1) ||
            isdefined(env, :ImplicitEM) || isdefined(env, :SROCK1) || isdefined(env, :DRI1)
    ) && push!(providers, :stochasticdiffeq)
    (isdefined(env, :LSODA) || isdefined(env, :lsoda)) && push!(providers, :lsoda)
    (isdefined(env, :IRKGaussLegendre) || isdefined(env, :IRKGL16)) && push!(providers, :irkgl)
    return providers
end

function _is_identity_mass_matrix(M)
    (M === nothing || M === I) && return true
    if M isa LinearAlgebra.UniformScaling
        return M.λ == 1
    elseif M isa LinearAlgebra.Diagonal
        return all(x -> x == 1, M.diag)
    elseif M isa AbstractMatrix
        size(M, 1) == size(M, 2) || return false
        LinearAlgebra.isdiag(M) || return false
        return all(i -> M[i, i] == 1, axes(M, 1))
    end
    return false
end

function _is_singular_mass_matrix(M)
    (M === nothing || M === I) && return false
    if M isa LinearAlgebra.UniformScaling
        return iszero(M.λ)
    elseif M isa LinearAlgebra.Diagonal
        return any(iszero, M.diag)
    elseif M isa AbstractMatrix
        size(M, 1) == size(M, 2) || return false
        LinearAlgebra.isdiag(M) || return false
        return any(i -> iszero(M[i, i]), axes(M, 1))
    end
    return false
end

function _has_explicit_matrix_mass_matrix(p)
    return hasproperty(p, :f) && hasproperty(p.f, :mass_matrix) && p.f.mass_matrix isa AbstractMatrix
end

"""
    benchmark_context(prob, profile::AbstractBenchmarkProfile; env = Main,
        static_prob = nothing, dense_output = :dense in profile.outputs,
        accuracy_regime = first(profile.accuracies)) -> BenchmarkContext

Inspect `prob` and `env` to construct a [`BenchmarkContext`](@ref) for `profile`.
"""
function benchmark_context(
        prob,
        profile::AbstractBenchmarkProfile;
        env::Module = Main,
        static_prob = nothing,
        dense_output::Bool = (:dense in profile.outputs || :dense_output in profile.outputs),
        accuracy_regime::Symbol = isempty(profile.accuracies) ? :standard : first(profile.accuracies),
    )
    base_prob = prob isa AbstractEnsembleProblem ? prob.prob : prob
    f = base_prob.f
    state_dim = length(base_prob.u0)
    iip = SciMLBase.isinplace(base_prob)
    analytic = SciMLBase.has_analytic(f)
    has_jac = hasproperty(f, :jac) && f.jac !== nothing
    has_mm = hasproperty(f, :mass_matrix) && !_is_identity_mass_matrix(f.mass_matrix)
    mm_struct = if !has_mm
        :none
    elseif f.mass_matrix isa LinearAlgebra.UniformScaling ||
            f.mass_matrix isa LinearAlgebra.Diagonal ||
            (f.mass_matrix isa AbstractMatrix && LinearAlgebra.isdiag(f.mass_matrix))
        :diagonal
    else
        :general
    end
    mm_repr = if !hasproperty(f, :mass_matrix) || f.mass_matrix === nothing ||
            f.mass_matrix isa LinearAlgebra.UniformScaling
        :uniform_scaling
    elseif f.mass_matrix isa AbstractMatrix
        :matrix
    else
        :operator
    end
    has_cb = hasproperty(base_prob, :kwargs) && haskey(base_prob.kwargs, :callback)
    jac_struct = if hasproperty(f, :jac_prototype) && f.jac_prototype !== nothing
        nameof(typeof(f.jac_prototype)) == :SparseMatrixCSC ? :sparse : :structured
    else
        :dense
    end
    return BenchmarkContext(
        _profile_domain(profile),
        state_dim,
        iip,
        static_prob !== nothing,
        analytic,
        has_jac,
        has_mm,
        mm_struct,
        mm_repr,
        has_cb,
        jac_struct,
        :cpu,
        dense_output,
        accuracy_regime,
        _detect_providers(env),
    )
end

function _default_tolerances(profile::NonstiffODE)
    abstols = profile.abstols !== nothing ? copy(profile.abstols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (6:12)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (4:7)) : (1.0 ./ 10.0 .^ (5:9)))
        )
    reltols = profile.reltols !== nothing ? copy(profile.reltols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (3:9)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (2:5)) : (1.0 ./ 10.0 .^ (3:7)))
        )
    return abstols, reltols
end

function _default_tolerances(profile::StiffODE)
    abstols = profile.abstols !== nothing ? copy(profile.abstols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (7:12)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (4:7)) : (1.0 ./ 10.0 .^ (5:9)))
        )
    reltols = profile.reltols !== nothing ? copy(profile.reltols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (4:9)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (2:5)) : (1.0 ./ 10.0 .^ (2:6)))
        )
    return abstols, reltols
end

function _default_tolerances(profile::NonstiffDDE)
    abstols = profile.abstols !== nothing ? copy(profile.abstols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (6:12)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (4:7)) : (1.0 ./ 10.0 .^ (5:9)))
        )
    reltols = profile.reltols !== nothing ? copy(profile.reltols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (3:9)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (2:5)) : (1.0 ./ 10.0 .^ (3:7)))
        )
    return abstols, reltols
end

function _default_tolerances(profile::Union{StiffDDE, DAE})
    abstols = profile.abstols !== nothing ? copy(profile.abstols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (7:12)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (4:7)) : (1.0 ./ 10.0 .^ (5:9)))
        )
    reltols = profile.reltols !== nothing ? copy(profile.reltols) :
        (
            :high in profile.accuracies ? (1.0 ./ 10.0 .^ (4:9)) :
            (:low in profile.accuracies ? (1.0 ./ 10.0 .^ (2:5)) : (1.0 ./ 10.0 .^ (2:6)))
        )
    return abstols, reltols
end

"""
    LaneSpec

Concrete execution specification for one work-precision lane inside a [`BenchmarkPlan`](@ref).
"""
struct LaneSpec
    name::Symbol
    setups::Vector{Dict{Symbol, Any}}
    spec_ids::Vector{Symbol}
    abstols::Vector{Float64}
    reltols::Vector{Float64}
    error_estimates::Vector{Symbol}
    default_error_estimate::Symbol
    solve_kwargs::NamedTuple
    reference::Any
end

function Base.show(io::IO, lane::LaneSpec)
    return print(
        io, "LaneSpec(:", lane.name, ", setups=", length(lane.setups),
        ", errors=", lane.error_estimates, ", default=:", lane.default_error_estimate, ")"
    )
end

"""
    PlotSpec

One deterministic view entry in a [`PlotPlan`](@ref).
"""
struct PlotSpec
    id::String
    title::String
    lane::Symbol
    kind::Symbol
    error_estimate::Symbol
    family::Union{Nothing, Symbol}
    tags::Union{Nothing, Vector{Symbol}}
    reference_tags::Union{Nothing, Vector{Symbol}}
    best_n::Int
end

"""
    PlotPlan(specs::Vector{PlotSpec})

Deterministic, inspectable sequence of views built by [`benchmark_plan`](@ref) and
executed by [`autoplot`](@ref) / [`plot_views`](@ref).
"""
struct PlotPlan
    specs::Vector{PlotSpec}
end

function Base.show(io::IO, plan::PlotPlan)
    return print(io, "PlotPlan(", length(plan.specs), " views)")
end

"""
    BenchmarkPlan

Fully expanded, inspectable benchmark execution plan produced by [`benchmark_plan`](@ref).
Inspect `plan` (or `show(plan)`) before running [`execute_plan`](@ref) to review all
lanes, included/skipped configurations, budgets, and plot views.

The `fingerprint` field is a SHA-256 digest covering the problem name, profile metadata
(including the shape and values of `expected_value` on SDE profiles), problem context
(`state_dim`, `isinplace`, `has_static_variant`), execution `budget` (`numruns`, `maxiters`,
`timeout`), lane names, tolerances and error estimates, and each setup's ID, name, and tags.
Algorithm objects and solver keyword values are omitted.
"""
struct BenchmarkPlan
    problem_name::String
    prob::Any
    profile::AbstractBenchmarkProfile
    context::BenchmarkContext
    lanes::Vector{LaneSpec}
    dispositions::Vector{CandidateDisposition}
    skipped::Vector{CandidateDisposition}
    plot_plan::PlotPlan
    budget::NamedTuple
    fingerprint::String
end

function Base.show(io::IO, plan::BenchmarkPlan)
    println(
        io, "BenchmarkPlan(\"", plan.problem_name, "\", profile=", typeof(plan.profile),
        ", lanes=", length(plan.lanes), ", included=", count(d -> d.included, plan.dispositions),
        ", skipped=", length(plan.skipped), ", views=", length(plan.plot_plan.specs),
        ", fingerprint=", plan.fingerprint[1:min(12, end)], "...)"
    )
    for lane in plan.lanes
        println(io, "  lane :", lane.name, " — ", length(lane.setups), " setups, errors=", lane.error_estimates)
    end
    if !isempty(plan.skipped)
        println(io, "  skipped (", length(plan.skipped), "):")
        for disp in plan.skipped[1:min(8, length(plan.skipped))]
            println(io, "    - ", disp.spec_id, ": ", disp.reason)
        end
        length(plan.skipped) > 8 && println(io, "    ... and ", length(plan.skipped) - 8, " more")
    end
    return nothing
end

function _evaluate_spec(spec::AlgorithmSpec, ctx::BenchmarkContext, env::Module, exclude_set::Set{Symbol})
    spec.id in exclude_set && return (false, "excluded by profile/caller")
    spec.unavailable_reason !== nothing && return (false, spec.unavailable_reason)
    if spec.applicable !== nothing
        res = spec.applicable(ctx, env)
        if res isa Tuple
            res[1] || return (false, String(res[2]))
        elseif res isa Bool
            res || return (false, "inapplicable to benchmark context")
        end
    end
    return (true, "included")
end

function _spec_to_setup(
        spec::AlgorithmSpec, ctx::BenchmarkContext, env::Module,
        profile::AbstractBenchmarkProfile;
        prob_choice::Union{Nothing, Int} = nothing,
        name_suffix::String = "",
        extra_tags::Vector{Symbol} = Symbol[],
    )
    alg = spec.factory(ctx, env)
    tags = Symbol[]
    append!(tags, spec.families)
    push!(tags, spec.provider)
    append!(tags, spec.domains)
    append!(tags, spec.roles)
    if spec.id in profile.reference_ids && :reference ∉ tags
        push!(tags, :reference)
    end
    append!(tags, spec.tags)
    append!(tags, extra_tags)
    if name_suffix == "Static"
        filter!(t -> t !== :reference, tags)
    end
    unique!(tags)
    entry = Dict{Symbol, Any}(
        :alg => alg,
        :tags => tags,
        :spec_id => spec.id,
        :name => isempty(name_suffix) ? spec.name : "$(spec.name) $name_suffix",
    )
    prob_choice !== nothing && (entry[:prob_choice] = prob_choice)
    for (k, v) in pairs(spec.solve_kwargs)
        entry[k] = v
    end
    return entry
end

const _LANE_LABELS = Dict{Symbol, String}(
    :endpoint => "Endpoint",
    :dense_output => "Dense Output",
    :autodiff_variants => "AutoDiff Variants",
    :strong => "Strong Error",
    :weak => "Weak Error",
)

const _FAMILY_LABELS = Dict{Symbol, String}(
    :adams => "Adams",
    :bdf => "BDF",
    :euler_maruyama => "Euler-Maruyama",
    :explicit_rk => "Explicit RK",
    :exponential => "Exponential",
    :extrapolation => "Extrapolation",
    :firk => "FIRK",
    :implicit_rk => "Implicit RK",
    :implicit_sde => "Implicit SDE",
    :milstein => "Milstein",
    :multistep => "Multistep",
    :rosenbrock => "Rosenbrock",
    :sdc => "SDC",
    :sdirk => "SDIRK",
    :sra => "SRA",
    :sri => "SRI",
    :srock => "SROCK",
    :ssprk => "SSPRK",
    :stabilized_rk => "Stabilized RK",
    :symplectic => "Symplectic",
    :weak_srk => "Weak SRK",
)

_lane_label(lane::Symbol) = get(_LANE_LABELS, lane, titlecase(replace(string(lane), "_" => " ")))
_family_label(fam::Symbol) = get(_FAMILY_LABELS, fam, titlecase(replace(string(fam), "_" => " ")))

_default_linsolve_anchor_ids(::StiffODE) = _DEFAULT_STIFF_LINSOLVE_ANCHORS
_default_linsolve_anchor_ids(::DAE) = _DEFAULT_DAE_LINSOLVE_ANCHORS

function _linsolve_sweep_active(profile::Union{StiffODE, DAE}, ctx::BenchmarkContext)
    ls = profile.linsolves
    (ls === :none || ls === nothing) && return false
    if ls === :auto
        return ctx.jacobian_structure === :sparse ||
            ctx.jacobian_structure === :structured ||
            ctx.state_dim >= profile.large_threshold
    end
    return !isempty(ls)
end

function _resolve_module(env::Module, pkg_sym::Symbol)
    if isdefined(env, pkg_sym)
        m = getfield(env, pkg_sym)
        m isa Module && return m
    end
    return nothing
end

function _resolve_env_binding(env::Module, pkg_sym::Symbol, sym::Symbol)
    if isdefined(env, sym)
        return getfield(env, sym)
    end
    m = _resolve_module(env, pkg_sym)
    if m !== nothing && isdefined(m, sym)
        return getfield(m, sym)
    end
    return nothing
end

_ext_loaded(mod, ext_name::Symbol) = mod isa Module && Base.get_extension(mod, ext_name) !== nothing

function _jac_prototype(prob)
    base_prob = prob isa AbstractEnsembleProblem ? prob.prob : prob
    hasproperty(base_prob, :f) || return nothing
    f = base_prob.f
    return hasproperty(f, :jac_prototype) ? f.jac_prototype : nothing
end

function _jac_prototype_kind(prob)
    proto = _jac_prototype(prob)
    proto === nothing && return :dense
    nameof(typeof(proto)) === :SparseMatrixCSC && return :sparse
    proto isa Matrix && return :dense_matrix
    proto isa AbstractMatrix && return :structured_matrix
    return :operator
end

function _scalar_real_float_type(::Type{T}) where {T}
    T <: Number || return nothing
    (T <: Bool || T <: Integer) && return nothing
    rt = try
        float(real(T))
    catch
        return nothing
    end
    return rt isa Type && rt <: AbstractFloat ? rt : nothing
end

function _problem_real_eltype(prob)
    base_prob = prob isa AbstractEnsembleProblem ? prob.prob : prob
    u0_rt = if hasproperty(base_prob, :u0) && base_prob.u0 !== nothing
        uT = base_prob.u0 isa AbstractArray ? eltype(base_prob.u0) : typeof(base_prob.u0)
        _scalar_real_float_type(uT)
    else
        nothing
    end
    proto = _jac_prototype(base_prob)
    proto_rt = proto isa AbstractMatrix ? _scalar_real_float_type(eltype(proto)) : nothing
    if u0_rt !== nothing && proto_rt !== nothing
        return eps(proto_rt) > eps(u0_rt) ? proto_rt : u0_rt
    end
    return u0_rt !== nothing ? u0_rt : proto_rt
end

_is_float64_eltype(T) = T === nothing || T === Float64
_is_blas_float_eltype(T) = T === nothing || T === Float64 || T === Float32

function _to_sparse(A, sparse_fn)
    W = convert(AbstractMatrix, A)
    nameof(typeof(W)) === :SparseMatrixCSC && return W
    sparse_fn === nothing && error("SparseArrays.sparse is required to build sparse preconditioners")
    return sparse_fn(W)
end

function _linsolve_incompatibility_reason(ls_spec, proto_kind::Symbol, prob_real_eltype)
    ls = ls_spec.linsolve
    ls isa Symbol && return nothing
    tname = nameof(typeof(ls))
    if tname in _SPARSE_ONLY_LINSOLVES && proto_kind !== :sparse
        return "linsolve variant skipped: $(ls_spec.label) requires a sparse Jacobian prototype"
    end
    if tname in _FLOAT64_ONLY_LINSOLVES && !_is_float64_eltype(prob_real_eltype)
        return "linsolve variant skipped: $(ls_spec.label) is not supported for element type $(prob_real_eltype)"
    end
    if tname === :SupernodalLUFactorization && !_is_blas_float_eltype(prob_real_eltype)
        return "linsolve variant skipped: $(ls_spec.label) is not supported for element type $(prob_real_eltype)"
    end
    if tname === :RFLUFactorization && !(proto_kind in (:dense, :dense_matrix))
        return "linsolve variant skipped: $(ls_spec.label) requires a dense Jacobian prototype"
    end
    return nothing
end

function _sanitize_variant_tag(label::AbstractString)
    s = lowercase(replace(strip(label), r"[^a-zA-Z0-9]+" => "_"))
    s = strip(s, '_')
    return isempty(s) ? :variant : Symbol(s)
end

function _default_linsolve_label(ls)
    ls isa Symbol && return string(ls)
    tname = string(nameof(typeof(ls)))
    if startswith(tname, "KrylovJL_")
        return tname[10:end]
    elseif endswith(tname, "Factorization")
        return tname[1:(end - 13)]
    elseif endswith(tname, "Factorize")
        return tname[1:(end - 9)]
    end
    return tname
end

function _try_construct_linsolve(ctor)
    ctor === nothing && return nothing
    return try
        ctor()
    catch
        nothing
    end
end

function _discover_linsolves(
        ctx::BenchmarkContext,
        env::Module;
        proto_kind::Symbol = ctx.jacobian_structure,
        prob_real_eltype = Float64,
    )
    specs = NamedTuple[]
    skipped_items = NamedTuple{(:tag, :label, :reason), Tuple{Symbol, String, String}}[]
    ls_mod = _resolve_module(env, :LinearSolve)
    if proto_kind === :sparse
        for (sym, label, ext_sym) in (
                (:KLUFactorization, "KLU", nothing),
                (:UMFPACKFactorization, "UMFPACK", nothing),
                (:SupernodalLUFactorization, "SupernodalLU", nothing),
                (:SparspakFactorization, "Sparspak", :LinearSolveSparspakExt),
                (:MKLPardisoFactorize, "MKLPardiso", :LinearSolvePardisoExt),
            )
            ext_sym !== nothing && !_ext_loaded(ls_mod, ext_sym) && continue
            ctor = _resolve_env_binding(env, :LinearSolve, sym)
            ctor === nothing && continue
            tag = _sanitize_variant_tag(label)
            if sym in _FLOAT64_ONLY_LINSOLVES && !_is_float64_eltype(prob_real_eltype)
                push!(
                    skipped_items,
                    (; tag, label, reason = "linsolve variant skipped: $(label) is not supported for element type $(prob_real_eltype)"),
                )
                continue
            elseif sym === :SupernodalLUFactorization && !_is_blas_float_eltype(prob_real_eltype)
                push!(
                    skipped_items,
                    (; tag, label, reason = "linsolve variant skipped: $(label) is not supported for element type $(prob_real_eltype)"),
                )
                continue
            elseif sym === :SparspakFactorization && !(prob_real_eltype === nothing || prob_real_eltype <: AbstractFloat)
                push!(
                    skipped_items,
                    (; tag, label, reason = "linsolve variant skipped: $(label) is not supported for element type $(prob_real_eltype)"),
                )
                continue
            end
            ls = _try_construct_linsolve(ctor)
            ls === nothing && continue
            push!(specs, (; label, tag, linsolve = ls, is_krylov = false, precs_builder = nothing))
        end
    elseif proto_kind === :dense || proto_kind === :dense_matrix
        for (sym, label, ext_sym) in (
                (:LUFactorization, "LU", nothing),
                (:RFLUFactorization, "RFLU", :LinearSolveRecursiveFactorizationExt),
            )
            ext_sym !== nothing && !_ext_loaded(ls_mod, ext_sym) && continue
            ctor = _resolve_env_binding(env, :LinearSolve, sym)
            ctor === nothing && continue
            tag = _sanitize_variant_tag(label)
            if sym === :RFLUFactorization && !_is_blas_float_eltype(prob_real_eltype)
                push!(
                    skipped_items,
                    (; tag, label, reason = "linsolve variant skipped: $(label) is not supported for element type $(prob_real_eltype)"),
                )
                continue
            end
            ls = _try_construct_linsolve(ctor)
            ls === nothing && continue
            push!(specs, (; label, tag, linsolve = ls, is_krylov = false, precs_builder = nothing))
        end
    end
    gmres_ctor = _resolve_env_binding(env, :LinearSolve, :KrylovJL_GMRES)
    gmres = _try_construct_linsolve(gmres_ctor)
    if gmres !== nothing
        push!(
            specs,
            (;
                label = "GMRES",
                tag = :gmres,
                linsolve = gmres,
                is_krylov = true,
                precs_builder = pfn -> gmres_ctor(; precs = pfn),
            ),
        )
    end
    return specs, skipped_items
end

function _normalize_linsolves(
        linsolves,
        ctx::BenchmarkContext,
        env::Module;
        proto_kind::Symbol = ctx.jacobian_structure,
        prob_real_eltype = Float64,
    )
    linsolves === :auto && return _discover_linsolves(ctx, env; proto_kind, prob_real_eltype)
    skipped_items = NamedTuple{(:tag, :label, :reason), Tuple{Symbol, String, String}}[]
    (linsolves === :none || linsolves === nothing) && return NamedTuple[], skipped_items
    specs = NamedTuple[]
    for item in linsolves
        label, ls = item isa Pair ? (strip(String(first(item))), last(item)) : (_default_linsolve_label(item), item)
        tname = ls isa Symbol ? string(ls) : string(nameof(typeof(ls)))
        is_krylov = !(ls isa Symbol) && (startswith(tname, "KrylovJL") || hasfield(typeof(ls), :precs))
        precs_builder = if is_krylov && hasfield(typeof(ls), :precs)
            pfn -> remake(ls; precs = pfn)
        elseif is_krylov && startswith(tname, "KrylovJL_GMRES")
            gmres_ctor = _resolve_env_binding(env, :LinearSolve, :KrylovJL_GMRES)
            gmres_ctor === nothing ? nothing : (pfn -> gmres_ctor(; precs = pfn))
        else
            nothing
        end
        push!(specs, (; label, tag = _sanitize_variant_tag(label), linsolve = ls, is_krylov, precs_builder))
    end
    return specs, skipped_items
end

function _discover_preconditioners(
        ctx::BenchmarkContext,
        env::Module;
        prob_real_eltype = Float64,
        abstols::AbstractVector = Float64[],
        reltols::AbstractVector = Float64[],
    )
    specs = NamedTuple[]
    skipped_items = NamedTuple{(:tag, :label, :reason), Tuple{Symbol, String, String}}[]
    ctx.jacobian_structure === :sparse || return specs, skipped_items
    ilu_fn = _resolve_env_binding(env, :IncompleteLU, :ilu)
    asprecond = _resolve_env_binding(env, :AlgebraicMultigrid, :aspreconditioner)
    rs_fn = _resolve_env_binding(env, :AlgebraicMultigrid, :ruge_stuben)
    has_ilu = ilu_fn !== nothing
    has_amg = asprecond !== nothing && rs_fn !== nothing
    (has_ilu || has_amg) || return specs, skipped_items

    if !_is_float64_eltype(prob_real_eltype)
        has_ilu && push!(
            skipped_items,
            (; tag = :ilu, label = "iLU", reason = "auto preconditioner skipped: iLU is not validated for element type $(prob_real_eltype)"),
        )
        has_amg && push!(
            skipped_items,
            (; tag = :amg, label = "AMG", reason = "auto preconditioner skipped: AMG is not validated for element type $(prob_real_eltype)"),
        )
        return specs, skipped_items
    end

    sparse_fn = _resolve_env_binding(env, :SparseArrays, :sparse)
    if sparse_fn === nothing
        has_ilu && push!(
            skipped_items,
            (; tag = :ilu, label = "iLU", reason = "auto preconditioner skipped: SparseArrays.sparse is not available in $(nameof(env))"),
        )
        has_amg && push!(
            skipped_items,
            (; tag = :amg, label = "AMG", reason = "auto preconditioner skipped: SparseArrays.sparse is not available in $(nameof(env))"),
        )
        return specs, skipped_items
    end

    if has_ilu
        ilu_precs = (A, p) -> begin
            W = _to_sparse(A, sparse_fn)
            return ilu_fn(W; τ = 0.01), I
        end
        push!(
            specs,
            (;
                label = "iLU",
                tag = :ilu,
                precs = ilu_precs,
                concrete_jac = true,
                sundials_prec = nothing,
                sundials_psetup = nothing,
                sundials_prec_side = 1,
            ),
        )
    end
    if has_amg
        amg_precs = (A, p) -> begin
            W = _to_sparse(A, sparse_fn)
            return asprecond(rs_fn(W)), I
        end
        push!(
            specs,
            (;
                label = "AMG",
                tag = :amg,
                precs = amg_precs,
                concrete_jac = true,
                sundials_prec = nothing,
                sundials_psetup = nothing,
                sundials_prec_side = 1,
            ),
        )
    end
    return specs, skipped_items
end

function _normalize_preconditioners(
        preconditioners,
        ctx::BenchmarkContext,
        env::Module;
        prob_real_eltype = Float64,
        abstols::AbstractVector = Float64[],
        reltols::AbstractVector = Float64[],
    )
    preconditioners === :auto && return _discover_preconditioners(ctx, env; prob_real_eltype, abstols, reltols)
    skipped_items = NamedTuple{(:tag, :label, :reason), Tuple{Symbol, String, String}}[]
    (preconditioners === :none || preconditioners === nothing) && return NamedTuple[], skipped_items
    specs = NamedTuple[]
    for item in preconditioners
        label = strip(String(first(item)))
        v = last(item)
        if v isa NamedTuple
            push!(
                specs,
                (;
                    label,
                    tag = _sanitize_variant_tag(label),
                    precs = get(v, :precs, nothing),
                    concrete_jac = Bool(get(v, :concrete_jac, true)),
                    sundials_prec = get(v, :sundials_prec, nothing),
                    sundials_psetup = get(v, :sundials_psetup, nothing),
                    sundials_prec_side = Int(get(v, :sundials_prec_side, 1)),
                ),
            )
        else
            push!(
                specs,
                (;
                    label,
                    tag = _sanitize_variant_tag(label),
                    precs = v,
                    concrete_jac = true,
                    sundials_prec = nothing,
                    sundials_psetup = nothing,
                    sundials_prec_side = 1,
                ),
            )
        end
    end
    return specs, skipped_items
end

function _base_variant_tags(spec::AlgorithmSpec, extra_tags::Vector{Symbol})
    tags = Symbol[]
    append!(tags, spec.families)
    push!(tags, spec.provider)
    append!(tags, spec.domains)
    append!(tags, spec.roles)
    append!(tags, spec.tags)
    append!(tags, extra_tags)
    filter!(t -> t !== :reference, tags)
    push!(tags, :linsolve_variant)
    unique!(tags)
    return tags
end

function _make_variant_setup(
        alg,
        name::String,
        spec_id::Symbol,
        tags::Vector{Symbol},
        prob_choice::Union{Nothing, Int},
        solve_kwargs::NamedTuple,
    )
    entry = Dict{Symbol, Any}(
        :alg => alg,
        :tags => copy(tags),
        :spec_id => spec_id,
        :name => name,
    )
    prob_choice !== nothing && (entry[:prob_choice] = prob_choice)
    for (k, v) in pairs(solve_kwargs)
        entry[k] = v
    end
    return entry
end

function _sundials_wants_solver(profile::Union{StiffODE, DAE}, active_linsolves, target::Symbol)
    profile.linsolves === :auto && return true
    needle = uppercase(string(target))
    for ls in active_linsolves
        uppercase(ls.label) == needle && return true
        ls.linsolve === target && return true
        tname = ls.linsolve isa Symbol ? uppercase(string(ls.linsolve)) : uppercase(string(nameof(typeof(ls.linsolve))))
        occursin(needle, tname) && return true
    end
    return false
end

function _expand_linsolve_variants(
        spec::AlgorithmSpec,
        eval_ctx::BenchmarkContext,
        env::Module,
        profile::Union{StiffODE, DAE},
        eval_prob,
        prob_choice::Union{Nothing, Int},
        extra_tags::Vector{Symbol};
        abstols::AbstractVector = Float64[],
        reltols::AbstractVector = Float64[],
    )
    setups = Tuple{Symbol, Dict{Symbol, Any}}[]
    skipped = CandidateDisposition[]
    _linsolve_sweep_active(profile, eval_ctx) || return setups, skipped
    anchor_ids = profile.linsolve_anchor_ids === nothing ? _default_linsolve_anchor_ids(profile) : profile.linsolve_anchor_ids
    spec.id in anchor_ids || return setups, skipped

    proto_kind = _jac_prototype_kind(eval_prob)
    prob_real_eltype = _problem_real_eltype(eval_prob)
    active_linsolves, ls_discovery_skipped = _normalize_linsolves(
        profile.linsolves, eval_ctx, env; proto_kind, prob_real_eltype
    )
    active_precs, pc_discovery_skipped = _normalize_preconditioners(
        profile.preconditioners, eval_ctx, env; prob_real_eltype, abstols, reltols
    )
    base_tags = _base_variant_tags(spec, extra_tags)

    if spec.provider === :sundials
        if !_is_float64_eltype(prob_real_eltype)
            push!(
                skipped,
                CandidateDisposition(
                    spec.id,
                    spec.name,
                    spec.provider,
                    false,
                    "Sundials linsolve sweep skipped: unsupported element type $(prob_real_eltype)",
                ),
            )
            return setups, skipped
        end
        alg_sym = spec.id === :ida ? :IDA : (spec.id === :cvode_bdf ? :CVODE_BDF : nothing)
        alg_sym === nothing && return setups, skipped
        ctor = _resolve_solver(env, :Sundials, alg_sym)
        ctor === nothing && return setups, skipped

        if _sundials_wants_solver(profile, active_linsolves, :KLU)
            if proto_kind !== :sparse
                if profile.linsolves !== :auto
                    push!(
                        skipped,
                        CandidateDisposition(
                            Symbol(spec.id, :_klu),
                            "$(spec.name) (KLU)",
                            spec.provider,
                            false,
                            "Sundials :KLU requires a sparse Jacobian prototype",
                        ),
                    )
                end
            elseif eval_ctx.has_jac
                alg_klu = try
                    ctor(; linear_solver = :KLU)
                catch
                    nothing
                end
                if alg_klu !== nothing
                    sid = Symbol(spec.id, :_klu)
                    push!(setups, (sid, _make_variant_setup(alg_klu, "$(spec.name) (KLU)", sid, base_tags, prob_choice, spec.solve_kwargs)))
                end
            else
                push!(
                    skipped,
                    CandidateDisposition(
                        Symbol(spec.id, :_klu),
                        "$(spec.name) (KLU)",
                        spec.provider,
                        false,
                        "Sundials :KLU requires an analytical Jacobian (prob.f.jac !== nothing)",
                    ),
                )
            end
        end

        if _sundials_wants_solver(profile, active_linsolves, :GMRES)
            alg_gmres = try
                ctor(; linear_solver = :GMRES)
            catch
                nothing
            end
            if alg_gmres !== nothing
                sid = Symbol(spec.id, :_gmres)
                push!(setups, (sid, _make_variant_setup(alg_gmres, "$(spec.name) (GMRES)", sid, base_tags, prob_choice, spec.solve_kwargs)))
                for pc in active_precs
                    (pc.sundials_prec !== nothing && pc.sundials_psetup !== nothing) || continue
                    alg_p = try
                        ctor(; linear_solver = :GMRES, prec = pc.sundials_prec, psetup = pc.sundials_psetup, prec_side = pc.sundials_prec_side)
                    catch
                        nothing
                    end
                    alg_p === nothing && continue
                    psid = Symbol(spec.id, :_gmres_, pc.tag)
                    ptags = vcat(base_tags, [:preconditioned])
                    unique!(ptags)
                    push!(setups, (psid, _make_variant_setup(alg_p, "$(spec.name) (GMRES + $(pc.label))", psid, ptags, prob_choice, spec.solve_kwargs)))
                end
            end
        end
        return setups, skipped
    end

    spec.provider === :ordinarydiffeq || return setups, skipped
    base_alg = spec.factory(eval_ctx, env)
    if !hasfield(typeof(base_alg), :linsolve)
        push!(
            skipped,
            CandidateDisposition(
                spec.id,
                spec.name,
                spec.provider,
                false,
                "linsolve sweep skipped: $(spec.name) does not accept a linsolve keyword",
            ),
        )
        return setups, skipped
    end
    has_cjac = hasfield(typeof(base_alg), :concrete_jac)

    for item in ls_discovery_skipped
        push!(
            skipped,
            CandidateDisposition(
                Symbol(spec.id, :_, item.tag),
                "$(spec.name) ($(item.label))",
                spec.provider,
                false,
                item.reason,
            ),
        )
    end

    for ls in active_linsolves
        ls.linsolve isa Symbol && continue
        incompat_reason = _linsolve_incompatibility_reason(ls, proto_kind, prob_real_eltype)
        if incompat_reason !== nothing
            push!(
                skipped,
                CandidateDisposition(
                    Symbol(spec.id, :_, ls.tag),
                    "$(spec.name) ($(ls.label))",
                    spec.provider,
                    false,
                    incompat_reason,
                ),
            )
            continue
        end
        alg_ls = try
            remake(base_alg; linsolve = ls.linsolve)
        catch
            nothing
        end
        if alg_ls === nothing
            push!(
                skipped,
                CandidateDisposition(
                    Symbol(spec.id, :_, ls.tag),
                    "$(spec.name) ($(ls.label))",
                    spec.provider,
                    false,
                    "linsolve variant skipped: $(spec.name) rejected linsolve $(ls.label)",
                ),
            )
            continue
        end
        sid = Symbol(spec.id, :_, ls.tag)
        push!(setups, (sid, _make_variant_setup(alg_ls, "$(spec.name) ($(ls.label))", sid, base_tags, prob_choice, spec.solve_kwargs)))

        if ls.is_krylov && ls.precs_builder !== nothing
            for item in pc_discovery_skipped
                push!(
                    skipped,
                    CandidateDisposition(
                        Symbol(spec.id, :_, ls.tag, :_, item.tag),
                        "$(spec.name) ($(ls.label) + $(item.label))",
                        spec.provider,
                        false,
                        item.reason,
                    ),
                )
            end
            for pc in active_precs
                pc.precs === nothing && continue
                alg_p = try
                    ls_p = ls.precs_builder(pc.precs)
                    has_cjac ? remake(base_alg; linsolve = ls_p, concrete_jac = pc.concrete_jac) : remake(base_alg; linsolve = ls_p)
                catch
                    nothing
                end
                alg_p === nothing && continue
                psid = Symbol(spec.id, :_, ls.tag, :_, pc.tag)
                ptags = vcat(base_tags, [:preconditioned])
                unique!(ptags)
                push!(setups, (psid, _make_variant_setup(alg_p, "$(spec.name) ($(ls.label) + $(pc.label))", psid, ptags, prob_choice, spec.solve_kwargs)))
            end
        end
    end
    return setups, skipped
end

function _linsolve_fingerprint_meta(profile::Union{StiffODE, DAE}, ctx::BenchmarkContext)
    ls = profile.linsolves
    pc = profile.preconditioners
    ls_desc = ls isa Symbol ? string(ls) : (ls === nothing ? "nothing" : join([x isa Pair ? string(first(x)) : _default_linsolve_label(x) for x in ls], ","))
    pc_desc = pc isa Symbol ? string(pc) : (pc === nothing ? "nothing" : join([string(first(x)) for x in pc], ","))
    anchors = profile.linsolve_anchor_ids === nothing ? "default" : join(string.(profile.linsolve_anchor_ids), ",")
    return "active=$(_linsolve_sweep_active(profile, ctx))|ls=$(ls_desc)|pc=$(pc_desc)|threshold=$(profile.large_threshold)|anchors=$(anchors)"
end

function _build_plot_plan(
        lanes::Vector{LaneSpec};
        best_n::Int = 1,
        include_all::Bool = false,
        all_error_estimates::Bool = false,
        best_ranking::Symbol = :time,
    )
    best_ranking in (:time, :pareto) || throw(
        ArgumentError("Unknown best_ranking :$best_ranking; expected :time or :pareto")
    )
    best_kind = best_ranking === :pareto ? :best_of_families_pareto : :best_of_families
    specs = PlotSpec[]
    for lane in lanes
        has_ref = any(s -> :reference in get(s, :tags, Symbol[]) && :static ∉ get(s, :tags, Symbol[]), lane.setups)
        overlay_ref_tags = has_ref ? [:reference, :pareto_reference] : [:pareto_reference]
        all_ref_tags = has_ref ? [:reference] : nothing
        has_ext = any(s -> :external in get(s, :tags, Symbol[]) && :tuning ∉ get(s, :tags, Symbol[]) && :linsolve_variant ∉ get(s, :tags, Symbol[]), lane.setups)
        has_static = any(s -> :static in get(s, :tags, Symbol[]), lane.setups)
        has_linsolve_variants = any(s -> :linsolve_variant in get(s, :tags, Symbol[]) && :tuning ∉ get(s, :tags, Symbol[]), lane.setups)

        fams = Symbol[]
        tuning_fams = Symbol[]
        for s in lane.setups
            stags = get(s, :tags, Symbol[])
            all_tags = _combined_tags(s[:alg], stags, get(s, :auto_tags, true))
            if :tuning in stags
                for t in all_tags
                    tag_kind(t) === :family && t ∉ tuning_fams && push!(tuning_fams, t)
                end
                continue
            end
            :linsolve_variant in stags && continue
            for t in all_tags
                tag_kind(t) === :family && t ∉ fams && push!(fams, t)
            end
        end
        sort!(fams)
        sort!(tuning_fams)

        errs = all_error_estimates ? lane.error_estimates : [lane.default_error_estimate]
        lane_lbl = _lane_label(lane.name)
        for err in errs
            before_count = length(specs)
            suffix = length(errs) > 1 ? "_$(err)" : ""
            lane_tag = length(lanes) > 1 ? "$(lane.name)_" : ""
            if include_all
                push!(
                    specs,
                    PlotSpec(
                        "$(lane_tag)all$(suffix)",
                        "$(lane_lbl): All Methods ($(err))",
                        lane.name,
                        :all,
                        err,
                        nothing,
                        nothing,
                        all_ref_tags,
                        best_n,
                    ),
                )
            end
            if !isempty(fams)
                push!(
                    specs,
                    PlotSpec(
                        "$(lane_tag)best_of_families$(suffix)",
                        "$(lane_lbl): Best of Families ($(err))",
                        lane.name,
                        best_kind,
                        err,
                        nothing,
                        nothing,
                        nothing,
                        best_n,
                    ),
                )
            end
            for fam in fams
                fam_lbl = _family_label(fam)
                push!(
                    specs,
                    PlotSpec(
                        "$(lane_tag)family_$(fam)$(suffix)",
                        "$(lane_lbl): $(fam_lbl) ($(err))",
                        lane.name,
                        :family,
                        err,
                        fam,
                        [fam],
                        overlay_ref_tags,
                        best_n,
                    ),
                )
            end
            if has_ext
                push!(
                    specs,
                    PlotSpec(
                        "$(lane_tag)external_baselines$(suffix)",
                        "$(lane_lbl): Cross-Package Comparison ($(err))",
                        lane.name,
                        :tags,
                        err,
                        nothing,
                        [:external],
                        overlay_ref_tags,
                        best_n,
                    ),
                )
            end
            if has_linsolve_variants
                push!(
                    specs,
                    PlotSpec(
                        "$(lane.name)_linsolves_$(err)",
                        "$(lane_lbl): Linear Solvers & Preconditioners ($(err))",
                        lane.name,
                        :tags,
                        err,
                        nothing,
                        [:linsolve_variant],
                        overlay_ref_tags,
                        best_n,
                    ),
                )
            end
            if has_static
                push!(
                    specs,
                    PlotSpec(
                        "$(lane_tag)static_comparison$(suffix)",
                        "$(lane_lbl): Static vs Mutable ($(err))",
                        lane.name,
                        :static_comparison,
                        err,
                        nothing,
                        nothing,
                        nothing,
                        best_n,
                    ),
                )
            end
            for fam in tuning_fams
                fam_lbl = _family_label(fam)
                push!(
                    specs,
                    PlotSpec(
                        "$(lane_tag)tuning_$(fam)$(suffix)",
                        "$(lane_lbl): $(fam_lbl) Tuning ($(err))",
                        lane.name,
                        :tuning,
                        err,
                        fam,
                        nothing,
                        overlay_ref_tags,
                        best_n,
                    ),
                )
            end
            if length(specs) == before_count && !isempty(lane.setups)
                push!(
                    specs,
                    PlotSpec(
                        "$(lane_tag)all$(suffix)",
                        "$(lane_lbl): All Methods ($(err))",
                        lane.name,
                        :all,
                        err,
                        nothing,
                        nothing,
                        all_ref_tags,
                        best_n,
                    ),
                )
            end
        end
    end
    return PlotPlan(specs)
end

function _fingerprint_expected_value(io::IO, val)
    if val === nothing
        print(io, "nothing")
    elseif val isa Number
        print(io, typeof(val), ":", repr(val))
    elseif val isa AbstractArray
        print(io, typeof(val), ":", size(val), ":[")
        for (idx, x) in enumerate(val)
            idx > 1 && print(io, ",")
            _fingerprint_expected_value(io, x)
        end
        print(io, "]")
    elseif val isa Tuple
        print(io, "Tuple:(")
        for (idx, x) in enumerate(val)
            idx > 1 && print(io, ",")
            _fingerprint_expected_value(io, x)
        end
        print(io, ")")
    else
        print(io, typeof(val), ":", repr(val))
    end
    return nothing
end

function _plan_fingerprint(
        problem_name::String,
        profile::AbstractBenchmarkProfile,
        ctx::BenchmarkContext,
        lanes::Vector{LaneSpec},
        budget::NamedTuple;
        has_dae_prob::Bool = false,
    )
    io = IOBuffer()
    println(io, "problem=", problem_name)
    println(io, "profile=", nameof(typeof(profile)), "|coverage=", profile.coverage, "|external=", profile.external)
    if profile isa NonstiffDDE
        println(io, "dde=fpsolve=", profile.fpsolve === nothing ? "default" : string(profile.fpsolve))
    elseif profile isa StiffDDE
        println(
            io, "dde=fpsolve=", profile.fpsolve === nothing ? "default" : string(profile.fpsolve),
            "|include_explicit=", profile.include_explicit,
        )
    elseif profile isa StiffODE
        println(io, "stiff=", _linsolve_fingerprint_meta(profile, ctx))
    elseif profile isa DAE
        println(
            io, "dae=mm=", profile.include_mass_matrix,
            "|res=", profile.include_dae_residual,
            "|paired=", has_dae_prob,
            "|", _linsolve_fingerprint_meta(profile, ctx),
        )
    elseif profile isa NonstiffSDE || profile isa StiffSDE
        println(
            io, "sde=noise_type=", profile.noise_type,
            "|error_mode=", profile.error_mode,
            "|interpretation=", profile.interpretation,
            "|include_fixed_step=", profile.include_fixed_step,
            "|dts=", profile.dts,
            "|test_dt=", profile.test_dt,
            "|has_appxsol_setup=", profile.appxsol_setup !== nothing,
            "|expected_value=", sprint(_fingerprint_expected_value, profile.expected_value),
            "|numruns_error=", profile.numruns_error,
            "|trajectories=", profile.trajectories,
            "|parallel_type=", profile.parallel_type,
            profile isa StiffSDE ? "|include_explicit=$(profile.include_explicit)" : "",
        )
    end
    println(io, "dim=", ctx.state_dim, "|iip=", ctx.isinplace, "|static=", ctx.has_static_variant, "|dae_prob=", has_dae_prob)
    println(io, "budget=numruns=", budget.numruns, "|maxiters=", budget.maxiters, "|timeout=", budget.timeout)
    for lane in lanes
        println(io, "lane=", lane.name, "|abstols=", lane.abstols, "|reltols=", lane.reltols, "|errs=", lane.error_estimates)
        for (s, sid) in zip(lane.setups, lane.spec_ids)
            println(io, "  spec=", sid, "|name=", get(s, :name, ""), "|tags=", get(s, :tags, Symbol[]))
        end
    end
    return bytes2hex(sha256(take!(io)))
end

function _ref_supports_dense(ref)
    ref === nothing && return false
    if ref isa SciMLBase.AbstractTimeseriesSolution
        return ref.dense
    end
    return true
end

function _validate_lane_references(
        lane_name::Symbol,
        plan_prob,
        lane_ref,
        setups;
        require_dense::Bool = false
    )
    if plan_prob isa AbstractArray
        refs = _build_lane_appxsol(plan_prob, lane_ref)
        used_idxs = unique(Int(get(s, :prob_choice, 1)) for s in setups)
        for idx in used_idxs
            1 <= idx <= length(plan_prob) || throw(
                ArgumentError("Setup `prob_choice = $idx` out of bounds for $(length(plan_prob)) problems.")
            )
            p = plan_prob[idx]
            r = refs[idx]
            if r === nothing
                if !SciMLBase.has_analytic(p.f)
                    kind = require_dense ? "Dense benchmark lane (:$lane_name)" : "Benchmark lane (:$lane_name)"
                    hint = require_dense ?
                        "pass an interpolating `reference` or `dense_reference`" :
                        "provide `reference = ...` (or a per-problem reference vector matching `[prob, static_prob]`)"
                    throw(
                        ArgumentError(
                            "$kind requires a reference solution for problem index $idx, which has no analytic solution; $hint."
                        )
                    )
                end
            elseif require_dense && !_ref_supports_dense(r)
                throw(
                    ArgumentError(
                        "Dense benchmark lane (:$lane_name) requires an interpolating reference (with `dense = true`) " *
                            "for problem index $idx; pass an interpolating `reference` or `dense_reference`."
                    )
                )
            end
        end
        return nothing
    end
    if lane_ref === nothing
        if !SciMLBase.has_analytic(plan_prob.f)
            kind = require_dense ? "Dense benchmark lane (:$lane_name)" : "Benchmark lane (:$lane_name)"
            hint = require_dense ?
                "pass an interpolating `reference` or `dense_reference`" :
                "provide `reference = ...`"
            throw(
                ArgumentError(
                    "$kind requires a reference solution because the problem has no analytic solution; $hint."
                )
            )
        end
    elseif require_dense && !_ref_supports_dense(lane_ref)
        throw(
            ArgumentError(
                "Dense benchmark lane (:$lane_name) requires an interpolating reference (with `dense = true`); " *
                    "pass an interpolating `reference` or `dense_reference`."
            )
        )
    end
    return nothing
end

function _wrap_dde_setup!(setup::Dict{Symbol, Any}, mos, fpsolve)
    setup[:alg] = fpsolve === nothing ? mos(setup[:alg]) : mos(setup[:alg]; fpsolve = fpsolve)
    tags = get!(setup, :tags, Symbol[])
    :dde in tags || push!(tags, :dde)
    return setup
end

"""
    benchmark_plan(prob, profile::AbstractBenchmarkProfile; reference = nothing,
        dense_reference = nothing, catalog = nothing, env = Main, problem_name = "ODE",
        static_prob = nothing, dae_prob = nothing, extra_setups = nothing, exclude = nothing,
        best_n::Int = 1, include_all::Bool = false,
        all_error_estimates::Bool = false, best_ranking::Symbol = :time) -> BenchmarkPlan

Expand `profile` and `prob` into a deterministic, inspectable [`BenchmarkPlan`](@ref)
without executing any solves. When the `:dense` output lane is requested, every numerical
reference used by a dense-lane setup must support continuous interpolation (`dense = true`),
even when the problem also provides an analytic solution; omitted (`nothing`) per-problem
entries are permitted only for problems that define an analytic solution.

By default (`best_ranking = :time`), generated `best_of_families` report views rank curves
using coverage-penalized mean log₁₀ time (`_wp_report_rank`, counting attempted tolerances
via `length(wp.times)`), preserving reproducibility for saved plans. Pass
`best_ranking = :pareto` to emit `:best_of_families_pareto` views that rank multi-point
candidates (at least 2 finite nonnegative-error, positive-time points) by unique strict
Pareto frontier point count first, breaking ties by coverage-penalized mean log₁₀ time.
Public [`best_by_tag`](@ref) and [`best_of_families`](@ref) preserve count-first `:area`
ordering.
By default (`include_all = false`), the combined `"all"` view is omitted for classified
lanes, while a fallback `"all"` view is still emitted when no other plot view applies (for
example, custom-only lanes with `:auto_tags => false`).

For [`DAE`](@ref) profiles, pass `dae_prob` alongside a mass-matrix `ODEProblem` to run a
paired `[prob, dae_prob]` comparison (`prob_choice = 1` for mass-matrix solvers and
`prob_choice = 2` for residual DAE solvers). Passing both `static_prob` and `dae_prob`,
passing `dae_prob` with a non-`DAE` profile, or passing `dae_prob` when `prob` is already
an `AbstractDAEProblem` throws an `ArgumentError`.
"""
function benchmark_plan(
        prob,
        profile::AbstractBenchmarkProfile;
        reference = nothing,
        dense_reference = nothing,
        catalog::Union{Nothing, AlgorithmCatalog} = nothing,
        env::Module = Main,
        problem_name::AbstractString = "ODE",
        static_prob = nothing,
        dae_prob = nothing,
        extra_setups = nothing,
        exclude = nothing,
        best_n::Int = 1,
        include_all::Bool = false,
        all_error_estimates::Bool = false,
        best_ranking::Symbol = :time,
    )
    if static_prob !== nothing && dae_prob !== nothing
        throw(ArgumentError("Cannot pass both `static_prob` and `dae_prob`."))
    end
    if dae_prob !== nothing && !(profile isa DAE)
        throw(ArgumentError("`dae_prob` is only supported for the `DAE` benchmark profile."))
    end
    if prob isa AbstractDAEProblem && dae_prob !== nothing
        throw(ArgumentError("Cannot pass `dae_prob` when `prob` is already an `AbstractDAEProblem`."))
    end
    is_dde = profile isa NonstiffDDE || profile isa StiffDDE
    mos = nothing
    if is_dde
        mos = _resolve_solver(env, :DelayDiffEq, :MethodOfSteps)
        mos === nothing && throw(
            ArgumentError(
                "$(nameof(typeof(profile))) requires `DelayDiffEq.MethodOfSteps` to be loaded in `env`."
            )
        )
    end

    ctx = benchmark_context(prob, profile; env, static_prob)
    cat = catalog === nothing ? default_catalog(; env) : catalog
    candidate_entries = Tuple{AlgorithmSpec, BenchmarkContext, Any, Union{Nothing, Int}, Vector{Symbol}}[]
    if profile isa DAE
        if prob isa AbstractDAEProblem
            if profile.include_dae_residual
                for spec in catalog_specs(cat; domain = :dae, coverage = profile.coverage, external = profile.external)
                    push!(candidate_entries, (spec, ctx, prob, nothing, [:dae_residual]))
                end
            end
        elseif dae_prob !== nothing
            ctx_mm = benchmark_context(prob, profile; env, static_prob = nothing)
            ctx_dae = benchmark_context(dae_prob, profile; env, static_prob = nothing)
            if profile.include_mass_matrix
                for spec in catalog_specs(cat; domain = :stiff, coverage = profile.coverage, external = profile.external)
                    spec.supports_mass_matrix || continue
                    push!(candidate_entries, (spec, ctx_mm, prob, 1, [:mass_matrix]))
                end
            end
            if profile.include_dae_residual
                for spec in catalog_specs(cat; domain = :dae, coverage = profile.coverage, external = profile.external)
                    push!(candidate_entries, (spec, ctx_dae, dae_prob, 2, [:dae_residual]))
                end
            end
        else
            if profile.include_mass_matrix
                for spec in catalog_specs(cat; domain = :stiff, coverage = profile.coverage, external = profile.external)
                    spec.supports_mass_matrix || continue
                    push!(candidate_entries, (spec, ctx, prob, nothing, [:mass_matrix]))
                end
            end
        end
    elseif profile isa StiffDDE
        raw_stiff = catalog_specs(cat; domain = :stiff, coverage = profile.coverage, external = profile.external)
        for spec in raw_stiff
            push!(candidate_entries, (spec, ctx, prob, nothing, Symbol[]))
        end
        if profile.include_explicit
            seen_ids = Set(s.id for s in raw_stiff)
            for spec in catalog_specs(cat; domain = :nonstiff, coverage = profile.coverage, external = profile.external)
                spec.id in seen_ids && continue
                :explicit_rk in spec.families || continue
                push!(candidate_entries, (spec, ctx, prob, nothing, Symbol[]))
            end
        end
    else
        for spec in catalog_specs(cat; domain = ctx.domain, coverage = profile.coverage, external = profile.external)
            push!(candidate_entries, (spec, ctx, prob, nothing, Symbol[]))
        end
    end
    filter!(entry -> !_is_sde_spec(first(entry)), candidate_entries)

    exclude_set = Set{Symbol}(profile.exclude)
    exclude !== nothing && union!(exclude_set, exclude)

    abstols, reltols = _default_tolerances(profile)
    dispositions = CandidateDisposition[]
    skipped = CandidateDisposition[]

    endpoint_setups = Dict{Symbol, Any}[]
    endpoint_ids = Symbol[]
    dense_setups = Dict{Symbol, Any}[]
    dense_ids = Symbol[]

    want_endpoint = :endpoint in profile.outputs || isempty(profile.outputs)
    want_dense = :dense in profile.outputs || :dense_output in profile.outputs ||
        :interpolation in profile.outputs
    static_has_mm = static_prob !== nothing && hasproperty(static_prob.f, :mass_matrix) &&
        !_is_identity_mass_matrix(static_prob.f.mass_matrix)
    static_explicit_mm = static_prob !== nothing && _has_explicit_matrix_mass_matrix(static_prob)
    profile_include_static = hasproperty(profile, :include_static) && profile.include_static
    dde_allowed_fams = profile isa NonstiffDDE ? (:explicit_rk,) :
        (profile isa StiffDDE ? (profile.include_explicit ? (:rosenbrock, :sdirk, :esdirk, :explicit_rk) : (:rosenbrock, :sdirk, :esdirk)) : ())

    for (spec, eval_ctx, eval_prob, prob_choice, extra_tags) in candidate_entries
        primary_has_mm = hasproperty(eval_prob.f, :mass_matrix) && !_is_identity_mass_matrix(eval_prob.f.mass_matrix)
        primary_explicit_mm = _has_explicit_matrix_mass_matrix(eval_prob)

        if profile isa NonstiffODE
            if !profile.include_simd && :simd in spec.tags
                disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, "SIMD specifications disabled on NonstiffODE profile")
                push!(dispositions, disp)
                push!(skipped, disp)
                continue
            end
            if !profile.include_sdc && :sdc in spec.families
                disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, "SDC specifications disabled on NonstiffODE profile")
                push!(dispositions, disp)
                push!(skipped, disp)
                continue
            end
            if !profile.include_tuning && :tuning in spec.tags
                disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, "tuning specifications disabled on NonstiffODE profile")
                push!(dispositions, disp)
                push!(skipped, disp)
                continue
            end
        elseif is_dde
            if spec.provider !== :ordinarydiffeq
                disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, "non-OrdinaryDiffEq solver skipped for MethodOfSteps DDE wrapping")
                push!(dispositions, disp)
                push!(skipped, disp)
                continue
            end
            if :simd in spec.tags || :sdc in spec.families || :tuning in spec.tags
                disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, "SIMD/SDC/tuning variant skipped on DDE profile")
                push!(dispositions, disp)
                push!(skipped, disp)
                continue
            end
            if !any(f -> f in dde_allowed_fams, spec.families)
                disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, "algorithm family not enabled for $(nameof(typeof(profile))) MethodOfSteps wrapping")
                push!(dispositions, disp)
                push!(skipped, disp)
                continue
            end
            if !spec.supports_dense
                disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, "MethodOfSteps requires dense interpolation support")
                push!(dispositions, disp)
                push!(skipped, disp)
                continue
            end
        end

        ok, reason = _evaluate_spec(spec, eval_ctx, env, exclude_set)
        if !ok
            disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, reason)
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        end

        primary_singular_mm = spec.id === :rosenbrock32 && hasproperty(eval_prob.f, :mass_matrix) &&
            _is_singular_mass_matrix(eval_prob.f.mass_matrix)
        static_singular_mm = spec.id === :rosenbrock32 && static_prob !== nothing &&
            hasproperty(static_prob.f, :mass_matrix) && _is_singular_mass_matrix(static_prob.f.mass_matrix)
        run_primary_shape = spec.supports_inplace || !eval_ctx.isinplace
        run_static_shape = static_prob !== nothing && profile_include_static && spec.supports_static
        run_primary = run_primary_shape && (!primary_has_mm || spec.supports_mass_matrix) && !primary_singular_mm
        run_static = run_static_shape && (!static_has_mm || spec.supports_mass_matrix) && !static_singular_mm
        is_tuning = :tuning in spec.tags
        run_primary_dense = !is_tuning && run_primary && spec.supports_dense &&
            (!primary_explicit_mm || spec.supports_differential_vars_dense)
        run_static_dense = !is_tuning && run_static && spec.supports_dense &&
            (!static_explicit_mm || spec.supports_differential_vars_dense)
        explicit_mm_blocked_dense = spec.supports_dense && (
            (run_primary && primary_explicit_mm && !spec.supports_differential_vars_dense) ||
                (run_static && static_explicit_mm && !spec.supports_differential_vars_dense)
        )
        will_run_ep = want_endpoint && (run_primary || run_static)
        will_run_dense = want_dense && (run_primary_dense || run_static_dense)

        if !will_run_ep && !will_run_dense
            skip_reason = if is_tuning && !want_endpoint
                "endpoint-only tuning specification skipped: profile does not request :endpoint lane"
            elseif !run_primary && !run_static
                if primary_singular_mm || static_singular_mm
                    "$(spec.name) does not support singular mass matrices (DAEs)"
                elseif (run_primary_shape || run_static_shape) && !spec.supports_mass_matrix &&
                        (primary_has_mm || static_has_mm)
                    "$(spec.name) does not support non-identity mass matrices"
                else
                    "algorithm does not support in-place problem without a static variant"
                end
            elseif !spec.supports_dense
                "dense_output lane skipped: specification marks supports_dense = false"
            else
                "dense_output lane skipped: explicit AbstractMatrix mass_matrix supplies differential_vars incompatible with this solver's dense interpolant"
            end
            disp = CandidateDisposition(spec.id, spec.name, spec.provider, false, skip_reason)
            push!(dispositions, disp)
            push!(skipped, disp)
            continue
        end

        disp = CandidateDisposition(spec.id, spec.name, spec.provider, true, reason)
        push!(dispositions, disp)

        ls_variants = Tuple{Symbol, Dict{Symbol, Any}}[]
        if (profile isa StiffODE || profile isa DAE) && !is_tuning && run_primary
            ls_variants, ls_skipped = _expand_linsolve_variants(
                spec, eval_ctx, env, profile, eval_prob, prob_choice, extra_tags;
                abstols, reltols,
            )
            for sdisp in ls_skipped
                push!(dispositions, sdisp)
                push!(skipped, sdisp)
            end
        end

        skip_sundials_dense = spec.provider === :sundials &&
            (spec.id === :cvode_bdf || spec.id === :ida) &&
            eval_ctx.jacobian_structure === :sparse && eval_ctx.has_jac &&
            !isempty(ls_variants)

        if want_endpoint
            if run_primary
                if skip_sundials_dense
                    push!(
                        skipped,
                        CandidateDisposition(
                            spec.id,
                            spec.name,
                            spec.provider,
                            false,
                            "Sundials default :Dense linear solver does not support sparse analytical Jacobians; swept via :KLU/:GMRES variants",
                        ),
                    )
                else
                    s = _spec_to_setup(spec, eval_ctx, env, profile; prob_choice, extra_tags)
                    is_dde && _wrap_dde_setup!(s, mos, profile.fpsolve)
                    push!(endpoint_setups, s)
                    push!(endpoint_ids, spec.id)
                end
                for (vsid, vs) in ls_variants
                    push!(endpoint_setups, Dict{Symbol, Any}(k => (k === :tags ? copy(v) : v) for (k, v) in vs))
                    push!(endpoint_ids, vsid)
                end
            end
            if run_static
                s = _spec_to_setup(
                    spec, eval_ctx, env, profile;
                    prob_choice = 2, name_suffix = "Static", extra_tags = vcat(extra_tags, [:static])
                )
                is_dde && _wrap_dde_setup!(s, mos, profile.fpsolve)
                push!(endpoint_setups, s)
                push!(endpoint_ids, Symbol(spec.id, :_static))
            end
        end

        if want_dense
            if run_primary_dense
                s = _spec_to_setup(spec, eval_ctx, env, profile; prob_choice, extra_tags)
                is_dde && _wrap_dde_setup!(s, mos, profile.fpsolve)
                push!(dense_setups, s)
                push!(dense_ids, spec.id)
                for (vsid, vs) in ls_variants
                    push!(dense_setups, Dict{Symbol, Any}(k => (k === :tags ? copy(v) : v) for (k, v) in vs))
                    push!(dense_ids, vsid)
                end
            end
            if run_static_dense
                s = _spec_to_setup(
                    spec, eval_ctx, env, profile;
                    prob_choice = 2, name_suffix = "Static", extra_tags = vcat(extra_tags, [:static])
                )
                is_dde && _wrap_dde_setup!(s, mos, profile.fpsolve)
                push!(dense_setups, s)
                push!(dense_ids, Symbol(spec.id, :_static))
            end
            if is_tuning
                # Tuning variants run on the endpoint lane only.
            elseif !spec.supports_dense
                push!(
                    skipped,
                    CandidateDisposition(
                        spec.id, spec.name, spec.provider, false,
                        "dense_output lane skipped: specification marks supports_dense = false"
                    ),
                )
            elseif explicit_mm_blocked_dense
                push!(
                    skipped,
                    CandidateDisposition(
                        spec.id, spec.name, spec.provider, false,
                        "dense_output lane skipped: explicit AbstractMatrix mass_matrix supplies differential_vars incompatible with this solver's dense interpolant"
                    ),
                )
            end
        end
    end

    all_extras = vcat(profile.extra_setups, extra_setups === nothing ? Dict{Symbol, Any}[] : [Dict{Symbol, Any}(s) for s in extra_setups])
    for (idx, extra) in enumerate(all_extras)
        s = Dict{Symbol, Any}(extra)
        target_lanes = pop!(s, :lanes, nothing)
        sid = Symbol(get(s, :spec_id, Symbol("extra_", idx)))
        s[:spec_id] = sid
        in_ep = target_lanes === nothing || :endpoint in target_lanes
        in_dense = target_lanes === nothing || :dense_output in target_lanes || :dense in target_lanes
        emitted_extra = false
        if want_endpoint && in_ep
            push!(endpoint_setups, s)
            push!(endpoint_ids, sid)
            emitted_extra = true
        end
        if want_dense && in_dense
            push!(dense_setups, deepcopy(s))
            push!(dense_ids, sid)
            emitted_extra = true
        end
        if emitted_extra
            push!(dispositions, CandidateDisposition(sid, String(_setup_name(s)), :user, true, "explicit override setup"))
        else
            edisp = CandidateDisposition(sid, String(_setup_name(s)), :user, false, "explicit override setup targets no requested lane")
            push!(dispositions, edisp)
            push!(skipped, edisp)
        end
    end

    bench_prob = static_prob !== nothing ? [prob, static_prob] : (dae_prob !== nothing ? [prob, dae_prob] : prob)
    lanes = LaneSpec[]
    if want_endpoint && !isempty(endpoint_setups)
        _validate_lane_references(:endpoint, bench_prob, reference, endpoint_setups; require_dense = false)
        push!(
            lanes,
            LaneSpec(
                :endpoint,
                endpoint_setups,
                endpoint_ids,
                abstols,
                reltols,
                [:final],
                :final,
                (save_everystep = false,),
                reference,
            ),
        )
    end
    if want_dense && !isempty(dense_setups)
        dense_ref = dense_reference === nothing ? reference : dense_reference
        _validate_lane_references(:dense_output, bench_prob, dense_ref, dense_setups; require_dense = true)
        push!(
            lanes,
            LaneSpec(
                :dense_output,
                dense_setups,
                dense_ids,
                abstols,
                reltols,
                [:final, :l2, :L2],
                :L2,
                (dense = true,),
                dense_ref,
            ),
        )
    end
    if profile isa StiffODE && profile.ad_backends !== nothing && !isempty(endpoint_setups)
        ad_candidates = filter(s -> hasfield(typeof(s[:alg]), :autodiff), endpoint_setups)
        if !isempty(ad_candidates)
            ad_setups = with_autodiff_variants(ad_candidates; ad_backends = profile.ad_backends)
            ad_ids = [Symbol(get(s, :spec_id, :ad_variant)) for s in ad_setups]
            _validate_lane_references(:autodiff_variants, bench_prob, reference, ad_setups; require_dense = false)
            push!(
                lanes,
                LaneSpec(
                    :autodiff_variants,
                    ad_setups,
                    ad_ids,
                    abstols,
                    reltols,
                    [:final],
                    :final,
                    (save_everystep = false,),
                    reference,
                ),
            )
        end
    end

    plot_plan = _build_plot_plan(lanes; best_n, include_all, all_error_estimates, best_ranking)
    budget = (numruns = profile.numruns, maxiters = profile.maxiters, timeout = profile.timeout)
    fingerprint = _plan_fingerprint(String(problem_name), profile, ctx, lanes, budget; has_dae_prob = dae_prob !== nothing)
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
