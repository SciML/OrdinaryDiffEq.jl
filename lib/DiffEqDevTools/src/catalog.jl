const _CATALOG_LOCK = ReentrantLock()
const _CATALOG_PROVIDERS = Dict{Symbol, Function}()

"""
    AlgorithmSpec(; id, name, factory, families = (), provider = :ordinarydiffeq,
        domains = (:nonstiff,), coverage = :recommended, roles = (), tags = (),
        applicable = nothing, solve_kwargs = NamedTuple(), supports_dense = true,
        supports_inplace = true, supports_static = false, supports_autodiff = false,
        supports_mass_matrix = true, supports_differential_vars_dense = true,
        unavailable_reason = nothing, noise_types = ())

Specification for a benchmarkable solver configuration in an [`AlgorithmCatalog`](@ref).

Set `supports_mass_matrix = false` to exclude the specification from both endpoint and dense
lanes on problems with a non-identity mass matrix. Set `supports_differential_vars_dense = false`
when the algorithm's dense interpolant requires `differential_vars::Nothing` (so it should be
skipped in `:dense_output` lanes on explicit `AbstractMatrix` mass matrices while remaining
eligible for `:endpoint` lanes on explicit identity matrices).

A non-empty `noise_types` tuple marks the specification as stochastic (SDE), which keeps
it out of ODE, DDE, and DAE benchmark plans while leaving unfiltered [`catalog_specs`](@ref)
discovery intact.
"""
struct AlgorithmSpec
    id::Symbol
    name::String
    factory::Any
    families::Tuple{Vararg{Symbol}}
    provider::Symbol
    domains::Tuple{Vararg{Symbol}}
    coverage::Symbol
    roles::Tuple{Vararg{Symbol}}
    tags::Tuple{Vararg{Symbol}}
    applicable::Any
    solve_kwargs::NamedTuple
    supports_dense::Bool
    supports_inplace::Bool
    supports_static::Bool
    supports_autodiff::Bool
    supports_mass_matrix::Bool
    supports_differential_vars_dense::Bool
    unavailable_reason::Union{Nothing, String}
    noise_types::Tuple{Vararg{Symbol}}
end

function AlgorithmSpec(
        id::Symbol,
        name::AbstractString,
        factory,
        families,
        provider::Symbol,
        domains,
        coverage::Symbol,
        roles,
        tags,
        applicable,
        solve_kwargs::NamedTuple,
        supports_dense::Bool,
        supports_inplace::Bool,
        supports_static::Bool,
        supports_autodiff::Bool,
        supports_mass_matrix::Bool,
        supports_differential_vars_dense::Bool,
        unavailable_reason::Union{Nothing, AbstractString},
    )
    return AlgorithmSpec(
        id,
        String(name),
        factory,
        Tuple{Vararg{Symbol}}(families),
        provider,
        Tuple{Vararg{Symbol}}(domains),
        coverage,
        Tuple{Vararg{Symbol}}(roles),
        Tuple{Vararg{Symbol}}(tags),
        applicable,
        solve_kwargs,
        supports_dense,
        supports_inplace,
        supports_static,
        supports_autodiff,
        supports_mass_matrix,
        supports_differential_vars_dense,
        unavailable_reason === nothing ? nothing : String(unavailable_reason),
        (),
    )
end

_is_sde_spec(spec::AlgorithmSpec) = !isempty(spec.noise_types) || spec.provider === :stochasticdiffeq

function AlgorithmSpec(;
        id::Symbol,
        name::AbstractString = String(id),
        factory,
        families = (),
        provider::Symbol = :ordinarydiffeq,
        domains = (:nonstiff,),
        coverage::Symbol = :recommended,
        roles = (),
        tags = (),
        applicable = nothing,
        solve_kwargs::NamedTuple = NamedTuple(),
        supports_dense::Bool = true,
        supports_inplace::Bool = true,
        supports_static::Bool = false,
        supports_autodiff::Bool = false,
        supports_mass_matrix::Bool = true,
        supports_differential_vars_dense::Bool = true,
        unavailable_reason::Union{Nothing, AbstractString} = nothing,
        noise_types = (),
    )
    coverage in (:core, :recommended, :comprehensive) || throw(
        ArgumentError("Unknown coverage level :$coverage; expected :core, :recommended, or :comprehensive")
    )
    reason = unavailable_reason === nothing ? nothing : String(unavailable_reason)
    return AlgorithmSpec(
        id,
        String(name),
        factory,
        Tuple{Vararg{Symbol}}(families),
        provider,
        Tuple{Vararg{Symbol}}(domains),
        coverage,
        Tuple{Vararg{Symbol}}(roles),
        Tuple{Vararg{Symbol}}(tags),
        applicable,
        solve_kwargs,
        supports_dense,
        supports_inplace,
        supports_static,
        supports_autodiff,
        supports_mass_matrix,
        supports_differential_vars_dense,
        reason,
        Tuple{Vararg{Symbol}}(noise_types),
    )
end

function Base.show(io::IO, spec::AlgorithmSpec)
    return print(
        io, "AlgorithmSpec(:", spec.id, ", name=\"", spec.name,
        "\", provider=:", spec.provider, ", coverage=:", spec.coverage, ")"
    )
end

"""
    CandidateDisposition(spec_id, name, provider, included, reason)

Record whether a catalog candidate was included in a [`BenchmarkPlan`](@ref) or skipped,
along with the human-readable reason.
"""
struct CandidateDisposition
    spec_id::Symbol
    name::String
    provider::Symbol
    included::Bool
    reason::String
end

function Base.show(io::IO, disp::CandidateDisposition)
    state = disp.included ? "included" : "skipped"
    return print(io, "CandidateDisposition(:", disp.spec_id, ", ", state, ": ", disp.reason, ")")
end

"""
    AlgorithmCatalog(specs::Vector{AlgorithmSpec})

Collection of [`AlgorithmSpec`](@ref) entries across solver providers and domains.
"""
struct AlgorithmCatalog
    specs::Vector{AlgorithmSpec}
end

AlgorithmCatalog() = AlgorithmCatalog(AlgorithmSpec[])

function Base.show(io::IO, catalog::AlgorithmCatalog)
    return print(io, "AlgorithmCatalog(", length(catalog.specs), " specs)")
end

"""
    register_catalog_provider!(provider_id::Symbol, builder::Function)

Register an external catalog provider `builder(env::Module) -> Vector{AlgorithmSpec}` to be
included by [`default_catalog`](@ref).
"""
function register_catalog_provider!(provider_id::Symbol, builder::Function)
    lock(_CATALOG_LOCK) do
        return _CATALOG_PROVIDERS[provider_id] = builder
    end
    return provider_id
end

"""
    unregister_catalog_provider!(provider_id::Symbol)

Remove a catalog provider previously added with [`register_catalog_provider!`](@ref).
"""
function unregister_catalog_provider!(provider_id::Symbol)
    lock(_CATALOG_LOCK) do
        return delete!(_CATALOG_PROVIDERS, provider_id)
    end
    return provider_id
end

function _resolve_solver(env::Module, pkg_sym::Symbol, alg_sym::Symbol)
    if isdefined(env, alg_sym)
        return getfield(env, alg_sym)
    end
    if isdefined(env, pkg_sym)
        pkg = getfield(env, pkg_sym)
        pkg isa Module && isdefined(pkg, alg_sym) && return getfield(pkg, alg_sym)
    end
    if isdefined(env, :OrdinaryDiffEq)
        ode = getfield(env, :OrdinaryDiffEq)
        ode isa Module && isdefined(ode, alg_sym) && return getfield(ode, alg_sym)
    end
    return nothing
end

function _make_optional_factory(pkg_sym::Symbol, alg_sym::Symbol, args_fn, kwargs_fn)
    return (ctx, e) -> begin
        c = _resolve_solver(e, pkg_sym, alg_sym)
        c === nothing && error("Solver :$(alg_sym) is not loaded in $(nameof(e))")
        return c(args_fn(ctx, e)...; kwargs_fn(ctx, e)...)
    end
end

function _arkode_applicable(_ctx, e)
    s = _resolve_solver(e, :Sundials, :Sundials)
    return s !== nothing && isdefined(s, :Explicit)
end

function _arkode_args(_ctx, e)
    s = _resolve_solver(e, :Sundials, :Sundials)
    return (getfield(s, :Explicit)(),)
end

function _lsoda_applicable(ctx, _e)
    !ctx.has_mass_matrix || return (false, "lsoda does not support mass matrices")
    !ctx.has_callbacks || return (false, "lsoda is incompatible with callbacks")
    return true
end

function _no_callbacks_applicable(name::String)
    return (ctx, _e) -> !ctx.has_callbacks || (false, "$(name) is incompatible with callbacks")
end

function _odeinterface_mm_applicable(ctx, _e)
    if ctx.has_mass_matrix && ctx.mass_matrix_representation === :uniform_scaling
        return (false, "ODEInterfaceDiffEq requires a materialized mass matrix (non-unit UniformScaling unsupported)")
    end
    return true
end

function _optional_symbol_spec(
        env::Module;
        id::Symbol,
        name::String = String(id),
        pkg_sym::Symbol,
        alg_sym::Symbol,
        provider::Symbol,
        families::Tuple{Vararg{Symbol}},
        domains::Tuple{Vararg{Symbol}},
        coverage::Symbol = :comprehensive,
        roles::Tuple{Vararg{Symbol}} = (),
        tags::Tuple{Vararg{Symbol}} = (),
        args_fn = (_ctx, _env) -> (),
        kwargs_fn = (_ctx, _env) -> NamedTuple(),
        applicable = nothing,
        solve_kwargs::NamedTuple = NamedTuple(),
        supports_dense::Bool = false,
        supports_static::Bool = false,
        supports_autodiff::Bool = false,
        supports_mass_matrix::Bool = false,
    )
    ctor = _resolve_solver(env, pkg_sym, alg_sym)
    reason = ctor === nothing ?
        "Symbol :$(alg_sym) (package $(pkg_sym)) is not loaded in $(nameof(env))" : nothing
    combined_applicable = if supports_mass_matrix
        applicable
    else
        (ctx, e) -> begin
            if ctx.has_mass_matrix
                return (false, "$(name) does not support non-identity mass matrices")
            end
            return applicable === nothing ? true : applicable(ctx, e)
        end
    end
    return AlgorithmSpec(;
        id,
        name,
        factory = _make_optional_factory(pkg_sym, alg_sym, args_fn, kwargs_fn),
        families,
        provider,
        domains,
        coverage,
        roles,
        tags,
        applicable = combined_applicable,
        solve_kwargs,
        supports_dense,
        supports_static,
        supports_autodiff,
        supports_mass_matrix,
        unavailable_reason = reason,
    )
end

function _external_catalog_specs(env::Module)
    return AlgorithmSpec[
        _optional_symbol_spec(
            env;
            id = :dopri5,
            pkg_sym = :ODEInterfaceDiffEq,
            alg_sym = :dopri5,
            provider = :odeinterface,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :recommended,
            tags = (:external, :odeinterface, :explicit_rk),
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :dop853,
            pkg_sym = :ODEInterfaceDiffEq,
            alg_sym = :dop853,
            provider = :odeinterface,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:external, :odeinterface, :explicit_rk),
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :odex,
            pkg_sym = :ODEInterfaceDiffEq,
            alg_sym = :odex,
            provider = :odeinterface,
            families = (:extrapolation,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:external, :odeinterface, :extrapolation),
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :ddeabm,
            pkg_sym = :ODEInterfaceDiffEq,
            alg_sym = :ddeabm,
            provider = :odeinterface,
            families = (:adams, :multistep),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:external, :odeinterface, :adams, :multistep, :accepted_steps_unavailable),
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :radau,
            pkg_sym = :ODEInterfaceDiffEq,
            alg_sym = :radau,
            provider = :odeinterface,
            families = (:firk,),
            domains = (:stiff,),
            coverage = :comprehensive,
            tags = (:external, :odeinterface, :firk),
            supports_dense = false,
            supports_mass_matrix = true,
            applicable = _odeinterface_mm_applicable,
        ),
        _optional_symbol_spec(
            env;
            id = :rodas,
            pkg_sym = :ODEInterfaceDiffEq,
            alg_sym = :rodas,
            provider = :odeinterface,
            families = (:rosenbrock,),
            domains = (:stiff,),
            coverage = :comprehensive,
            tags = (:external, :odeinterface, :rosenbrock),
            supports_dense = false,
            supports_mass_matrix = true,
            applicable = _odeinterface_mm_applicable,
        ),
        _optional_symbol_spec(
            env;
            id = :cvode_adams,
            name = "CVODE_Adams",
            pkg_sym = :Sundials,
            alg_sym = :CVODE_Adams,
            provider = :sundials,
            families = (:adams, :multistep),
            domains = (:nonstiff,),
            coverage = :recommended,
            tags = (:external, :sundials, :adams, :multistep),
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :cvode_bdf,
            name = "CVODE_BDF",
            pkg_sym = :Sundials,
            alg_sym = :CVODE_BDF,
            provider = :sundials,
            families = (:bdf, :multistep),
            domains = (:stiff,),
            coverage = :recommended,
            tags = (:external, :sundials, :bdf, :multistep),
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :arkode_order6,
            name = "ARKODE order 6",
            pkg_sym = :Sundials,
            alg_sym = :ARKODE,
            provider = :sundials,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:external, :sundials, :explicit_rk),
            args_fn = _arkode_args,
            kwargs_fn = (_ctx, _e) -> (order = 6,),
            applicable = _arkode_applicable,
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :lsoda,
            pkg_sym = :LSODA,
            alg_sym = :lsoda,
            provider = :lsoda,
            families = (:multistep,),
            domains = (:nonstiff, :stiff),
            coverage = :comprehensive,
            tags = (:external, :lsoda, :multistep, :accepted_steps_unavailable),
            applicable = _lsoda_applicable,
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :irkgl16,
            name = "IRKGL16",
            pkg_sym = :IRKGaussLegendre,
            alg_sym = :IRKGL16,
            provider = :irkgl,
            families = (:implicit_rk,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:external, :irkgl, :implicit_rk),
            kwargs_fn = (_ctx, _e) -> (simd = false,),
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :irkgl16_simd,
            name = "IRKGL16 SIMD",
            pkg_sym = :IRKGaussLegendre,
            alg_sym = :IRKGL16,
            provider = :irkgl,
            families = (:implicit_rk,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:external, :irkgl, :implicit_rk, :simd, :rhs_calls_unavailable),
            kwargs_fn = (_ctx, _e) -> (simd = true,),
            supports_dense = false,
        ),
        _optional_symbol_spec(
            env;
            id = :ida,
            name = "IDA",
            pkg_sym = :Sundials,
            alg_sym = :IDA,
            provider = :sundials,
            families = (:bdf,),
            domains = (:dae,),
            coverage = :core,
            roles = (:reference,),
            tags = (:external, :sundials, :bdf, :dae_residual),
            supports_dense = false,
            supports_mass_matrix = false,
        ),
        _optional_symbol_spec(
            env;
            id = :daskr,
            name = "DASKR",
            pkg_sym = :DASKR,
            alg_sym = :daskr,
            provider = :daskr,
            families = (:bdf,),
            domains = (:dae,),
            coverage = :recommended,
            tags = (:external, :daskr, :bdf, :dae_residual),
            applicable = _no_callbacks_applicable("DASKR"),
            supports_dense = false,
            supports_mass_matrix = false,
        ),
        _optional_symbol_spec(
            env;
            id = :dassl,
            name = "DASSL",
            pkg_sym = :DASSL,
            alg_sym = :dassl,
            provider = :dassl,
            families = (:bdf,),
            domains = (:dae,),
            coverage = :comprehensive,
            tags = (:external, :dassl, :bdf, :dae_residual),
            applicable = _no_callbacks_applicable("DASSL"),
            supports_dense = false,
            supports_mass_matrix = false,
        ),
    ]
end

function _unwrap_unionall(T)
    u = T
    while u isa UnionAll
        u = u.body
    end
    return u
end

function _extract_spec_type(m::Method)
    sig = _unwrap_unionall(m.sig)
    sig isa DataType || return nothing
    length(sig.parameters) == 2 || return nothing
    arg = _unwrap_unionall(sig.parameters[2])
    arg isa DataType || return nothing
    arg <: Type && length(arg.parameters) == 1 || return nothing
    target = arg.parameters[1]
    T = target isa TypeVar ? target.ub : target
    (T === Any || T === Union{} || T isa Union) && return nothing
    return T
end

function _type_has_autodiff(T)
    u = _unwrap_unionall(T)
    return u isa DataType && (:autodiff in fieldnames(u))
end

function _default_provider_for_type(T)
    mod_str = String(nameof(parentmodule(T)))
    startswith(mod_str, "OrdinaryDiffEq") && return :ordinarydiffeq
    startswith(mod_str, "StochasticDiffEq") && return :stochasticdiffeq
    return Symbol(lowercase(mod_str))
end

function _wrap_applicable(app, mass_matrix::Union{Nothing, Bool}, inplace::Bool)
    if app === nothing && mass_matrix === true && inplace
        return nothing
    end
    return function (ctx, env)
        if mass_matrix !== true && ctx.has_mass_matrix
            reason = mass_matrix === false ?
                "Algorithm does not support mass matrices" :
                "Algorithm does not declare mass-matrix support"
            return (false, reason)
        end
        if !inplace && ctx.isinplace && !ctx.has_static_variant
            return (false, "Algorithm does not support in-place problems")
        end
        app === nothing && return true
        return applicable(app, ctx, env) ? app(ctx, env) : app(ctx)
    end
end

function _wrap_constructor(ctor, T, solve_kwargs::NamedTuple)
    if ctor !== nothing
        return (ctx, env) -> applicable(ctor, ctx, env) ? ctor(ctx, env) : ctor()
    end
    return (_ctx, _env) -> isempty(solve_kwargs) ? T() : T(; solve_kwargs...)
end

const _DIFF_VARS_INCOMPATIBLE_DENSE_MODULES = Set{Symbol}(
    (
        :OrdinaryDiffEqFunctionMap,
        :OrdinaryDiffEqHighOrderRK,
        :OrdinaryDiffEqLowOrderRK,
        :OrdinaryDiffEqRKN,
        :OrdinaryDiffEqSSPRK,
        :OrdinaryDiffEqTsit5,
        :OrdinaryDiffEqVerner,
    )
)

function _spec_from_scimlbase(T, entry)
    provider = entry.provider === nothing ? _default_provider_for_type(T) : entry.provider
    supports_autodiff = entry.autodiff === nothing ? _type_has_autodiff(T) : entry.autodiff
    solve_kwargs = entry.kwargs isa NamedTuple ? entry.kwargs : NamedTuple(entry.kwargs)
    owner_mod = nameof(parentmodule(_unwrap_unionall(T)))
    supports_diff_vars_dense = (entry.mass_matrix === true) ||
        !(owner_mod in _DIFF_VARS_INCOMPATIBLE_DENSE_MODULES)
    return AlgorithmSpec(
        id = entry.id,
        name = entry.name,
        factory = _wrap_constructor(entry.constructor, T, solve_kwargs),
        families = entry.families,
        provider = provider,
        domains = entry.domains,
        coverage = entry.coverage,
        roles = entry.roles,
        tags = entry.tags,
        applicable = _wrap_applicable(entry.applicable, entry.mass_matrix, entry.inplace),
        solve_kwargs = solve_kwargs,
        supports_dense = entry.dense,
        supports_inplace = entry.inplace,
        supports_static = entry.static,
        supports_autodiff = supports_autodiff,
        supports_mass_matrix = (entry.mass_matrix === true),
        supports_differential_vars_dense = supports_diff_vars_dense,
    )
end

function _spec_from_scimlbase_sde(T, entry)
    isempty(entry.noise_types) && throw(
        ArgumentError(lazy"SDEAlgSpec :$(entry.id) must declare at least one noise_type.")
    )
    provider = entry.provider === nothing ? _default_provider_for_type(T) : entry.provider
    supports_autodiff = entry.autodiff === nothing ? _type_has_autodiff(T) : entry.autodiff
    solve_kwargs = entry.kwargs isa NamedTuple ? entry.kwargs : NamedTuple(entry.kwargs)
    return AlgorithmSpec(
        id = entry.id,
        name = entry.name,
        factory = _wrap_constructor(entry.constructor, T, solve_kwargs),
        families = entry.families,
        provider = provider,
        domains = entry.domains,
        coverage = entry.coverage,
        roles = entry.roles,
        tags = entry.tags,
        applicable = _wrap_applicable(entry.applicable, true, true),
        solve_kwargs = solve_kwargs,
        supports_dense = entry.dense,
        supports_inplace = true,
        supports_static = entry.static,
        supports_autodiff = supports_autodiff,
        supports_mass_matrix = false,
        supports_differential_vars_dense = true,
        noise_types = entry.noise_types,
    )
end

function _scimlbase_catalog_specs()
    specs = AlgorithmSpec[]
    has_ode_spec = isdefined(SciMLBase, :ODEAlgSpec)
    has_sde_spec = isdefined(SciMLBase, :SDEAlgSpec)
    (isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :AbstractAlgSpec) && (has_ode_spec || has_sde_spec)) || return specs
    seen_types = Set{Any}()
    seen_ids = Set{Symbol}()
    for m in methods(SciMLBase.alg_spec)
        T = _extract_spec_type(m)
        T === nothing && continue
        T in seen_types && continue
        push!(seen_types, T)
        raw = SciMLBase.alg_spec(T)
        raw === nothing && continue
        entries = raw isa SciMLBase.AbstractAlgSpec ? (raw,) : raw
        for entry in entries
            spec = if has_ode_spec && entry isa SciMLBase.ODEAlgSpec
                _spec_from_scimlbase(T, entry)
            elseif has_sde_spec && entry isa SciMLBase.SDEAlgSpec
                isempty(entry.noise_types) && continue
                _spec_from_scimlbase_sde(T, entry)
            else
                continue
            end
            spec.id in seen_ids && continue
            push!(seen_ids, spec.id)
            push!(specs, spec)
        end
    end
    sort!(specs; by = s -> (get(_COVERAGE_ORDER, s.coverage, 99), s.provider, s.id))
    return specs
end


"""
    default_catalog(; env::Module = Main) -> AlgorithmCatalog

Construct the default [`AlgorithmCatalog`](@ref) combining built-in solver specifications
(from OrdinaryDiffEqCore when loaded), optional external solver specifications, and any
providers registered via [`register_catalog_provider!`](@ref).

Legacy fallback entries for external packages without co-located `SciMLBase.alg_spec`
definitions enforce conservative capability guards (for example, `ODEInterfaceDiffEq`
`radau`/`rodas` fallbacks require a materialized mass matrix and are skipped on non-unit
`UniformScaling` mass matrices). `SciMLBase.SDEAlgSpec` entries with empty `noise_types`
are skipped during discovery so unusable stochastic specs never abort unrelated plans.
"""
function default_catalog(; env::Module = Main)
    specs = _scimlbase_catalog_specs()
    seen_ids = Set(s.id for s in specs)
    providers = lock(_CATALOG_LOCK) do
        return copy(_CATALOG_PROVIDERS)
    end
    for s in _external_catalog_specs(env)
        s.id in seen_ids && continue
        push!(seen_ids, s.id)
        push!(specs, s)
    end
    for k in sort!(collect(keys(providers)))
        for s in providers[k](env)
            s.id in seen_ids && continue
            push!(seen_ids, s.id)
            push!(specs, s)
        end
    end
    return AlgorithmCatalog(specs)
end

const _COVERAGE_ORDER = Dict{Symbol, Int}(:core => 1, :recommended => 2, :comprehensive => 3)

"""
    catalog_specs(catalog::AlgorithmCatalog; domain = nothing, coverage = :comprehensive,
        external = :available, noise_type = nothing) -> Vector{AlgorithmSpec}

Filter an [`AlgorithmCatalog`](@ref) by `domain`, `coverage` level (`:core`,
`:recommended`, or `:comprehensive`), `external` policy (`:available`, `:only`, or
`:none`), and optional `noise_type`.
"""
function catalog_specs(
        catalog::AlgorithmCatalog;
        domain::Union{Nothing, Symbol} = nothing,
        coverage::Symbol = :comprehensive,
        external::Symbol = :available,
        noise_type::Union{Nothing, Symbol} = nothing,
    )
    haskey(_COVERAGE_ORDER, coverage) || throw(
        ArgumentError("Unknown coverage level :$coverage; expected :core, :recommended, or :comprehensive")
    )
    external in (:available, :only, :none) || throw(
        ArgumentError("Unknown external policy :$external; expected :available, :only, or :none")
    )
    max_level = _COVERAGE_ORDER[coverage]
    return filter(catalog.specs) do spec
        (domain === nothing || domain in spec.domains) || return false
        _COVERAGE_ORDER[spec.coverage] <= max_level || return false
        is_ext = !(spec.provider in (:ordinarydiffeq, :stochasticdiffeq))
        external === :none && is_ext && return false
        external === :only && !is_ext && return false
        (noise_type === nothing || noise_type in spec.noise_types) || return false
        return true
    end
end
