_is_sde_spec(spec::AlgorithmSpec) = !isempty(get(spec.extra, :noise_types, ())) || spec.provider === :stochasticdiffeq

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
        supports_differential_vars_dense = true,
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
