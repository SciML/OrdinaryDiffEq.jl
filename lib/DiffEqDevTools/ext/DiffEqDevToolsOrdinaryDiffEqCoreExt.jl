module DiffEqDevToolsOrdinaryDiffEqCoreExt

import DiffEqDevTools
import OrdinaryDiffEqCore

const ODEC = OrdinaryDiffEqCore

const _MODULE_FAMILY_TAGS = Dict{Symbol, Tuple{Vararg{Symbol}}}(
    :OrdinaryDiffEqExplicitRK => (:explicit_rk,),
    :OrdinaryDiffEqTsit5 => (:explicit_rk,),
    :OrdinaryDiffEqVerner => (:explicit_rk,),
    :OrdinaryDiffEqLowOrderRK => (:explicit_rk,),
    :OrdinaryDiffEqHighOrderRK => (:explicit_rk,),
    :OrdinaryDiffEqFeagin => (:explicit_rk,),
    :OrdinaryDiffEqQPRK => (:explicit_rk,),
    :OrdinaryDiffEqPRK => (:explicit_rk,),
    :OrdinaryDiffEqSIMDRK => (:explicit_rk, :simd),
    :OrdinaryDiffEqLowStorageRK => (:low_storage_rk, :explicit_rk),
    :OrdinaryDiffEqSSPRK => (:ssprk, :explicit_rk),
    :OrdinaryDiffEqStabilizedRK => (:stabilized_rk,),
    :OrdinaryDiffEqStabilizedIRK => (:stabilized_rk,),
    :OrdinaryDiffEqSymplecticRK => (:symplectic,),
    :OrdinaryDiffEqRKN => (:rkn,),
    :OrdinaryDiffEqExtrapolation => (:extrapolation,),
    :OrdinaryDiffEqBDF => (:bdf, :multistep),
    :OrdinaryDiffEqNordsieck => (:multistep,),
    :OrdinaryDiffEqAdamsBashforthMoulton => (:adams, :multistep),
    :OrdinaryDiffEqIMEXMultistep => (:imex, :multistep),
    :OrdinaryDiffEqSDIRK => (:sdirk,),
    :OrdinaryDiffEqPDIRK => (:sdirk,),
    :OrdinaryDiffEqSDC => (:sdc,),
    :OrdinaryDiffEqTaylorSeries => (:taylor,),
    :OrdinaryDiffEqTaylorSeriesImplicit => (:taylor,),
    :OrdinaryDiffEqMultirate => (:multirate,),
    :OrdinaryDiffEqMultirateImplicit => (:multirate,),
    :OrdinaryDiffEqLinear => (:linear,),
    :OrdinaryDiffEqAMF => (:amf,),
    :OrdinaryDiffEqFIRK => (:firk,),
    :OrdinaryDiffEqRosenbrock => (:rosenbrock,),
    :OrdinaryDiffEqExponentialRK => (:exponential,),
)

function DiffEqDevTools.preset_algorithm_tags(
        alg::Union{
            ODEC.OrdinaryDiffEqAlgorithm,
            ODEC.DAEAlgorithm,
            ODEC.StochasticDiffEqAlgorithm,
            ODEC.StochasticDiffEqRODEAlgorithm,
        }
    )
    tags = Symbol[]

    if alg isa ODEC.DAEAlgorithm
        append!(tags, (:dae, :implicit, :ordinarydiffeq))
    elseif alg isa ODEC.OrdinaryDiffEqAlgorithm
        push!(tags, ODEC.isimplicit(alg) ? :implicit : :explicit)
        push!(tags, :ordinarydiffeq)
    elseif alg isa ODEC.StochasticDiffEqAlgorithm
        push!(tags, :sde)
    else
        push!(tags, :rode)
    end

    mod_name = nameof(parentmodule(typeof(alg)))
    append!(tags, get(_MODULE_FAMILY_TAGS, mod_name, ()))

    alg isa ODEC.RosenbrockAlgorithm && push!(tags, :rosenbrock)
    alg isa ODEC.ExponentialAlgorithm && push!(tags, :exponential)
    alg isa ODEC.PartitionedAlgorithm && push!(tags, :partitioned)
    alg isa ODEC.OrdinaryDiffEqCompositeAlgorithm && push!(tags, :composite)
    if alg isa ODEC.OrdinaryDiffEqAdamsVarOrderVarStepAlgorithm
        append!(tags, (:adams, :variable_order, :multistep))
    end

    applicable(ODEC.isfirk, alg) && ODEC.isfirk(alg) && push!(tags, :firk)
    if applicable(ODEC.isesdirk, alg) && ODEC.isesdirk(alg)
        append!(tags, (:sdirk, :esdirk))
    end
    applicable(ODEC.issplit, alg) && ODEC.issplit(alg) && push!(tags, :split)
    applicable(ODEC.ismultistep, alg) && ODEC.ismultistep(alg) &&
        push!(tags, :multistep)

    return unique!(tags)
    function __init__()
        DiffEqDevTools.register_catalog_provider!(:ordinarydiffeq, _ordinarydiffeq_catalog_specs)
        return nothing
    end

end

function _ode_spec(
        env::Module;
        id::Symbol,
        name::String = String(id),
        pkg_sym::Symbol,
        alg_sym::Symbol,
        families::Tuple{Vararg{Symbol}},
        domains::Tuple{Vararg{Symbol}},
        coverage::Symbol,
        roles::Tuple{Vararg{Symbol}} = (),
        tags::Tuple{Vararg{Symbol}} = (),
        kwargs::NamedTuple = NamedTuple(),
        supports_dense::Bool = true,
        supports_static::Bool = false,
        supports_autodiff::Bool = false,
        applicable = nothing,
    )
    return DiffEqDevTools._optional_symbol_spec(
        env;
        id,
        name,
        pkg_sym,
        alg_sym,
        provider = :ordinarydiffeq,
        families,
        domains,
        coverage,
        roles,
        tags,
        kwargs_fn = (_ctx, _e) -> kwargs,
        applicable,
        supports_dense,
        supports_static,
        supports_autodiff,
    )
    function __init__()
        DiffEqDevTools.register_catalog_provider!(:ordinarydiffeq, _ordinarydiffeq_catalog_specs)
        return nothing
    end

end

function _ordinarydiffeq_catalog_specs(env::Module)
    return DiffEqDevTools.AlgorithmSpec[
        # NonstiffODE
        _ode_spec(
            env;
            id = :dp5,
            name = "DP5",
            pkg_sym = :OrdinaryDiffEqLowOrderRK,
            alg_sym = :DP5,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :core,
            roles = (:reference,),
            supports_dense = true,
        ),
        _ode_spec(
            env;
            id = :tsit5,
            name = "Tsit5",
            pkg_sym = :OrdinaryDiffEqTsit5,
            alg_sym = :Tsit5,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :core,
            roles = (:recommended, :reference),
            supports_dense = true,
            supports_static = true,
        ),
        _ode_spec(
            env;
            id = :bs5,
            name = "BS5",
            pkg_sym = :OrdinaryDiffEqHighOrderRK,
            alg_sym = :BS5,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :recommended,
            supports_dense = true,
        ),
        _ode_spec(
            env;
            id = :vern6,
            name = "Vern6",
            pkg_sym = :OrdinaryDiffEqVerner,
            alg_sym = :Vern6,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :recommended,
            roles = (:reference,),
            supports_dense = true,
            supports_static = true,
        ),
        _ode_spec(
            env;
            id = :dp8,
            name = "DP8",
            pkg_sym = :OrdinaryDiffEqHighOrderRK,
            alg_sym = :DP8,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :recommended,
            supports_dense = true,
        ),
        _ode_spec(
            env;
            id = :vern7,
            name = "Vern7",
            pkg_sym = :OrdinaryDiffEqVerner,
            alg_sym = :Vern7,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :core,
            roles = (:recommended, :reference),
            supports_dense = true,
            supports_static = true,
        ),
        _ode_spec(
            env;
            id = :vern8,
            name = "Vern8",
            pkg_sym = :OrdinaryDiffEqVerner,
            alg_sym = :Vern8,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :recommended,
            supports_dense = true,
            supports_static = true,
        ),
        _ode_spec(
            env;
            id = :vern9,
            name = "Vern9",
            pkg_sym = :OrdinaryDiffEqVerner,
            alg_sym = :Vern9,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :core,
            roles = (:reference,),
            supports_dense = true,
            supports_static = true,
        ),
        _ode_spec(
            env;
            id = :vcabm,
            name = "VCABM",
            pkg_sym = :OrdinaryDiffEqAdamsBashforthMoulton,
            alg_sym = :VCABM,
            families = (:adams, :multistep),
            domains = (:nonstiff,),
            coverage = :recommended,
            supports_dense = true,
            supports_static = true,
        ),
        _ode_spec(
            env;
            id = :aitken_neville,
            name = "AitkenNeville",
            pkg_sym = :OrdinaryDiffEqExtrapolation,
            alg_sym = :AitkenNeville,
            families = (:extrapolation,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            kwargs = (min_order = 1, max_order = 9, init_order = 4, threading = true),
            supports_dense = true,
        ),
        _ode_spec(
            env;
            id = :extrapolation_deuflhard,
            name = "ExtrapolationMidpointDeuflhard",
            pkg_sym = :OrdinaryDiffEqExtrapolation,
            alg_sym = :ExtrapolationMidpointDeuflhard,
            families = (:extrapolation,),
            domains = (:nonstiff,),
            coverage = :recommended,
            kwargs = (min_order = 1, max_order = 9, init_order = 4, threading = true),
            supports_dense = true,
        ),
        _ode_spec(
            env;
            id = :extrapolation_hairerwanner,
            name = "ExtrapolationMidpointHairerWanner",
            pkg_sym = :OrdinaryDiffEqExtrapolation,
            alg_sym = :ExtrapolationMidpointHairerWanner,
            families = (:extrapolation,),
            domains = (:nonstiff,),
            coverage = :recommended,
            kwargs = (min_order = 2, max_order = 11, init_order = 4, threading = true),
            supports_dense = true,
        ),
        _ode_spec(
            env;
            id = :mer5v2,
            name = "MER5v2",
            pkg_sym = :OrdinaryDiffEqSIMDRK,
            alg_sym = :MER5v2,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:simd, :rhs_calls_unavailable),
            supports_dense = false,
            supports_static = true,
            applicable = (ctx, _e) -> ctx.has_static_variant || !ctx.isinplace ? true :
                (false, "SIMD RK requires out-of-place static problem"),
        ),
        _ode_spec(
            env;
            id = :mer6v2,
            name = "MER6v2",
            pkg_sym = :OrdinaryDiffEqSIMDRK,
            alg_sym = :MER6v2,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:simd, :rhs_calls_unavailable),
            supports_dense = false,
            supports_static = true,
            applicable = (ctx, _e) -> ctx.has_static_variant || !ctx.isinplace ? true :
                (false, "SIMD RK requires out-of-place static problem"),
        ),
        _ode_spec(
            env;
            id = :rk6v4,
            name = "RK6v4",
            pkg_sym = :OrdinaryDiffEqSIMDRK,
            alg_sym = :RK6v4,
            families = (:explicit_rk,),
            domains = (:nonstiff,),
            coverage = :comprehensive,
            tags = (:simd, :rhs_calls_unavailable),
            supports_dense = false,
            supports_static = true,
            applicable = (ctx, _e) -> ctx.has_static_variant || !ctx.isinplace ? true :
                (false, "SIMD RK requires out-of-place static problem"),
        ),
        # StiffODE
        _ode_spec(
            env;
            id = :rosenbrock23,
            name = "Rosenbrock23",
            pkg_sym = :OrdinaryDiffEqRosenbrock,
            alg_sym = :Rosenbrock23,
            families = (:rosenbrock,),
            domains = (:stiff,),
            coverage = :core,
            roles = (:reference,),
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :rodas4p,
            name = "Rodas4P",
            pkg_sym = :OrdinaryDiffEqRosenbrock,
            alg_sym = :Rodas4P,
            families = (:rosenbrock,),
            domains = (:stiff,),
            coverage = :recommended,
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :rodas5p,
            name = "Rodas5P",
            pkg_sym = :OrdinaryDiffEqRosenbrock,
            alg_sym = :Rodas5P,
            families = (:rosenbrock,),
            domains = (:stiff,),
            coverage = :core,
            roles = (:recommended, :reference),
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :trbdf2,
            name = "TRBDF2",
            pkg_sym = :OrdinaryDiffEqSDIRK,
            alg_sym = :TRBDF2,
            families = (:sdirk, :esdirk),
            domains = (:stiff,),
            coverage = :core,
            roles = (:reference,),
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :kencarp4,
            name = "KenCarp4",
            pkg_sym = :OrdinaryDiffEqSDIRK,
            alg_sym = :KenCarp4,
            families = (:sdirk, :esdirk),
            domains = (:stiff,),
            coverage = :recommended,
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :kencarp47,
            name = "KenCarp47",
            pkg_sym = :OrdinaryDiffEqSDIRK,
            alg_sym = :KenCarp47,
            families = (:sdirk, :esdirk),
            domains = (:stiff,),
            coverage = :comprehensive,
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :kvaerno5,
            name = "Kvaerno5",
            pkg_sym = :OrdinaryDiffEqSDIRK,
            alg_sym = :Kvaerno5,
            families = (:sdirk, :esdirk),
            domains = (:stiff,),
            coverage = :comprehensive,
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :qndf,
            name = "QNDF",
            pkg_sym = :OrdinaryDiffEqBDF,
            alg_sym = :QNDF,
            families = (:bdf, :multistep),
            domains = (:stiff,),
            coverage = :recommended,
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :fbdf,
            name = "FBDF",
            pkg_sym = :OrdinaryDiffEqBDF,
            alg_sym = :FBDF,
            families = (:bdf, :multistep),
            domains = (:stiff,),
            coverage = :core,
            roles = (:recommended, :reference),
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :radauiia5,
            name = "RadauIIA5",
            pkg_sym = :OrdinaryDiffEqFIRK,
            alg_sym = :RadauIIA5,
            families = (:firk,),
            domains = (:stiff,),
            coverage = :core,
            roles = (:recommended,),
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :implicit_euler_extrapolation,
            name = "ImplicitEulerExtrapolation",
            pkg_sym = :OrdinaryDiffEqExtrapolation,
            alg_sym = :ImplicitEulerExtrapolation,
            families = (:extrapolation,),
            domains = (:stiff,),
            coverage = :comprehensive,
            supports_dense = true,
            supports_autodiff = true,
        ),
        _ode_spec(
            env;
            id = :rock2,
            name = "ROCK2",
            pkg_sym = :OrdinaryDiffEqStabilizedRK,
            alg_sym = :ROCK2,
            families = (:stabilized_rk,),
            domains = (:stiff,),
            coverage = :comprehensive,
            supports_dense = true,
            applicable = (ctx, _e) -> !ctx.has_mass_matrix ? true :
                (false, "ROCK2 does not support mass matrices"),
        ),
    ]
    function __init__()
        DiffEqDevTools.register_catalog_provider!(:ordinarydiffeq, _ordinarydiffeq_catalog_specs)
        return nothing
    end

end

function __init__()
    DiffEqDevTools.register_catalog_provider!(:ordinarydiffeq, _ordinarydiffeq_catalog_specs)
    return nothing
end

end
