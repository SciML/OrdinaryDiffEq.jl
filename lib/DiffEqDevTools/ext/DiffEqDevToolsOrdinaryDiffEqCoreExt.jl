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
end

end
