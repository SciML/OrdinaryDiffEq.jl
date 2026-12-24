module OrdinaryDiffEqCoreReactantExt

using DiffEqBase: DiffEqBase
using OrdinaryDiffEqCore: OrdinaryDiffEqCore, ODEIntegrator
using ReactantCore: promote_to_traced
# `TracedRNumber` has no public equivalent; methods for traced numbers dispatch on it.
using Reactant: TracedRNumber

const IEEEFloat = Union{Float16, Float32, Float64}
const ControllerFloat = Union{Float32, Float64}
const TracedODEIntegrator{T} = ODEIntegrator{A, I, U, D, TracedRNumber{T}} where {A, I, U, D}

function OrdinaryDiffEqCore.value_eps(x::TracedRNumber{T}) where {T <: IEEEFloat}
    a = abs(x)
    return max(min(nextfloat(a) - a, eps(floatmax(T))), floatmin(T))
end

function OrdinaryDiffEqCore.tstop_tolerance(x::TracedRNumber{T}) where {T <: IEEEFloat}
    a = abs(x)
    spacing = min(nextfloat(a) - a, eps(floatmax(T)))
    return ifelse(iszero(spacing), floatmin(T), 100 * spacing)
end

function OrdinaryDiffEqCore.dt_below_time_eps(
        dt::Union{T, TracedRNumber{T}}, t::TracedRNumber{T}
    ) where {T <: IEEEFloat}
    return isfinite(t) & (abs(promote_to_traced(dt)) <= OrdinaryDiffEqCore.value_eps(t))
end

function DiffEqBase.timedepentdtmin(integrator::TracedODEIntegrator{T}) where {T <: IEEEFloat}
    limit = promote_to_traced(integrator.opts.dtmin)
    return ifelse(
        isfinite(integrator.t) & !isnan(limit),
        max(OrdinaryDiffEqCore.value_eps(integrator.t), limit),
        T(NaN),
    )
end

function _controller_fastpower(
        x::TracedRNumber{T}, y::TracedRNumber{T}
    ) where {T <: ControllerFloat}
    return ifelse(isnan(x), ifelse(y >= zero(T), T(Inf), zero(T)), x^y)
end
OrdinaryDiffEqCore.controller_fastpower(
    x::TracedRNumber{T}, y::Union{T, TracedRNumber{T}}
) where {T <: ControllerFloat} = _controller_fastpower(x, promote_to_traced(y))
OrdinaryDiffEqCore.controller_fastpower(
    x::T, y::TracedRNumber{T}
) where {T <: ControllerFloat} = _controller_fastpower(promote_to_traced(x), y)

unsupported_float16() = throw(
    ArgumentError("Float16 step-size control is not supported inside Reactant compilation")
)
OrdinaryDiffEqCore.controller_fastpower(
    x::TracedRNumber{Float16}, y::Union{Float16, TracedRNumber{Float16}}
) = unsupported_float16()
OrdinaryDiffEqCore.controller_fastpower(x::Float16, y::TracedRNumber{Float16}) =
    unsupported_float16()

OrdinaryDiffEqCore.constvalue(::Type{<:TracedRNumber{T}}) where {T} = T

end
