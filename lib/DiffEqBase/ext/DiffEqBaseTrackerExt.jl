module DiffEqBaseTrackerExt

import DiffEqBase
import Tracker
import RecursiveArrayTools
import SciMLBase: AbstractDEProblem, value
import SciMLBase

# Error estimates and step sizes are computed from values, unless time is tracked
@inline DiffEqBase.stepcontrol_value(x::Tracker.TrackedReal, t) = value(x)
@inline DiffEqBase.stepcontrol_value(x::Tracker.TrackedArray, t) = value(x)
@inline function DiffEqBase.stepcontrol_value(x::AbstractArray{<:Tracker.TrackedReal}, t)
    return map(value, x)
end
@inline DiffEqBase.stepcontrol_value(x::Tracker.TrackedReal, ::Tracker.TrackedReal) = x
@inline DiffEqBase.stepcontrol_value(x::Tracker.TrackedArray, ::Tracker.TrackedReal) = x
@inline function DiffEqBase.stepcontrol_value(
        x::AbstractArray{<:Tracker.TrackedReal}, ::Tracker.TrackedReal
    )
    return x
end

# Support adaptive with non-tracked time
@inline function DiffEqBase.ODE_DEFAULT_NORM(u::Tracker.TrackedArray, t)
    return sqrt(sum(abs2, value(u)) / length(u))
end
@inline function DiffEqBase.ODE_DEFAULT_NORM(
        u::AbstractArray{<:Tracker.TrackedReal, N},
        t
    ) where {N}
    return sqrt(sum(x -> abs2(value(x)), u) / max(length(u), 1))
end
@inline function DiffEqBase.ODE_DEFAULT_NORM(
        u::Array{<:Tracker.TrackedReal, N},
        t
    ) where {N}
    return sqrt(sum(x -> abs2(value(x)), u) / max(length(u), 1))
end
@inline DiffEqBase.ODE_DEFAULT_NORM(u::Tracker.TrackedReal, t) = abs(value(u))

# Support TrackedReal time, don't drop tracking on the adaptivity there
@inline function DiffEqBase.ODE_DEFAULT_NORM(
        u::Tracker.TrackedArray,
        t::Tracker.TrackedReal
    )
    return sqrt(sum(abs2, u) / length(u))
end
@inline function DiffEqBase.ODE_DEFAULT_NORM(
        u::AbstractArray{<:Tracker.TrackedReal, N},
        t::Tracker.TrackedReal
    ) where {N}
    return sqrt(sum(abs2, u) / max(length(u), 1))
end
@inline function DiffEqBase.ODE_DEFAULT_NORM(
        u::Array{<:Tracker.TrackedReal, N},
        t::Tracker.TrackedReal
    ) where {N}
    return sqrt(sum(abs2, u) / max(length(u), 1))
end
@inline DiffEqBase.ODE_DEFAULT_NORM(u::Tracker.TrackedReal, t::Tracker.TrackedReal) = abs(u)

function DiffEqBase.solve_up(
        prob::AbstractDEProblem,
        sensealg::Union{
            SciMLBase.AbstractOverloadingSensitivityAlgorithm,
            Nothing,
        }, u0::Tracker.TrackedArray,
        p::Tracker.TrackedArray, args...; kwargs...
    )
    return Tracker.track(DiffEqBase.solve_up, prob, sensealg, u0, p, args...; kwargs...)
end

function DiffEqBase.solve_up(
        prob::AbstractDEProblem,
        sensealg::Union{
            SciMLBase.AbstractOverloadingSensitivityAlgorithm,
            Nothing,
        }, u0::Tracker.TrackedArray, p, args...;
        kwargs...
    )
    return Tracker.track(DiffEqBase.solve_up, prob, sensealg, u0, p, args...; kwargs...)
end

function DiffEqBase.solve_up(
        prob::AbstractDEProblem,
        sensealg::Union{
            SciMLBase.AbstractOverloadingSensitivityAlgorithm,
            Nothing,
        }, u0, p::Tracker.TrackedArray, args...;
        kwargs...
    )
    return Tracker.track(DiffEqBase.solve_up, prob, sensealg, u0, p, args...; kwargs...)
end

Tracker.@grad function DiffEqBase.solve_up(
        prob,
        sensealg::Union{
            Nothing,
            SciMLBase.AbstractOverloadingSensitivityAlgorithm,
        },
        u0, p, args...;
        kwargs...
    )
    sol,
        pb_f = DiffEqBase._solve_adjoint(
        prob, sensealg, Tracker.data(u0), Tracker.data(p),
        SciMLBase.TrackerOriginator(), args...; kwargs...
    )

    # In RecursiveArrayTools v4 `AbstractVectorOfArray <: AbstractArray`, so
    # the `sol isa AbstractArray` branch below now matches ODESolution and
    # returns the nested `Vector{Vector{Float64}}` in `sol.u`. Downstream
    # `sum(solve(...))` then reduces the outer vector element-wise and Tracker
    # errors with "Function output is not scalar". Return the wrapper itself
    # for AbstractVectorOfArray so the caller's reduction goes through the
    # RAT v4 AbstractArray interface and produces a scalar as before.
    if sol isa RecursiveArrayTools.AbstractVectorOfArray
        return sol, pb_f
    end
    if sol isa AbstractArray
        !hasfield(typeof(sol), :u) && return sol, pb_f # being safe here
        return sol.u, pb_f # AbstractNoTimeSolution isa AbstractArray
    end
    return sol, pb_f
end

end
