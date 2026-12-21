# Adams/BDF methods in Nordsieck forms
@doc generic_solver_docstring(
    """An adaptive 5th order fixed-leading coefficient Adams method in Nordsieck form.
    !!! warning "Experimental"
        `AN5` is experimental, the solver `VCABM` is generally preferred.
    """,
    "AN5",
    "Adaptive step size Adams explicit Method",
    "",
    "",
    ""
)
struct AN5 <: OrdinaryDiffEqAdaptiveAlgorithm end
"""
!!! warning "Experimental"

    `JVODE` is experimental, the solver `VCABM` is generally preferred.
"""
struct JVODE{bType, aType, qType} <: OrdinaryDiffEqAdamsVarOrderVarStepAlgorithm
    algorithm::Symbol
    bias1::bType
    bias2::bType
    bias3::bType
    addon::aType
    qmin::qType
    qmax::qType
    dt_deadband_min::qType
    dt_deadband_max::qType
end

function JVODE(
        algorithm = :Adams; bias1 = 6, bias2 = 6, bias3 = 10,
        addon = 1 // 10^6, qmin = float(1 / 5), qmax = float(10),
        dt_deadband_min = float(2 // 3), dt_deadband_max = float(3 // 2),
        qsteady_min = nothing, qsteady_max = nothing
    )
    # JVODE's old `qsteady_max` was also its CVODE-style growth threshold on
    # `dt_new / dt`, so it maps to both deadband edges; that threshold made
    # `qsteady_min` irrelevant.
    if qsteady_min !== nothing || qsteady_max !== nothing
        Base.depwarn("`qsteady_min` / `qsteady_max` are deprecated; use `dt_deadband_min` / `dt_deadband_max`.", :JVODE)
        if qsteady_max !== nothing
            dt_deadband_min, dt_deadband_max = inv(qsteady_max), qsteady_max
        end
    end
    qmin, qmax, dt_deadband_min, dt_deadband_max = promote(
        qmin, qmax, dt_deadband_min, dt_deadband_max
    )
    return JVODE(algorithm, bias1, bias2, bias3, addon, qmin, qmax, dt_deadband_min, dt_deadband_max)
end
"""
!!! warning "Experimental"

    `JVODE` is experimental, the solver `VCABM` is generally preferred.
"""
JVODE_Adams(; kwargs...) = JVODE(:Adams; kwargs...)
"""
!!! warning "Experimental"

    `JVODE` is experimental, the solver `FBDF` is generally preferred.
"""
JVODE_BDF(; kwargs...) = JVODE(:BDF; kwargs...)
