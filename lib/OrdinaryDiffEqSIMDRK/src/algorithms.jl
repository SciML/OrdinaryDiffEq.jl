"""
    MER5v2(; stage_limiter! = trivial_limiter!, step_limiter! = trivial_limiter!, thread = Serial())

Fifth-order explicit Runge-Kutta method optimized for SIMD execution.

Only out-of-place problems are supported: use a scalar problem or an `ODEProblem` whose
derivative function has the form `f(u, p, t)`. In-place derivative functions of the form
`f!(du, u, p, t)` do not have a cache implementation.

# Keywords

  - `step_limiter!`: deprecated algorithm-level step limiter. Prefer the `step_limiter`
    keyword to `solve` or `init`.
  - `stage_limiter!`: deprecated constructor field retained for compatibility; these
    methods do not apply stage limiters.
  - `thread`: FastBroadcast threading mode.
"""
struct MER5v2{StageLimiter, StepLimiter, Thread} <: OrdinaryDiffEqAdaptiveAlgorithm
    stage_limiter!::StageLimiter
    step_limiter!::StepLimiter
    thread::Thread
end

function MER5v2(;
        stage_limiter! = trivial_limiter!, step_limiter! = trivial_limiter!,
        thread = Serial()
    )
    return MER5v2{typeof(stage_limiter!), typeof(step_limiter!), typeof(thread)}(
        stage_limiter!,
        step_limiter!,
        thread
    )
end


"""
    MER6v2(; stage_limiter! = trivial_limiter!, step_limiter! = trivial_limiter!, thread = Serial())

Sixth-order explicit Runge-Kutta method optimized for SIMD execution.

Only out-of-place problems are supported: use a scalar problem or an `ODEProblem` whose
derivative function has the form `f(u, p, t)`. In-place derivative functions of the form
`f!(du, u, p, t)` do not have a cache implementation.

# Keywords

  - `step_limiter!`: deprecated algorithm-level step limiter. Prefer the `step_limiter`
    keyword to `solve` or `init`.
  - `stage_limiter!`: deprecated constructor field retained for compatibility; these
    methods do not apply stage limiters.
  - `thread`: FastBroadcast threading mode.
"""
struct MER6v2{StageLimiter, StepLimiter, Thread} <: OrdinaryDiffEqAdaptiveAlgorithm
    stage_limiter!::StageLimiter
    step_limiter!::StepLimiter
    thread::Thread
end

function MER6v2(;
        stage_limiter! = trivial_limiter!, step_limiter! = trivial_limiter!,
        thread = Serial()
    )
    return MER6v2{typeof(stage_limiter!), typeof(step_limiter!), typeof(thread)}(
        stage_limiter!,
        step_limiter!,
        thread
    )
end


"""
    RK6v4(; stage_limiter! = trivial_limiter!, step_limiter! = trivial_limiter!, thread = Serial())

Sixth-order explicit Runge-Kutta method optimized for SIMD execution.

Only out-of-place problems are supported: use a scalar problem or an `ODEProblem` whose
derivative function has the form `f(u, p, t)`. In-place derivative functions of the form
`f!(du, u, p, t)` do not have a cache implementation.

# Keywords

  - `step_limiter!`: deprecated algorithm-level step limiter. Prefer the `step_limiter`
    keyword to `solve` or `init`.
  - `stage_limiter!`: deprecated constructor field retained for compatibility; these
    methods do not apply stage limiters.
  - `thread`: FastBroadcast threading mode.
"""
struct RK6v4{StageLimiter, StepLimiter, Thread} <: OrdinaryDiffEqAdaptiveAlgorithm
    stage_limiter!::StageLimiter
    step_limiter!::StepLimiter
    thread::Thread
end

function RK6v4(;
        stage_limiter! = trivial_limiter!, step_limiter! = trivial_limiter!,
        thread = Serial()
    )
    return RK6v4{typeof(stage_limiter!), typeof(step_limiter!), typeof(thread)}(
        stage_limiter!,
        step_limiter!,
        thread
    )
end


function Base.show(io::IO, alg::Union{MER5v2, MER6v2, RK6v4})
    return print(
        io, "$(nameof(typeof(alg)))(stage_limiter! = ", alg.stage_limiter!,
        ", step_limiter! = ", alg.step_limiter!,
        ", thread = ", alg.thread, ")"
    )
end

OrdinaryDiffEqCore.alg_order(alg::MER5v2) = 5
OrdinaryDiffEqCore.alg_order(alg::MER6v2) = 6
OrdinaryDiffEqCore.alg_order(alg::RK6v4) = 6


if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :ODEAlgSpec)
    SciMLBase.alg_spec(::Type{<:MER5v2}) = SciMLBase.ODEAlgSpec(
        id = :mer5v2,
        name = "MER5v2",
        families = (:explicit_rk,),
        domains = (:nonstiff,),
        coverage = :comprehensive,
        tags = (:simd, :rhs_calls_unavailable),
        dense = false,
        inplace = false,
        static = true,
    )

    SciMLBase.alg_spec(::Type{<:MER6v2}) = SciMLBase.ODEAlgSpec(
        id = :mer6v2,
        name = "MER6v2",
        families = (:explicit_rk,),
        domains = (:nonstiff,),
        coverage = :comprehensive,
        tags = (:simd, :rhs_calls_unavailable),
        dense = false,
        inplace = false,
        static = true,
    )

    SciMLBase.alg_spec(::Type{<:RK6v4}) = SciMLBase.ODEAlgSpec(
        id = :rk6v4,
        name = "RK6v4",
        families = (:explicit_rk,),
        domains = (:nonstiff,),
        coverage = :comprehensive,
        tags = (:simd, :rhs_calls_unavailable),
        dense = false,
        inplace = false,
        static = true,
    )
end
