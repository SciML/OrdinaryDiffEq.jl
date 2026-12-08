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


function _simdrk_applicable(ctx)
    return (ctx.has_static_variant || !ctx.isinplace) ? true :
        (false, "SIMD RK requires out-of-place static problem")
end

SciMLBase.alg_benchmark_spec(::Type{<:MER5v2}) = (
    id = :mer5v2,
    name = "MER5v2",
    families = (:explicit_rk,),
    domains = (:nonstiff,),
    coverage = :comprehensive,
    tags = (:simd, :rhs_calls_unavailable),
    capabilities = (dense = false, static = true),
    applicable = _simdrk_applicable,
)

SciMLBase.alg_benchmark_spec(::Type{<:MER6v2}) = (
    id = :mer6v2,
    name = "MER6v2",
    families = (:explicit_rk,),
    domains = (:nonstiff,),
    coverage = :comprehensive,
    tags = (:simd, :rhs_calls_unavailable),
    capabilities = (dense = false, static = true),
    applicable = _simdrk_applicable,
)

SciMLBase.alg_benchmark_spec(::Type{<:RK6v4}) = (
    id = :rk6v4,
    name = "RK6v4",
    families = (:explicit_rk,),
    domains = (:nonstiff,),
    coverage = :comprehensive,
    tags = (:simd, :rhs_calls_unavailable),
    capabilities = (dense = false, static = true),
    applicable = _simdrk_applicable,
)
