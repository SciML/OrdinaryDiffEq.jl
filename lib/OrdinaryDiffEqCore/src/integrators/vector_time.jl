"""
    BatchTime(values)
    BatchStep(values, origin, next_t)

A vector of physical times or step sizes with one entry per trajectory. The
`values` field holds the vector. Broadcast expressions inside `BatchState` /
`BatchVec` unwrap `BatchTime` to `transpose(values)` so it scales columns of a
batched state matrix, while plain array broadcasts (such as `zero(tab.C) .* dt`)
treat `BatchTime` as a scalar element.

When `is_step` is `true` (constructed via `BatchStep`), `t + dt` and
`muladd(1, dt, t)` return `BatchTime(next_t)` directly whenever `t.values === origin`,
eliminating endpoint overshoot without per-solver modifications.
"""
struct BatchTime{V <: AbstractVector}
    values::V
    origin::V
    next_t::V
    is_step::Bool
end

BatchTime(values::V) where {V <: AbstractVector} = BatchTime{V}(values, values, values, false)
"""
    BatchStep(values, origin, next_t)

Construct a step-size [`BatchTime`](@ref) associated with origin time vector
`origin` and clipped trial endpoint `next_t`, so `t + dt` and `muladd(1, dt, t)`
return `BatchTime(next_t)` without endpoint overshoot.
"""
BatchStep(values::V, origin::V, next_t::V) where {V <: AbstractVector} = BatchTime{V}(values, origin, next_t, true)

Base.broadcastable(t::BatchTime) = Ref(t)
Base.eltype(::Type{BatchTime{V}}) where {V} = eltype(V)
Base.eltype(t::BatchTime) = eltype(t.values)
Base.one(t::BatchTime) = one(eltype(t.values))
Base.oneunit(t::BatchTime) = oneunit(eltype(t.values))
Base.zero(t::BatchTime) = BatchTime(zero(t.values))
Base.float(t::BatchTime) = BatchTime(float.(t.values))
Base.real(t::BatchTime) = t
Base.abs(t::BatchTime) = BatchTime(abs.(t.values))
Base.sign(t::BatchTime) = BatchTime(sign.(t.values))
Base.oftype(t::BatchTime, x::Real) = BatchTime(fill!(similar(t.values), x))
Base.isnan(t::BatchTime) = any(isnan, t.values)
Base.isfinite(t::BatchTime) = all(isfinite, t.values)
Base.iszero(t::BatchTime) = all(iszero, t.values)
Base.:(==)(x::BatchTime, y::BatchTime) = x.values == y.values
Base.isapprox(x::BatchTime, y::BatchTime; kwargs...) = isapprox(x.values, y.values; kwargs...)
Base.convert(::Type{BatchTime{V}}, t::BatchTime{V}) where {V} = t
Base.promote_rule(::Type{BatchTime{V}}, ::Type{<:Real}) where {V} = BatchTime{V}
constvalue(t::BatchTime) = t

@inline function Base.inv(t::BatchTime)
    z = zero(eltype(t.values))
    return BatchTime(ifelse.(iszero.(t.values), z, inv.(t.values)))
end

@inline function Base.:*(c::Real, t::BatchTime)
    if isone(c) && t.is_step
        return BatchTime(c .* t.values, t.origin, t.next_t, true)
    end
    return BatchTime(c .* t.values)
end
@inline Base.:*(t::BatchTime, c::Real) = c * t
@inline Base.:*(x::BatchTime, y::BatchTime) = BatchTime(x.values .* y.values)
@inline Base.:/(t::BatchTime, c::Real) = BatchTime(t.values ./ c)
@inline Base.:/(c::Real, t::BatchTime) = c * inv(t)
@inline Base.:/(x::BatchTime, y::BatchTime) = BatchTime(x.values .* inv(y).values)
@inline Base.:-(t::BatchTime) = BatchTime(.-t.values)
@inline Base.:-(x::BatchTime, y::BatchTime) = BatchTime(x.values .- y.values)
@inline Base.:+(t::BatchTime, c::Real) = BatchTime(t.values .+ c)
@inline Base.:+(c::Real, t::BatchTime) = t + c
@inline Base.:-(t::BatchTime, c::Real) = BatchTime(t.values .- c)
@inline Base.:-(c::Real, t::BatchTime) = BatchTime(c .- t.values)

Base.:^(t::BatchTime, n::Integer) = BatchTime(t.values .^ n)
Base.:^(t::BatchTime, p::Real) = BatchTime(t.values .^ p)
Base.sqrt(t::BatchTime) = BatchTime(sqrt.(t.values))
Base.eps(t::BatchTime) = BatchTime(eps.(t.values))
@inline function Base.:+(t::BatchTime, dt::BatchTime)
    if dt.is_step && !t.is_step && t.values === dt.origin
        return BatchTime(dt.next_t)
    elseif t.is_step && !dt.is_step && dt.values === t.origin
        return BatchTime(t.next_t)
    end
    return BatchTime(t.values .+ dt.values)
end

@inline function Base.muladd(c::Real, dt::BatchTime, t::BatchTime)
    if isone(c) && dt.is_step && !t.is_step && t.values === dt.origin
        return BatchTime(dt.next_t)
    end
    return BatchTime(muladd.(c, dt.values, t.values))
end
@inline Base.muladd(dt::BatchTime, c::Real, t::BatchTime) = muladd(c, dt, t)

"""
    BatchState(data::AbstractMatrix)

Column-batched ODE state matrix wrapper that routes broadcasts containing
`BatchTime` scalars into column-aligned array broadcasts while keeping standard
`AbstractMatrix` indexing and storage.
"""
struct BatchState{T, M <: AbstractMatrix{T}} <: AbstractMatrix{T}
    data::M
end

BatchState(s::BatchState) = s

"""
    BatchVec(data::AbstractMatrix)

1D flattened view of a `BatchState` returned by `SciMLBase._vec(::BatchState)`
so linear solver buffers and column-aligned broadcasts over `_vec(k)` still
preserve the `(n_state, n_batch)` column structure.
"""
struct BatchVec{T, M <: AbstractMatrix{T}} <: AbstractVector{T}
    data::M
end

Base.parent(s::BatchState) = s.data
Base.size(s::BatchState) = size(s.data)
Base.axes(s::BatchState) = axes(s.data)
Base.IndexStyle(::Type{BatchState{T, M}}) where {T, M} = Base.IndexStyle(M)
@inline Base.getindex(s::BatchState, i::Int) = getindex(s.data, i)
@inline Base.getindex(s::BatchState, i::Int, j::Int) = getindex(s.data, i, j)
@inline Base.getindex(s::BatchState, I...) = getindex(s.data, I...)
@inline Base.setindex!(s::BatchState, v, i::Int) = (setindex!(s.data, v, i); s)
@inline Base.setindex!(s::BatchState, v, i::Int, j::Int) = (setindex!(s.data, v, i, j); s)
@inline Base.setindex!(s::BatchState, v, I...) = (setindex!(s.data, v, I...); s)
Base.copy(s::BatchState) = BatchState(copy(s.data))
Base.zero(s::BatchState) = BatchState(zero(s.data))
Base.fill!(s::BatchState, v) = (fill!(s.data, v); s)
Base.copyto!(dst::BatchState, src::BatchState) = (copyto!(dst.data, src.data); dst)
Base.copyto!(dst::BatchState, src::Matrix) = (copyto!(dst.data, src); dst)
Base.copyto!(dst::Matrix, src::BatchState) = copyto!(dst, src.data)
Base.similar(s::BatchState) = BatchState(similar(s.data))
Base.similar(s::BatchState, ::Type{S}) where {S} = BatchState(similar(s.data, S))
function Base.similar(s::BatchState, ::Type{S}, dims::Dims) where {S}
    return length(dims) == 2 && dims == size(s.data) ? BatchState(similar(s.data, S, dims)) :
        similar(s.data, S, dims)
end
LinearAlgebra.rmul!(s::BatchState, x::Number) = (LinearAlgebra.rmul!(s.data, x); s)
LinearAlgebra.rmul!(s::BatchState, x::BatchTime) = (s.data .*= transpose(x.values); s)
ArrayInterface.ismutable(::Type{<:BatchState}) = true
Adapt.adapt_structure(to, s::BatchState) = BatchState(Adapt.adapt_structure(to, s.data))
Base.Array(s::BatchState) = Array(s.data)

Base.parent(v::BatchVec) = v.data
Base.size(v::BatchVec) = (length(v.data),)
Base.axes(v::BatchVec) = (Base.OneTo(length(v.data)),)
@inline Base.getindex(v::BatchVec, i::Int) = getindex(v.data, i)
@inline Base.setindex!(v::BatchVec, val, i::Int) = (setindex!(v.data, val, i); v)
Base.copy(v::BatchVec) = BatchVec(copy(v.data))
Base.zero(v::BatchVec) = BatchVec(zero(v.data))
Base.fill!(v::BatchVec, val) = (fill!(v.data, val); v)
Base.similar(v::BatchVec) = BatchVec(similar(v.data))
Base.similar(v::BatchVec, ::Type{S}) where {S} = BatchVec(similar(v.data, S))
function Base.similar(v::BatchVec, ::Type{S}, dims::Dims) where {S}
    return length(dims) == 1 && dims[1] == length(v.data) ? BatchVec(similar(v.data, S)) :
        similar(v.data, S, dims)
end
Base.copyto!(dst::BatchVec, src::BatchVec) = (copyto!(dst.data, src.data); dst)
Base.copyto!(dst::BatchVec, src::Vector) = (copyto!(vec(dst.data), src); dst)
Base.copyto!(dst::Vector, src::BatchVec) = copyto!(dst, vec(src.data))
LinearAlgebra.rmul!(v::BatchVec, x::Number) = (LinearAlgebra.rmul!(v.data, x); v)
LinearAlgebra.rmul!(v::BatchVec, x::BatchTime) = (v.data .*= transpose(x.values); v)
ArrayInterface.ismutable(::Type{<:BatchVec}) = true
Adapt.adapt_structure(to, v::BatchVec) = BatchVec(Adapt.adapt_structure(to, v.data))
Base.Array(v::BatchVec) = Array(vec(v.data))

_vec(s::BatchState) = BatchVec(s.data)
function _reshape(v::BatchVec, dims::Dims)
    return dims == size(v.data) ? BatchState(v.data) : reshape(vec(v.data), dims)
end

@inline Base.:*(t::BatchTime, s::BatchState) = BatchState(s.data .* transpose(t.values))
@inline Base.:*(s::BatchState, t::BatchTime) = t * s
@inline Base.:/(s::BatchState, t::BatchTime) = BatchState(s.data .* transpose(inv(t).values))
@inline Base.:*(t::BatchTime, A::AbstractMatrix) = A .* transpose(t.values)
@inline Base.:*(A::AbstractMatrix, t::BatchTime) = A .* transpose(t.values)
@inline Base.:/(A::AbstractMatrix, t::BatchTime) = A .* transpose(inv(t).values)
@inline Base.:*(t::BatchTime, v::BatchVec) = BatchVec(v.data .* transpose(t.values))
@inline Base.:*(v::BatchVec, t::BatchTime) = t * v
@inline Base.:/(v::BatchVec, t::BatchTime) = BatchVec(v.data .* transpose(inv(t).values))

# Broadcast styles for BatchState (2D) and BatchVec (1D).
# Because neither subtypes DefaultArrayStyle, FastBroadcast automatically routes `@..`
# through Base.Broadcast.materialize! -> copyto! / copy without modifying FastBroadcast.
struct BatchBroadcastStyle{S <: Broadcast.BroadcastStyle} <: Broadcast.AbstractArrayStyle{2} end
BatchBroadcastStyle(::S) where {S <: Broadcast.BroadcastStyle} = BatchBroadcastStyle{S}()
BatchBroadcastStyle(::Type{<:BatchBroadcastStyle{S}}) where {S} = S()
@inline _wrap_batch_style(::Broadcast.Unknown) = Broadcast.Unknown()
@inline _wrap_batch_style(s::Broadcast.BroadcastStyle) = BatchBroadcastStyle(s)

Broadcast.BroadcastStyle(::Type{BatchState{T, M}}) where {T, M} = BatchBroadcastStyle(Broadcast.BroadcastStyle(M))
function Broadcast.BroadcastStyle(s::BatchBroadcastStyle{S1}, ::Broadcast.DefaultArrayStyle{N}) where {S1, N}
    return N <= 2 ? _wrap_batch_style(Broadcast.BroadcastStyle(S1(), Broadcast.DefaultArrayStyle{N}())) :
        Broadcast.Unknown()
end
function Broadcast.BroadcastStyle(::Broadcast.DefaultArrayStyle{N}, s::BatchBroadcastStyle{S1}) where {S1, N}
    return N <= 2 ? _wrap_batch_style(Broadcast.BroadcastStyle(Broadcast.DefaultArrayStyle{N}(), S1())) :
        Broadcast.Unknown()
end
Broadcast.BroadcastStyle(::BatchBroadcastStyle{S1}, ::BatchBroadcastStyle{S2}) where {S1, S2} =
    _wrap_batch_style(Broadcast.BroadcastStyle(S1(), S2()))
function Broadcast.BroadcastStyle(::BatchBroadcastStyle{S1}, o::Broadcast.AbstractArrayStyle{N}) where {S1, N}
    return N <= 2 ? _wrap_batch_style(Broadcast.BroadcastStyle(S1(), o)) : Broadcast.Unknown()
end

struct BatchVecBroadcastStyle{S <: Broadcast.BroadcastStyle} <: Broadcast.AbstractArrayStyle{1} end
BatchVecBroadcastStyle(::S) where {S <: Broadcast.BroadcastStyle} = BatchVecBroadcastStyle{S}()
@inline _wrap_batchvec_style(::Broadcast.Unknown) = Broadcast.Unknown()
@inline _wrap_batchvec_style(s::Broadcast.BroadcastStyle) = BatchVecBroadcastStyle(s)

Broadcast.BroadcastStyle(::Type{BatchVec{T, M}}) where {T, M} = BatchVecBroadcastStyle(Broadcast.BroadcastStyle(M))
function Broadcast.BroadcastStyle(s::BatchVecBroadcastStyle{S1}, ::Broadcast.DefaultArrayStyle{N}) where {S1, N}
    return N <= 1 ? _wrap_batchvec_style(Broadcast.BroadcastStyle(S1(), Broadcast.DefaultArrayStyle{N}())) :
        Broadcast.Unknown()
end
function Broadcast.BroadcastStyle(::Broadcast.DefaultArrayStyle{N}, s::BatchVecBroadcastStyle{S1}) where {S1, N}
    return N <= 1 ? _wrap_batchvec_style(Broadcast.BroadcastStyle(Broadcast.DefaultArrayStyle{N}(), S1())) :
        Broadcast.Unknown()
end
Broadcast.BroadcastStyle(::BatchVecBroadcastStyle{S1}, ::BatchVecBroadcastStyle{S2}) where {S1, S2} =
    _wrap_batchvec_style(Broadcast.BroadcastStyle(S1(), S2()))
function Broadcast.BroadcastStyle(::BatchVecBroadcastStyle{S1}, o::Broadcast.AbstractArrayStyle{N}) where {S1, N}
    return N <= 1 ? _wrap_batchvec_style(Broadcast.BroadcastStyle(S1(), o)) : Broadcast.Unknown()
end
Broadcast.BroadcastStyle(::BatchBroadcastStyle, ::BatchVecBroadcastStyle) = Broadcast.Unknown()
Broadcast.BroadcastStyle(::BatchVecBroadcastStyle, ::BatchBroadcastStyle) = Broadcast.Unknown()

@inline _unwrap_batch_arg(x) = x
@inline _unwrap_batch_arg(x::BatchState) = x.data
@inline _unwrap_batch_arg(x::BatchVec) = vec(x.data)
@inline _unwrap_batch_arg(x::BatchTime) = transpose(x.values)
@inline _unwrap_batch_arg(x::Ref{<:BatchTime}) = transpose(x[].values)
@inline function _unwrap_batch_arg(bc::Broadcast.Broadcasted)
    args = map(_unwrap_batch_arg, bc.args)
    return Broadcast.broadcasted(bc.f, args...)
end

@inline _unwrap_batchvec_arg(x, sz) = x
@inline _unwrap_batchvec_arg(x::BatchVec, sz) = x.data
@inline _unwrap_batchvec_arg(x::BatchState, sz) = x.data
@inline _unwrap_batchvec_arg(x::BatchTime, sz) = transpose(x.values)
@inline _unwrap_batchvec_arg(x::Ref{<:BatchTime}, sz) = transpose(x[].values)
@inline function _unwrap_batchvec_arg(x::AbstractVector, sz)
    return length(x) == prod(sz) ? reshape(x, sz) : x
end
@inline function _unwrap_batchvec_arg(bc::Broadcast.Broadcasted, sz)
    args = map(a -> _unwrap_batchvec_arg(a, sz), bc.args)
    return Broadcast.broadcasted(bc.f, args...)
end

@inline function Base.copyto!(dst::BatchState, bc::Broadcast.Broadcasted{<:BatchBroadcastStyle})
    unwrapped = Broadcast.instantiate(_unwrap_batch_arg(bc))
    copyto!(dst.data, unwrapped)
    return dst
end
@inline function Base.copyto!(dst::BatchState, bc::Broadcast.Broadcasted{<:Broadcast.AbstractArrayStyle{0}})
    unwrapped = Broadcast.instantiate(_unwrap_batch_arg(bc))
    copyto!(dst.data, unwrapped)
    return dst
end
@inline function Base.copyto!(dst::BatchState, bc::Broadcast.Broadcasted)
    unwrapped = Broadcast.instantiate(_unwrap_batch_arg(bc))
    copyto!(dst.data, unwrapped)
    return dst
end
@inline function Base.copyto!(dst::BatchState, bc::Broadcast.Broadcasted{Nothing})
    unwrapped = Broadcast.instantiate(_unwrap_batch_arg(bc))
    copyto!(dst.data, unwrapped)
    return dst
end
@inline function Base.copy(bc::Broadcast.Broadcasted{<:BatchBroadcastStyle})
    unwrapped = Broadcast.instantiate(_unwrap_batch_arg(bc))
    res = copy(unwrapped)
    return res isa AbstractMatrix ? BatchState(res) : res
end

@inline function Base.copyto!(dst::BatchVec, bc::Broadcast.Broadcasted{<:BatchVecBroadcastStyle})
    unwrapped = Broadcast.instantiate(_unwrap_batchvec_arg(bc, size(dst.data)))
    copyto!(dst.data, unwrapped)
    return dst
end
@inline function Base.copyto!(dst::BatchVec, bc::Broadcast.Broadcasted{<:Broadcast.AbstractArrayStyle{0}})
    unwrapped = Broadcast.instantiate(_unwrap_batchvec_arg(bc, size(dst.data)))
    copyto!(dst.data, unwrapped)
    return dst
end
@inline function Base.copyto!(dst::BatchVec, bc::Broadcast.Broadcasted)
    unwrapped = Broadcast.instantiate(_unwrap_batchvec_arg(bc, size(dst.data)))
    copyto!(dst.data, unwrapped)
    return dst
end
@inline function Base.copyto!(dst::BatchVec, bc::Broadcast.Broadcasted{Nothing})
    unwrapped = Broadcast.instantiate(_unwrap_batchvec_arg(bc, size(dst.data)))
    copyto!(dst.data, unwrapped)
    return dst
end
@inline function Base.copy(bc::Broadcast.Broadcasted{<:BatchVecBroadcastStyle})
    sz = nothing
    for a in bc.args
        if a isa BatchVec
            sz = size(a.data)
            break
        end
    end
    if sz === nothing
        unwrapped = Broadcast.instantiate(_unwrap_batch_arg(bc))
        res = copy(unwrapped)
        return res isa AbstractVector ? res : vec(res)
    else
        unwrapped = Broadcast.instantiate(_unwrap_batchvec_arg(bc, sz))
        res = copy(unwrapped)
        return res isa AbstractMatrix && size(res) == sz ? BatchVec(res) : res
    end
end

const VectorTimeProblem = ODEProblem{U, TS} where {U, TS <: Tuple{AbstractVector, AbstractVector}}
"""
    VectorTimeIntegrator

Type alias for an in-place [`ODEIntegrator`](@ref) whose time `t` is a [`BatchTime`](@ref).
"""
const VectorTimeIntegrator = ODEIntegrator{A, true, U, DU, T} where {A, U, DU, T <: BatchTime}

"""
    supports_vector_time(alg)

Whether `alg` supports independent time vectors in its in-place cache and step.
Inferred by default from algorithm family supertypes in `OrdinaryDiffEqCore`;
solver families with per-trajectory divergent control flow opt out.
"""
supports_vector_time(alg) = false
function supports_vector_time(alg::OrdinaryDiffEqAdaptiveAlgorithm)
    (isfirk(alg) || ismultistep(alg) || has_special_newton_error(alg)) && return false
    ctrl = default_controller(Float64, alg)
    ctrl isa Union{IController, PIController, PIDController, PredictiveController} || return false
    modname = nameof(parentmodule(typeof(alg)))
    modname in (
        :OrdinaryDiffEqBDF, :OrdinaryDiffEqStabilizedRK, :OrdinaryDiffEqExtrapolation,
        :OrdinaryDiffEqAdamsBashforthMoulton, :OrdinaryDiffEqFIRK, :OrdinaryDiffEqNordsieck,
    ) && return false
    nameof(typeof(alg)) === :Trapezoid && return false
    return true
end
supports_vector_time(::OrdinaryDiffEqCompositeAlgorithm) = false
supports_vector_time(::OrdinaryDiffEqAdamsVarOrderVarStepAlgorithm) = false
supports_vector_time(::OrdinaryDiffEqAdaptiveExponentialAlgorithm) = false
supports_vector_time(::OrdinaryDiffEqAdaptivePartitionedAlgorithm) = false
supports_vector_time(::OrdinaryDiffEqAdaptiveImplicitSecondOrderAlgorithm) = false
supports_vector_time(::DAEAlgorithm) = false

struct BatchControllerCache{E, C, L} <: AbstractControllerCache
    EEst::E
    controller::C
    lanes::L
end

struct BatchNormVec{T, V <: AbstractVector{T}} <: AbstractVector{T}
    values::V
end

Base.parent(x::BatchNormVec) = x.values
Base.Array(x::BatchNormVec) = Array(x.values)

Base.size(x::BatchNormVec) = size(x.values)
Base.axes(x::BatchNormVec) = axes(x.values)
@inline Base.getindex(x::BatchNormVec, i::Int) = x.values[i]
@inline Base.setindex!(x::BatchNormVec, v, i::Int) = (x.values[i] = v; x)
Base.zero(x::BatchNormVec) = BatchNormVec(zero(x.values))
Base.copy(x::BatchNormVec) = BatchNormVec(copy(x.values))
Base.copyto!(dst::Vector, src::BatchNormVec) = copyto!(dst, src.values)
Base.:*(x::BatchNormVec, y::BatchNormVec) = BatchNormVec(x.values .* y.values)
Base.:*(c::Real, x::BatchNormVec) = BatchNormVec(c .* x.values)
Base.:*(x::BatchNormVec, c::Real) = c * x
Base.:+(x::BatchNormVec, y::BatchNormVec) = BatchNormVec(x.values .+ y.values)
Base.:-(x::BatchNormVec, y::BatchNormVec) = BatchNormVec(x.values .- y.values)
Base.sqrt(x::BatchNormVec) = BatchNormVec(sqrt.(x.values))
function Base.:/(x::BatchNormVec, y::BatchNormVec)
    z = zero(promote_type(eltype(x.values), eltype(y.values)))
    return BatchNormVec(ifelse.(iszero.(x.values) .& iszero.(y.values), z, x.values ./ y.values))
end
Base.isapprox(x::BatchNormVec, y::Real; kwargs...) = all(v -> isapprox(v, y; kwargs...), x.values)
Base.isapprox(y::Real, x::BatchNormVec; kwargs...) = isapprox(x, y; kwargs...)

function set_EEst!(cache::BatchControllerCache, error::BatchNormVec)
    copyto!(cache.EEst, error.values)
    return nothing
end

function set_EEst!(cache::BatchControllerCache, error::AbstractVector)
    copyto!(cache.EEst, error)
    return nothing
end

function set_EEst!(cache::BatchControllerCache, error::Number)
    fill!(cache.EEst, error)
    return nothing
end

batch_norm(x::Number, t) = abs(x)
batch_norm(x::AbstractMatrix, t) = BatchNormVec(vec(sqrt.(sum(abs2, x; dims = 1) ./ size(x, 1))))
batch_norm(x::BatchState, t) = batch_norm(parent(x), t)
batch_norm(x::BatchVec, t) = batch_norm(parent(x), t)

@inline function batch_pi_scale(error, previous, first, failed, beta1, beta2, basic)
    (; qmin, qmax, qmax_first_step, gamma, qsteady_min, qsteady_max, failfactor) = basic
    if failed || !isfinite(error)
        return inv(failfactor)
    elseif error > one(error)
        return inv(min(inv(qmin), error^beta1 / gamma))
    end
    qmax = first ? qmax_first_step : qmax
    q = if iszero(error)
        inv(qmax)
    else
        clamp(error^beta1 / (previous^beta2 * gamma), inv(qmax), inv(qmin))
    end
    return qsteady_min <= q <= qsteady_max ? one(q) : inv(q)
end

@inline function batch_retry_limit(t, next_t)
    neighbor = next_t > t ? prevfloat(next_t) : nextfloat(next_t)
    return min(abs(neighbor - t), prevfloat(abs(next_t - t)))
end

@inline function batch_trial_time(t, target, proposed, direction, dtmax)
    next_t = abs(target - t) <= proposed ? target : t + direction * proposed
    abs(next_t - t) <= dtmax && return next_t
    return next_t > t ? prevfloat(next_t) : nextfloat(next_t)
end

function check_batch_targets(targets, t, tf, direction, active)
    all(@. !active | ifelse(direction > 0, (t < targets) & (targets <= tf), (tf <= targets) & (targets < t))) ||
        throw(ArgumentError("Active batch targets must advance toward the final time without passing it."))
    return nothing
end

function loopheader!(integrator::VectorTimeIntegrator)
    (; active, failed, next_t, retcode) = integrator.controller_cache.lanes
    next = next_t.values
    t = integrator.t.values
    step = integrator.dt.values
    zero_t = zero(eltype(t))
    proposed = integrator.dtpropose.values
    targets = integrator.tstop_target.values
    direction = integrator.tdir
    (; dtmin, dtmax) = integrator.opts
    integrator.iter += 1
    @. proposed = direction * clamp(abs(proposed), dtmin, dtmax)
    @. next = ifelse(active, batch_trial_time(t, targets, abs(proposed), direction, dtmax), t)
    @. retcode = ifelse(active & (next == t), ReturnCode.DtLessThanMin, retcode)
    @. active = active & (next != t)
    @. step = ifelse(active, next - t, zero_t)
    fill!(failed, false)
    return nothing
end

function loopfooter!(integrator::VectorTimeIntegrator)
    (; EEst, controller, lanes) = integrator.controller_cache
    (; active, failed, accepted, next_t, retry_limit, naccept, nreject, retcode, previous_error, targets) = lanes
    (; beta1, beta2, qoldinit, settings) = controller
    (; dtmin, observer) = integrator.opts
    t = integrator.t.values
    tprev = integrator.tprev.values
    step = integrator.dt.values
    proposed = integrator.dtpropose.values
    direction = integrator.tdir
    tf = integrator.tspan_end.values
    next = next_t.values

    finite_state = vec(all(isfinite, parent(integrator.u); dims = 1))
    if integrator.force_stepfail
        @. failed = failed | active
        integrator.force_stepfail = false
    end
    @. failed = failed | !finite_state
    @. accepted = active & !failed & isfinite(EEst) & (EEst <= 1)
    @. retry_limit = batch_retry_limit(t, next)
    @. retcode = ifelse(
        active & !accepted & ((abs(step) <= dtmin) | iszero(retry_limit) | (retry_limit < dtmin)),
        ReturnCode.DtLessThanMin, retcode
    )
    @. proposed = ifelse(
        active, step * batch_pi_scale(EEst, previous_error, naccept == 0, failed, beta1, beta2, settings), proposed
    )
    @. proposed = ifelse(active & !accepted, direction * min(abs(proposed), retry_limit), proposed)
    @. previous_error = ifelse(accepted, max(EEst, qoldinit), previous_error)
    @. naccept = naccept + accepted
    @. nreject = nreject + (active & !accepted)
    @. tprev = ifelse(accepted, t, tprev)
    @. t = ifelse(accepted, next, t)
    @. retcode = ifelse(accepted & (t == tf), ReturnCode.Success, retcode)
    @. active = active & (retcode == ReturnCode.Default)

    mask = reshape(accepted, 1, :)
    integrator.uprev .= ifelse.(mask, integrator.u, integrator.uprev)
    if integrator.fsalfirst !== nothing
        integrator.fsalfirst .= ifelse.(mask, integrator.fsallast, integrator.fsalfirst)
    end
    if observer !== nothing
        observer(integrator, accepted, targets)
        target_storage = integrator.tstop_target.values
        targets === target_storage || copyto!(target_storage, targets)
        check_batch_targets(target_storage, t, tf, direction, active)
    end
    if integrator.opts.save_everystep && any(accepted) && (integrator.opts.save_end || any(active))
        save_batch!(integrator)
    end
    return nothing
end

function save_batch!(integrator)
    push!(integrator.sol.t, copy(integrator.t.values))
    push!(integrator.sol.u, copy(parent(integrator.uprev)))
    return nothing
end

function batch_trial_available!(integrator)
    (; active, retcode) = integrator.controller_cache.lanes
    if integrator.iter >= integrator.opts.maxiters
        @. retcode = ifelse(active, ReturnCode.MaxIters, retcode)
        fill!(active, false)
        return false
    end
    return any(active)
end

@inline function vector_trial!(integrator)
    loopheader!(integrator)
    perform_step!(integrator, integrator.cache)
    loopfooter!(integrator)
    return nothing
end

"""
    batch_stats(integrator)

Return the live `naccept`, `nreject`, and `retcode` vectors for an integrator
initialized with a tuple of time vectors. The vectors share the state backend
and have one entry per trajectory. Each entry is read-only to callers.
"""
function batch_stats(integrator::VectorTimeIntegrator)
    (; naccept, nreject, retcode) = integrator.controller_cache.lanes
    return (; naccept, nreject, retcode)
end

function finish_batch!(integrator::VectorTimeIntegrator)
    (; naccept, nreject, retcode) = batch_stats(integrator)
    copyto!(integrator.u, integrator.uprev)
    integrator.stats.naccept = sum(naccept)
    integrator.stats.nreject = sum(nreject)
    if !any(integrator.controller_cache.lanes.active)
        if integrator.opts.save_end && (isempty(integrator.sol.t) || last(integrator.sol.t) != integrator.t.values)
            save_batch!(integrator)
        end
        code = ReturnCode.T(mapreduce(Int, max, retcode))
        integrator.sol = SciMLBase.solution_new_retcode(integrator.sol, code)
    end
    return integrator.sol
end

function SciMLBase.solve!(integrator::VectorTimeIntegrator)
    while batch_trial_available!(integrator)
        vector_trial!(integrator)
    end
    return finish_batch!(integrator)
end

function SciMLBase.step!(integrator::VectorTimeIntegrator)
    while batch_trial_available!(integrator)
        vector_trial!(integrator)
        any(integrator.controller_cache.lanes.accepted) && break
    end
    finish_batch!(integrator)
    return nothing
end

function SciMLBase.done(integrator::VectorTimeIntegrator)
    batch_trial_available!(integrator) && return false
    integrator.sol.retcode == ReturnCode.Default && finish_batch!(integrator)
    return true
end

struct VectorTimeInterpolation <: SciMLBase.AbstractDiffEqInterpolation end
SciMLBase.interp_summary(::VectorTimeInterpolation) = "No interpolation"
(::VectorTimeInterpolation)(args...) = throw(ArgumentError("Use the saved states and times of the vector-time solution."))

function SciMLBase.init(
        prob::VectorTimeProblem, alg::OrdinaryDiffEqAlgorithm;
        u0 = prob.u0, p = prob.p, tspan = prob.tspan, kwargs...
    )
    if u0 !== prob.u0 || p !== prob.p || tspan !== prob.tspan
        return SciMLBase.init(SciMLBase.remake(prob; u0, p, tspan), alg; kwargs...)
    end
    return init_vector_time(prob, alg; prob.kwargs..., kwargs...)
end

function SciMLBase.solve(prob::VectorTimeProblem, alg::OrdinaryDiffEqAlgorithm; kwargs...)
    return solve!(SciMLBase.init(prob, alg; kwargs...))
end

function _batch_controller_params(controller::PIController, alg, ::Type{error_type}) where {error_type}
    basic = resolve_basic(controller.basic, alg, error_type)
    return controller.beta1, controller.beta2, controller.qoldinit, basic
end

function _batch_controller_params(controller::AbstractController, alg, ::Type{error_type}) where {error_type}
    pi = PIController(error_type, alg)
    basic = hasfield(typeof(controller), :basic) ? resolve_basic(controller.basic, alg, error_type) :
        resolve_basic(pi.basic, alg, error_type)
    if controller isa IController
        order = max(alg_adaptive_order(alg), 1)
        return error_type(inv(order + 1)), zero(error_type), pi.qoldinit, basic
    elseif controller isa PIDController
        order = max(alg_adaptive_order(alg), 1)
        b1 = error_type(controller.beta[1]) / error_type(order + 1)
        b2 = -error_type(controller.beta[2]) / error_type(order + 1)
        return b1, b2, pi.qoldinit, basic
    end
    return pi.beta1, pi.beta2, pi.qoldinit, basic
end

function init_vector_time(prob::VectorTimeProblem, alg::OrdinaryDiffEqAlgorithm; kwargs...)
    supports_vector_time(alg) ||
        throw(ArgumentError("$(nameof(typeof(alg))) does not support independent time vectors."))
    return _init_vector_time_unchecked(prob, alg; kwargs...)
end

function _init_vector_time_unchecked(
        prob::VectorTimeProblem, alg::OrdinaryDiffEqAlgorithm;
        dt = nothing, abstol = 1.0e-6, reltol = 1.0e-3, dtmin = 0, dtmax = Inf,
        maxiters::Integer = 100_000, targets = nothing, active = nothing, failed = nothing,
        observer = nothing, adaptive = true, dense = false, callback = nothing,
        save_start = true, save_end = true, save_everystep = false, save_on = true,
        verbose = Standard(), kwargs...
    )
    isempty(kwargs) || throw(ArgumentError("Unsupported vector-time solve options: $(keys(kwargs))."))
    adaptive && !dense && callback === nothing ||
        throw(ArgumentError("Vector-time stepping requires adaptive = true, dense = false, and callback = nothing."))
    (; f, u0, p) = prob
    t0, tf = prob.tspan
    endpoint_type = promote_type(eltype(t0), eltype(tf))
    T = endpoint_type <: Integer ? float(endpoint_type) : endpoint_type
    isinplace(prob) && u0 isa AbstractMatrix{<:AbstractFloat} && T <: AbstractFloat ||
        throw(ArgumentError("Vector-time stepping requires an in-place ODE with a floating-point state matrix and time vectors."))
    f isa ODEFunction && f.mass_matrix === I && !SciMLBase.has_initialization_data(f) ||
        throw(ArgumentError("Vector-time stepping requires a plain ODE with an identity mass matrix."))
    targets = isnothing(targets) ? copyto!(similar(tf, T), tf) : targets
    active = isnothing(active) ? similar(t0, Bool) : active
    failed = isnothing(failed) ? similar(active) : failed
    isempty(u0) && throw(ArgumentError("Batched ODE states must be nonempty."))
    size(u0, 2) == length(t0) == length(tf) == length(targets) == length(active) == length(failed) ||
        throw(DimensionMismatch("Batched ODE inputs must have one entry per state column."))
    all(isfinite, t0) && all(isfinite, tf) || throw(ArgumentError("Batch times must be finite."))
    isfinite(dtmin) && 0 <= dtmin <= dtmax && dtmax > 0 && maxiters > 0 ||
        throw(ArgumentError("Batched step bounds must be ordered with positive dtmax and maxiters."))
    isfinite(abstol) && isfinite(reltol) && abstol > 0 && reltol >= 0 ||
        throw(ArgumentError("Use a positive absolute tolerance and a nonnegative relative tolerance."))
    dt isa AbstractVector && length(dt) != length(t0) &&
        throw(DimensionMismatch("Pass one initial step size per trajectory."))

    t = copyto!(similar(t0, T), t0)
    tf = copyto!(similar(t), tf)
    span = tf .- t
    direction = sign.(span)
    proposed = similar(t)
    if dt === nothing
        @. proposed = max(abs(span) / T(100), eps(t))
    else
        @. proposed = abs(dt)
    end
    all(x -> isfinite(x) && x > 0, proposed) ||
        throw(ArgumentError("Initial batch step sizes must be finite and nonzero."))
    @. active = t != tf
    target_storage = targets isa typeof(t) ? targets : copyto!(similar(t), targets)
    check_batch_targets(target_storage, t, tf, direction, active)
    step = direction .* proposed
    fill!(failed, false)
    accepted = similar(active)
    next_t = BatchTime(copyto!(similar(t), t))
    retry_limit = similar(t)
    naccept = fill!(similar(t, Int), 0)
    nreject = fill!(similar(t, Int), 0)
    retcode = similar(t, ReturnCode.T)
    @. retcode = ifelse(active, ReturnCode.Default, ReturnCode.Success)

    error_type = promote_type(eltype(u0), T)
    controller = default_controller(error_type, alg)
    beta1, beta2, qoldinit, basic = _batch_controller_params(controller, alg, error_type)
    # The device closure only captures numeric controller settings.
    knobs = (;
        basic.qmin, basic.qmax, basic.qmax_first_step, basic.gamma,
        basic.qsteady_min, basic.qsteady_max, basic.failfactor,
    )
    settings = Ref(knobs)
    EEst = similar(t, error_type)
    previous_error = fill!(similar(EEst), qoldinit)
    lanes = (; active, failed, accepted, next_t, retry_limit, naccept, nreject, retcode, previous_error, targets)
    controller_cache = BatchControllerCache(EEst, (; beta1, beta2, qoldinit, settings), lanes)
    verbose_spec = _process_verbose_param(verbose)
    opts = (;
        adaptive = true, abstol, reltol, internalnorm = batch_norm, dtmin = T(dtmin), dtmax = T(dtmax), maxiters, observer,
        stage_limiter! = trivial_limiter!, step_limiter! = trivial_limiter!, calck = false, dense = false,
        save_end = save_on && save_end, save_everystep = save_on && save_everystep, verbose = verbose_spec,
    )
    limiters = resolve_stage_step_limiters(alg, trivial_limiter!, trivial_limiter!, verbose_spec)
    all(limiter -> limiter === trivial_limiter!, limiters) ||
        throw(ArgumentError("Vector-time stepping requires the default stage and step limiters."))
    u = BatchState(copy(u0))
    uprev = BatchState(copy(u0))
    t_batch = BatchTime(t)
    dt_batch = BatchStep(step, t, next_t.values)
    tspan_end = BatchTime(tf)
    U = eltype(u)
    cache = alg_cache(
        alg, u, u, U, U, T, uprev, uprev, f, t_batch, dt_batch,
        reltol, p, false, Val(true), verbose_spec
    )
    fsalfirst, fsallast = get_fsalfirstlast(cache, u)
    stats = SciMLBase.DEStats(0)
    sol = SciMLBase.build_solution(
        prob, alg, typeof(t)[], typeof(u0)[]; stats, interp = VectorTimeInterpolation(), calculate_error = false
    )
    k = typeof(u)[]
    tprev = BatchTime(copyto!(similar(t), t))
    dtpropose = BatchTime(proposed)
    tstop_target = BatchTime(target_storage)
    eigen_est = last_event_error = zero(T)
    integrator = ODEIntegrator{
        typeof(alg), true, typeof(u), Nothing, typeof(t_batch), typeof(p), T,
        typeof(direction), typeof(k), typeof(sol), typeof(f), typeof(cache), typeof(opts),
        typeof(fsalfirst), T, Nothing, Nothing, Nothing, typeof(controller_cache),
        Nothing, Nothing, Nothing, Nothing, Nothing, Nothing, Nothing,
    }(
        sol, u, nothing, k, t_batch, dt_batch, f, p,
        uprev, uprev, nothing, tprev, tspan_end, nothing,
        alg, dt_batch, isdtchangeable(alg), false, 0,
        dtpropose, direction, eigen_est, controller_cache,
        0, 0, 0, 0, cache, nothing,
        0, false, false, false, false, tstop_target, dt_batch,
        false, false, 0, 1, last_event_error, false, false, false,
        false, true, false, opts, stats, nothing, nothing,
        fsalfirst, fsallast, nothing, false, t_batch, nothing, nothing, nothing,
        nothing, nothing, nothing,
    )
    if any(active)
        initialize!(integrator, cache)
        @. retcode = ifelse(active & failed, ReturnCode.InitialFailure, retcode)
        @. active = active & !failed
    end

    save_on && save_start && save_batch!(integrator)
    return integrator
end
