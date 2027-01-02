module DiffEqBaseForwardDiffExt

import DiffEqBase
import SciMLBase
import ForwardDiff
import ArrayInterface
import FunctionWrappers: FunctionWrapper
using DiffEqBase: FunctionWrappersWrappers, OrdinaryDiffEqTag, _promote_tspan,
    has_continuous_callback
import DiffEqBase: hasdualpromote, wrapfun_dae_iip, wrapfun_iip_opaque,
    prob2dtmin, promote_tspan_tstops, ODE_DEFAULT_NORM, calculate_residuals,
    componentwise
import SciMLBase: Void, wrapfun_oop, wrapfun_iip, promote_tspan, sse, __sum, totallength,
    unitfulvalue
import RecursiveArrayTools: ArrayPartition
import StaticArraysCore: MArray, SArray, SVector
import RespecializeParams
import RespecializeParams: OpaqueVoid

const dualT = ForwardDiff.Dual{ForwardDiff.Tag{OrdinaryDiffEqTag, Float64}, Float64, 1}
dualgen(::Type{T}) where {T} = ForwardDiff.Dual{ForwardDiff.Tag{OrdinaryDiffEqTag, T}, T, 1}
dualgen(::Type{T}, ::Val{CS}) where {T, CS} = ForwardDiff.Dual{ForwardDiff.Tag{OrdinaryDiffEqTag, T}, T, CS}

const oop_arglists = (
    Tuple{Vector{Float64}, Vector{Float64}, Float64},
    Tuple{Vector{Float64}, SciMLBase.NullParameters, Float64},
    Tuple{Vector{Float64}, Vector{Float64}, dualT},
    Tuple{Vector{dualT}, Vector{Float64}, Float64},
    Tuple{Vector{dualT}, SciMLBase.NullParameters, Float64},
    Tuple{Vector{Float64}, SciMLBase.NullParameters, dualT},
)

const NORECOMPILE_OOP_SUPPORTED_ARGS = (
    Tuple{
        Vector{Float64},
        Vector{Float64}, Float64,
    },
    Tuple{
        Vector{Float64},
        SciMLBase.NullParameters, Float64,
    },
)
const oop_returnlists = (
    Vector{Float64}, Vector{Float64},
    ntuple(x -> Vector{dualT}, length(oop_arglists) - 2)...,
)

function wrapfun_oop(ff, inputs::Tuple = ())
    if !isempty(inputs)
        IT = Tuple{map(typeof, inputs)...}
        if IT ∉ NORECOMPILE_OOP_SUPPORTED_ARGS
            throw(DiffEqBase.NoRecompileArgumentError(IT))
        end
    end
    return FunctionWrappersWrappers.FunctionWrappersWrapper(
        ff, oop_arglists,
        oop_returnlists
    )
end

# Construct FunctionWrappersWrapper bypassing the convenience constructor.
# The convenience constructor's `map` doesn't infer when the callable has many
# type parameters (e.g. ODEFunction with 20+), because the FunctionWrapper
# constructor in the separately-precompiled FunctionWrappers package can't be
# traced through for complex types. Using Type{A} dispatch binds the arglist
# types as type parameters, making FW{Nothing, A}(vff) fully inferrable.
function _make_fww(
        @nospecialize(vff),
        ::Type{A1}, ::Type{A2}, ::Type{A3}, ::Type{A4},
    ) where {A1, A2, A3, A4}
    FW = FunctionWrapper
    fwt = (
        FW{Nothing, A1}(vff), FW{Nothing, A2}(vff),
        FW{Nothing, A3}(vff), FW{Nothing, A4}(vff),
    )
    return _make_fww(fwt)
end

function _make_fww(@nospecialize(vff), ::Type{A1}, ::Type{A2}) where {A1, A2}
    FW = FunctionWrapper
    fwt = (FW{Nothing, A1}(vff), FW{Nothing, A2}(vff))
    return _make_fww(fwt)
end

function _make_fww(fwt::Tuple)
    cs = FunctionWrappersWrappers.SingleCacheStorage()
    return FunctionWrappersWrappers.FunctionWrappersWrapper{
        typeof(fwt), FunctionWrappersWrappers.AllowNonIsBits, typeof(cs),
    }(fwt, cs)
end

function wrapfun_dae_iip(
        ff,
        inputs::Tuple{T1, T2, T3, T4, T5},
        ::Val{CS}
    ) where {T1, T2, T3, T4, T5, CS}
    dualT = dualgen(eltype(T3), Val(CS))
    dualT1 = ArrayInterface.promote_eltype(T1, dualT)
    dualT2 = ArrayInterface.promote_eltype(T2, dualT)
    dualT3 = ArrayInterface.promote_eltype(T3, dualT)
    # Separated Jacobians differentiate one of du or u. Initialization and
    # sparse coloring can use other tags, chunk sizes, or tracer types.
    return FunctionWrappersWrappers.FunctionWrappersWrapper(
        Void(ff),
        (
            Tuple{T1, T2, T3, T4, T5},
            Tuple{dualT1, dualT2, dualT3, T4, T5},
            Tuple{dualT1, T2, dualT3, T4, T5},
            Tuple{dualT1, dualT2, T3, T4, T5},
        ),
        (Nothing, Nothing, Nothing, Nothing);
        policy = FunctionWrappersWrappers.AllowAll()
    )
end

function wrapfun_iip(
        ff,
        inputs::Tuple{T1, T2, T3, T4}
    ) where {T1, T2, T3, T4}
    T = eltype(T2)
    dualT = dualgen(T)
    dualT1 = ArrayInterface.promote_eltype(T1, dualT)
    dualT2 = ArrayInterface.promote_eltype(T2, dualT)
    dualT4 = dualgen(promote_type(T, T4))

    return _make_fww(
        Void(ff),
        Tuple{T1, T2, T3, T4},
        Tuple{dualT1, dualT2, T3, T4},
        Tuple{dualT1, T2, T3, dualT4},
        Tuple{dualT1, dualT2, T3, dualT4}
    )
end

# 3-arg version: compile FunctionWrapper variants with the specified chunk size.
# Uses chunk=CS for u-related duals (Jacobian computation) and chunk=1 for
# t-related duals (time derivative is always scalar, so chunk=1).
function wrapfun_iip(
        ff,
        inputs::Tuple{T1, T2, T3, T4},
        ::Val{CS}
    ) where {T1, T2, T3, T4, CS}
    T = eltype(T2)

    # Jacobian (u-derivative) uses chunk=CS
    dualT_jac = dualgen(T, Val(CS))
    dualT1_jac = ArrayInterface.promote_eltype(T1, dualT_jac)
    dualT2_jac = ArrayInterface.promote_eltype(T2, dualT_jac)

    # Time derivative uses chunk=1 (scalar differentiation w.r.t. t)
    dualT_time = dualgen(T)
    dualT1_time = ArrayInterface.promote_eltype(T1, dualT_time)
    dualT4_time = dualgen(promote_type(T, T4))

    return _make_fww(
        Void(ff),
        Tuple{T1, T2, T3, T4},
        Tuple{dualT1_jac, dualT2_jac, T3, T4},
        Tuple{dualT1_time, T2, T3, dualT4_time},
        Tuple{dualT1_jac, dualT2_jac, T3, dualT4_time}
    )
end

# Opaque-p variant of the 3-arg wrapfun_iip: same matrix of (du, u, p, t)
# variants as the regular FD wrapper, but with the opaque container substituted
# in place of `T3` (the parameter slot) — `OpaqueParams` for an `isbits` `P`,
# `OpaqueRef` otherwise. The user's `ff` is wrapped in `OpaqueVoid(P, ff)` so
# the unpack-to-`P` happens before `ff` is invoked.
function wrapfun_iip_opaque(
        ff,
        ::Type{P},
        inputs::Tuple{T1, T2, T3, T4},
        ::Val{CS},
    ) where {P, T1, T2, T3, T4, CS}
    T = eltype(T2)

    dualT_jac = dualgen(T, Val(CS))
    dualT1_jac = ArrayInterface.promote_eltype(T1, dualT_jac)
    dualT2_jac = ArrayInterface.promote_eltype(T2, dualT_jac)

    dualT_time = dualgen(T)
    dualT1_time = ArrayInterface.promote_eltype(T1, dualT_time)
    dualT4_time = dualgen(promote_type(T, T4))

    O = RespecializeParams.opaque_container_type(P)
    return _make_fww(
        OpaqueVoid(P, ff),
        Tuple{T1, T2, O, T4},
        Tuple{dualT1_jac, dualT2_jac, O, T4},
        Tuple{dualT1_time, T2, O, dualT4_time},
        Tuple{dualT1_jac, dualT2_jac, O, dualT4_time}
    )
end


# The time span is promoted to duals only if continuous callbacks need dual event times.
# Otherwise time stays primal, and the solve is identical to the solve of the sensitivity
# system, also for complex states.
function _promote_dual_tspan(::Type{D}, tspan, prob, kwargs) where {D}
    if (haskey(kwargs, :callback) && has_continuous_callback(kwargs[:callback])) ||
            (haskey(prob.kwargs, :callback) && has_continuous_callback(prob.kwargs[:callback]))
        return _promote_tspan(D.(tspan), kwargs)
    else
        return _promote_tspan(tspan, kwargs)
    end
end

function promote_tspan(u0::AbstractArray{<:ForwardDiff.Dual}, p, tspan, prob, kwargs)
    return _promote_dual_tspan(eltype(u0), tspan, prob, kwargs)
end

function promote_tspan(
        u0::AbstractArray{<:Complex{<:ForwardDiff.Dual}}, p, tspan, prob,
        kwargs
    )
    return _promote_dual_tspan(real(eltype(u0)), tspan, prob, kwargs)
end

function promote_tspan(
        u0::AbstractArray{<:ForwardDiff.Dual}, p,
        tspan::Tuple{<:ForwardDiff.Dual, <:ForwardDiff.Dual}, prob, kwargs
    )
    return _promote_tspan(tspan, kwargs)
end
_precludes_dual(::Type{T}) where {T} = T === Union{} || (isconcretetype(T) && !(T <: ForwardDiff.Dual))

function promote_tspan_tstops(tspan::Tuple, tstops::Number, kwargs)
    return promote_tspan_tstops(tspan, (tstops,), kwargs)
end
function promote_tspan_tstops(tspan::Tuple, tstops::Union{AbstractArray, Tuple}, kwargs)
    _precludes_dual(eltype(tstops)) && return tspan
    any(t -> t isa ForwardDiff.Dual, tspan) && return tspan
    # Only stops that `initialize_tstops` keeps (strictly inside the `dt`-promoted
    # span the integrator sees) set the time type.
    t0, tf = _promote_tspan(tspan, kwargs)
    tdir = sign(tf - t0)
    Tdual = Union{}
    for t in tstops
        if t isa ForwardDiff.Dual && tdir * t0 < tdir * t < tdir * tf
            Tdual = promote_type(Tdual, typeof(t))
        end
    end
    Tdual === Union{} && return tspan
    T = promote_type(Tdual, typeof(t0), typeof(tf))
    return (convert(T, t0), convert(T, tf))
end
# Copy of the other prob2dtmin dispatch, just for optionality
function prob2dtmin(tspan, ::ForwardDiff.Dual, use_end_time)
    t1, t2 = tspan
    isfinite(t1) || throw(ArgumentError("t0 in the tspan `(t0, t1)` must be finite"))
    if use_end_time && isfinite(t2 - t1)
        return max(eps(t2), eps(t1))
    else
        return max(eps(typeof(t1)), eps(t1))
    end
end

function hasdualpromote(u0, t::Number)
    return hasmethod(
        ArrayInterface.promote_eltype,
        Tuple{Type{typeof(u0)}, Type{dualgen(eltype(u0))}}
    ) &&
        hasmethod(
        promote_rule,
        Tuple{Type{eltype(u0)}, Type{dualgen(eltype(u0))}}
    ) &&
        hasmethod(
        promote_rule,
        Tuple{Type{eltype(u0)}, Type{typeof(t)}}
    )
end

# The norm of a dual (or of an array of duals) is the RMS norm over all its components,
# i.e., the norm of the corresponding state of the sensitivity system.
@inline ODE_DEFAULT_NORM(u::ForwardDiff.Dual, ::Any) = sqrt(sse(u) / totallength(u))
@inline function ODE_DEFAULT_NORM(
        u::AbstractArray{<:ForwardDiff.Dual{Tag, T}},
        t::Any
    ) where {Tag, T}
    return sqrt(__sum(sse, u; init = sse(zero(T))) / totallength(u))
end
@inline function ODE_DEFAULT_NORM(u::ForwardDiff.Dual, ::ForwardDiff.Dual)
    return sqrt(sse(u) / totallength(u))
end
@inline function ODE_DEFAULT_NORM(
        u::AbstractArray{<:ForwardDiff.Dual{Tag, T}},
        ::ForwardDiff.Dual
    ) where {Tag, T}
    return sqrt(__sum(sse, u; init = sse(zero(T))) / totallength(u))
end

# Duals and complex numbers of duals with tag `T` and `N` partials.
const DualOrComplexDual{T, N} = Union{
    ForwardDiff.Dual{T, <:Any, N}, Complex{<:ForwardDiff.Dual{T, <:Any, N}},
}

# The value and the partials of a dual are the states of the corresponding sensitivity
# system. For a complex number of duals, they are the complex numbers formed by the values
# and by the partials of its real and imaginary parts, which are the states of the
# sensitivity system of a complex state.
@inline _dual_value(::Type{T}, x::ForwardDiff.Dual) where {T} = ForwardDiff.value(T, x)
@inline function _dual_value(::Type{T}, z::Complex) where {T}
    return complex(map(x -> _dual_value(T, x), reim(z))...)
end
@inline _dual_partials(::Type{T}, x::ForwardDiff.Dual) where {T} = ForwardDiff.partials(T, x).values
@inline function _dual_partials(::Type{T}, z::Complex) where {T}
    return map(complex, map(x -> _dual_partials(T, x), reim(z))...)
end

# Inverse of `_dual_value` and `_dual_partials` (also for duals without partials)
function _from_components(::Type{T}, value::Real, partials::Tuple) where {T}
    return ForwardDiff.Dual{T}(value, partials)
end
function _from_components(::Type{T}, value::Complex, partials::Tuple) where {T}
    return complex(
        ForwardDiff.Dual{T}(real(value), map(real, partials)),
        ForwardDiff.Dual{T}(imag(value), map(imag, partials))
    )
end

# The components of a dual (or a complex number of duals) are processed separately.
# Nested duals recurse.
@inline function componentwise(
        f::F, x::DualOrComplexDual{T, N}, xs::DualOrComplexDual{T, N}...
    ) where {F, T, N}
    ys = (x, xs...)
    g(zs...) = componentwise(f, zs...)
    value = g(map(y -> _dual_value(T, y), ys)...)
    partials = map(g, map(y -> _dual_partials(T, y), ys)...)
    return _from_components(T, value, partials)
end

# The residuals of a dual solve are identical to the residuals of the corresponding
# sensitivity system: the value and each partial are scaled by their own magnitude.
# Tolerances and `δ` are constants of the integration, not states: AD values, e.g. of
# default tolerances that released integrators derive from dual states, are dropped.
@inline function calculate_residuals(
        ũ::DualOrComplexDual{T, N}, u₀::DualOrComplexDual{T, N},
        u₁::DualOrComplexDual{T, N}, α, ρ, internalnorm, t
    ) where {T, N}
    α, ρ = unitfulvalue(α), unitfulvalue(ρ)
    return componentwise(ũ, u₀, u₁) do x, y, z
        calculate_residuals(x, y, z, α, ρ, internalnorm, t)
    end
end

@inline function calculate_residuals(
        u₀::DualOrComplexDual{T, N}, u₁::DualOrComplexDual{T, N},
        α, ρ, internalnorm, t
    ) where {T, N}
    α, ρ = unitfulvalue(α), unitfulvalue(ρ)
    return componentwise(u₀, u₁) do x, y
        calculate_residuals(x, y, α, ρ, internalnorm, t)
    end
end

@inline function calculate_residuals(
        E₁::DualOrComplexDual{T, N}, E₂::DualOrComplexDual{T, N},
        u₀::DualOrComplexDual{T, N}, u₁::DualOrComplexDual{T, N},
        α::Real, ρ::Real, δ::Real, scalarnorm, t
    ) where {T, N}
    α, ρ, δ = unitfulvalue(α), unitfulvalue(ρ), unitfulvalue(δ)
    return componentwise(E₁, E₂, u₀, u₁) do a, b, x, y
        calculate_residuals(a, b, x, y, α, ρ, δ, scalarnorm, t)
    end
end

# Number and type of the components of a (possibly nested or complex) dual, i.e., of the
# states of the sensitivity system it represents.
_ncomponents(::Type{<:Number}) = 1
_ncomponents(::Type{ForwardDiff.Dual{T, V, N}}) where {T, V, N} = (N + 1) * _ncomponents(V)
_ncomponents(::Type{Complex{D}}) where {D <: ForwardDiff.Dual} = _ncomponents(D)

_componenttype(::Type{T}) where {T <: Number} = T
_componenttype(::Type{ForwardDiff.Dual{T, V, N}}) where {T, V, N} = _componenttype(V)
_componenttype(::Type{Complex{D}}) where {D <: ForwardDiff.Dual} = complex(_componenttype(D))

# The `i`th component of `x`. The order is the memory layout of (nested) duals: the
# components of the value first, then the ones of each partial.
@inline _component(x::Number, i::Int) = x
@inline function _component(x::ForwardDiff.Dual{T, V}, i::Int) where {T, V}
    j, k = divrem(i - 1, _ncomponents(V))
    y = j == 0 ? ForwardDiff.value(T, x) : @inbounds(ForwardDiff.partials(T, x, j))
    return _component(y, k + 1)
end
@inline function _component(z::Complex{<:ForwardDiff.Dual}, i::Int)
    return complex(map(x -> _component(x, i), reim(z))...)
end

# A vector without allocations. An `SVector` can only be used if StaticArrays is loaded.
struct TupleVector{T, N} <: AbstractVector{T}
    data::NTuple{N, T}
end
Base.size(::TupleVector{T, N}) where {T, N} = (N,)
Base.IndexStyle(::Type{<:TupleVector}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(x::TupleVector, i::Int) = x.data[i]

# The states of the sensitivity system as a flat vector, in the order of `_component`: all
# components of the first element, then the ones of the second element, etc. This is the memory
# layout of (nested) real duals, which are reinterpreted without copies if possible: on the CPU,
# and in dense arrays on other devices. Other arrays are copied.
@inline function _flatten(x::D) where {D <: DualOrComplexDual}
    return TupleVector(ntuple(i -> _component(x, i), Val(_ncomponents(D))))
end
function _flatten(x::AbstractArray{D}) where {D <: DualOrComplexDual}
    y = _flatten_data(DiffEqBase._without_names(x))
    return DiffEqBase._with_names(x, y, Val(_ncomponents(D)))
end
_flatten_data(x::AbstractArray) = _flatten_copy(x)
function _flatten_data(x::AbstractArray{D}) where {D <: ForwardDiff.Dual}
    # `reinterpret` supports only axes that can be resized, not e.g. the ones of `OffsetArray`s,
    # and no zero-dimensional arrays
    return if isbitstype(D) && (x isa DenseArray || _on_cpu(x)) &&
            axes(x) isa Tuple{Base.OneTo, Vararg{Base.OneTo}}
        vec(reinterpret(_componenttype(D), x))
    else
        _flatten_copy(x)
    end
end
@inline function _flatten(x::Union{SArray{<:Tuple, D}, MArray{<:Tuple, D}}) where {D <: DualOrComplexDual}
    n = _ncomponents(D)
    m = n * length(x)
    components = ntuple(Val(m)) do i
        j, k = divrem(i - 1, n)
        _component(@inbounds(x[j + 1]), k + 1)
    end
    return SVector{m, _componenttype(D)}(components)
end

function _flatten_copy(x::AbstractArray{D}) where {D}
    return vec(_component.(reshape(x[:], 1, :), 1:_ncomponents(D)))
end

# The partitions are flattened separately, which does not change the order of the components.
# Partitions can be numbers. Elements of partitions without duals are converted to duals with zero partials.
function _flatten(x::ArrayPartition{D}) where {D <: DualOrComplexDual}
    return ArrayPartition(map(y -> _flatten(_convert_eltype(D, y)), x.x))
end
_convert_eltype(::Type{D}, x::Number) where {D} = convert(D, x)
_convert_eltype(::Type{D}, x::AbstractArray{D}) where {D} = x
_convert_eltype(::Type{D}, x::AbstractArray) where {D} = D.(x)

# Whether the elements of (a wrapper of) an array are known to be in the memory of the CPU
_on_cpu(::Array) = true
function _on_cpu(x::AbstractArray)
    y = parent(x)
    return y !== x && _on_cpu(y)
end

# The norm for step size control is evaluated on the states of the sensitivity system,
# see `DiffEqBase.StepControlNorm`. The dispatch is on every call, not on the state.
const DualLike = Union{DualOrComplexDual, AbstractArray{<:DualOrComplexDual}}
@inline (n::DiffEqBase.StepControlNorm)(x::DualLike, t) = _flat_norm(n.norm, x, t)
@inline (n::DiffEqBase.StepControlNorm)(x, t::ForwardDiff.Dual) = n.norm(x, unitfulvalue(t))
@inline function (n::DiffEqBase.StepControlNorm)(x::DualLike, t::ForwardDiff.Dual)
    return _flat_norm(n.norm, x, unitfulvalue(t))
end

@inline _flat_norm(norm::F, x, t) where {F} = norm(_flatten(x), t)
# The default norm does not depend on the order of the components, so it is a reduction of `x`
@inline function _flat_norm(::typeof(ODE_DEFAULT_NORM), x::DualOrComplexDual, t)
    return sqrt(_sum_abs2(x) / _ncomponents(typeof(x)))
end
@inline function _flat_norm(::typeof(ODE_DEFAULT_NORM), x::AbstractArray{D}, t) where {D}
    s = sum(_sum_abs2, x; init = zero(real(_componenttype(D))))
    return sqrt(s / max(length(x) * _ncomponents(D), 1))
end
@inline function _sum_abs2(x::Number)
    return sum(ntuple(i -> abs2(_component(x, i)), Val(_ncomponents(typeof(x)))))
end

if !hasmethod(nextfloat, Tuple{ForwardDiff.Dual})
    # Type piracy. Should upstream
    function Base.nextfloat(d::ForwardDiff.Dual{T, V, N}) where {T, V, N}
        return ForwardDiff.Dual{T}(nextfloat(d.value), d.partials)
    end
    function Base.prevfloat(d::ForwardDiff.Dual{T, V, N}) where {T, V, N}
        return ForwardDiff.Dual{T}(prevfloat(d.value), d.partials)
    end
end

import PrecompileTools
PrecompileTools.@compile_workload begin
    # Scalar operations on Dual numbers (arithmetic, math functions, comparisons)
    d1 = dualT(1.0, ForwardDiff.Partials((0.5,)))
    d2 = dualT(2.0, ForwardDiff.Partials((1.0,)))
    s = 3.14

    # Arithmetic: Dual-Dual and Dual-scalar
    d1 + d2
    d1 - d2
    d1 * d2
    d1 / d2
    d1 + s
    s + d1
    d1 - s
    s - d1
    d1 * s
    s * d1
    d1 / s
    s / d1
    -d1
    abs(d1)

    # Powers and roots
    d1^2
    d1^3
    d2^0.5
    sqrt(d2)
    cbrt(d2)

    # Transcendental functions
    exp(d1)
    log(d2)
    sin(d1)
    cos(d1)
    tan(d1)
    asin(dualT(0.5, ForwardDiff.Partials((1.0,))))
    acos(dualT(0.5, ForwardDiff.Partials((1.0,))))
    atan(d1)
    atan(d1, d2)
    sinh(d1)
    cosh(d1)
    tanh(d1)

    # Comparisons (used in step size control, event detection)
    d1 < d2
    d1 > d2
    d1 <= d2
    d1 >= d2
    d1 == d2
    isnan(d1)
    isinf(d1)
    isfinite(d1)

    # min/max (used in limiters and error control)
    min(d1, d2)
    max(d1, d2)
    min(d1, s)
    max(d1, s)

    # Conversion and promotion
    zero(dualT)
    one(dualT)
    float(d1)
    ForwardDiff.value(d1)
    ForwardDiff.partials(d1)

    # Array operations on Vector{dualT}
    v1 = [d1, d2, dualT(0.0, ForwardDiff.Partials((0.0,)))]
    v2 = [d2, d1, dualT(1.0, ForwardDiff.Partials((0.1,)))]

    # Basic array ops
    v1 + v2
    v1 - v2
    v1 .* v2
    v1 ./ v2
    s .* v1
    v1 .+ s
    v1 .- s
    v1 .^ 2
    v1 .^ 0.5

    # In-place array operations
    out = similar(v1)
    out .= v1 .+ v2
    out .= v1 .- v2
    out .= v1 .* v2
    out .= s .* v1
    out .= v1 .* s .+ v2
    out .= v1 .* s .- v2 .* s

    # Reductions (used in norm calculations, error estimation)
    sum(v1)
    sum(abs2, v1)
    maximum(abs, v1)

    # LinearAlgebra operations
    using LinearAlgebra: dot, norm
    dot(v1, v2)
    norm(v1)
    norm(v1, Inf)
    norm(v1, 1)

    # copy / fill
    copy(v1)
    fill!(out, zero(dualT))

    # SubArray primitive broadcast operations for Float64 and Dual types.
    # These are generic building blocks used by any ODE function with views.
    # Note: fused multi-operand broadcast expressions (e.g. `dy .= k .* y1 .+ k .* y2 .* y3`)
    # create unique nested Broadcasted types per expression and cannot be generically precompiled.
    for T in (Float64, dualT)
        x = zeros(T, 4)
        dx = zeros(T, 4)
        sv1 = @view x[1:2]
        sv2 = @view x[3:4]
        dsv1 = @view dx[1:2]
        k = 0.04

        # Primitive SubArray broadcast operations
        dsv1 .= sv1
        dsv1 .= k .* sv1
        dsv1 .= sv1 .* sv2
        dsv1 .= sv1 .+ sv2
        dsv1 .= sv1 .- sv2
        dsv1 .= sv1 .^ 2
        dsv1 .= .-sv1
    end
end

end
