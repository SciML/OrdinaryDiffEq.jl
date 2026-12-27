# Accumulate Runge-Kutta stage and interpolant linear combinations one stage at
# a time through small `@noinline` kernels rather than expanding wide
# multi-array broadcasts into `perform_step!`, `_ode_addsteps!`, and
# `_ode_interpolant(!)`. This keeps LLVM IR size and register pressure bounded
# while preserving zero allocations for in-place caches and single-allocation
# updates for out-of-place `Array` states.

@inline _verner_scale_coeff(::Nothing, c) = c
@inline _verner_scale_coeff(s, c) = s * c

@inline _verner_weighted_sum(ks::Tuple{Any}, cs::Tuple{Any}) = ks[1] * cs[1]
@inline function _verner_weighted_sum(ks::Tuple, cs::Tuple)
    return @muladd ks[1] * cs[1] + _verner_weighted_sum(Base.tail(ks), Base.tail(cs))
end

Base.@noinline function _verner_axpy!(
        out::Array{T, D}, c, kj::Array{K, D}
    ) where {T <: Number, K <: Number, D}
    @inbounds @simd for i in eachindex(out, kj)
        out[i] = muladd(c, kj[i], out[i])
    end
    return nothing
end

Base.@noinline function _verner_scale!(
        out::Array{T, D}, c, kj::Array{K, D}
    ) where {T <: Number, K <: Number, D}
    @inbounds @simd for i in eachindex(out, kj)
        out[i] = c * kj[i]
    end
    return nothing
end

Base.@noinline function _verner_add!(
        out::Array{T, D}, src::Array{S, D}
    ) where {T <: Number, S <: Number, D}
    @inbounds @simd for i in eachindex(out, src)
        out[i] += src[i]
    end
    return nothing
end

Base.@noinline function _verner_y0_axpy!(
        out::Array{T, D}, y0::Array{T0, D}, c, s::Array{S, D}
    ) where {T <: Number, T0 <: Number, S <: Number, D}
    @inbounds @simd for i in eachindex(out, y0, s)
        out[i] = muladd(c, s[i], y0[i])
    end
    return nothing
end

Base.@noinline function _verner_dot(
        a::Array{T, D}, b::Array{S, D}
    ) where {T <: Real, S <: Real, D}
    acc = zero(zero(T) * zero(S))
    @inbounds @simd for i in eachindex(a, b)
        acc = muladd(a[i], b[i], acc)
    end
    return acc
end

Base.@noinline function _verner_bcast_axpy!(out, c, kj, thread)
    @.. broadcast = false thread = thread out = muladd(c, kj, out)
    return nothing
end

Base.@noinline function _verner_bcast_scale!(out, c, kj, thread)
    @.. broadcast = false thread = thread out = c * kj
    return nothing
end

# Compute `out = y0 + dt * sum_j cs[j] * ks[j]`.
@inline function _verner_lincomb!(out, y0, dt, ks, cs)
    return _verner_lincomb!(out, y0, dt, ks, cs, Serial())
end

Base.@noinline function _verner_lincomb!(
        out::Array{T, D}, y0::Array{T0, D}, dt::Real,
        ks::Tuple{Array{K, D}, Vararg{Array{K, D}, N}},
        cs::Tuple{C, Vararg{C, N}},
        thread::Serial
    ) where {T <: Real, T0 <: Real, K <: Real, D, N, C <: Real}
    if out !== y0
        copyto!(out, y0)
    end
    @inbounds for j in 1:(N + 1)
        _verner_axpy!(out, dt * cs[j], ks[j])
    end
    return out
end

@inline function _verner_lincomb!(
        out::Array{T, D}, y0::Array{T0, D}, dt,
        ks::Tuple{Array{K, D}, Vararg{Array{K, D}, N}},
        cs::Tuple{C, Vararg{C, N}},
        thread::Serial
    ) where {T <: Number, T0 <: Number, K <: Number, D, N, C}
    if out !== y0
        copyto!(out, y0)
    end
    @inbounds for j in 1:(N + 1)
        _verner_axpy!(out, dt * cs[j], ks[j])
    end
    return out
end

@inline function _verner_lincomb!(
        out, y0, dt, ks::NTuple{N, Any}, cs::NTuple{N, Any}, thread
    ) where {N}
    if out !== y0
        @.. broadcast = false thread = thread out = y0
    end
    @inbounds for j in 1:N
        _verner_bcast_axpy!(out, dt * cs[j], ks[j], thread)
    end
    return out
end

# Compute `out = scale * sum_j cs[j] * ks[j]` (`scale === nothing` means unscaled).
@inline function _verner_scaled_lincomb!(out, scale, ks, cs)
    return _verner_scaled_lincomb!(out, scale, ks, cs, Serial())
end

Base.@noinline function _verner_scaled_lincomb!(
        out::Array{T, D}, scale::Union{Nothing, Real},
        ks::Tuple{Array{K, D}, Vararg{Array{K, D}, N}},
        cs::Tuple{C, Vararg{C, N}},
        thread::Serial
    ) where {T <: Real, K <: Real, D, N, C <: Real}
    @inbounds begin
        _verner_scale!(out, _verner_scale_coeff(scale, cs[1]), ks[1])
        for j in 2:(N + 1)
            _verner_axpy!(out, _verner_scale_coeff(scale, cs[j]), ks[j])
        end
    end
    return out
end

@inline function _verner_scaled_lincomb!(
        out::Array{T, D}, scale,
        ks::Tuple{Array{K, D}, Vararg{Array{K, D}, N}},
        cs::Tuple{C, Vararg{C, N}},
        thread::Serial
    ) where {T <: Number, K <: Number, D, N, C}
    @inbounds begin
        _verner_scale!(out, _verner_scale_coeff(scale, cs[1]), ks[1])
        for j in 2:(N + 1)
            _verner_axpy!(out, _verner_scale_coeff(scale, cs[j]), ks[j])
        end
    end
    return out
end

@inline function _verner_scaled_lincomb!(
        out, scale, ks::NTuple{N, Any}, cs::NTuple{N, Any}, thread
    ) where {N}
    @inbounds begin
        _verner_bcast_scale!(out, _verner_scale_coeff(scale, cs[1]), ks[1], thread)
        for j in 2:N
            _verner_bcast_axpy!(out, _verner_scale_coeff(scale, cs[j]), ks[j], thread)
        end
    end
    return out
end

# Out-of-place `y0 + dt * sum_j cs[j] * ks[j]`.
Base.@noinline function _verner_lincomb(
        y0::Array{T, D}, dt::Real,
        ks::Tuple{Array{K, D}, Vararg{Array{K, D}, N}},
        cs::Tuple{C, Vararg{C, N}}
    ) where {T <: Real, K <: Real, D, N, C <: Real}
    RT = typeof(zero(T) + (dt * cs[1]) * zero(K))
    out = similar(y0, RT)
    return _verner_lincomb!(out, y0, dt, ks, cs, Serial())
end

@inline function _verner_lincomb(
        y0::Union{Array{T, D}, SubArray{T, D}}, dt,
        ks::Tuple{
            Union{Array{K, D}, SubArray{K, D}},
            Vararg{Union{Array{K, D}, SubArray{K, D}}, N},
        },
        cs::Tuple{C, Vararg{C, N}}
    ) where {T <: Number, K <: Number, D, N, C}
    RT = typeof(zero(T) + (dt * cs[1]) * zero(K))
    out = similar(y0, RT)
    return _verner_lincomb!(out, y0, dt, ks, cs, Serial())
end

@inline function _verner_lincomb(y0, dt, ks::NTuple{N, Any}, cs::NTuple{N, Any}) where {N}
    return @muladd y0 + dt * _verner_weighted_sum(ks, cs)
end

# Out-of-place `scale * sum_j cs[j] * ks[j]` (`scale === nothing` means unscaled).
Base.@noinline function _verner_scaled_lincomb(
        scale::Union{Nothing, Real},
        ks::Tuple{Array{K, D}, Vararg{Array{K, D}, N}},
        cs::Tuple{C, Vararg{C, N}}
    ) where {K <: Real, D, N, C <: Real}
    RT = typeof(_verner_scale_coeff(scale, cs[1]) * zero(K))
    out = similar(ks[1], RT)
    return _verner_scaled_lincomb!(out, scale, ks, cs, Serial())
end

@inline function _verner_scaled_lincomb(
        scale,
        ks::Tuple{
            Union{Array{K, D}, SubArray{K, D}},
            Vararg{Union{Array{K, D}, SubArray{K, D}}, N},
        },
        cs::Tuple{C, Vararg{C, N}}
    ) where {K <: Number, D, N, C}
    RT = typeof(_verner_scale_coeff(scale, cs[1]) * zero(K))
    out = similar(ks[1], RT)
    return _verner_scaled_lincomb!(out, scale, ks, cs, Serial())
end

@inline function _verner_scaled_lincomb(
        scale, ks::NTuple{N, Any}, cs::NTuple{N, Any}
    ) where {N}
    s = _verner_weighted_sum(ks, cs)
    return scale === nothing ? s : s * scale
end
