module OrdinaryDiffEqVernerEnzymeCoreExt

using EnzymeCore:
    Active, Annotation, BatchDuplicated, BatchDuplicatedNoNeed,
    BatchMixedDuplicated, Const, Duplicated, DuplicatedNoNeed,
    EnzymeRules, MixedDuplicated, make_zero
using FastBroadcast: Serial
using OrdinaryDiffEqVerner:
    RKV76IIaTableau,
    Vern6ExtraStages, Vern6InterpolationCoefficients, Vern6Tableau,
    Vern7ExtraStages, Vern7InterpolationCoefficients, Vern7Tableau,
    Vern8ExtraStages, Vern8InterpolationCoefficients, Vern8Tableau,
    Vern9ExtraStages, Vern9InterpolationCoefficients, Vern9Tableau,
    _verner_add!, _verner_axpy!, _verner_dot, _verner_lincomb,
    _verner_lincomb!, _verner_scale!, _verner_scale_coeff,
    _verner_scaled_lincomb, _verner_scaled_lincomb!, _verner_y0_axpy!

EnzymeRules.inactive_type(::Type{<:Vern6ExtraStages}) = true
EnzymeRules.inactive_type(::Type{<:Vern6InterpolationCoefficients}) = true
EnzymeRules.inactive_type(::Type{<:Vern6Tableau}) = true
EnzymeRules.inactive_type(::Type{<:Vern7ExtraStages}) = true
EnzymeRules.inactive_type(::Type{<:Vern7InterpolationCoefficients}) = true
EnzymeRules.inactive_type(::Type{<:Vern7Tableau}) = true
EnzymeRules.inactive_type(::Type{<:Vern8ExtraStages}) = true
EnzymeRules.inactive_type(::Type{<:Vern8InterpolationCoefficients}) = true
EnzymeRules.inactive_type(::Type{<:Vern8Tableau}) = true
EnzymeRules.inactive_type(::Type{<:Vern9ExtraStages}) = true
EnzymeRules.inactive_type(::Type{<:Vern9InterpolationCoefficients}) = true
EnzymeRules.inactive_type(::Type{<:Vern9Tableau}) = true
EnzymeRules.inactive_type(::Type{<:RKV76IIaTableau}) = true

@inline _shadow1(x::Union{Duplicated, DuplicatedNoNeed}) = x.dval
@inline _shadow1(x::MixedDuplicated) = x.dval[]
@inline _shadow1(x::Const) = make_zero(x.val)

@inline _shadow_lane(x::Union{Duplicated, DuplicatedNoNeed}, ::Int) = x.dval
@inline _shadow_lane(x::MixedDuplicated, ::Int) = x.dval[]
@inline _shadow_lane(x::Union{BatchDuplicated, BatchDuplicatedNoNeed}, w::Int) = x.dval[w]
@inline _shadow_lane(x::BatchMixedDuplicated, w::Int) = x.dval[w][]
@inline _shadow_lane(x::Const, ::Int) = make_zero(x.val)

@inline _return_shadow(::Val{1}, x) = _shadow1(x)
@inline _return_shadow(::Val{W}, x) where {W} = ntuple(w -> _shadow_lane(x, w), Val(W))

@inline _zero_active(::Val{1}, x) = zero(x)
@inline _zero_active(::Val{W}, x) where {W} = ntuple(_ -> zero(x), Val(W))

@inline function _sum_ks!(
        s::Array{T, D},
        ks::Tuple{Array{K, D}, Vararg{Array{K, D}, N}},
        cs::Tuple{C, Vararg{C, N}}
    ) where {T <: Real, K <: Real, D, N, C <: Real}
    @inbounds begin
        _verner_scale!(s, cs[1], ks[1])
        for j in 2:(N + 1)
            _verner_axpy!(s, cs[j], ks[j])
        end
    end
    return s
end

@inline function _copy_ks(
        ks::Tuple{Array{K, D}, Vararg{Array{K, D}, N}}
    ) where {N, K, D}
    copies = Vector{Array{K, D}}(undef, N + 1)
    @inbounds for j in 1:(N + 1)
        copies[j] = copy(ks[j])
    end
    return copies
end

@inline _rev_dcs(::Array, ks_tape, ::Const, scale_val) = nothing
@inline function _rev_dcs(
        dout::Array{T, D}, ks_tape::Vector{Array{K, D}},
        ::Active{Tuple{C, Vararg{C, N}}}, scale_val::S
    ) where {T <: Real, K <: Real, D, N, C <: Real, S}
    return ntuple(Val(N + 1)) do j
        p = _verner_dot(dout, @inbounds ks_tape[j])
        return convert(C, _verner_scale_coeff(scale_val, p))
    end
end

@inline _rev_ddt(::Array, ::Const, ks_tape, cs) = nothing
@inline function _rev_ddt(
        dout::Array{T, D}, ::Active{DT}, ks_tape::Array{S, D}, ::Const
    ) where {T <: Real, DT <: Real, S <: Real, D}
    return convert(DT, _verner_dot(dout, ks_tape))
end
@inline function _rev_ddt(
        dout::Array{T, D}, ::Active{DT}, ks_tape::Vector{Array{K, D}},
        cs::Active{Tuple{C, Vararg{C, N}}}
    ) where {T <: Real, DT <: Real, K <: Real, D, N, C <: Real}
    acc = zero(DT)
    @inbounds for j in 1:(N + 1)
        acc += convert(DT, cs.val[j] * _verner_dot(dout, ks_tape[j]))
    end
    return acc
end

@inline function _rev_scalar_and_coeffs(dout, dt, ks_tape, cs, scale_val)
    return _rev_ddt(dout, dt, ks_tape, cs), _rev_dcs(dout, ks_tape, cs, scale_val)
end

@inline function _rev_accumulate_ks!(
        dout::Array{T, D},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs_val::Tuple{C, Vararg{C, N}}, scale_val, w::Int
    ) where {T <: Real, K <: Real, D, N, C <: Real}
    ks isa Const && return nothing
    dks = _shadow_lane(ks, w)
    @inbounds for j in 1:(N + 1)
        _verner_axpy!(dks[j], _verner_scale_coeff(scale_val, cs_val[j]), dout)
    end
    return nothing
end

# ---------------------------------------------------------------------------
# In-place `_verner_lincomb!(out, y0, dt, ks, cs, thread::Serial)`
# ---------------------------------------------------------------------------
function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_verner_lincomb!)},
        ::Type{RT},
        out::Annotation{Array{T, D}},
        y0::Annotation{Array{T0, D}},
        dt::Annotation{<:Real},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}},
        thread::Const{Serial}
    ) where {W, RT, T <: Real, T0 <: Real, K <: Real, D, N, C <: Real}
    tape = if out isa Const
        _verner_lincomb!(out.val, y0.val, dt.val, ks.val, cs.val, thread.val)
        nothing
    elseif cs isa Active
        ks_copy = _copy_ks(ks.val)
        _verner_lincomb!(out.val, y0.val, dt.val, ks.val, cs.val, thread.val)
        ks_copy
    elseif dt isa Active
        s = similar(out.val)
        _sum_ks!(s, ks.val, cs.val)
        _verner_y0_axpy!(out.val, y0.val, dt.val, s)
        s
    else
        _verner_lincomb!(out.val, y0.val, dt.val, ks.val, cs.val, thread.val)
        nothing
    end
    primal = EnzymeRules.needs_primal(config) ? out.val : nothing
    shadow = EnzymeRules.needs_shadow(config) ? _return_shadow(Val(W), out) : nothing
    return EnzymeRules.AugmentedReturn(primal, shadow, tape)
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_verner_lincomb!)},
        ::Type{RT},
        tape,
        out::Annotation{Array{T, D}},
        y0::Annotation{Array{T0, D}},
        dt::Annotation{<:Real},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}},
        thread::Const{Serial}
    ) where {W, RT, T <: Real, T0 <: Real, K <: Real, D, N, C <: Real}
    if out isa Const
        ddt = dt isa Active ? _zero_active(Val(W), dt.val) : nothing
        dcs = cs isa Active ? _zero_active(Val(W), cs.val) : nothing
        return (nothing, nothing, ddt, nothing, dcs, nothing)
    end
    same_y0 = !(y0 isa Const) && (out.val === y0.val)
    if W == 1
        dout = _shadow_lane(out, 1)
        ddt, dcs = _rev_scalar_and_coeffs(dout, dt, tape, cs, dt.val)
        _rev_accumulate_ks!(dout, ks, cs.val, dt.val, 1)
        if !same_y0
            if !(y0 isa Const)
                _verner_add!(_shadow_lane(y0, 1), dout)
            end
            fill!(dout, zero(T))
        end
        return (nothing, nothing, ddt, nothing, dcs, nothing)
    else
        res = ntuple(Val(W)) do w
            dout_w = _shadow_lane(out, w)
            ddt_w, dcs_w = _rev_scalar_and_coeffs(dout_w, dt, tape, cs, dt.val)
            _rev_accumulate_ks!(dout_w, ks, cs.val, dt.val, w)
            if !same_y0
                if !(y0 isa Const)
                    _verner_add!(_shadow_lane(y0, w), dout_w)
                end
                fill!(dout_w, zero(T))
            end
            return (ddt_w, dcs_w)
        end
        ddt = dt isa Active ? ntuple(w -> res[w][1], Val(W)) : nothing
        dcs = cs isa Active ? ntuple(w -> res[w][2], Val(W)) : nothing
        return (nothing, nothing, ddt, nothing, dcs, nothing)
    end
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W},
        ::Const{typeof(_verner_lincomb!)},
        ::Type{RT},
        out::Annotation{Array{T, D}},
        y0::Annotation{Array{T0, D}},
        dt::Annotation{<:Real},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}},
        thread::Const{Serial}
    ) where {W, RT, T <: Real, T0 <: Real, K <: Real, D, N, C <: Real}
    if !(out isa Const)
        need_s = !(dt isa Const)
        s = need_s ? _sum_ks!(similar(out.val), ks.val, cs.val) : nothing
        for w in 1:W
            dout = _shadow_lane(out, w)
            if y0 isa Const
                fill!(dout, zero(T))
            elseif dout !== _shadow_lane(y0, w)
                copyto!(dout, _shadow_lane(y0, w))
            end
            if !(ks isa Const)
                dks = _shadow_lane(ks, w)
                @inbounds for j in 1:(N + 1)
                    _verner_axpy!(dout, dt.val * cs.val[j], dks[j])
                end
            end
            if !(cs isa Const)
                dcs = _shadow_lane(cs, w)
                @inbounds for j in 1:(N + 1)
                    _verner_axpy!(dout, dt.val * dcs[j], ks.val[j])
                end
            end
            if need_s
                ddt = _shadow_lane(dt, w)
                _verner_axpy!(dout, ddt, s)
            end
        end
        if need_s
            _verner_y0_axpy!(out.val, y0.val, dt.val, s)
        else
            _verner_lincomb!(out.val, y0.val, dt.val, ks.val, cs.val, thread.val)
        end
    else
        _verner_lincomb!(out.val, y0.val, dt.val, ks.val, cs.val, thread.val)
    end
    primal = EnzymeRules.needs_primal(config) ? out.val : nothing
    EnzymeRules.needs_shadow(config) || return primal
    shadow = _return_shadow(Val(W), out)
    EnzymeRules.needs_primal(config) || return shadow
    return W == 1 ? Duplicated(primal, shadow) : BatchDuplicated(primal, shadow)
end

# ---------------------------------------------------------------------------
# Out-of-place `_verner_lincomb(y0, dt, ks, cs)`
# ---------------------------------------------------------------------------
function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_verner_lincomb)},
        ::Type{RT},
        y0::Annotation{Array{T, D}},
        dt::Annotation{<:Real},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}}
    ) where {W, RT, T <: Real, K <: Real, D, N, C <: Real}
    RT_el = typeof(zero(T) + (dt.val * cs.val[1]) * zero(K))
    out = similar(y0.val, RT_el)
    if !EnzymeRules.needs_shadow(config)
        _verner_lincomb!(out, y0.val, dt.val, ks.val, cs.val, Serial())
        primal = EnzymeRules.needs_primal(config) ? out : nothing
        return EnzymeRules.AugmentedReturn(primal, nothing, nothing)
    end
    ks_tape = if cs isa Active
        ks_copy = _copy_ks(ks.val)
        _verner_lincomb!(out, y0.val, dt.val, ks.val, cs.val, Serial())
        ks_copy
    elseif dt isa Active
        s = similar(out)
        _sum_ks!(s, ks.val, cs.val)
        _verner_y0_axpy!(out, y0.val, dt.val, s)
        s
    else
        _verner_lincomb!(out, y0.val, dt.val, ks.val, cs.val, Serial())
        nothing
    end
    dout = W == 1 ? zero(out) : ntuple(_ -> zero(out), Val(W))
    primal = EnzymeRules.needs_primal(config) ? out : nothing
    return EnzymeRules.AugmentedReturn(primal, dout, (dout, ks_tape))
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_verner_lincomb)},
        ::Type{RT},
        tape,
        y0::Annotation{Array{T, D}},
        dt::Annotation{<:Real},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}}
    ) where {W, RT, T <: Real, K <: Real, D, N, C <: Real}
    if tape === nothing
        ddt = dt isa Active ? _zero_active(Val(W), dt.val) : nothing
        dcs = cs isa Active ? _zero_active(Val(W), cs.val) : nothing
        return (nothing, ddt, nothing, dcs)
    end
    dout_all, ks_tape = tape
    if W == 1
        dout = dout_all
        ddt, dcs = _rev_scalar_and_coeffs(dout, dt, ks_tape, cs, dt.val)
        _rev_accumulate_ks!(dout, ks, cs.val, dt.val, 1)
        if !(y0 isa Const)
            _verner_add!(_shadow_lane(y0, 1), dout)
        end
        fill!(dout, zero(eltype(dout)))
        return (nothing, ddt, nothing, dcs)
    else
        res = ntuple(Val(W)) do w
            dout_w = dout_all[w]
            ddt_w, dcs_w = _rev_scalar_and_coeffs(dout_w, dt, ks_tape, cs, dt.val)
            _rev_accumulate_ks!(dout_w, ks, cs.val, dt.val, w)
            if !(y0 isa Const)
                _verner_add!(_shadow_lane(y0, w), dout_w)
            end
            fill!(dout_w, zero(eltype(dout_w)))
            return (ddt_w, dcs_w)
        end
        ddt = dt isa Active ? ntuple(w -> res[w][1], Val(W)) : nothing
        dcs = cs isa Active ? ntuple(w -> res[w][2], Val(W)) : nothing
        return (nothing, ddt, nothing, dcs)
    end
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W},
        ::Const{typeof(_verner_lincomb)},
        ::Type{RT},
        y0::Annotation{Array{T, D}},
        dt::Annotation{<:Real},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}}
    ) where {W, RT, T <: Real, K <: Real, D, N, C <: Real}
    RT_el = typeof(zero(T) + (dt.val * cs.val[1]) * zero(K))
    out = similar(y0.val, RT_el)
    if !EnzymeRules.needs_shadow(config)
        _verner_lincomb!(out, y0.val, dt.val, ks.val, cs.val, Serial())
        return EnzymeRules.needs_primal(config) ? out : nothing
    end
    need_s = !(dt isa Const)
    s = need_s ? _sum_ks!(similar(out), ks.val, cs.val) : nothing
    if need_s
        _verner_y0_axpy!(out, y0.val, dt.val, s)
    else
        _verner_lincomb!(out, y0.val, dt.val, ks.val, cs.val, Serial())
    end
    douts = ntuple(Val(W)) do w
        dout = zero(out)
        if !(y0 isa Const)
            copyto!(dout, _shadow_lane(y0, w))
        end
        if !(ks isa Const)
            dks = _shadow_lane(ks, w)
            @inbounds for j in 1:(N + 1)
                _verner_axpy!(dout, dt.val * cs.val[j], dks[j])
            end
        end
        if !(cs isa Const)
            dcs = _shadow_lane(cs, w)
            @inbounds for j in 1:(N + 1)
                _verner_axpy!(dout, dt.val * dcs[j], ks.val[j])
            end
        end
        if need_s
            _verner_axpy!(dout, _shadow_lane(dt, w), s)
        end
        return dout
    end
    shadow = W == 1 ? douts[1] : douts
    EnzymeRules.needs_primal(config) || return shadow
    return W == 1 ? Duplicated(out, shadow) : BatchDuplicated(out, shadow)
end

# ---------------------------------------------------------------------------
# In-place `_verner_scaled_lincomb!(out, scale, ks, cs, thread::Serial)`
# ---------------------------------------------------------------------------
function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_verner_scaled_lincomb!)},
        ::Type{RT},
        out::Annotation{Array{T, D}},
        scale::Annotation{<:Union{Nothing, Real}},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}},
        thread::Const{Serial}
    ) where {W, RT, T <: Real, K <: Real, D, N, C <: Real}
    tape = if out isa Const
        _verner_scaled_lincomb!(out.val, scale.val, ks.val, cs.val, thread.val)
        nothing
    elseif cs isa Active
        ks_copy = _copy_ks(ks.val)
        _verner_scaled_lincomb!(out.val, scale.val, ks.val, cs.val, thread.val)
        ks_copy
    elseif scale isa Active
        s = similar(out.val)
        _sum_ks!(s, ks.val, cs.val)
        _verner_scale!(out.val, scale.val, s)
        s
    else
        _verner_scaled_lincomb!(out.val, scale.val, ks.val, cs.val, thread.val)
        nothing
    end
    primal = EnzymeRules.needs_primal(config) ? out.val : nothing
    shadow = EnzymeRules.needs_shadow(config) ? _return_shadow(Val(W), out) : nothing
    return EnzymeRules.AugmentedReturn(primal, shadow, tape)
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_verner_scaled_lincomb!)},
        ::Type{RT},
        tape,
        out::Annotation{Array{T, D}},
        scale::Annotation{<:Union{Nothing, Real}},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}},
        thread::Const{Serial}
    ) where {W, RT, T <: Real, K <: Real, D, N, C <: Real}
    if out isa Const
        dscale = scale isa Active ? _zero_active(Val(W), scale.val) : nothing
        dcs = cs isa Active ? _zero_active(Val(W), cs.val) : nothing
        return (nothing, dscale, nothing, dcs, nothing)
    end
    if W == 1
        dout = _shadow_lane(out, 1)
        dscale, dcs = _rev_scalar_and_coeffs(dout, scale, tape, cs, scale.val)
        _rev_accumulate_ks!(dout, ks, cs.val, scale.val, 1)
        fill!(dout, zero(T))
        return (nothing, dscale, nothing, dcs, nothing)
    else
        res = ntuple(Val(W)) do w
            dout_w = _shadow_lane(out, w)
            dscale_w, dcs_w = _rev_scalar_and_coeffs(dout_w, scale, tape, cs, scale.val)
            _rev_accumulate_ks!(dout_w, ks, cs.val, scale.val, w)
            fill!(dout_w, zero(T))
            return (dscale_w, dcs_w)
        end
        dscale = scale isa Active ? ntuple(w -> res[w][1], Val(W)) : nothing
        dcs = cs isa Active ? ntuple(w -> res[w][2], Val(W)) : nothing
        return (nothing, dscale, nothing, dcs, nothing)
    end
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W},
        ::Const{typeof(_verner_scaled_lincomb!)},
        ::Type{RT},
        out::Annotation{Array{T, D}},
        scale::Annotation{<:Union{Nothing, Real}},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}},
        thread::Const{Serial}
    ) where {W, RT, T <: Real, K <: Real, D, N, C <: Real}
    if !(out isa Const)
        need_s = !(scale isa Const)
        s = need_s ? _sum_ks!(similar(out.val), ks.val, cs.val) : nothing
        for w in 1:W
            dout = _shadow_lane(out, w)
            fill!(dout, zero(T))
            if !(ks isa Const)
                dks = _shadow_lane(ks, w)
                @inbounds for j in 1:(N + 1)
                    _verner_axpy!(dout, _verner_scale_coeff(scale.val, cs.val[j]), dks[j])
                end
            end
            if !(cs isa Const)
                dcs = _shadow_lane(cs, w)
                @inbounds for j in 1:(N + 1)
                    _verner_axpy!(dout, _verner_scale_coeff(scale.val, dcs[j]), ks.val[j])
                end
            end
            if need_s
                _verner_axpy!(dout, _shadow_lane(scale, w), s)
            end
        end
        if need_s
            _verner_scale!(out.val, scale.val, s)
        else
            _verner_scaled_lincomb!(out.val, scale.val, ks.val, cs.val, thread.val)
        end
    else
        _verner_scaled_lincomb!(out.val, scale.val, ks.val, cs.val, thread.val)
    end
    primal = EnzymeRules.needs_primal(config) ? out.val : nothing
    EnzymeRules.needs_shadow(config) || return primal
    shadow = _return_shadow(Val(W), out)
    EnzymeRules.needs_primal(config) || return shadow
    return W == 1 ? Duplicated(primal, shadow) : BatchDuplicated(primal, shadow)
end

# ---------------------------------------------------------------------------
# Out-of-place `_verner_scaled_lincomb(scale, ks, cs)`
# ---------------------------------------------------------------------------
function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_verner_scaled_lincomb)},
        ::Type{RT},
        scale::Annotation{<:Union{Nothing, Real}},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}}
    ) where {W, RT, K <: Real, D, N, C <: Real}
    RT_el = typeof(_verner_scale_coeff(scale.val, cs.val[1]) * zero(K))
    out = similar(ks.val[1], RT_el)
    if !EnzymeRules.needs_shadow(config)
        _verner_scaled_lincomb!(out, scale.val, ks.val, cs.val, Serial())
        primal = EnzymeRules.needs_primal(config) ? out : nothing
        return EnzymeRules.AugmentedReturn(primal, nothing, nothing)
    end
    ks_tape = if cs isa Active
        ks_copy = _copy_ks(ks.val)
        _verner_scaled_lincomb!(out, scale.val, ks.val, cs.val, Serial())
        ks_copy
    elseif scale isa Active
        s = similar(out)
        _sum_ks!(s, ks.val, cs.val)
        _verner_scale!(out, scale.val, s)
        s
    else
        _verner_scaled_lincomb!(out, scale.val, ks.val, cs.val, Serial())
        nothing
    end
    dout = W == 1 ? zero(out) : ntuple(_ -> zero(out), Val(W))
    primal = EnzymeRules.needs_primal(config) ? out : nothing
    return EnzymeRules.AugmentedReturn(primal, dout, (dout, ks_tape))
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_verner_scaled_lincomb)},
        ::Type{RT},
        tape,
        scale::Annotation{<:Union{Nothing, Real}},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}}
    ) where {W, RT, K <: Real, D, N, C <: Real}
    if tape === nothing
        dscale = scale isa Active ? _zero_active(Val(W), scale.val) : nothing
        dcs = cs isa Active ? _zero_active(Val(W), cs.val) : nothing
        return (dscale, nothing, dcs)
    end
    dout_all, ks_tape = tape
    if W == 1
        dout = dout_all
        dscale, dcs = _rev_scalar_and_coeffs(dout, scale, ks_tape, cs, scale.val)
        _rev_accumulate_ks!(dout, ks, cs.val, scale.val, 1)
        fill!(dout, zero(eltype(dout)))
        return (dscale, nothing, dcs)
    else
        res = ntuple(Val(W)) do w
            dout_w = dout_all[w]
            dscale_w, dcs_w = _rev_scalar_and_coeffs(dout_w, scale, ks_tape, cs, scale.val)
            _rev_accumulate_ks!(dout_w, ks, cs.val, scale.val, w)
            fill!(dout_w, zero(eltype(dout_w)))
            return (dscale_w, dcs_w)
        end
        dscale = scale isa Active ? ntuple(w -> res[w][1], Val(W)) : nothing
        dcs = cs isa Active ? ntuple(w -> res[w][2], Val(W)) : nothing
        return (dscale, nothing, dcs)
    end
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W},
        ::Const{typeof(_verner_scaled_lincomb)},
        ::Type{RT},
        scale::Annotation{<:Union{Nothing, Real}},
        ks::Annotation{<:Tuple{Array{K, D}, Vararg{Array{K, D}, N}}},
        cs::Annotation{<:Tuple{C, Vararg{C, N}}}
    ) where {W, RT, K <: Real, D, N, C <: Real}
    RT_el = typeof(_verner_scale_coeff(scale.val, cs.val[1]) * zero(K))
    out = similar(ks.val[1], RT_el)
    if !EnzymeRules.needs_shadow(config)
        _verner_scaled_lincomb!(out, scale.val, ks.val, cs.val, Serial())
        return EnzymeRules.needs_primal(config) ? out : nothing
    end
    need_s = !(scale isa Const)
    s = need_s ? _sum_ks!(similar(out), ks.val, cs.val) : nothing
    if need_s
        _verner_scale!(out, scale.val, s)
    else
        _verner_scaled_lincomb!(out, scale.val, ks.val, cs.val, Serial())
    end
    douts = ntuple(Val(W)) do w
        dout = zero(out)
        if !(ks isa Const)
            dks = _shadow_lane(ks, w)
            @inbounds for j in 1:(N + 1)
                _verner_axpy!(dout, _verner_scale_coeff(scale.val, cs.val[j]), dks[j])
            end
        end
        if !(cs isa Const)
            dcs = _shadow_lane(cs, w)
            @inbounds for j in 1:(N + 1)
                _verner_axpy!(dout, _verner_scale_coeff(scale.val, dcs[j]), ks.val[j])
            end
        end
        if need_s
            _verner_axpy!(dout, _shadow_lane(scale, w), s)
        end
        return dout
    end
    shadow = W == 1 ? douts[1] : douts
    EnzymeRules.needs_primal(config) || return shadow
    return W == 1 ? Duplicated(out, shadow) : BatchDuplicated(out, shadow)
end

end
