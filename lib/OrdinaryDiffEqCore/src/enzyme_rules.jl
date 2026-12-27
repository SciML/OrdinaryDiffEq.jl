function EnzymeCore.EnzymeRules.inactive(
        ::typeof(increment_nf!), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive_noinl(
        ::typeof(fixed_t_for_tstop_error!), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(increment_accept!), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(increment_reject!), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive_noinl(
        ::typeof(check_error!), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(init_progress), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(log_step!), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(final_progress), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(ode_determine_initdt), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(finalize_callbacks_on_exception!), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(SciMLBase.log_numerical_instability), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(Core.kwcall), ::Any, ::typeof(SciMLBase.log_numerical_instability), args...
    )
    return true
end

@inline _enzyme_arg_shadow(x::Union{EnzymeCore.Duplicated, EnzymeCore.DuplicatedNoNeed}) = x.dval
@inline _enzyme_arg_shadow(x::EnzymeCore.MixedDuplicated) = x.dval[]
@inline _enzyme_arg_shadow(x::EnzymeCore.Const) = EnzymeCore.make_zero(x.val)

@inline _enzyme_arg_shadow_lane(
    x::Union{EnzymeCore.BatchDuplicated, EnzymeCore.BatchDuplicatedNoNeed}, w::Int
) = x.dval[w]
@inline _enzyme_arg_shadow_lane(x::EnzymeCore.BatchMixedDuplicated, w::Int) = x.dval[w][]
@inline _enzyme_arg_shadow_lane(x::EnzymeCore.Const, ::Int) = EnzymeCore.make_zero(x.val)

@inline _enzyme_zero_active(::Val{1}, x) = EnzymeCore.make_zero(x)
@inline _enzyme_zero_active(::Val{W}, x) where {W} = ntuple(_ -> EnzymeCore.make_zero(x), Val(W))

@inline _enzyme_shadow_tuple(::Val{1}, x) = (_enzyme_arg_shadow(x),)
@inline _enzyme_shadow_tuple(::Val{W}, x) where {W} =
    ntuple(w -> (_enzyme_arg_shadow_lane(x, w),), Val(W))

function EnzymeCore.EnzymeRules.augmented_primal(
        config::EnzymeCore.EnzymeRules.RevConfigWidth{W},
        ::EnzymeCore.Const{typeof(_shadow_tuple)},
        ::Type{RT},
        x::EnzymeCore.Annotation{<:Array},
        anchor::EnzymeCore.Annotation
    ) where {W, RT}
    primal = EnzymeCore.EnzymeRules.needs_primal(config) ? (x.val,) : nothing
    shadow = EnzymeCore.EnzymeRules.needs_shadow(config) ?
        _enzyme_shadow_tuple(Val(W), x) : nothing
    return EnzymeCore.EnzymeRules.AugmentedReturn(primal, shadow, nothing)
end

function EnzymeCore.EnzymeRules.reverse(
        ::EnzymeCore.EnzymeRules.RevConfigWidth{W},
        ::EnzymeCore.Const{typeof(_shadow_tuple)},
        ::Type{RT},
        tape,
        x::EnzymeCore.Annotation{<:Array},
        anchor::EnzymeCore.Annotation
    ) where {W, RT}
    danchor = anchor isa EnzymeCore.Active ? _enzyme_zero_active(Val(W), anchor.val) : nothing
    return (nothing, danchor)
end

function EnzymeCore.EnzymeRules.forward(
        config::EnzymeCore.EnzymeRules.FwdConfigWidth{W},
        ::EnzymeCore.Const{typeof(_shadow_tuple)},
        ::Type{RT},
        x::EnzymeCore.Annotation{<:Array},
        anchor::EnzymeCore.Annotation
    ) where {W, RT}
    primal = EnzymeCore.EnzymeRules.needs_primal(config) ? (x.val,) : nothing
    EnzymeCore.EnzymeRules.needs_shadow(config) || return primal
    shadow = _enzyme_shadow_tuple(Val(W), x)
    EnzymeCore.EnzymeRules.needs_primal(config) || return shadow
    return W == 1 ? EnzymeCore.Duplicated(primal, shadow) :
        EnzymeCore.BatchDuplicated(primal, shadow)
end

# Discrete time-grid index helpers have zero derivative; block inlining so
# Enzyme treats the index as constant.
function EnzymeCore.EnzymeRules.inactive(
        ::typeof(_searchsortedfirst), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(_searchsortedlast), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(_ts_grid_kind), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(ts_hint_start), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(reprobe_ts_hint!), args...
    )
    return true
end

function EnzymeCore.EnzymeRules.inactive(
        ::typeof(maybe_reprobe_ts_hint!), args...
    )
    return true
end
