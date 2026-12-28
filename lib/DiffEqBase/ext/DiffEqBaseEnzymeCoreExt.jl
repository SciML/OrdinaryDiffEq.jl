module DiffEqBaseEnzymeCoreExt

using DiffEqBase: DiffEqBase
using EnzymeCore: Annotation, BatchDuplicated, Const, Duplicated, EnzymeRules,
    make_zero

function _unsupported_active_rhs_wrapper(rhs)
    return error(
        "Enzyme differentiation through `FunctionWrappersWrapper` is not supported when " *
            "`f` ($(typeof(rhs))) carries differentiable closed-over state. Pass " *
            "differentiated parameters via `p` or use `SciMLBase.FullSpecialize`."
    )
end

@inline _zero_wrapper_shadow(::Val{1}, val) = make_zero(val)
@inline _zero_wrapper_shadow(::Val{W}, val) where {W} =
    ntuple(_ -> make_zero(val), Val(W))

# `FunctionWrapper` stores a raw C function pointer (`ptrtoint`) into a mutable
# struct. When `f` is constant (the common case where differentiated state flows
# through `u0` and `p`), constructing the wrapper outside Enzyme's IR avoids a
# spurious runtime-activity error while attaching a zero shadow when stored in
# an active `ODEProblem`.
function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(DiffEqBase._wrap_function_wrapper)},
        ::Type{RT},
        rhs::Annotation,
        args_type::Const{<:Type},
        ret_type::Const{<:Type},
    ) where {W, RT}
    rhs isa Const || _unsupported_active_rhs_wrapper(rhs.val)
    val = DiffEqBase._wrap_function_wrapper(rhs.val, args_type.val, ret_type.val)
    primal = EnzymeRules.needs_primal(config) ? val : nothing
    shadow = EnzymeRules.needs_shadow(config) ? _zero_wrapper_shadow(Val(W), val) : nothing
    return EnzymeRules.AugmentedReturn(primal, shadow, nothing)
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(DiffEqBase._wrap_function_wrapper)},
        ::Type{RT},
        tape,
        rhs::Annotation,
        args_type::Const{<:Type},
        ret_type::Const{<:Type},
    ) where {W, RT}
    return (nothing, nothing, nothing)
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W},
        ::Const{typeof(DiffEqBase._wrap_function_wrapper)},
        ::Type{RT},
        rhs::Annotation,
        args_type::Const{<:Type},
        ret_type::Const{<:Type},
    ) where {W, RT}
    rhs isa Const || _unsupported_active_rhs_wrapper(rhs.val)
    val = DiffEqBase._wrap_function_wrapper(rhs.val, args_type.val, ret_type.val)
    primal = EnzymeRules.needs_primal(config) ? val : nothing
    EnzymeRules.needs_shadow(config) || return primal
    shadow = _zero_wrapper_shadow(Val(W), val)
    EnzymeRules.needs_primal(config) || return shadow
    return W == 1 ? Duplicated(primal, shadow) : BatchDuplicated(primal, shadow)
end

end
