module OrdinaryDiffEqLinearEnzymeExt

@static if isempty(VERSION.prerelease)
    import OrdinaryDiffEqLinear
    import Enzyme

    # Force a cache miss during Enzyme differentiation so `perform_step!`
    # recomputes the matrix exponential and preserves derivatives w.r.t. `dt` and `A`.
    function Enzyme.EnzymeRules.forward(
            config::Enzyme.EnzymeRules.FwdConfig,
            ::Enzyme.Const{typeof(OrdinaryDiffEqLinear._can_reuse_exp_matrix)},
            ::Type{RT},
            exp_matrix_cache::Enzyme.Annotation{<:OrdinaryDiffEqLinear.LinearExponentialMatrixCache},
            dt::Enzyme.Annotation,
            A::Enzyme.Annotation,
        ) where {RT <: Enzyme.Annotation}
        if !Enzyme.EnzymeRules.needs_shadow(config)
            return Enzyme.EnzymeRules.needs_primal(config) ? false : nothing
        end
        w = Enzyme.EnzymeRules.width(config)
        shadow = w == 1 ? false : ntuple(Returns(false), Val(w))
        return if Enzyme.EnzymeRules.needs_primal(config)
            w == 1 ? Enzyme.Duplicated(false, shadow) : Enzyme.BatchDuplicated(false, shadow)
        else
            shadow
        end
    end

    @inline function _zero_active_adjoint(config, arg::Enzyme.Active)
        w = Enzyme.EnzymeRules.width(config)
        z = Enzyme.make_zero(arg.val)
        return w == 1 ? z : ntuple(Returns(z), Val(w))
    end
    @inline _zero_active_adjoint(config, ::Enzyme.Annotation) = nothing

    function Enzyme.EnzymeRules.augmented_primal(
            config::Enzyme.EnzymeRules.RevConfig,
            ::Enzyme.Const{typeof(OrdinaryDiffEqLinear._can_reuse_exp_matrix)},
            ::Type{RT},
            exp_matrix_cache::Enzyme.Annotation{<:OrdinaryDiffEqLinear.LinearExponentialMatrixCache},
            dt::Enzyme.Annotation,
            A::Enzyme.Annotation,
        ) where {RT <: Enzyme.Annotation}
        primal = Enzyme.EnzymeRules.needs_primal(config) ? false : nothing
        shadow = if Enzyme.EnzymeRules.needs_shadow(config)
            w = Enzyme.EnzymeRules.width(config)
            w == 1 ? false : ntuple(Returns(false), Val(w))
        else
            nothing
        end
        return Enzyme.EnzymeRules.AugmentedReturn(primal, shadow, nothing)
    end

    function Enzyme.EnzymeRules.reverse(
            config::Enzyme.EnzymeRules.RevConfig,
            ::Enzyme.Const{typeof(OrdinaryDiffEqLinear._can_reuse_exp_matrix)},
            dret,
            tape,
            exp_matrix_cache::Enzyme.Annotation{<:OrdinaryDiffEqLinear.LinearExponentialMatrixCache},
            dt::Enzyme.Annotation,
            A::Enzyme.Annotation,
        )
        return (
            _zero_active_adjoint(config, exp_matrix_cache),
            _zero_active_adjoint(config, dt),
            _zero_active_adjoint(config, A),
        )
    end
end

end
