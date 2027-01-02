module DiffEqBaseMooncakeExt

import ChainRulesCore
import DiffEqBase
import Mooncake
import SciMLBase
import Mooncake: rrule!!, frule!!, CoDual, Dual, @is_primitive, MinimalCtx, NoRData,
    ReverseMode, primal, tangent, fdata, rdata, zero_tangent, instantiate, lazy_zero_rdata

const SolveUp = typeof(DiffEqBase.solve_up)
const Problem = SciMLBase.AbstractDEProblem
const Sensealg = Union{Nothing, SciMLBase.AbstractSensitivityAlgorithm}

@is_primitive MinimalCtx ReverseMode Tuple{SolveUp, Problem, Sensealg, Any, Any, Any}
@is_primitive MinimalCtx ReverseMode Tuple{
    typeof(Core.kwcall), NamedTuple, SolveUp, Problem, Sensealg, Any, Any, Any,
}

# Dispatch for auto-alg
@is_primitive MinimalCtx ReverseMode Tuple{SolveUp, Problem, Sensealg, Any, Any}
@is_primitive MinimalCtx ReverseMode Tuple{
    typeof(Core.kwcall), NamedTuple, SolveUp, Problem, Sensealg, Any, Any,
}

# The rule of `solve_up` comes from ChainRules. `@from_rrule` would convert the cotangent of the
# whole solution for its pullback, also that of the solver cache in the interpolation, which fails
# for the pointers of a sparse factorization. The pullback never reads the interpolation: `sol(t)`
# is an error for the solution of an adjoint (`sensitivitymode`).
function solve_up_rrule(args::Tuple, kwargs::NamedTuple)
    primals = map(primal, args)
    lazy_rdata = map(lazy_zero_rdata, primals)
    sol, solve_up_pullback = ChainRulesCore.rrule(primals...; kwargs...)
    sol_fdata = fdata(zero_tangent(sol))
    function solve_up_pb!!(sol_rdata)
        dsol = tangent(sol_fdata, sol_rdata)
        if sol isa SciMLBase.AbstractODESolution
            dsol = Mooncake.Tangent(merge(dsol.fields, (; interp = Mooncake.NoTangent())))
        end
        dargs = solve_up_pullback(Mooncake.to_cr_tangent(dsol))
        return map(args, lazy_rdata, dargs) do arg, zero_rdata, darg
            Mooncake.increment_and_get_rdata!(tangent(arg), instantiate(zero_rdata), darg)
        end
    end
    return CoDual(sol, sol_fdata), solve_up_pb!!
end

function rrule!!(
        f::CoDual{SolveUp}, prob::CoDual{<:Problem}, sensealg::CoDual{<:Sensealg},
        u0::CoDual, p::CoDual, alg::CoDual...,
    )
    return solve_up_rrule((f, prob, sensealg, u0, p, alg...), (;))
end

function rrule!!(
        ::CoDual{typeof(Core.kwcall)}, kwargs::CoDual{<:NamedTuple},
        f::CoDual{SolveUp}, prob::CoDual{<:Problem}, sensealg::CoDual{<:Sensealg},
        u0::CoDual, p::CoDual, alg::CoDual...,
    )
    sol, solve_up_pb!! = solve_up_rrule((f, prob, sensealg, u0, p, alg...), primal(kwargs))
    kwargs_rdata = rdata(zero_tangent(primal(kwargs)))
    kwcall_pb!!(sol_rdata) = (NoRData(), kwargs_rdata, solve_up_pb!!(sol_rdata)...)
    return sol, kwcall_pb!!
end

# promote_f can wrap f in a FunctionWrappersWrapper for performance. Constructing that
# wrapper hits raw :cfunction IR that Mooncake's forward-mode interpreter can't handle
# (SciML/SciMLSensitivity.jl#1427), so this treats the whole call as an opaque primitive
# instead: f/p's tangent is forwarded when returned unchanged, zeroed when f gets wrapped.
# The rare AutoDePSpecialize opaque-p branch isn't handled and errors loudly instead of
# silently returning a wrong gradient.
#
# Only covers the Val{false} method (algorithms that don't need ForwardDiff internally,
# e.g. Tsit5/Verner). The Val{true} method used by algorithms like Rosenbrock/BDF wraps
# jac/tgrad/f separately and is not covered here.
@is_primitive MinimalCtx Tuple{
    typeof(DiffEqBase.promote_f), Any, Val, Any, Any, Any, Val{false}, Val,
}

function _unsupported_promote_f_opaque_p()
    return error(
        "Mooncake differentiation through DiffEqBase.promote_f's AutoDePSpecialize/" *
            "opaque-p branch is not yet supported: `p` is repacked via " *
            "RespecializeParams.pack_auto, which has no derivative rule here.",
    )
end

# `f_out === f_primal` is not just "did promote_f wrap f": promote_f also rebuilds f via
# `@set f.jac_prototype = similar(...)` whenever jac_prototype is set, regardless of
# whether wrapping happens, so f_out can be a fresh (non-identical) but still-unwrapped
# object. Either way, zeroing f_out's tangent below is only exact if f_primal itself had
# nothing to differentiate; otherwise fail loud rather than silently drop a real gradient.
function _check_promote_f_input_has_no_tangent(f_primal)
    Mooncake.tangent_type(typeof(f_primal)) === Mooncake.NoTangent && return nothing
    return error(
        "Mooncake differentiation through DiffEqBase.promote_f is not supported when " *
            "the input `f` (tangent_type = $(Mooncake.tangent_type(typeof(f_primal)))) " *
            "carries its own differentiable state and promote_f returns a new object " *
            "for it (e.g. via wrapping, or via the jac_prototype eltype-promotion path).",
    )
end

_tuple_fdata(::Mooncake.NoFData, ::Mooncake.NoFData) = Mooncake.NoFData()
_tuple_fdata(a, b) = (a, b)

_tuple_tangent(::Mooncake.NoTangent, ::Mooncake.NoTangent) = Mooncake.NoTangent()
_tuple_tangent(a, b) = (a, b)

function rrule!!(
        pf::CoDual{typeof(DiffEqBase.promote_f)},
        f::CoDual, specialize::CoDual{<:Val}, u0::CoDual, p::CoDual, t::CoDual,
        wrapdiff::CoDual{Val{false}}, cs::CoDual{<:Val},
    )
    f_primal, p_primal = primal(f), primal(p)
    f_out, p_out = DiffEqBase.promote_f(
        f_primal, primal(specialize), primal(u0), p_primal, primal(t), Val(false),
        primal(cs),
    )
    p_out === p_primal || _unsupported_promote_f_opaque_p()
    f_out_is_identity = f_out === f_primal
    f_out_is_identity || _check_promote_f_input_has_no_tangent(f_primal)
    f_out_fdata = f_out_is_identity ? f.dx : fdata(zero_tangent(f_out))
    y = CoDual((f_out, p_out), _tuple_fdata(f_out_fdata, p.dx))

    # Zero rdata for the argument slots that never reach the outputs (callee, the Val
    # args, and u0/t, whose types but not values matter here). Uses lazy_zero_rdata
    # instead of a hardcoded NoRData() since e.g. t::Float64 has real rdata of its own.
    lazy_pf, lazy_specialize, lazy_u0, lazy_t, lazy_wrapdiff, lazy_cs = map(
        lazy_zero_rdata,
        (primal(pf), primal(specialize), primal(u0), primal(t), primal(wrapdiff), primal(cs)),
    )
    lazy_f = f_out_is_identity ? nothing : lazy_zero_rdata(f_primal)

    # `rdata_type` on a tuple collapses to a bare `NoRData` only when *every* field has
    # `NoRData`. With one differentiable field it keeps the full 2-tuple, e.g.
    # `Tuple{NoRData, Float64}` for a scalar `p` alongside an array-carrying `f_out`. It
    # never degrades a 2-tuple to a single bare rdata, so `dy` here is either `NoRData()`
    # or a 2-tuple, and there is no third shape to unpack.
    RDy = Mooncake.rdata_type(
        Mooncake.tangent_type(Tuple{typeof(f_out), typeof(p_out)})
    )
    function promote_f_pb!!(dy)
        df_out, dp_out = RDy === NoRData ? (NoRData(), NoRData()) : dy
        df = f_out_is_identity ? df_out : instantiate(lazy_f)
        return (
            instantiate(lazy_pf), df, instantiate(lazy_specialize), instantiate(lazy_u0),
            dp_out, instantiate(lazy_t), instantiate(lazy_wrapdiff), instantiate(lazy_cs),
        )
    end
    return y, promote_f_pb!!
end

function frule!!(
        ::Dual{typeof(DiffEqBase.promote_f)},
        f::Dual, specialize::Dual{<:Val}, u0::Dual, p::Dual, t::Dual,
        ::Dual{Val{false}}, cs::Dual{<:Val},
    )
    f_primal, p_primal = primal(f), primal(p)
    f_out, p_out = DiffEqBase.promote_f(
        f_primal, primal(specialize), primal(u0), p_primal, primal(t), Val(false),
        primal(cs),
    )
    p_out === p_primal || _unsupported_promote_f_opaque_p()
    f_out_is_identity = f_out === f_primal
    f_out_is_identity || _check_promote_f_input_has_no_tangent(f_primal)
    f_out_tangent = f_out_is_identity ? tangent(f) : zero_tangent(f_out)
    return Dual((f_out, p_out), _tuple_tangent(f_out_tangent, tangent(p)))
end

# With erased callbacks, ODEIntegrator.callback_cache is Union{Nothing, CallbackCache},
# which Mooncake can't build a tangent for (SciML/SciMLSensitivity.jl#1680). A concretely
# typed cache keeps its tangent, since event finding differentiates through it.
Mooncake.tangent_type(::Type{Union{Nothing, C}}) where {C <: DiffEqBase.CallbackCache} =
    Mooncake.NoTangent

end
