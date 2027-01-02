"""
    OrdinaryDiffEqTag

Tag type used by DiffEqBase's no-recompile wrappers for OrdinaryDiffEq-family
solver dispatch.
"""
struct OrdinaryDiffEqTag end

const NORECOMPILE_ARGUMENT_MESSAGE = """
No-recompile mode is only supported for state arguments
of type `Vector{Float64}`, time arguments of `Float64`
and parameter arguments of type `Vector{Float64}` or
`SciMLBase.NullParameters`.
"""

struct NoRecompileArgumentError <: Exception
    args::Any
end

function Base.showerror(io::IO, e::NoRecompileArgumentError)
    println(io, NORECOMPILE_ARGUMENT_MESSAGE)
    print(io, "Attempted arguments: ")
    return print(io, e.args)
end

function unwrap_fw(fw::FunctionWrapper)
    return fw.obj[]
end

# Default dispatch assumes no ForwardDiff, gets added in the new dispatch
function wrapfun_iip(ff, inputs)
    return FunctionWrappersWrappers.FunctionWrappersWrapper(
        Void(ff), (typeof(inputs),), (Nothing,)
    )
end

# 3-arg fallback: when ForwardDiff extension is not loaded, ignore chunk size
wrapfun_iip(ff, inputs, ::Val) = wrapfun_iip(ff, inputs)

function wrapfun_dae_iip(ff, inputs)
    return FunctionWrappersWrappers.FunctionWrappersWrapper(
        Void(ff), (typeof(inputs),), (Nothing,);
        policy = FunctionWrappersWrappers.AllowAll()
    )
end

wrapfun_dae_iip(ff, inputs, ::Val) = wrapfun_dae_iip(ff, inputs)

function wrapfun_oop(ff, inputs)
    return FunctionWrappersWrappers.FunctionWrappersWrapper(
        ff, (typeof(inputs),), (typeof(inputs[1]),)
    )
end

# Wrap an in-place Jacobian function jac!(J, u, p, t) -> Nothing.
# Unlike the RHS, the Jacobian is not called with Dual numbers
# (the analytical Jacobian IS the derivative), so we only need
# a single FunctionWrapper variant for each type of `J`. The signatures are
# type parameters, because the constructor that takes them as values is only
# inferred for a singleton `jac_f`, not for a type-erased one.
wrapfun_jac_iip(jac_f, inputs) = wrapfun_jac_iip(jac_f, typeof(inputs))

function wrapfun_jac_iip(jac_f, ::Type{A}) where {A}
    return FunctionWrappersWrappers.FunctionWrappersWrapper(
        (FunctionWrapper{Nothing, A}(Void(jac_f)),)
    )
end

function wrapfun_jac_iip(jac_f, ::Type{A1}, ::Type{A2}) where {A1, A2}
    ff = Void(jac_f)
    return FunctionWrappersWrappers.FunctionWrappersWrapper(
        (FunctionWrapper{Nothing, A1}(ff), FunctionWrapper{Nothing, A2}(ff))
    )
end
