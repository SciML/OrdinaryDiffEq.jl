macro trace_if(expr)
    return esc(
        quote
            if ReactantCore.within_compile()
                # Keep the trace macro's boxed temporaries out of host inference.
                let
                    ReactantCore.@trace track_numbers = false $expr
                end
            else
                $expr
            end
        end
    )
end

_maybe_traced(x) = ReactantCore.within_compile() ? ReactantCore.promote_to_traced(x) : x

# Reactant requires every loop-carried path to own its traced value at the loop boundary.
function _dealias_traced!(x)
    ReactantCore.within_compile() || return x
    x isa Union{Type, Function, Module, AbstractString, Symbol, SciMLBase.AbstractSciMLFunction} && return x
    if x isa DenseArray
        x isa Array && isbitstype(eltype(x)) && return x
        if !(x isa Array) && eltype(x) <: Number
            y = x .* one(eltype(x))
            return y isa typeof(x) ? y : convert(typeof(x), y)
        end
        y = nothing
        for i in eachindex(x)
            xi = x[i]
            vi = _dealias_traced!(xi)
            if vi !== xi
                y === nothing && (y = copy(x))
                y[i] = vi
            end
        end
        return y === nothing ? x : y
    end
    if x isa Number
        isbitstype(typeof(x)) && return x
        return x * one(x)
    end
    x isa Union{Tuple, NamedTuple} && return map(_dealias_traced!, x)
    T = typeof(x)
    isbitstype(T) && return x
    if ismutable(x)
        for name in fieldnames(T)
            (isdefined(x, name) && !isconst(T, name)) || continue
            setfield!(x, name, _dealias_traced!(getfield(x, name)))
        end
        return x
    end
    names = fieldnames(T)
    isempty(names) && return x
    values = map(name -> _dealias_traced!(getfield(x, name)), names)
    nt = NamedTuple{names}(values)
    for name in names
        getfield(nt, name) === getfield(x, name) || return ConstructionBase.setproperties(x, nt)
    end
    return x
end

function _traced_finalize_solution(integrator, retcode)
    return ConstructionBase.setproperties(
        integrator.sol,
        (;
            u = [integrator.u], t = [integrator.t], k = nothing,
            interp = nothing, dense = false, stats = nothing, retcode,
        )
    )
end
