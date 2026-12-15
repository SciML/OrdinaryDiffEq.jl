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

function _check_traced_time_grid(prob, dt, dtmax, adaptive, stage_limiter!)
    tstart, tend = prob.tspan
    tmag = max(abs(tstart), abs(tend))
    tmag isa Union{Float16, Float32, Float64} && issubnormal(eps(tmag)) || return
    span = abs(tend - tstart)
    abs(dtmax) < span && throw(ArgumentError("timespans with floatmin-scale spacing and a bounded dtmax are not supported under Reactant compilation because the backend flushes subnormals; rescale tspan/u0"))
    adaptive && return
    dt isa Real && abs(dt) + tstop_tolerance(tmag) >= span && return
    stage_limiter! === trivial_limiter! && _rhs_ignores_state_and_time(prob) && return
    throw(ArgumentError("Reactant cannot preserve the requested fixed time grid at subnormal time spacing; rescale tspan"))
end

function _rhs_ignores_state_and_time(prob)
    prob.f isa SciMLBase.ODEFunction || return false
    rhs = SciMLBase.unwrapped_f(prob.f.f)
    candidates = methods(rhs)
    length(candidates) == 1 || return false
    method = only(candidates)
    iip = isinplace(prob)
    (method.isva || method.nargs != 4 + iip || isdefined(method, :generator)) && return false
    # In lowered Julia IR, slot 1 is the callable and flag 0x08 marks an argument as used.
    flags = only(code_lowered(rhs)).slotflags
    return iszero((flags[2 + iip] | flags[4 + iip]) & 0x08)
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
            u = [integrator.u], t = [integrator.t], k = nothing, prob = nothing,
            interp = nothing, dense = false, stats = nothing, retcode,
        )
    )
end
