module DiffEqBaseEnzymeExt

@static if isempty(VERSION.prerelease)
    import DiffEqBase
    import DiffEqBase: SciMLStructures
    import ArrayInterface
    import SciMLBase
    import Enzyme: Enzyme, Const, Duplicated, MixedDuplicated
    import ChainRulesCore


    @inline function copy_or_reuse(config, val, idx)
        if Enzyme.EnzymeRules.overwritten(config)[idx] && ismutable(val)
            return deepcopy(val)
        else
            return val
        end
    end

    @inline function arg_copy(data, i)
        config, args = data
        copy_or_reuse(config, args[i].val, i + 5)
    end

    # Note these following functions are generally not considered user facing from within Enzyme.
    # They enable additional performance/usability here (e.g. inactive kwargs).
    # Contact wsmoses@ before modifying (and beware their semantics may change without semver).

    Enzyme.EnzymeRules.inactive_kwarg(::typeof(DiffEqBase.solve_up), prob, sensalg::Union{Nothing, SciMLBase.AbstractSensitivityAlgorithm}, u0, p, args...; kwargs...) = nothing

    if isdefined(Enzyme.EnzymeRules, :has_readonly_rule)
        Enzyme.EnzymeRules.has_readonly_rule(::typeof(DiffEqBase.solve_up), prob, sensalg::Union{Nothing, SciMLBase.AbstractSensitivityAlgorithm}, u0, p, args...; kwargs...) = nothing
    elseif isdefined(Enzyme.EnzymeRules, :has_easy_rule) && pkgversion(Enzyme) < v"0.13.209"
        Enzyme.EnzymeRules.has_easy_rule(::typeof(DiffEqBase.solve_up), prob, sensalg::Union{Nothing, SciMLBase.AbstractSensitivityAlgorithm}, u0, p, args...; kwargs...) = nothing
    end

    # `sensealg` is semantically inactive (a configuration token, not a value
    # whose tangent has meaning), but Enzyme's `set_runtime_activity(Reverse)`
    # can still promote module-level `const _MTK_SENSEALG = GaussAdjoint(...)`
    # references — or any sensealg captured in an `ODEProblem` field — to
    # `Duplicated{<:AbstractSensitivityAlgorithm}` before this rule is matched.
    # Accept any `Enzyme.Annotation` wrapping a sensealg value (Const /
    # Duplicated / MixedDuplicated / Active) and read only `sensealg.val`;
    # the shadow has no meaning. The inner-type constraint keeps
    # `SensitivityADPassThrough` (which is `<:AbstractDEAlgorithm`, not
    # `<:AbstractSensitivityAlgorithm`) off this rule so that case still
    # falls through to direct AD of `solve_up`.
    function Enzyme.EnzymeRules.augmented_primal(
            config::Enzyme.EnzymeRules.RevConfigWidth{1},
            func::Const{typeof(DiffEqBase.solve_up)}, RTA::Union{Type{Duplicated{RT}}, Type{MixedDuplicated{RT}}}, prob,
            sensealg::Enzyme.Annotation{<:Union{Nothing, SciMLBase.AbstractSensitivityAlgorithm}},
            u0, p, args...; kwargs...
        ) where {RT}

        res = DiffEqBase._solve_adjoint(
            copy_or_reuse(config, prob.val, 2), copy_or_reuse(config, sensealg.val, 3),
            copy_or_reuse(config, u0.val, 4), copy_or_reuse(config, p.val, 5),
            SciMLBase.EnzymeOriginator(), ntuple(Base.Fix1(arg_copy, (config, args)), Val(length(args)))...;
            kwargs...
        )

        primal = if Enzyme.EnzymeRules.needs_primal(config)
            res[1]
        else
            nothing
        end

        shadow = if Enzyme.EnzymeRules.needs_shadow(config)
            mz = Enzyme.make_zero(res[1])
            if Base.isabstracttype(RT) && (Enzyme.guess_activity(Core.Typeof(res[1]), Enzyme.Reverse) <: Enzyme.MixedDuplicated)
                Ref(mz)::RT
            else
                mz::RT
            end
        else
            nothing
        end
        tup = if Enzyme.EnzymeRules.needs_shadow(config)
            (shadow, res[2])
        else
            nothing
        end
        return Enzyme.EnzymeRules.augmented_rule_return_type(config, RTA)(primal, shadow, tup)
    end

    # Solves running on several threads can share an argument, e.g. the `p` of every
    # trajectory of an `EnsembleThreads` solve, and then also its shadow. Enzyme's generated
    # code adds to shadows atomically when Julia has several threads, so additions here are
    # atomic too: a lock would not exclude the generated ones. Arrays without atomic
    # elements take the lock, which only orders the additions made by this rule.
    const SHADOW_LOCK = ReentrantLock()
    const AtomicElement = Union{Float32, Float64, ComplexF32, ComplexF64}

    function _add_to_shadow!(d, s)
        if d isa AbstractVector{Float32} && s isa AbstractVector{Float32} ||
                d isa AbstractVector{Float64} && s isa AbstractVector{Float64}
            storage = _dense_shadow_storage(d)
            source = _dense_shadow_storage(s)
            if storage !== nothing && source !== nothing &&
                    axes(storage) == axes(source) && !Base.mightalias(storage, source)
                # Order the atomic writes against wrapped destinations using broadcast.
                return @lock SHADOW_LOCK _add_to_shadow!(storage, source)
            end
        end
        @lock SHADOW_LOCK d .+= s
        return nothing
    end

    # A parent type does not establish how a wrapper maps its indices. Only use
    # the storage when a full, one-based view exposes that mapping directly.
    _dense_shadow_storage(d::Vector) = d
    function _dense_shadow_storage(d::AbstractVector{T}) where {T}
        ArrayInterface.parent_type(typeof(d)) === Vector{T} || return nothing
        inds = Base.OneTo(length(d))
        axes(d) == (inds,) || return nothing
        v = view(d, inds)
        v isa SubArray{T, 1, Vector{T}} || return nothing
        parentindices(v) === (inds,) && axes(parent(v)) == (inds,) || return nothing
        return parent(v)
    end

    _add_to_shadow!(d::Array{<:AtomicElement}, s) = _atomic_add!(d, d, LinearIndices(d), s)
    function _add_to_shadow!(d::SubArray{<:AtomicElement, <:Any, <:Array}, s)
        a = parent(d)
        return _atomic_add!(d, a, view(LinearIndices(a), parentindices(d)...), s)
    end

    # `d .+= s`, where `d[k]` is stored at `a[inds[k]]`.
    function _atomic_add!(d, a, inds, s)
        if !(s isa AbstractArray) || axes(s) != axes(d)
            s = zero(d) .+= s
        end
        GC.@preserve a for (i, x) in zip(inds, s)
            _atomic_add!(pointer(a, i), x)
        end
        return nothing
    end
    @inline function _atomic_add!(ptr::Ptr{T}, x) where {T <: AbstractFloat}
        unsafe_modify!(ptr, +, convert(T, x), :monotonic)
        return nothing
    end
    @inline function _atomic_add!(ptr::Ptr{Complex{T}}, x) where {T}
        _atomic_add!(Ptr{T}(ptr), real(x))
        _atomic_add!(Ptr{T}(ptr) + sizeof(T), imag(x))
        return nothing
    end

    # Accumulate a reverse-pass cotangent `darg` into the Enzyme shadow `dval`.
    # Ordinary array shadows take an elementwise add. An `MTKParameters` shadow
    # cannot be broadcast against its structural `NamedTuple` tangent, so its
    # differentiable buffers (`tunable`, `caches`) are accumulated directly.
    @inline _accumulate_tangent!(dval, darg) = _add_to_shadow!(dval, darg)
    @inline _accumulate_tangent!(dval, ::Nothing) = nothing
    @inline function _accumulate_tangent!(dval, darg::NamedTuple)
        if hasproperty(darg, :tunable) && darg.tunable !== nothing
            _add_to_shadow!(dval.tunable, darg.tunable)
        end
        if hasproperty(darg, :caches) && darg.caches !== nothing
            for (c, dc) in zip(dval.caches, darg.caches)
                dc === nothing || _add_to_shadow!(c, dc)
            end
        end
        nothing
    end

    # The returned solution's `prob.p` is built from the `p` argument (possibly wrapped
    # in `DespecializedParameters`), so whatever the caller computed from `sol.prob.p`
    # — e.g. an observed variable read with `sol[sym]` — left its derivative in
    # `dval.prob.p`. The ChainRules pullback never reads it, so route its tunable part
    # into the shadow of `p` here, and zero what was read so it is consumed exactly once.
    function _accumulate_solution_p!(p, dval, rta)
        p isa Union{Duplicated, MixedDuplicated} || return nothing
        (hasproperty(dval, :prob) && hasproperty(dval.prob, :p)) || return nothing
        pdval = p isa MixedDuplicated ? p.dval[] : p.dval
        rta && pdval === p.val && return nothing
        _accumulate_shadow!(pdval, SciMLBase.unwrap_parameters(dval.prob.p))
        return nothing
    end

    # Only numeric arrays and the tunable buffer of an aliasing SciMLStructure (e.g.
    # `MTKParameters`) are handled. For other parameter types (tuples, plain structs,
    # arrays of arrays, non-aliasing SciMLStructures), and for the non-tunable parts of a
    # SciMLStructure, the part of the gradient that reaches `p` through `sol.prob.p` is
    # still dropped, as before this rule handled it.
    function _accumulate_shadow!(dp, ds)
        if dp isa AbstractArray{<:Number} && ds isa AbstractArray{<:Number}
            _add_to_shadow!(dp, ds)
            fill!(ds, false)
        elseif typeof(dp) === typeof(ds) && SciMLStructures.isscimlstructure(dp)
            tp, _, aliases = SciMLStructures.canonicalize(SciMLStructures.Tunable(), dp)
            ts, _, aliases_s = SciMLStructures.canonicalize(SciMLStructures.Tunable(), ds)
            if aliases && aliases_s
                _add_to_shadow!(tp, ts)
                fill!(ts, false)
            end
        end
        return nothing
    end

    # `ODESolution.u` is commonly an `Array` of mutable state arrays (e.g.
    # `Vector{Vector{Float64}}`). Calling `Enzyme.make_zero!` directly on the outer
    # array allocates a `Base.IdSet` for alias tracking (which also prevents outer
    # forward-mode AD from differentiating through this reverse rule when
    # `make_zero!` has no custom rule). Zeroing concrete mutable array elements
    # individually avoids that `IdSet` while falling back to `Enzyme.make_zero!(u)`
    # for immutable element types (such as `Vector{SVector}`), non-concrete element
    # types, and non-nested arrays.
    function _zero_solution_u!(u::Array{T}) where {T <: AbstractArray}
        if Base.isconcretetype(T) && ismutabletype(T)
            for i in eachindex(u)
                isassigned(u, i) && _zero_solution_u!(@inbounds u[i])
            end
        else
            Enzyme.make_zero!(u)
        end
        return nothing
    end
    _zero_solution_u!(u) = Enzyme.make_zero!(u)

    function Enzyme.EnzymeRules.reverse(
            config::Enzyme.EnzymeRules.RevConfigWidth{1},
            func::Const{typeof(DiffEqBase.solve_up)}, ::Union{Type{Duplicated{RT}}, Type{MixedDuplicated{RT}}}, tape, prob,
            sensealg::Enzyme.Annotation{<:Union{Nothing, SciMLBase.AbstractSensitivityAlgorithm}},
            u0, p, args...; kwargs...
        ) where {RT}

        if Enzyme.EnzymeRules.needs_shadow(config)
            dres, clos = tape
            dres = dres::RT
            # augmented_primal returns a Ref-wrapped shadow for the abstract
            # MixedDuplicated case; unwrap before handing the cotangent to the
            # ChainRules pullback (which expects the bare ODESolution tangent).
            dval = dres isa Base.RefValue ? dres[] : dres
            rta = Enzyme.EnzymeRules.runtime_activity(config) # detect runtime activity
            # Before the pullback, so it never sees (and cannot count again) this part.
            _accumulate_solution_p!(p, dval, rta)
            dargs = clos(dval)
            # `sensealg` is inactive (see augmented_primal note); skip its slot
            # whether it arrived as Const or as a runtime-activity-promoted
            # Duplicated/MixedDuplicated/Active.
            for (darg, ptr) in zip(dargs, (func, prob, sensealg, u0, p, args...))
                if ptr isa Enzyme.Const
                    continue
                end
                if ptr === sensealg
                    continue
                end
                if darg == ChainRulesCore.NoTangent()
                    continue
                end
                # Under `set_runtime_activity` (detected by rta), a runtime-inactive value arrives as
                # Duplicated/MixedDuplicated with its shadow ALIASING the primal
                # (`dval === val`). Accumulating the cotangent into such a shadow writes
                # gradient values into the caller's primal data (e.g. the `u0` of a
                # `Const` problem whose array was reused via `remake`), silently
                # corrupting subsequent calls. Skip them: a runtime-inactive value
                # accumulates nowhere, exactly as if it were `Const`.
                if ptr isa MixedDuplicated
                    rta && ptr.dval[] === ptr.val && continue
                    _accumulate_tangent!(ptr.dval[], darg)
                else
                    rta && ptr.dval === ptr.val && continue
                    _accumulate_tangent!(ptr.dval, darg)
                end
            end
            _zero_solution_u!(dval.u)
        end

        return ntuple(Returns(nothing), Val(length(args) + 4))
    end
end

end
