const FIRST_AUTODIFF_TGRAD_MESSAGE = """
First call to automatic differentiation for time gradient
failed. This means that the user `f` function is not compatible
with automatic differentiation. Methods to fix this include:

1. Turn off automatic differentiation (e.g. Rosenbrock23() becomes
   Rosenbrock23(autodiff=AutoFiniteDiff())). More details can be found at
   https://docs.sciml.ai/DiffEqDocs/stable/features/performance_overloads/
2. Improving the compatibility of `f` with ForwardDiff.jl automatic
   differentiation (using tools like PreallocationTools.jl). More details
   can be found at https://docs.sciml.ai/DiffEqDocs/stable/basics/faq/#Autodifferentiation-and-Dual-Numbers
3. Defining analytical Jacobians and time gradients. More details can be
   found at https://docs.sciml.ai/DiffEqDocs/stable/types/ode_types/#SciMLBase.ODEFunction

Note 1: this failure occurred inside of the time gradient function. These
time gradients are only required by Rosenbrock methods (`Rosenbrock23`,
`Rodas4`, etc.) and are done by automatic differentiation w.r.t. the
argument `t`. If your function is compatible with automatic differentiation
w.r.t. `u`, i.e. for Jacobian generation, another way to work around this
issue is to switch to a non-Rosenbrock method.

Note 2: turning off automatic differentiation tends to have a very minimal
performance impact (for this use case, because it's forward mode for a
square Jacobian. This is different from optimization gradient scenarios).
However, one should be careful as some methods are more sensitive to
accurate gradients than others. Specifically, Rodas methods like `Rodas4`
and `Rodas5P` require accurate Jacobians in order to have good convergence,
while many other methods like BDF (`QNDF`, `FBDF`), SDIRK (`KenCarp4`),
and Rosenbrock-W (`Rosenbrock23`) do not. Thus if using an algorithm which
is sensitive to autodiff and solving at a low tolerance, please change the
algorithm as well.
"""

struct FirstAutodiffTgradError <: Exception
    e::Any
end

function Base.showerror(io::IO, e::FirstAutodiffTgradError)
    println(io, FIRST_AUTODIFF_TGRAD_MESSAGE)
    Base.showerror(io, e.e)
end

const FIRST_AUTODIFF_JAC_MESSAGE = """
First call to automatic differentiation for the Jacobian
failed. This means that the user `f` function is not compatible
with automatic differentiation. Methods to fix this include:

1. Turn off automatic differentiation (e.g. Rosenbrock23() becomes
   Rosenbrock23(autodiff = AutoFiniteDiff())). More details can befound at
   https://docs.sciml.ai/DiffEqDocs/stable/features/performance_overloads/
2. Improving the compatibility of `f` with ForwardDiff.jl automatic
   differentiation (using tools like PreallocationTools.jl). More details
   can be found at https://docs.sciml.ai/DiffEqDocs/stable/basics/faq/#Autodifferentiation-and-Dual-Numbers
3. Defining analytical Jacobians. More details can be
   found at https://docs.sciml.ai/DiffEqDocs/stable/types/ode_types/#SciMLBase.ODEFunction

Note: turning off automatic differentiation tends to have a very minimal
performance impact (for this use case, because it's forward mode for a
square Jacobian. This is different from optimization gradient scenarios).
However, one should be careful as some methods are more sensitive to
accurate gradients than others. Specifically, Rodas methods like `Rodas4`
and `Rodas5P` require accurate Jacobians in order to have good convergence,
while many other methods like BDF (`QNDF`, `FBDF`), SDIRK (`KenCarp4`),
and Rosenbrock-W (`Rosenbrock23`) do not. Thus if using an algorithm which
is sensitive to autodiff and solving at a low tolerance, please change the
algorithm as well.
"""

struct FirstAutodiffJacError <: Exception
    e::Any
end

function Base.showerror(io::IO, e::FirstAutodiffJacError)
    println(io, FIRST_AUTODIFF_JAC_MESSAGE)
    Base.showerror(io, e.e)
end

function jacobian(f::F, x::AbstractArray{<:Number}, integrator) where {F}
    alg = unwrap_alg(integrator, true)

    # Update stats.nf

    dense = ADTypes.dense_ad(alg_autodiff(alg))

    if dense isa AutoForwardDiff
        sparsity, colorvec = sparsity_colorvec(integrator.f, x)
        maxcolor = maximum(colorvec)
        chunk_size = (get_chunksize(alg) == Val(0) || get_chunksize(alg) == Val(nothing)) ?
            nothing : get_chunksize(alg)
        num_of_chunks = div(
            maxcolor,
            isnothing(chunk_size) ?
                getsize(ForwardDiff.pickchunksize(maxcolor)) : _unwrap_val(chunk_size),
            RoundUp
        )

        integrator.stats.nf += num_of_chunks

    elseif dense isa AutoFiniteDiff
        sparsity, colorvec = sparsity_colorvec(integrator.f, x)
        if dense.fdtype == Val(:forward)
            integrator.stats.nf += maximum(colorvec) + 1
        elseif dense.fdtype == Val(:central)
            integrator.stats.nf += 2 * maximum(colorvec)
        elseif dense.fdtype == Val(:complex)
            integrator.stats.nf += maximum(colorvec)
        end
    else
        integrator.stats.nf += 1
    end

    # Apply GPU-safe wrapping for AutoForwardDiff when dealing with GPU arrays
    dense = gpu_safe_autodiff(dense, x)

    autodiff_alg = gpu_safe_autodiff(alg_autodiff(alg), x)

    if alg_autodiff(alg) isa AutoSparse
        autodiff_alg = SciMLBase.@set autodiff_alg.dense_ad = dense
    else
        autodiff_alg = dense
    end

    if integrator.iter == 1
        try
            jac = DI.jacobian(f, autodiff_alg, x)
        catch e
            throw(FirstAutodiffJacError(e))
        end
    else
        jac = DI.jacobian(f, autodiff_alg, x)
    end

    return jac
end

# fallback for scalar x, is needed for calc_J to work
function jacobian(f::F, x, integrator) where {F}
    alg = unwrap_alg(integrator, true)

    dense = ADTypes.dense_ad(alg_autodiff(alg))

    if dense isa AutoForwardDiff
        integrator.stats.nf += 1
    elseif dense isa AutoFiniteDiff
        if dense.fdtype == Val(:forward)
            integrator.stats.nf += 2
        elseif dense.fdtype == Val(:central)
            integrator.stats.nf += 2
        elseif dense.fdtype == Val(:complex)
            integrator.stats.nf += 1
        end
    else
        integrator.stats.nf += 1
    end

    # Apply GPU-safe wrapping for AutoForwardDiff when dealing with GPU arrays
    dense = gpu_safe_autodiff(dense, x)

    autodiff_alg = gpu_safe_autodiff(alg_autodiff(alg), x)

    if autodiff_alg isa AutoSparse
        autodiff_alg = SciMLBase.@set autodiff_alg.dense_ad = dense
    else
        autodiff_alg = dense
    end

    if integrator.iter == 1
        try
            jac = DI.derivative(f, autodiff_alg, x)
        catch e
            throw(FirstAutodiffJacError(e))
        end
    else
        jac = DI.derivative(f, autodiff_alg, x)
    end

    return jac
end

"""
    jacobian!(J, f, x, fx, integrator, jac_config)

Compute the Jacobian of `f` at `x` into `J` in place, using the AD backend or
finite differences configured in `jac_config` (respecting the finite-difference
direction). `fx` is a preallocated RHS buffer. No-op for an empty state.
"""
function jacobian!(
        J::AbstractMatrix{<:Number}, f::F, x::AbstractArray{<:Number},
        fx::AbstractArray{<:Number}, integrator::SciMLBase.DEIntegrator,
        jac_config
    ) where {F}
    # Handle empty state vector - nothing to compute
    if isempty(x)
        return nothing
    end

    return _jacobian!(unwrap_alg(integrator, true), integrator, J, f, x, fx, jac_config)
end

function _jacobian!(alg, integrator, J, f, x, fx, jac_config)
    if isempty(x)
        return nothing
    end

    dense = ADTypes.dense_ad(alg_autodiff(alg))

    if dense isa AutoForwardDiff
        if alg_autodiff(alg) isa AutoSparse
            integrator.stats.nf += maximum(ncolors(jac_config[1]))
        else
            sparsity, colorvec = sparsity_colorvec(integrator.f, x)
            maxcolor = maximum(colorvec)
            chunk_size = (
                    get_chunksize(alg) == Val(0) ||
                    get_chunksize(alg) == Val(nothing)
                ) ? nothing : get_chunksize(alg)
            num_of_chunks = chunk_size === nothing ?
                Int(
                    ceil(
                        maxcolor /
                        getsize(ForwardDiff.pickchunksize(maxcolor))
                    )
                ) :
                Int(ceil(maxcolor / _unwrap_val(chunk_size)))

            integrator.stats.nf += num_of_chunks
        end

    elseif dense isa AutoFiniteDiff
        sparsity, colorvec = sparsity_colorvec(integrator.f, x)
        if dense.fdtype == Val(:forward)
            integrator.stats.nf += maximum(colorvec) + 1
        elseif dense.fdtype == Val(:central)
            integrator.stats.nf += 2 * maximum(colorvec)
        elseif dense.fdtype == Val(:complex)
            integrator.stats.nf += maximum(colorvec)
        end
    else
        integrator.stats.nf += 1
    end

    config = jac_config[1]
    backend = gpu_safe_autodiff(alg_autodiff(alg), x)
    shrunk = shrunk_forwarddiff_backend(backend, x, jac_config)

    if integrator.iter == 1
        try
            _resized_jacobian!(f, fx, J, config, backend, shrunk, x)
        catch e
            throw(FirstAutodiffJacError(e))
        end
    else
        _resized_jacobian!(f, fx, J, config, backend, shrunk, x)
    end

    return nothing
end

_resized_jacobian!(f, fx, J, config, backend, ::Nothing, x) = DI.jacobian!(f, fx, J, config, backend, x)
function _resized_jacobian!(f, fx, J, config, backend, shrunk, x)
    return DI.jacobian!(unwrap_jac_f(f), fx, J, shrunk, x)
end

# A despecialized RHS only accepts duals of the chunk chosen at `init`.
unwrap_jac_f(f::UJacobianWrapper) = SciMLBase.@set f.f = SciMLBase.unwrapped_f(f.f)
unwrap_jac_f(f) = f

"""
    shrunk_forwarddiff_backend(backend, x, jac_config)

Return `nothing` when the prepared Jacobian config can differentiate at `x`, and otherwise
an `AutoForwardDiff` backend with chunk size `length(x)`.

The chunk of a ForwardDiff config is part of its type, so `resize_jac_config!` keeps the
chunk that `build_resize_jac_config` prepared and recorded in `jac_config[3]`. ForwardDiff rejects
a chunk longer than the input, so once the state shrinks below that chunk the Jacobian is
computed without the prepared config. An automatic chunk never exceeds ForwardDiff's chunk
threshold, so `ForwardDiff.pickchunksize(length(x))` is `length(x)` in that case too.
"""
shrunk_forwarddiff_backend(backend, x, jac_config) = nothing

function shrunk_forwarddiff_backend(
        backend::AutoForwardDiff, x, jac_config::Tuple{Any, Any, Integer}
    )
    n = length(x)
    jac_config[3] <= n && return nothing
    return AutoForwardDiff(; chunksize = n, tag = backend.tag)
end

"""
    prepared_chunksize(backend, u)

Chunk size of a dense ForwardDiff Jacobian config prepared with `backend` at `u`, or
`nothing` for any other backend.
"""
prepared_chunksize(backend, u) = nothing

function prepared_chunksize(backend::AutoForwardDiff, u)
    k = OrdinaryDiffEqCore._get_fwd_chunksize_int(backend)
    return k == 0 ? ForwardDiff.pickchunksize(length(u)) : k
end

"""
    build_jac_config(alg, f, uf, du1, uprev, u, tmp, du2)

Construct the differentiation configuration used to compute the state Jacobian of
`f` via [`jacobian!`](@ref) (a DifferentiationInterface preparation, or `nothing`
when the problem supplies its own `jac`/`Wfact`). The state Jacobian perturbs
`u`, not `t`, so the finite-difference direction does not depend on the
integration direction; the returned tuple holds the same config twice.
"""
function build_jac_config(
        alg, f::F1, uf::F2, du1, uprev,
        u, tmp, du2
    ) where {F1, F2}
    haslinsolve = hasfield(typeof(alg), :linsolve)

    if !SciMLBase.has_jac(f) &&
            (!SciMLBase.has_Wfact_t(f)) &&
            (
            (
                concrete_jac(alg) === nothing && (
                    !haslinsolve || (
                        haslinsolve &&
                            (alg.linsolve === nothing || LinearSolve.needs_concrete_A(alg.linsolve))
                    )
                )
            ) ||
                (concrete_jac(alg) !== nothing && concrete_jac(alg))
        )
        jac_prototype = f.jac_prototype

        if is_sparse_csc(jac_prototype) && has_mass_matrix(f)
            if f.mass_matrix isa UniformScaling
                idxs = diagind(jac_prototype)
                @. @view(jac_prototype[idxs]) = 1
            else
                mm = concrete_mass_matrix(f.mass_matrix)
                idxs = findall(!iszero, mm)
                @. @view(jac_prototype[idxs]) = @view(mm[idxs])
            end
        end

        autodiff_alg = gpu_safe_autodiff(alg_autodiff(alg), u)
        dense = autodiff_alg isa AutoSparse ? ADTypes.dense_ad(autodiff_alg) : autodiff_alg

        jac_config1 = DI.prepare_jacobian(uf, du1, autodiff_alg, u, strict = Val(false))
        jac_config = (jac_config1, jac_config1)

    else
        jac_config = (nothing, nothing)
    end

    return jac_config
end

"""
    build_resize_jac_config(alg, f, uf, du1, uprev, u, tmp, du2)

Construct a Jacobian configuration for a solver cache that supports state resizing.
The first two entries are the preparations returned by [`build_jac_config`](@ref).
For prepared configurations, a third entry records the dense ForwardDiff chunk size
(`nothing` for other backends), so [`jacobian!`](@ref) can select a fitting chunk
after the state shrinks. The no-configuration value is `(nothing, nothing)`.

Use [`resize_jac_config!`](@ref) to resize these configurations with the cache.
"""
function build_resize_jac_config(alg, f, uf, du1, uprev, u, tmp, du2)
    config = build_jac_config(alg, f, uf, du1, uprev, u, tmp, du2)
    isnothing(config[1]) && return config
    backend = gpu_safe_autodiff(alg_autodiff(alg), u)
    return (config..., prepared_chunksize(backend, u))
end

function get_chunksize(
        jac_config::ForwardDiff.JacobianConfig{
            T,
            V,
            N,
            D,
        }
    ) where {
        T, V, N, D,
    }
    return Val(N)
end # don't degrade compile time information to runtime information

"""
    resize_jac_config!(cache, integrator, alg = integrator.alg)

Resize the Jacobian differentiation configuration on `cache` to match a changed
state length (e.g. after a `resize!` callback), rebuilding the AD/finite-difference
configs for the new size with the backend of `alg`. A ForwardDiff config keeps its chunk
size; see `shrunk_forwarddiff_backend` for a state that shrinks below it.
"""
function resize_jac_config!(cache, integrator, alg = integrator.alg)
    if !isnothing(cache.jac_config) && !isnothing(cache.jac_config[1])
        uf = cache.uf
        uf = SciMLBase.@set uf.f = SciMLBase.unwrapped_f(uf.f)

        # for correct FiniteDiff dirs
        autodiff_alg = alg_autodiff(alg)
        if autodiff_alg isa AutoFiniteDiff
            ad_right = SciMLBase.@set autodiff_alg.dir = 1
            ad_left = SciMLBase.@set autodiff_alg.dir = -1
        else
            ad_right = autodiff_alg
            ad_left = autodiff_alg
        end

        cache.jac_config = (
            [
                DI.prepare!_jacobian(
                    uf, cache.du1, config, ad, integrator.u
                )
                    for (ad, config) in zip(
                        (ad_right, ad_left), cache.jac_config
                    )
            ]...,
            Base.tail(Base.tail(cache.jac_config))...,
        )
    end
    return cache.jac_config
end

"""
    resize_grad_config!(cache, integrator, alg = integrator.alg)

Resize the time-derivative differentiation configuration on `cache` to match a
changed state length, using the backend of `alg`.
"""
function resize_grad_config!(cache, integrator, alg = integrator.alg)
    if !isnothing(cache.grad_config) && !isnothing(cache.grad_config[1])

        # for correct FiniteDiff dirs
        autodiff_alg = ADTypes.dense_ad(alg_autodiff(alg))
        if autodiff_alg isa AutoFiniteDiff
            ad_right = SciMLBase.@set autodiff_alg.dir = 1
            ad_left = SciMLBase.@set autodiff_alg.dir = -1
        else
            ad_right = autodiff_alg
            ad_left = autodiff_alg
        end

        cache.grad_config = (
            [
                DI.prepare!_derivative(
                    cache.tf, cache.du1, config, ad, integrator.t
                )
                    for (ad, config) in zip(
                        (ad_right, ad_left), cache.grad_config
                    )
            ]...,
        )
    end
    return cache.grad_config
end

"""
    gpu_safe_autodiff(backend, u)

Automatically wrap AutoForwardDiff with AutoForwardFromPrimitive for GPU arrays
that don't support fast scalar indexing (e.g., GPU arrays).
"""
function gpu_safe_autodiff(backend::AutoForwardDiff, u)
    if ArrayInterface.fast_scalar_indexing(u)
        # CPU arrays with fast scalar indexing - use original backend
        return backend
    else
        # GPU arrays or arrays without fast scalar indexing - use primitive wrapper
        return DI.AutoForwardFromPrimitive(backend)
    end
end

# Fallback for other AD backends
gpu_safe_autodiff(backend, u) = backend

"""
    build_grad_config(alg, f, tf, du1, t)

Construct the differentiation configuration used to compute the time derivative
`∂f/∂t` (needed by Rosenbrock methods) via the `tf` time-gradient wrapper. Returns
`nothing` when `f` provides an analytic `tgrad`; for finite differencing it returns
forward/backward-direction configs.
"""
function build_grad_config(alg, f::F1, tf::F2, du1, t) where {F1, F2}
    if !SciMLBase.has_tgrad(f)
        ad = ADTypes.dense_ad(alg_autodiff(alg))

        # Apply GPU-safe wrapping for AutoForwardDiff when dealing with GPU arrays
        ad = gpu_safe_autodiff(ad, du1)

        if ad isa AutoFiniteDiff
            dir_true = @set ad.dir = 1
            dir_false = @set ad.dir = -1

            grad_config_true = DI.prepare_derivative(tf, du1, dir_true, t)
            grad_config_false = DI.prepare_derivative(tf, du1, dir_false, t)

            grad_config = (grad_config_true, grad_config_false)
        elseif ad isa AutoForwardDiff
            grad_config1 = DI.prepare_derivative(tf, du1, ad, convert(eltype(du1), t))
            grad_config = (grad_config1, grad_config1)
        else
            grad_config1 = DI.prepare_derivative(tf, du1, ad, t)
            grad_config = (grad_config1, grad_config1)
        end
        return grad_config
    else
        return (nothing, nothing)
    end
end

function sparsity_colorvec(f::F, x) where {F}
    sparsity = f.sparsity

    if is_sparse_csc(sparsity) && has_mass_matrix(f)
        if f.mass_matrix isa UniformScaling
            idxs = diagind(sparsity)
            @. @view(sparsity[idxs]) = 1
        else
            mm = concrete_mass_matrix(f.mass_matrix)
            idxs = findall(!iszero, mm)
            @. @view(sparsity[idxs]) = @view(mm[idxs])
        end
    end

    col_alg = GreedyColoringAlgorithm()
    col_prob = ColoringProblem()
    colorvec = SciMLBase.has_colorvec(f) ? f.colorvec :
        (isnothing(sparsity) ? (1:length(x)) : column_colors(coloring(sparsity, col_prob, col_alg)))
    return sparsity, colorvec
end
