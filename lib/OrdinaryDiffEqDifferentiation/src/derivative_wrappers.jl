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

function jacobian(
        f::F, x::AbstractArray{<:Number}, integrator, autodiff = nothing
    ) where {F}
    autodiff = @something autodiff alg_autodiff(unwrap_alg(integrator, true))

    # Update stats.nf

    dense = ADTypes.dense_ad(autodiff)

    if dense isa AutoForwardDiff
        sparsity, colorvec = sparsity_colorvec(integrator.f, x)
        maxcolor = maximum(colorvec)
        chunk_size = OrdinaryDiffEqCore._get_fwd_chunksize_int(dense)
        num_of_chunks = div(
            maxcolor,
            iszero(chunk_size) ? getsize(ForwardDiff.pickchunksize(maxcolor)) : chunk_size,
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

    autodiff_alg = gpu_safe_autodiff(autodiff, x)

    if autodiff isa AutoSparse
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
function jacobian(
        f::F, x, integrator, autodiff = nothing
    ) where {F}
    autodiff = @something autodiff alg_autodiff(unwrap_alg(integrator, true))

    dense = ADTypes.dense_ad(autodiff)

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

    autodiff_alg = gpu_safe_autodiff(autodiff, x)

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

    backend = gpu_safe_autodiff(alg_autodiff(alg), x)
    cached_config = jac_config[1]
    config = jacobian_preparation(cached_config, backend, J, f, x, fx)
    dense = ADTypes.dense_ad(alg_autodiff(alg))

    if dense isa AutoForwardDiff
        if alg_autodiff(alg) isa AutoSparse
            integrator.stats.nf += maximum(ncolors(config))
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

    # Keep the temporary preparation out of the ordinary Jacobian call.
    if backend isa AutoForwardDiff && x isa Vector && isdefined(config, :config) &&
            config.config isa ForwardDiff.JacobianConfig &&
            length(x) < _unwrap_val(get_chunksize(config.config))
        smaller = AutoForwardDiff(; chunksize = length(x), tag = backend.tag)
        wrapped = f isa UJacobianWrapper ?
            (SciMLBase.@set f.f = SciMLBase.unwrapped_f(f.f)) : f
        resized = DI.prepare_jacobian(wrapped, fx, smaller, x; strict = Val(false))
        return evaluate_jacobian!(wrapped, fx, J, resized, smaller, x, integrator.iter)
    end
    result = evaluate_jacobian!(f, fx, J, config, backend, x, integrator.iter)
    if cached_config isa SparseJacobianConfig && cached_config.resize_pending
        cached_config.resize_pending = false
    end
    return result
end

mutable struct SparseJacobianConfig{P}
    prep::P
    resized_prep::Union{Nothing, DI.Prep}
    resize_pending::Bool
end

sparse_jacobian_prep(config::SparseJacobianConfig) = something(config.resized_prep, config.prep)
sparsity_pattern(config::SparseJacobianConfig) = sparsity_pattern(sparse_jacobian_prep(config))

jacobian_preparation(config, backend, J, f, x, fx) = config
function jacobian_preparation(config::SparseJacobianConfig, backend, J, f, x, fx)
    if config.resize_pending
        resize_sparse_jac_config!(config, backend, f, x, fx)
        is_sparse(J) && prepare_sparse_jac!(J, sparsity_pattern(config))
    end
    return sparse_jacobian_prep(config)
end

function resize_sparse_jac_config!(config, backend, uf, u, du)
    unwrapped = SciMLBase.@set uf.f = SciMLBase.unwrapped_f(uf.f)
    prep = DI.prepare!_jacobian(unwrapped, du, sparse_jacobian_prep(config), backend, u)
    # A change in the number of colors can change the AD preparation type.
    if prep isa typeof(config.prep)
        config.prep = prep
        config.resized_prep = nothing
    else
        config.resized_prep = prep
    end
    return nothing
end

function sparse_jacobian_resize_pending(cache)
    isdefined(cache, :jac_config) || return false
    jac_config = cache.jac_config
    jac_config === nothing && return false
    config = jac_config[1]
    return config isa SparseJacobianConfig && config.resize_pending
end

function evaluate_jacobian!(f, fx, J, config, backend, x, iter)
    if iter == 1
        try
            DI.jacobian!(f, fx, J, config, backend, x)
        catch e
            throw(FirstAutodiffJacError(e))
        end
    else
        DI.jacobian!(f, fx, J, config, backend, x)
    end
    return nothing
end

"""
    build_jac_config(alg, f, uf, du1, uprev, u, tmp, du2)

Construct the differentiation configuration used to compute the state Jacobian of
`f` via [`jacobian!`](@ref). When the problem supplies its own `jac` or `Wfact`,
the configurations are `nothing`. The state Jacobian perturbs
`u`, not `t`, so the finite-difference direction does not depend on the
integration direction; the returned tuple holds the same config twice.
Sparse preparations also track whether the Jacobian needs to be rebuilt after a resize.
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
        prep = DI.prepare_jacobian(uf, du1, autodiff_alg, u, strict = Val(false))
        jac_config1 = autodiff_alg isa AutoSparse ? SparseJacobianConfig(prep, nothing, false) : prep
        jac_config = (jac_config1, jac_config1)

    else
        jac_config = (nothing, nothing)
    end

    return jac_config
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

# Composite differentiation defaults describe one child, so use the cache's owner.
function cache_algorithm(integrator, cache)
    isdefined(integrator, :cache) || return integrator.alg
    return something(find_cache_algorithm(cache, integrator.cache, integrator.alg), integrator.alg)
end

function find_cache_algorithm(target, cache, alg)
    cache === target && return alg
    if cache isa OrdinaryDiffEqCore.CompositeCache
        for (subcache, subalg) in zip(cache.caches, alg.algs)
            owner = find_cache_algorithm(target, subcache, subalg)
            owner === nothing || return owner
        end
    elseif cache isa OrdinaryDiffEqCore.DefaultCache
        for i in 1:6
            name = Symbol(:cache, i)
            isdefined(cache, name) || continue
            owner = find_cache_algorithm(target, getfield(cache, name), alg.algs[i])
            owner === nothing || return owner
        end
    else
        for name in (:nlsolver, :nlsolvers)
            isdefined(cache, name) || continue
            solvers = getfield(cache, name)
            for solver in (solvers isa Union{AbstractArray, Tuple} ? solvers : (solvers,))
                solver === target && return alg
                isdefined(solver, :cache) && solver.cache === target && return alg
            end
        end
    end
    return nothing
end

function _resize_single_jac_config(jac_config, uf, du1, u, autodiff_alg, integrator)
    (isnothing(jac_config) || isnothing(jac_config[1])) && return jac_config
    config = jac_config[1]
    if config isa SparseJacobianConfig
        if integrator.cache isa OrdinaryDiffEqCore.DefaultCache
            # Sparsity detection can call the RHS before the caller has resized its parameters.
            config.resize_pending = true
        else
            resize_sparse_jac_config!(config, autodiff_alg, uf, u, du1)
        end
        return jac_config
    end

    uf_unwrapped = SciMLBase.@set uf.f = SciMLBase.unwrapped_f(uf.f)

    # for correct FiniteDiff dirs
    if autodiff_alg isa AutoFiniteDiff
        ad_right = SciMLBase.@set autodiff_alg.dir = 1
        ad_left = SciMLBase.@set autodiff_alg.dir = -1
    else
        ad_right = autodiff_alg
        ad_left = autodiff_alg
    end

    return (
        [
            DI.prepare!_jacobian(
                uf_unwrapped, du1, c, ad, u
            )
                for (ad, c) in zip(
                    (ad_right, ad_left), jac_config
                )
        ]...,
    )
end

"""
    resize_jac_config!(cache, integrator, alg = cache_algorithm(integrator, cache))

Resize the Jacobian differentiation configuration on `cache` to match a changed state length (e.g. after a `resize!` callback), rebuilding the AD/finite-difference configs for the new size with the backend of `alg`.
By default `alg` is the algorithm that owns the cache, which for a composite or default algorithm is the member using it.
"""
function resize_jac_config!(cache, integrator, alg = cache_algorithm(integrator, cache))
    cache.jac_config = _resize_single_jac_config(
        cache.jac_config, cache.uf, cache.du1, integrator.u, alg_autodiff(alg), integrator
    )
    return cache.jac_config
end

"""
    resize_dae_jacobians!(cache, integrator, i::Int, alg = cache_algorithm(integrator, cache))

Resize the separated DAE Jacobian wrappers and differentiation configurations on `cache`
to match a changed state length `i`.
"""
@inline resize_dae_u_wrapper!(uf_u, u, i::Int) = resize!(uf_u.du_fixed, i)

function resize_dae_jacobians!(
        cache, integrator, i::Int, alg = cache_algorithm(integrator, cache)
    )
    (isdefined(cache, :dae_jacobians) && cache.dae_jacobians !== nothing) || return nothing
    dae_jac = cache.dae_jacobians
    dae_jac.uf_u === nothing || resize_dae_u_wrapper!(dae_jac.uf_u, integrator.u, i)
    dae_jac.uf_du === nothing || resize!(dae_jac.uf_du.u_fixed, i)
    if hasproperty(dae_jac, :jac_config_u) &&
            (dae_jac.jac_config_u !== nothing || dae_jac.jac_config_du !== nothing)
        dae_alg = hasproperty(dae_jac, :jac_alg) && dae_jac.jac_alg !== nothing ?
            dae_jac.jac_alg : alg
        autodiff_alg = alg_autodiff(dae_alg)
        if autodiff_alg isa ADTypes.AutoSparse && is_sparse_csc(cache.J) &&
                size(cache.J) == (i, i) && !sparse_jacobian_resize_pending(cache)
            autodiff_alg = ADTypes.AutoSparse(
                ADTypes.dense_ad(autodiff_alg);
                sparsity_detector = ADTypes.KnownJacobianSparsityDetector(cache.J),
                coloring_algorithm = ADTypes.coloring_algorithm(autodiff_alg),
            )
        end
        new_jcu = _resize_single_jac_config(
            dae_jac.jac_config_u, dae_jac.uf_u, cache.du1, integrator.u, autodiff_alg, integrator
        )
        new_jcdu = _resize_single_jac_config(
            dae_jac.jac_config_du, dae_jac.uf_du, cache.du1, integrator.u, autodiff_alg, integrator
        )
        cache.dae_jacobians = typeof(dae_jac)(
            dae_jac.J_du, dae_jac.uf_u, dae_jac.uf_du, new_jcu, new_jcdu, dae_jac.jac_alg,
            dae_jac.J_cj,
        )
    end
    return nothing
end

"""
    resize_grad_config!(cache, integrator, alg = cache_algorithm(integrator, cache))

Resize the time-derivative differentiation configuration on `cache` to match a changed state length, using the backend of `alg`.
By default `alg` is the algorithm that owns the cache, which for a composite or default algorithm is the member using it.
"""
function resize_grad_config!(cache, integrator, alg = cache_algorithm(integrator, cache))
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
