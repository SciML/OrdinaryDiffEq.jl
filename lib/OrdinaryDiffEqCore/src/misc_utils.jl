macro swap!(x, y)
    return quote
        local tmp = $(esc(x))
        $(esc(x)) = $(esc(y))
        $(esc(y)) = tmp
    end
end

"""
    @cache struct MyCache ... end

Macro used to define a mutable solver cache. It emits the given `struct` definition
and additionally generates a `full_cache(c::MyCache)` method returning the tuple of
its resizable buffer fields (those typed `uType`, `rateType`, `kType`,
`uNoUnitsType`, or the `du`/`dual_du` of a `DiffCacheType`). That `full_cache`
tuple is what the `resize!`/`deleteat!` integrator interface iterates over when the
state length changes.
"""
macro cache(expr)
    name = expr.args[2].args[1].args[1]
    fields = [x for x in expr.args[3].args if typeof(x) != LineNumberNode]
    cache_vars = Expr[]
    jac_vars = Pair{Symbol, Expr}[]
    for x in fields
        if x.args[2] == :uType || x.args[2] == :rateType ||
                x.args[2] == :kType || x.args[2] == :uNoUnitsType
            push!(cache_vars, :(c.$(x.args[1])))
        elseif x.args[2] == :DiffCacheType
            push!(cache_vars, :(c.$(x.args[1]).du))
            push!(cache_vars, :(c.$(x.args[1]).dual_du))
        end
    end
    return quote
        $(esc(expr))
        $(GlobalRef(SciMLBase, :full_cache))(c::$(esc(name))) = tuple($(cache_vars...))
    end
end

# Nest one layer of value in order to get rid of possible Dual{Complex} or Complex{Dual} issues
# value should recurse for anything else.
"""
    constvalue(x)

Strip any ForwardDiff/unit wrapper from `x` (or a type `T`) down to its underlying
numeric value, taking the real part for `Complex` so that a scalar constant can be
compared/used unambiguously. Used e.g. for eigenvalue estimates.
"""
function constvalue(::Type{T}) where {T}
    _T = SciMLBase.value(T)
    return _T <: Complex ? SciMLBase.value(real(_T)) : SciMLBase.value(_T)
end
function constvalue(x)
    _x = SciMLBase.value(x)
    return _x isa Complex ? SciMLBase.value(real(_x)) : SciMLBase.value(_x)
end

"""
    eigen_est_from_stages(k, kprev, g, gprev, uprev, u, abstol, reltol, internalnorm, t)
    eigen_est_from_stages(k, kprev, g, gprev, uprev, u, integrator)

Estimate the magnitude of the dominant Jacobian eigenvalue from the derivatives `k` and
`kprev` evaluated at the stage values `g` and `gprev`. The estimate is the quotient of
weighted Euclidean norms `‖k - kprev‖ / ‖g - gprev‖` from Hairer & Wanner, Solving
Ordinary Differential Equations II, Section IV.2, with component `i` weighted by the
error-control scale `abstol[i] + reltol[i] * max(|uprev[i]|, |u[i]|)`. The weights keep
components with different magnitudes comparable while avoiding the large quotients caused
by dividing componentwise by a comparatively small stage difference.

The estimate also considers weighted quotients restricted to components with resolved stage
changes and nonzero derivative differences. It considers the relative-tolerance dominated
group and also the absolute-tolerance dominated group when that group contributes less than
half of the squared stage displacement. This recovers a fast mode when larger weighted
displacements dominate the full quotient.

The integrator form also checks resolved absolute-tolerance dominated component ratios when
the current and preceding estimates indicate a time scale comparable to the step size. It
caps those ratios at three times the smaller estimate to limit isolated votes.

`abstol` and `reltol` may be scalars, arrays indexed like the state, or values that
broadcast against it, such as a tuple for a vector state or one tolerance per row
of a matrix state. The weights use the scalar `internalnorm` of each component,
matching `calculate_residuals`.
"""
function eigen_est_from_stages(
        k::Number, kprev::Number, g::Number, gprev::Number,
        uprev::Number, u::Number, abstol::Number, reltol::Number, internalnorm, t
    )
    dk, dg, _ = _eigen_est_component(k, kprev, g, gprev, uprev, u, abstol, reltol, internalnorm, t)
    return internalnorm(abs(dk) / abs(dg), t)
end

function eigen_est_from_stages(
        k, kprev, g, gprev, uprev, u, abstol, reltol, internalnorm, t
    )
    if k isa AbstractArray && isempty(k)
        return zero(internalnorm(inv(oneunit(t)), t))
    end
    estimate = if _eigen_est_indexed(k, kprev, g, gprev, uprev, u, abstol, reltol)
        _eigen_est_loop(k, kprev, g, gprev, uprev, u, abstol, reltol, internalnorm, t)
    else
        components = _eigen_est_component.(
            k, kprev, g, gprev, uprev, u, abstol, reltol, Ref(internalnorm), Ref(t)
        )
        _eigen_est_broadcast(components)
    end
    return internalnorm(estimate, t)
end

function eigen_est_from_stages(k, kprev, g, gprev, uprev, u, integrator)
    (; abstol, reltol, internalnorm) = integrator.opts
    t = integrator.t
    estimate = eigen_est_from_stages(
        k, kprev, g, gprev, uprev, u, abstol, reltol, internalnorm, t
    )
    alg = integrator.alg
    if !(k isa Number) && alg isa CompositeAlgorithm && alg.choice_function isa AutoSwitchCache
        limit = 3 * min(estimate, oftype(estimate, abs(integrator.eigen_est)))
        if limit > estimate && abs(limit * integrator.dt) >= 1
            return _eigen_est_absolute_guard(
                k, kprev, g, gprev, uprev, u, abstol, reltol, internalnorm, t, estimate, limit
            )
        end
    end
    return estimate
end

@inline function _eigen_est_absolute_ratio(k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t, estimate)
    dk, dg, _, resolved, relative = _eigen_est_differences(
        k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t
    )
    return resolved && !relative && _eigen_est_resolved(k, kprev, dk) ?
        internalnorm(abs(dk) / abs(dg), t) : estimate
end

function _eigen_est_absolute_guard(
        k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t, estimate, limit
    )
    if _eigen_est_indexed(k, kprev, g, gprev, u0, u1, abstol, reltol)
        result = estimate
        @inbounds for i in eachindex(k, kprev, g, gprev, u0, u1)
            ratio = _eigen_est_absolute_ratio(
                k[i], kprev[i], g[i], gprev[i], u0[i], u1[i],
                _eigen_tol_at(abstol, i), _eigen_tol_at(reltol, i), internalnorm, t, estimate
            )
            ratio >= limit && return limit
            result = max(result, ratio)
        end
        return result
    end
    ratios = _eigen_est_absolute_ratio.(
        k, kprev, g, gprev, u0, u1, abstol, reltol, Ref(internalnorm), Ref(t), Ref(estimate)
    )
    return clamp(maximum(ratios), estimate, limit)
end

@inline _eigen_est_wide(x) = x
@inline _eigen_est_wide(x::Float16) = Float32(x)
@inline _eigen_est_wide(x::Complex{Float16}) = Complex{Float32}(x)

@inline _eigen_est_resolved(g, gprev, dg) = !iszero(dg)
@inline function _eigen_est_resolved(g::T, gprev::T, dg) where {T <: Union{Float32, Float64}}
    magnitude = max(abs(g), abs(gprev))
    return abs(dg) > max(eps(T) * magnitude, nextfloat(zero(T)))
end

@inline function _eigen_est_resolved(
        g::Union{AbstractFloat, Complex{<:AbstractFloat}},
        gprev::Union{AbstractFloat, Complex{<:AbstractFloat}}, dg
    )
    return abs(dg) > eps(max(abs(g), abs(gprev)))
end

@inline function _eigen_est_differences(k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t)
    dk = _eigen_est_wide(k) - _eigen_est_wide(kprev)
    dg = _eigen_est_wide(g) - _eigen_est_wide(gprev)
    a = _eigen_est_wide(abstol)
    r = _eigen_est_wide(reltol) * max(internalnorm(_eigen_est_wide(u0), t), internalnorm(_eigen_est_wide(u1), t))
    resolved = !iszero(dk) && _eigen_est_resolved(g, gprev, dg)
    return dk, dg, a + r, resolved, r >= a
end

@inline function _eigen_est_component(k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t)
    dk, dg, scale, resolved, relative = _eigen_est_differences(
        k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t
    )
    return dk / scale, dg / scale, resolved, relative
end

# Scaled sum of squares (LAPACK `lassq`): `(scale, ssq)` represents the running
# sum as `scale^2 * ssq` without forming the square of the scale.
@inline function _eigen_est_lassq(scale, ssq, x)
    ax = abs(x)
    if iszero(ax)
        return scale, ssq
    elseif iszero(scale)
        return ax, ssq
    elseif scale < ax
        return ax, one(ssq) + ssq * abs2(scale / ax)
    end
    return scale, ssq + abs2(ax / scale)
end

@inline _eigen_tol_at(a::Number, i) = a
@inline _eigen_tol_at(a::AbstractArray, i) = a[i]

@inline _eigen_tol_indexed(a, x) = false
@inline _eigen_tol_indexed(a::Number, x) = true
@inline function _eigen_tol_indexed(a::AbstractArray, x)
    return ArrayInterface.fast_scalar_indexing(a) && axes(a) == axes(x)
end

@inline function _eigen_est_indexed(k, kprev, g, gprev, u0, u1, abstol, reltol)
    return k isa AbstractArray && g isa AbstractArray &&
        ArrayInterface.fast_scalar_indexing(k) &&
        ArrayInterface.fast_scalar_indexing(kprev) &&
        ArrayInterface.fast_scalar_indexing(g) &&
        ArrayInterface.fast_scalar_indexing(gprev) &&
        ArrayInterface.fast_scalar_indexing(u0) &&
        ArrayInterface.fast_scalar_indexing(u1) &&
        _eigen_tol_indexed(abstol, g) &&
        _eigen_tol_indexed(reltol, g)
end

@inline function _eigen_est_norm_ratio(kparts, gparts)
    return (kparts[1] / gparts[1]) * sqrt(kparts[2] / gparts[2])
end

@inline function _eigen_est_proportional(k, kprev, g, gprev, i, slope)
    dk = abs(k[i] - kprev[i])
    dg = abs(g[i] - gprev[i])
    return isfinite(dk) & (dk == slope * dg)
end

@inline function _eigen_est_loop(
        k::Array{T}, kprev::Array{T}, g::Array{T}, gprev::Array{T},
        u0::Array{T}, u1::Array{T}, abstol::T, reltol::T, internalnorm::typeof(ODE_DEFAULT_NORM), t
    ) where {T <: Union{Float32, Float64}}
    idxs = eachindex(k, kprev, g, gprev, u0, u1)
    if length(idxs) >= 16 && zero(T) < abstol <= one(T) && zero(T) <= reltol < one(T)
        i = first(idxs)
        dk, dg, scale, _, _ = _eigen_est_differences(
            k[i], kprev[i], g[i], gprev[i], u0[i], u1[i], abstol, reltol, internalnorm, t
        )
        slope = abs(dk / dg)
        if isfinite(slope) && min(abs(dk / scale), abs(dg / scale)) >= sqrt(floatmin(T)) &&
                _eigen_est_proportional(k, kprev, g, gprev, last(idxs), slope)
            # A common slope is the quotient for every positive choice of weights.
            proportional = true
            @inbounds @simd for j in idxs
                proportional &= _eigen_est_proportional(k, kprev, g, gprev, j, slope) &
                    isfinite(u0[j]) & isfinite(u1[j])
            end
            proportional && return slope
        end
    end
    kfull = gfull = krel = grel = kabs = gabs = zero(T)
    has_relative = has_absolute = false
    @inbounds @simd for i in idxs
        dk, dg, scale, resolved, relative = _eigen_est_differences(
            k[i], kprev[i], g[i], gprev[i], u0[i], u1[i], abstol, reltol, internalnorm, t
        )
        weight = inv(scale)
        k2, g2 = abs2(dk * weight), abs2(dg * weight)
        kfull += k2
        gfull += g2
        use_relative = resolved & relative
        use_absolute = resolved & !relative
        krel += ifelse(use_relative, k2, zero(T))
        grel += ifelse(use_relative, g2, zero(T))
        kabs += ifelse(use_absolute, k2, zero(T))
        gabs += ifelse(use_absolute, g2, zero(T))
        has_relative |= use_relative
        has_absolute |= use_absolute
    end
    # This floor bounds the relative error from rounding subnormal squares
    # by one unit of roundoff.
    floor = floatmin(T) * length(k)
    if !(isfinite(kfull) && isfinite(gfull)) ||
            (kfull < floor && !(iszero(kfull) && k == kprev)) ||
            (gfull < floor && !(iszero(gfull) && g == gprev)) ||
            (has_relative && min(krel, grel) < floor) ||
            (has_absolute && min(kabs, gabs) < floor)
        return _eigen_est_scaled_loop(k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t)
    end
    full = sqrt(kfull) / sqrt(gfull)
    rel = iszero(grel) ? full : max(full, sqrt(krel) / sqrt(grel))
    return zero(T) < gabs < gfull / 2 ? max(rel, sqrt(kabs) / sqrt(gabs)) : rel
end

_eigen_est_loop(k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t) =
    _eigen_est_scaled_loop(k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t)

function _eigen_est_scaled_loop(k, kprev, g, gprev, u0, u1, abstol, reltol, internalnorm, t)
    idxs = eachindex(k, kprev, g, gprev, u0, u1)
    i0 = first(idxs)
    dk, dg, resolved, relative = _eigen_est_component(
        k[i0], kprev[i0], g[i0], gprev[i0], u0[i0], u1[i0],
        _eigen_tol_at(abstol, i0), _eigen_tol_at(reltol, i0), internalnorm, t
    )
    kparts, gparts = (abs(dk), one(abs(dk))), (abs(dg), one(abs(dg)))
    kzero, gzero = (zero(kparts[1]), kparts[2]), (zero(gparts[1]), gparts[2])
    krel, grel = resolved && relative ? (kparts, gparts) : (kzero, gzero)
    kabs, gabs = resolved && !relative ? (kparts, gparts) : (kzero, gzero)
    @inbounds for i in Iterators.drop(idxs, 1)
        dk, dg, resolved, relative = _eigen_est_component(
            k[i], kprev[i], g[i], gprev[i], u0[i], u1[i],
            _eigen_tol_at(abstol, i), _eigen_tol_at(reltol, i), internalnorm, t
        )
        kparts = _eigen_est_lassq(kparts..., dk)
        gparts = _eigen_est_lassq(gparts..., dg)
        if resolved
            if relative
                krel = _eigen_est_lassq(krel..., dk)
                grel = _eigen_est_lassq(grel..., dg)
            else
                kabs = _eigen_est_lassq(kabs..., dk)
                gabs = _eigen_est_lassq(gabs..., dg)
            end
        end
    end
    full = _eigen_est_norm_ratio(kparts, gparts)
    rel = iszero(grel[1]) ? full : max(full, _eigen_est_norm_ratio(krel, grel))
    return _eigen_est_small_group(gabs, gparts) ? max(rel, _eigen_est_norm_ratio(kabs, gabs)) : rel
end

@inline _eigen_est_small_group(group, full) =
    !iszero(group[1]) && _eigen_est_norm_ratio(group, full) < inv(sqrt(2))

function _eigen_est_norm_parts_broadcast(getdiff, components)
    scale = mapreduce(component -> abs(getdiff(component)), max, components)
    iszero(scale) && return scale, one(scale)
    return scale, mapreduce(component -> abs2(getdiff(component) / scale), +, components)
end

function _eigen_est_group_broadcast(components, relative, estimate, gfull)
    gparts = _eigen_est_norm_parts_broadcast(
        component -> component[3] && component[4] == relative ? component[2] : zero(component[2]), components
    )
    if iszero(gparts[1]) || (!relative && !_eigen_est_small_group(gparts, gfull))
        return estimate
    end
    kparts = _eigen_est_norm_parts_broadcast(
        component -> component[3] && component[4] == relative ? component[1] : zero(component[1]), components
    )
    return max(estimate, _eigen_est_norm_ratio(kparts, gparts))
end

function _eigen_est_broadcast(components)
    kparts = _eigen_est_norm_parts_broadcast(first, components)
    gparts = _eigen_est_norm_parts_broadcast(component -> component[2], components)
    full = _eigen_est_norm_ratio(kparts, gparts)
    rel = _eigen_est_group_broadcast(components, true, full, gparts)
    return _eigen_est_group_broadcast(components, false, rel, gparts)
end

"""
    diffdir(integrator) -> Int

Return the finite-difference direction (`+1` or `-1`) to use for time
derivatives, chosen so the stencil stays inside the integration interval near an
endpoint.
"""
function diffdir(integrator::SciMLBase.DEIntegrator)
    difference = maximum(abs, integrator.uprev) * sqrt(eps(typeof(integrator.t)))
    return dir = integrator.tdir > zero(integrator.tdir) ?
        integrator.t > integrator.sol.prob.tspan[2] - difference ? -1 : 1 :
        integrator.t < integrator.sol.prob.tspan[2] + difference ? 1 : -1
end

"""
    error_constant(integrator, order) -> Real

Return the leading error constant of the current method at the given `order`, used
when scaling the local error estimate. Dispatches on `integrator.alg`.
"""
error_constant(integrator, order) = error_constant(integrator, integrator.alg, order)

"""
    AbstractThreadingOption

Abstract supertype for the `threading = …` option controlling how solvers that
expose independent internal work (extrapolation columns, parallel Runge-Kutta
stages) execute it. The concrete choices are [`Sequential`](@ref),
[`BaseThreads`](@ref), and [`PolyesterThreads`](@ref); [`isthreaded`](@ref)
reports whether a given option enables multithreading.

This is distinct from the `thread = …` option of the FastBroadcast-based solvers,
which takes `FastBroadcast.Serial()` or `FastBroadcast.Threaded()`.
"""
abstract type AbstractThreadingOption end
"""
    Sequential() <: AbstractThreadingOption

Threading option that disables internal multithreading — all per-element work runs
on a single thread. [`isthreaded`](@ref)`(Sequential())` is `false`.
"""
struct Sequential <: AbstractThreadingOption end
"""
    BaseThreads() <: AbstractThreadingOption

Threading option that parallelizes internal broadcasting with Julia's built-in
`Threads.@threads`. [`isthreaded`](@ref)`(BaseThreads())` is `true`.
"""
struct BaseThreads <: AbstractThreadingOption end
"""
    PolyesterThreads() <: AbstractThreadingOption

Threading option that parallelizes internal broadcasting with Polyester.jl's
low-overhead `@batch`. [`isthreaded`](@ref)`(PolyesterThreads())` is `true`.
"""
struct PolyesterThreads <: AbstractThreadingOption end

"""
    isthreaded(opt) -> Bool

Return whether the threading option `opt` enables multithreaded internal
broadcasting. `true` for [`BaseThreads`](@ref)/[`PolyesterThreads`](@ref) (and
`true` for a `Bool` `opt` equal to `true`), `false` for [`Sequential`](@ref).
"""
isthreaded(b::Bool) = b
isthreaded(::Sequential) = false
isthreaded(::BaseThreads) = true
isthreaded(::PolyesterThreads) = true

@inline function _threaded_execute(f, ::Union{BaseThreads, Bool}, range)
    return Threads.@threads :static for i in range
        f(i)
    end
end

function _polyester_batch(args...)
    throw(
        ArgumentError(
            LazyString(
                "PolyesterThreads() requires Polyester.jl to be loaded. ",
                "Add `using Polyester` to your code."
            )
        )
    )
end

@inline function _threaded_execute(f, ::PolyesterThreads, range)
    return _polyester_batch(f, range)
end

macro threaded(option, ex)
    ex.head === :for || error("@threaded expects a for loop")
    loop_var = esc(ex.args[1].args[1])
    range_expr = esc(ex.args[1].args[2])
    body = esc(ex.args[2])
    return quote
        opt = $(esc(option))
        if isthreaded(opt)
            _threaded_execute(opt, $range_expr) do $loop_var
                $body
            end
        else
            $(esc(ex))
        end
    end
end

"""
    @OnDemandTableauExtract TableauType T
    @OnDemandTableauExtract TableauType T T2

Construct `TableauType` from one or two scalar types and bind each field of the
constructed tableau to a same-named local variable in the invocation scope.
Solver implementations use this macro to expose coefficient fields to stage code
without storing a runtime tableau object.

# Arguments

  - `TableauType`: concrete or parametric tableau type defined in the invoking
    module. Its field names determine the generated local bindings.
  - `T`: scalar type passed as the first constructor argument.
  - `T2`: optional scalar type passed as the second constructor argument, commonly
    used for time nodes.

# Returns

An expression that constructs the tableau once and assigns every field value to a
local variable with the corresponding field name.

# Developer contract

`TableauType` must resolve in the invoking module and provide the selected
constructor. Its field layout is part of the solver implementation using the
macro. Invoke the macro inside a function before reading the generated names, and
do not use those generated locals as application API.

# Examples

```julia
using OrdinaryDiffEqCore: @OnDemandTableauExtract

struct ExampleTableau{T, T2}
    weight::T
    node::T2
end
ExampleTableau(::Type{T}, ::Type{T2}) where {T, T2} =
    ExampleTableau(one(T), convert(T2, 1 // 2))

function coefficients(T, T2)
    @OnDemandTableauExtract ExampleTableau T T2
    return weight, node
end

coefficients(Float64, Float64) == (1.0, 0.5)
```
"""
macro OnDemandTableauExtract(S_T, T, T2)
    S = getproperty(__module__, S_T)
    s = gensym(:s)
    q = quote
        $s = $S($T, $T2)
    end
    fn = fieldnames(S)
    for n in fn
        push!(q.args, Expr(:(=), n, Expr(:call, :getfield, s, QuoteNode(n))))
    end
    return esc(q)
end
macro OnDemandTableauExtract(S_T, T)
    S = getproperty(__module__, S_T)
    s = gensym(:s)
    q = quote
        $s = $S($T)
    end
    fn = fieldnames(S)
    for n in fn
        push!(q.args, Expr(:(=), n, Expr(:call, :getfield, s, QuoteNode(n))))
    end
    return esc(q)
end

"""
    @fold function_definition

Declare `function_definition` foldable using `Base.@assume_effects :foldable`.
OrdinaryDiffEq solver packages use this macro for deterministic tableau and
coefficient constructors that the compiler may evaluate at compile time.

# Arguments

  - `function_definition`: a function definition whose result depends only on its
    arguments and immutable global constants.

# Returns

The escaped function definition wrapped in the Julia foldability annotation.

# Developer contract

Only annotate functions that are deterministic, effect-free, and safe to evaluate
or eliminate at compile time. Incorrect use can cause invalid compiler
optimizations; functions that mutate external state, perform I/O, inspect mutable
globals, or depend on task state must not use `@fold`.

# Examples

```julia
using OrdinaryDiffEqCore: @fold

@fold function coefficient_pair(::Type{T}) where {T}
    return convert(T, 1 // 2), one(T)
end

coefficient_pair(Float64) == (0.5, 1.0)
```
"""
macro fold(arg)
    return esc(:(Base.@assume_effects :foldable $arg))
end

"""
    DifferentialVarsUndefined

Sentinel returned by [`get_differential_vars`](@ref) when the differential vs
algebraic split cannot be determined (the mass matrix is not diagonal). In that
case dense output falls back to linear interpolation.
"""
struct DifferentialVarsUndefined end

_device_sparse(M) = false
_mass_matrix_for_checks(M) = M
function _mass_matrix_for_checks(M::MatrixOperator)
    return _device_sparse(M.A) ? _mass_matrix_for_checks(M.A) : M
end
# ODE wrappers can expose a mass matrix without listing it in propertynames.
_mass_matrix_for_init(f::SciMLBase.AbstractODEFunction) = _mass_matrix_for_checks(f.mass_matrix)
_mass_matrix_for_init(f) = hasproperty(f, :mass_matrix) ?
    _mass_matrix_for_checks(f.mass_matrix) : nothing

"""
    get_differential_vars(f, u)

Returns an array of booleans for which values are the differential variables
vs algebraic variables. Returns `nothing` for the cases where all variables
are differential variables. Returns `DifferentialVarsUndefined` if it cannot
be determined (i.e. the mass matrix is not diagonal). When a sparse device
matrix is checked on the host, copy the Boolean mask back to the device
for interpolation.
"""
get_differential_vars(f, u) = _differential_vars_from_mass_matrix(_mass_matrix_for_init(f), u)

function _differential_vars_from_mass_matrix(mm, u)
    if !isnothing(mm)
        mm = mm isa MatrixOperator ? mm.A : mm

        if mm isa UniformScaling || mm isa SciMLOperators.IdentityOperator
            return nothing
        elseif mm isa SciMLOperators.ScalarOperator
            # λ·I: every variable is algebraic when λ is zero.
            return iszero(mm.val) ? falses(size(u)) : nothing
        elseif mm isa Diagonal
            # Check only `mm.diag`: the generic paths below visit every (i, j)
            # pair via scalar `getindex`, which is disallowed when `mm.diag` is
            # GPU-backed (e.g. `Diagonal{Float64, <:CuVector}`), while a
            # broadcast over `mm.diag` dispatches to a proper GPU kernel.
            return reshape(mm.diag .!= 0, size(u))
        elseif all(!iszero, mm)
            return trues(size(mm, 1))
        elseif !(mm isa SciMLOperators.AbstractSciMLOperator) && _isdiag(mm)
            mask = reshape(diag(mm) .!= 0, size(u))
            if !ArrayInterface.fast_scalar_indexing(u) &&
                    ArrayInterface.fast_scalar_indexing(mask)
                return copyto!(similar(u, Bool), Array(mask))
            end
            return mask
        else
            return DifferentialVarsUndefined()
        end
    else
        return nothing
    end
end

# Fallback for _isdiag - uses LinearAlgebra.isdiag which is O(n²)
# Sparse specialization is provided in OrdinaryDiffEqCoreSparseArraysExt
_isdiag(A::AbstractMatrix) = isdiag(A)

# Dense fallback to find large Jacobian entries.
# Sparse specialization is provided in OrdinaryDiffEqCoreSparseArraysExt
function _find_large_jac_entries!(rows::Set{Int}, cols::Set{Int}, entries::Vector, jac::AbstractMatrix)
    for i in axes(jac, 1), j in axes(jac, 2)
        val = jac[i, j]
        if !isfinite(val) || abs(val) > 1.0e6
            push!(rows, i)
            push!(cols, j)
            push!(entries, (i, j, val))
        end
    end
    return
end
"""
    find_algebraic_vars_eqs(M)

Find algebraic variables (zero columns) and algebraic equations (zero rows) from mass matrix.
Returns `(algebraic_vars, algebraic_eqs)` as boolean arrays (true = algebraic).

Works on CPU and GPU arrays. Sparse specialization (O(nnz)) is provided in
OrdinaryDiffEqCoreSparseArraysExt.
"""
function find_algebraic_vars_eqs(M::Diagonal)
    _idxs = map(iszero, diag(M))
    return _idxs, _idxs
end

function find_algebraic_vars_eqs(M::AbstractMatrix)
    algebraic_vars = vec(all(iszero, M, dims = 1))
    algebraic_eqs = vec(all(iszero, M, dims = 2))
    return algebraic_vars, algebraic_eqs
end

function find_algebraic_vars_eqs(M::SciMLOperators.AbstractSciMLOperator)
    return find_algebraic_vars_eqs(convert(AbstractMatrix, M))
end

"""
    _is_identity_massmatrix(mm) -> Bool

Whether `mm` acts as the identity matrix. Unlike `mm == I`, never scalar-indexes
`mm`: `==(A::AbstractMatrix, ::UniformScaling)` reads `first(A)` on Julia 1.13+,
which fails for GPU-backed mass matrices (e.g. `Diagonal{T, <:CuVector}`).
"""
_is_identity_massmatrix(mm::UniformScaling) = isone(mm.λ)
_is_identity_massmatrix(mm::Diagonal) = all(isone, mm.diag)
function _is_identity_massmatrix(mm::AbstractMatrix)
    mm = _mass_matrix_for_checks(mm)
    return ArrayInterface.fast_scalar_indexing(mm) ? mm == I :
        _is_identity_massmatrix(Matrix(mm))
end
_is_identity_massmatrix(mm) = mm == I

"""
    _is_zero_massmatrix(mm) -> Bool

Whether every entry of `mm` is zero. Unlike `all(isequal(0), mm)`, never
scalar-indexes `mm`, so it accepts GPU-backed mass matrices.
"""
_is_zero_massmatrix(mm::Diagonal) = all(iszero, mm.diag)
function _is_zero_massmatrix(mm::AbstractMatrix)
    return ArrayInterface.fast_scalar_indexing(mm) ? all(isequal(0), mm) :
        _is_zero_massmatrix(Matrix(mm))
end
_is_zero_massmatrix(mm) = all(isequal(0), mm)

"""
    _diff_alg_vars(mm, n) -> (diff_vars, alg_vars)

Indices of the differential (nonzero diagonal entry) and algebraic (zero
diagonal entry) variables of an `n` × `n` mass matrix. `findall` on `mm.diag`
dispatches to a device kernel for GPU-backed diagonals, while `mm[i, i]` in a
loop scalar-indexes.
"""
function _diff_alg_vars(mm::Diagonal, n)
    return findall(!iszero, mm.diag), findall(iszero, mm.diag)
end
function _diff_alg_vars(mm::AbstractMatrix, n)
    ArrayInterface.fast_scalar_indexing(mm) || return _diff_alg_vars(Matrix(mm), n)
    return findall(i -> mm[i, i] != 0, 1:n), findall(i -> mm[i, i] == 0, 1:n)
end

"""
    isnewton(nlsolver) -> Bool

Return whether the nonlinear solver `nlsolver` is a Newton-type solver (as opposed
to a fixed-point / functional iteration), which determines whether a W-matrix is
formed and updated.
"""
isnewton(::Any) = false

# Extract the chunk size integer from an ADType for use as a type parameter.
# Returns 0 when the chunk size should be automatically determined.
_ad_chunksize_int(::AutoForwardDiff{nothing}) = 0
_ad_chunksize_int(::AutoForwardDiff{CS}) where {CS} = CS
_ad_chunksize_int(::AutoSparse{<:AutoForwardDiff{nothing}}) = 0
_ad_chunksize_int(::AutoSparse{<:AutoForwardDiff{CS}}) where {CS} = CS
_ad_chunksize_int(_) = 0

# Extract the finite difference type from an ADType for use as a type parameter.
_ad_fdtype(::AutoFiniteDiff{FD}) where {FD} = FD
_ad_fdtype(::AutoSparse{<:AutoFiniteDiff{FD}}) where {FD} = FD
_ad_fdtype(_) = Val{:forward}()

# Fix AutoFiniteDiff dir: default dir of true (Bool) makes integration non-reversible
"""
    _fixup_ad(ad, args...)

Internal helper that adjusts an autodiff choice `ad` to be consistent with the
problem/solver context (e.g. disabling AD when it is not applicable). Returns the
possibly-modified autodiff choice.
"""
function _fixup_ad(ad_alg::AutoFiniteDiff)
    if ad_alg.dir isa Bool
        @reset ad_alg.dir = Int(ad_alg.dir)
    end
    return ad_alg
end
function _fixup_ad(ad_alg::Bool)
    throw(
        ArgumentError(
            "Passing a `Bool` for keyword argument `autodiff` is no longer supported. " *
                "Use an `ADType` specifier from ADTypes.jl, e.g. `AutoForwardDiff()` or `AutoFiniteDiff()`."
        )
    )
end
_fixup_ad(ad_alg) = ad_alg

# Warm-start state for the scalar interval searches in `ode_interpolation` /
# `ode_interpolation!`. The strategy is stored as a mutable
# `FindFirstFunctions.StrategyKind` enum field, so it can be re-selected as
# the time grid's structure becomes known (at solve init from
# `saveat`/`adaptive`, on grid growth, and at the ending phase) without
# changing the container's type. All strategies return exact
# `searchsortedfirst`/`searchsortedlast` results; the kind only affects
# lookup speed. Races on the mutable fields under concurrent interpolation
# only degrade the starting guess, never correctness.
mutable struct TsSearchHint{T <: AbstractVector}
    const ts::T
    # 0 means "no query yet": the first search then starts from `lastindex(ts)`
    # at query time. `ts` grows after construction, and mid-solve consumers
    # (delay-equation history lookups especially) query near the current end,
    # so a guess frozen at construction would go stale.
    idx_prev::Int
    kind::StrategyKind
    # `length(ts)` at the last grid probe. `typemax(Int)` disables re-probing
    # (the grid's uniformity is already known from the solve options).
    probed_len::Int
end

TsSearchHint(ts::AbstractVector) = TsSearchHint(ts, 0, KIND_BRACKET_GALLOP, 0)

@inline function ts_hint_start(h::TsSearchHint, v)
    prev = h.idx_prev
    return ifelse(prev == 0, lastindex(v), prev)
end

# Sampled uniformity probe: O(64) regardless of grid size. Interpolation
# search wins on near-uniform grids (`saveat` ranges, fixed-dt stepping,
# smooth adaptive solves); the hinted bracketing gallop is the robust choice
# for irregular grids under the correlated access patterns of adjoints and
# history lookups.
function _ts_grid_kind(ts::AbstractVector)
    n = length(ts)
    n < 4 && return KIND_BRACKET_GALLOP
    tf = first(ts)
    tl = last(ts)
    mean_dt = (tl - tf) / (n - 1)
    iszero(mean_dt) && return KIND_BRACKET_GALLOP
    # Skip the first and last few intervals: the adaptive initial-dt ramp-up
    # and the final truncated step are structural boundary artifacts, not
    # indicative of the interior grid.
    skip = min(4, (n - 1) ÷ 4)
    navail = n - 1 - 2 * skip
    navail < 1 && return KIND_BRACKET_GALLOP
    nsamples = min(navail, 64)
    stride = navail ÷ nsamples
    @inbounds for k in 0:(nsamples - 1)
        i = firstindex(ts) + skip + k * stride
        r = (ts[i + 1] - ts[i]) / mean_dt
        # sign flips, plateaus, and strong local stretching all disqualify
        # the linear index guess that interpolation search relies on
        (0.25 <= r <= 4.0) || return KIND_BRACKET_GALLOP
    end
    return KIND_INTERPOLATION_SEARCH
end

@inline function reprobe_ts_hint!(h::TsSearchHint)
    h.kind = _ts_grid_kind(h.ts)
    h.probed_len = length(h.ts)
    return nothing
end

# Cheap growth check performed by interpolation consumers (never by the step
# loop): re-probe once the grid has doubled since the last look.
@inline function maybe_reprobe_ts_hint!(h::TsSearchHint)
    p = h.probed_len
    p == typemax(Int) && return nothing
    length(h.ts) >= 2 * max(p, 32) && reprobe_ts_hint!(h)
    return nothing
end

# Interpolation objects that carry a `TsSearchHint` return it here; the
# fallback keeps foreign interpolation types on the plain binary search. The
# typed method for `InterpolationData` lives in interp_func.jl.
@inline _ts_hint(id) = nothing

# Ending-phase re-probe, called from `_postamble!` once the time grid is
# final. Skipped when the kind was fixed from the solve options.
function _finalize_ts_hint!(sol)
    interp = hasproperty(sol, :interp) ? sol.interp : nothing
    h = _ts_hint(interp)
    h === nothing && return nothing
    h.probed_len == typemax(Int) && return nothing
    reprobe_ts_hint!(h)
    return nothing
end
