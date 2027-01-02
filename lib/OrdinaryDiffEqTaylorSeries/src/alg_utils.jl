get_value(::Val{T}) where {T} = T

alg_order(::ExplicitTaylor2) = 2
alg_stability_size(alg::ExplicitTaylor2) = 1

alg_order(::ExplicitTaylor{P}) where {P} = P
alg_stability_size(alg::ExplicitTaylor) = 1

# These build each step from the Taylor jet rather than reusing the previous step's
# last derivative, so they are not FSAL. Without this they inherit the `true` default,
# which makes `ode_determine_initdt` write an extra `f` evaluation into `fsallast`.
isfsal(::ExplicitTaylor) = false
isfsal(::ExplicitTaylorAdaptiveOrder) = false

alg_order(alg::ExplicitTaylorAdaptiveOrder) = get_value(alg.min_order)
get_current_adaptive_order(::ExplicitTaylorAdaptiveOrder, cache) = cache.current_order[]
get_current_alg_order(::ExplicitTaylorAdaptiveOrder, cache) = cache.current_order[]

# A step at `current_order` is jetted one order higher, so `current_order` has to
# stay below `max_order`. With an empty window the order loop never runs and the
# step is accepted on a stale error estimate.
function order_window(alg::ExplicitTaylorAdaptiveOrder)
    min_order_value = get_value(alg.min_order)
    max_order_value = get_value(alg.max_order)
    if max_order_value <= min_order_value
        throw(
            ArgumentError(
                "ExplicitTaylorAdaptiveOrder requires max_order > min_order, got " *
                    "min_order = $min_order_value, max_order = $max_order_value"
            )
        )
    end
    return min_order_value, max_order_value
end

struct TaylorKernelCacheEntry
    parameters::Any
    value::Any
end

const JET_CACHE = IdDict{Any, Dict{Tuple, Vector{TaylorKernelCacheEntry}}}()
const POLYNOMIAL_CACHE = IdDict{Any, Dict{Tuple, Vector{TaylorKernelCacheEntry}}}()
const POLYNOMIAL_BUNDLE_CACHE = IdDict{Any, Dict{Tuple, Vector{TaylorKernelCacheEntry}}}()
const TAYLOR_KERNEL_CACHE_LOCK = ReentrantLock()
const TAYLOR_KERNEL_PARAMETER_LIMIT = 8

# Generated expressions can specialize on the parameter values and their types.
cacheable_taylor_parameters(p) = isbitstype(typeof(p)) || p isa Union{Type, BigFloat, BigInt}
cacheable_taylor_parameters(p::Array{T}) where {T} = isbitstype(T) || T <: Union{BigFloat, BigInt}
cacheable_taylor_parameters(p::SubArray) =
    parent(p) isa Array && cacheable_taylor_parameters(parent(p)) &&
    cacheable_taylor_parameters(parentindices(p))
cacheable_taylor_parameters(p::Dict{K, V}) where {K, V} =
    (isbitstype(K) || K <: Union{Symbol, String}) &&
    (isbitstype(V) || V <: Union{BigFloat, BigInt})
cacheable_taylor_parameters(p::Tuple) = all(cacheable_taylor_parameters, p)
cacheable_taylor_parameters(p::NamedTuple) = cacheable_taylor_parameters(values(p))

taylor_parameter_snapshot(p) = p
taylor_parameter_snapshot(p::Union{BigFloat, BigInt}) = deepcopy(p)
taylor_parameter_snapshot(p::Array{T}) where {T} = isbitstype(T) ? copy(p) : deepcopy(p)
taylor_parameter_snapshot(p::Union{SubArray, Dict}) = deepcopy(p)
taylor_parameter_snapshot(p::Tuple) = map(taylor_parameter_snapshot, p)
taylor_parameter_snapshot(p::NamedTuple) = map(taylor_parameter_snapshot, p)

same_taylor_parameters(a, b) = a === b
same_taylor_parameters(a::BigInt, b::BigInt) = isequal(a, b)
same_taylor_parameters(a::BigFloat, b::BigFloat) = precision(a) == precision(b) && isequal(a, b)
function same_taylor_parameters(a::T, b::T) where {T <: Tuple}
    # Avoid mapping over long immutable tuples at every step.
    isbitstype(T) && a === b && return true
    return all(map(same_taylor_parameters, a, b))
end
same_taylor_parameters(a::T, b::T) where {T <: NamedTuple} = same_taylor_parameters(values(a), values(b))
same_taylor_parameters(a::T, b::T) where {T <: SubArray} =
    same_taylor_parameters(parentindices(a), parentindices(b)) &&
    same_taylor_parameters(parent(a), parent(b))

function same_taylor_parameters(a::T, b::T) where {T <: Dict}
    length(a) == length(b) || return false
    # A traced RHS can iterate over the dictionary, so order also matters.
    for ((ka, va), (kb, vb)) in zip(a, b)
        ka === kb && same_taylor_parameters(va, vb) || return false
    end
    return true
end

@inline function same_taylor_parameters(a::Array{T, N}, b::Array{T, N}) where {T, N}
    size(a) == size(b) || return false
    @inbounds for i in eachindex(a, b)
        same_taylor_parameters(a[i], b[i]) || return false
    end
    return true
end

function cached_taylor_kernel(build, cache, f, signature, p)
    cacheable_taylor_parameters(p) || return build()
    Base.@lock TAYLOR_KERNEL_CACHE_LOCK begin
        kernels = get!(Dict{Tuple, Vector{TaylorKernelCacheEntry}}, cache, f)
        entries = get!(Vector{TaylorKernelCacheEntry}, kernels, signature)
        index = findfirst(entry -> same_taylor_parameters(entry.parameters, p), entries)
        index === nothing || return entries[index].value

        snapshot = taylor_parameter_snapshot(p)
        kernel = build()
        # A parameter scan can produce one distinct generated kernel per value.
        length(entries) == TAYLOR_KERNEL_PARAMETER_LIMIT && popfirst!(entries)
        push!(entries, TaylorKernelCacheEntry(snapshot, kernel))
        return kernel
    end
end

# Helper functions to unwrap Symbolics.Num to concrete values (needed for Symbolics v7+)
# After build_function evaluation, results may be wrapped in Num and need explicit unwrapping

# Convert symbolic value to concrete numeric type
# Uses Symbolics.value for proper evaluation to concrete numbers
@inline function _sym_to_numeric(x::Symbolics.Num, ::Type{T}) where {T}
    v = SymbolicUtils.unwrap(x)
    return v isa Number ? convert(T, v) : convert(T, Symbolics.value(x))
end
@inline function _sym_to_numeric(x::SymbolicUtils.BasicSymbolic, ::Type{T}) where {T}
    # BasicSymbolic that should be a concrete number - evaluate it
    return convert(T, Symbolics.value(Symbolics.Num(x)))
end
@inline _sym_to_numeric(x::Number, ::Type{T}) where {T} = convert(T, x)
@inline _sym_to_numeric(x, ::Type{T}) where {T} = convert(T, x)  # fallback

# Unwrap Symbolics values in TaylorScalar coefficients
@inline function sym_unwrap_taylor(ts::TaylorScalar, ::Type{T}) where {T}
    coeffs = TaylorDiff.flatten(ts)
    unwrapped = map(c -> _sym_to_numeric(c, T), coeffs)
    return TaylorScalar(unwrapped)  # Pass tuple directly
end

# For arrays of TaylorScalars
@inline function sym_unwrap_taylor(arr::AbstractArray{<:TaylorScalar}, ::Type{T}) where {T}
    return map(ts -> sym_unwrap_taylor(ts, T), arr)
end

# Fallback for other types (e.g., already-concrete values)
@inline sym_unwrap_taylor(x, ::Type{T}) where {T} = x

# A jet of order `P` does not always fill a Taylor buffer of the same order:
# `ExplicitTaylorAdaptiveOrder` sizes one buffer at `max_order` and runs every
# order through it. Assigning a `TaylorScalar{T, P}` where a `TaylorScalar{T, Q}`
# is expected goes through TaylorDiff's number-promotion constructor, which keeps
# the constant term and silently drops every derivative, so widen through the
# order-changing constructor instead. It zero-pads coefficients above `P`, which
# is exactly the polynomial the order-`P` jet represents.
@inline set_taylor_order(t::TaylorScalar, ::Val{Q}) where {Q} = TaylorScalar{Q}(t)
# `ExplicitTaylor` always jets straight into a buffer of its own order; rebuilding the
# `TaylorScalar` there is a copy that the compiler does not always elide.
@inline set_taylor_order(t::TaylorScalar{T, Q}, ::Val{Q}) where {T, Q} = t

@inline function taylor_from_coefficients(coeffs, i, ::Val{P}, buffer_order) where {P}
    offset = (i - 1) * (P + 1)
    taylor = TaylorScalar(ntuple(j -> coeffs[offset + j], Val(P + 1)))
    return set_taylor_order(taylor, buffer_order)
end

function build_jet(
        f::ODEFunction{iip}, p, order, length = nothing, buffer_order = order
    ) where {iip}
    # Unwrap FunctionWrappers since TaylorDiff/Symbolics types don't match wrapper signatures
    f = unwrapped_f(f)
    return build_jet(f, Val{iip}(), p, order, length, buffer_order)
end

function build_jet(
        f, ::Val{iip}, p, order::Val{P}, length = nothing,
        buffer_order::Val{Q} = order
    ) where {P, Q, iip}
    return cached_taylor_kernel(JET_CACHE, f, (order, buffer_order, length, iip), p) do
        build_uncached_jet(f, Val(iip), p, order, length, buffer_order)
    end
end

function symbolic_jet(f, ::Val{iip}, p, u0, t0, order) where {iip}
    if iip
        f0 = similar(u0)
        f(f0, u0, p, t0)
    else
        f0 = f(u0, p, t0)
    end
    u = TaylorDiff.make_seed(u0, f0, Val(1))
    for index in 2:order
        t = TaylorScalar{index - 1}(t0, one(t0))
        if iip
            fu = similar(u)
            f(fu, u, p, t)
        else
            fu = f(u, p, t)
        end
        d = TaylorDiff.get_coefficient(fu, index - 1) / index
        u = TaylorDiff.append_coefficient(u, d)
    end
    return u
end

function build_uncached_jet(f, ::Val{iip}, p, order::Val{P}, length, buffer_order) where {iip, P}
    @variables t0::Real
    u0 = isnothing(length) ? Symbolics.variable(:u0) : Symbolics.variables(:u0, 1:length)
    if iip
        @assert length isa Integer
    end
    u = symbolic_jet(f, Val(iip), p, u0, t0, P)

    # build_function needs the coefficients as ordinary arrays.
    if u isa TaylorScalar
        coeffs = collect(TaylorDiff.flatten(u))
        scalar_jet_coeffs = build_function(
            coeffs, u0, t0; expression = Val(false), cse = true
        )
        jet = (u0_val, t0_val) -> set_taylor_order(
            TaylorScalar(Tuple(scalar_jet_coeffs[1](u0_val, t0_val))), buffer_order
        )
    elseif u isa AbstractArray && eltype(u) <: TaylorScalar
        n = Base.length(u)
        coeffs = [TaylorDiff.flatten(u[i])[j] for i in 1:n for j in 1:(P + 1)]
        array_jet_coeffs = build_function(
            coeffs, u0, t0; expression = Val(false), cse = true
        )
        jet = (
            (u0_val, t0_val) -> begin
                coeffs_out = array_jet_coeffs[1](u0_val, t0_val)
                return [taylor_from_coefficients(coeffs_out, i, order, buffer_order) for i in 1:n]
            end,
            (out, coeffs_out, u0_val, t0_val) -> begin
                array_jet_coeffs[2](coeffs_out, u0_val, t0_val)
                for i in 1:n
                    out[i] = taylor_from_coefficients(coeffs_out, i, order, buffer_order)
                end
                return out
            end,
        )
    else
        jet = build_function(u, u0, t0; expression = Val(false), cse = true)
    end

    return jet
end

function build_polynomial(f::ODEFunction{iip}, p, coeffs::NTuple{P1, Float64}, length = nothing) where {P1, iip}
    f = unwrapped_f(f)
    return build_polynomial(f, Val{iip}(), p, coeffs, length)
end

function build_polynomial(f, ::Val{iip}, p, coeffs::NTuple{P1, Float64}, length = nothing) where {P1, iip}
    return cached_taylor_kernel(POLYNOMIAL_CACHE, f, (coeffs, length, iip), p) do
        build_uncached_polynomial(f, Val(iip), p, coeffs, length)
    end
end

function build_uncached_polynomial(f, ::Val{iip}, p, coeffs, length) where {iip}
    P = Base.length(coeffs) - 1
    @variables t0::Real dt::Real
    u0 = isnothing(length) ? Symbolics.variable(:u0) : Symbolics.variables(:u0, 1:length)
    u = symbolic_jet(f, Val(iip), p, u0, t0, P)
    ut = eval_taylor_polynomial(u, coeffs, dt)
    polynomial = build_function(ut, u0, t0, dt; expression = Val(false), cse = true)
    jacobian = Symbolics.jacobian(ut, u0)
    d_polynomial = build_function(jacobian, u0, t0, dt; expression = Val(false), cse = true)

    return polynomial, d_polynomial
end

# Symbolics' nested in-place output writes each buffer back to its container.
# Keep heterogeneous buffers concretely typed, while retaining their storage.
struct PolynomialOutputs{T}
    arrays::T
end
@inline Base.getindex(out::PolynomialOutputs, i::Int) = out.arrays[i]
@inline function Base.setindex!(out::PolynomialOutputs, value, i::Int)
    value === out.arrays[i] || copyto!(out.arrays[i], value)
    return value
end

# Joint Taylor kernel with output buffers followed by (u, t, h).
struct PolynomialBundle{F}
    f::F
    constant_jacobian::Bool
end
PolynomialBundle(f) = PolynomialBundle(f, false)
@inline function (bundle::PolynomialBundle)(a, u, t, h)
    bundle.f(PolynomialOutputs((a,)), u, t, h)
    return nothing
end
@inline function (bundle::PolynomialBundle)(a, b, u, t, h)
    bundle.f(PolynomialOutputs((a, b)), u, t, h)
    return nothing
end
@inline function (bundle::PolynomialBundle)(a, b, c, u, t, h)
    bundle.f(PolynomialOutputs((a, b, c)), u, t, h)
    return nothing
end
@inline function (bundle::PolynomialBundle)(a, b, c, d, u, t, h)
    bundle.f(PolynomialOutputs((a, b, c, d)), u, t, h)
    return nothing
end

# Symbolic workspace shared by kernels built from the same jet.
struct PolynomialPreparation{U, T, D, J}
    u0::U
    t0::T
    dt::D
    jet::J
    order::Int
    jacobians::Dict{Int, Any}
end

function prepare_polynomial(f, ::Val{iip}, p, order, length) where {iip}
    P = max(1, order)
    @variables t0::Real dt::Real
    u0 = isnothing(length) ? Symbolics.variable(:u0) : Symbolics.variables(:u0, 1:length)
    u = symbolic_jet(f, Val(iip), p, u0, t0, P)
    return PolynomialPreparation(u0, t0, dt, u, P, Dict{Int, Any}())
end

# Form several weighted polynomials from the same symbolic Taylor jet.
function polynomial_expressions(preparation::PolynomialPreparation, coefficient_sets)
    (; dt, jet, order) = preparation
    return map(coefficient_sets) do coeffs
        padded = ntuple(k -> k <= Base.length(coeffs) ? coeffs[k] : 0.0, order + 1)
        eval_taylor_polynomial(jet, padded, dt)
    end
end

# The coefficient Jacobians are independent of h and can be reused on retries.
function coefficient_jacobians_of(preparation::PolynomialPreparation, Q)
    (; jet, u0, jacobians) = preparation
    values = map(1:Q) do k
        get!(jacobians, k) do
            Symbolics.jacobian([TaylorDiff.flatten(jet[i])[k + 1] for i in eachindex(jet)], u0)
        end
    end
    return cat(values...; dims = 3)
end

# Use the symbolic union across orders. A zero at the predictor can be transient.
function prepare_banded_jacobians!(preparation, degree, accept_band)
    (; jet, u0, jacobians) = preparation
    n = length(u0)
    lower = upper = 0
    planes = map(1:degree) do k
        ops = [TaylorDiff.flatten(x)[k + 1] for x in jet]
        return Symbolics.sparsejacobian(ops, u0)
    end
    for A in planes, j in axes(A, 2), idx in nzrange(A, j)
        i = rowvals(A)[idx]
        lower = max(lower, i - j)
        upper = max(upper, j - i)
    end
    if !accept_band(n, lower, upper)
        for (k, A) in enumerate(planes)
            jacobians[k] = Matrix(A)
        end
        return nothing
    end
    for (k, A) in enumerate(planes)
        # Write holes as well. Endpoint checks reuse Newton assembly scratch.
        plane = zeros(Symbolics.Num, lower + upper + 1, n)
        for j in axes(A, 2), idx in nzrange(A, j)
            i = rowvals(A)[idx]
            plane[upper + 1 + i - j, j] = nonzeros(A)[idx]
        end
        jacobians[k] = plane
    end
    return lower, upper
end

"""
    build_polynomial_bundles(f, iip, p, specifications, n)
    build_polynomial_bundles(f, iip, p, specifications, n, accept_band)

Generate polynomial kernels for the specified coefficient sets from one Taylor jet.
The five-argument form returns a tuple of kernels with dense Jacobian outputs.

The six-argument form returns `(kernels, layout)`. A policy `accept_band(n, l, u)`
can accept a common lower and upper bandwidth across all requested coefficient
Jacobians. In that case `layout == (l, u)` and row `i` of column `j` is stored
in row `u + 1 + i - j` of each `(l + u + 1) × n` plane. With a rejected band
or `accept_band = nothing`, `layout === nothing` and each plane is `n × n`.
Policies participate in the kernel cache key and must give consistent decisions.
"""
function build_polynomial_bundles(f, iip::Val, p, specifications::Tuple, n)
    return first(build_polynomial_bundles(f, iip, p, specifications, n, nothing))
end

function build_polynomial_bundles(
        f, ::Val{iip}, p, specifications::Tuple, length, accept_band::F
    ) where {iip, F}
    key = (:group, specifications, length, iip, accept_band)
    result = cached_taylor_kernel(POLYNOMIAL_BUNDLE_CACHE, f, key, p) do
        build_uncached_polynomial_bundles(f, Val(iip), p, specifications, length, accept_band)
    end
    return result::Tuple{Tuple, Union{Nothing, Tuple{Int, Int}}}
end

function build_uncached_polynomial_bundles(f, ::Val{iip}, p, specifications, length, accept_band) where {iip}
    order = maximum(specifications) do spec
        max(maximum(Base.length, spec.coefficient_sets) - 1, spec.coefficient_jacobians)
    end
    preparation = Ref{Any}()
    prepare = function ()
        if !isassigned(preparation)
            preparation[] = prepare_polynomial(f, Val(iip), p, order, length)
        end
        return preparation[]
    end
    band = if accept_band !== nothing
        degree = maximum(spec -> spec.coefficient_jacobians, specifications)
        prepare_banded_jacobians!(prepare(), degree, accept_band)
    end
    bundles = map(specifications) do spec
        build_polynomial_bundle(
            f, Val(iip), p, spec.coefficient_sets, length, prepare;
            coefficient_jacobians = spec.coefficient_jacobians,
            band = spec.coefficient_jacobians > 0 ? band : nothing
        )
    end
    return bundles, band
end

function build_polynomial_bundle(
        f::ODEFunction{iip}, p, coefficient_sets::Tuple, length;
        jacobian = false, coefficient_jacobians = 0
    ) where {iip}
    return build_polynomial_bundle(
        unwrapped_f(f), Val(iip), p, coefficient_sets,
        length; jacobian, coefficient_jacobians
    )
end

# Build an in-place kernel (out_1, …, out_n[, J], u, t, h) for the weighted
# polynomials. J holds either the first polynomial's Jacobian or the n×n×Q
# stack of coefficient Jacobians, according to the requested mode.
function build_polynomial_bundle(
        f, ::Val{iip}, p, coefficient_sets::Tuple, length;
        jacobian = false, coefficient_jacobians = 0
    ) where {iip}
    order = max(maximum(Base.length, coefficient_sets) - 1, coefficient_jacobians)
    prepare = () -> prepare_polynomial(f, Val(iip), p, order, length)
    return build_polynomial_bundle(
        f, Val(iip), p, coefficient_sets, length, prepare;
        jacobian, coefficient_jacobians
    )
end

function build_polynomial_bundle(
        f, ::Val{iip}, p, coefficient_sets::Tuple, length, prepare;
        jacobian = false, coefficient_jacobians = 0, band = nothing
    ) where {iip}
    key = (coefficient_sets, length, jacobian, coefficient_jacobians, iip, band)
    return cached_taylor_kernel(POLYNOMIAL_BUNDLE_CACHE, f, key, p) do
        build_uncached_polynomial_bundle(coefficient_sets, prepare(); jacobian, coefficient_jacobians)
    end
end

function build_uncached_polynomial_bundle(
        coefficient_sets, preparation; jacobian, coefficient_jacobians
    )
    (; u0, t0, dt) = preparation
    expressions = polynomial_expressions(preparation, coefficient_sets)
    outputs = if jacobian
        [expressions..., Symbolics.jacobian(first(expressions), u0)]
    elseif coefficient_jacobians > 0
        [expressions..., coefficient_jacobians_of(preparation, coefficient_jacobians)]
    else
        collect(expressions)
    end
    # Share subexpressions while writing each preallocated output in place.
    _, joint! = build_function(
        outputs, u0, t0, dt;
        expression = Val(false), cse = true, skipzeros = false
    )
    # Check symbolic independence of state and time at the fixed parameters.
    constant_jacobian = (jacobian || coefficient_jacobians > 0) &&
        all(x -> isempty(Symbolics.get_variables(x)), last(outputs))
    return PolynomialBundle(joint!, constant_jacobian)
end

# Evaluate the Taylor polynomial by Horner's method.
@generated function evaluate_polynomial(t::TaylorScalar{T, P}, z) where {T, P}
    ex = :(v[$(P + 1)])
    for i in P:-1:1
        ex = :(v[$i] + z * $ex)
    end
    return :($(Expr(:meta, :inline)); v = TaylorDiff.flatten(t); $ex)
end

# Evaluate polynomial for scalar TaylorScalar (returns scalar)
@inline eval_taylor_polynomial(utaylor::TaylorScalar, dt) = evaluate_polynomial(utaylor, dt)
# Evaluate polynomial for array of TaylorScalars (returns array)
@inline eval_taylor_polynomial(utaylor::AbstractArray, dt) = map(x -> evaluate_polynomial(x, dt), utaylor)

# Evaluate a weighted Taylor polynomial for scalar or array states.
@inline eval_taylor_polynomial(u::TaylorScalar, coeffs, dt) = evalpoly(dt, map(*, coeffs, TaylorDiff.flatten(u)))
@inline eval_taylor_polynomial(us::AbstractArray, coeffs, dt) = map(x -> eval_taylor_polynomial(x, coeffs, dt), us)
