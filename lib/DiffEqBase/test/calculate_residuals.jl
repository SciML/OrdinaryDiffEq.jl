using Test, RecursiveArrayTools
using DiffEqBase: DiffEqBase, calculate_residuals, calculate_residuals!, componentwise,
    ODE_DEFAULT_NORM, StepControlNorm
using OffsetArrays: OffsetArray
using StaticArrays: SizedMatrix, SizedVector, SVector
using ComponentArrays: ComponentArray, ComponentVector, Axis, FlatAxis, PartitionedAxis,
    ShapedAxis, ViewAxis, getaxes, getdata
using ForwardDiff: ForwardDiff, Dual

# `Tag2` is created first, so it is the inner tag of nested duals `Dual{Tag1, Dual{Tag2}}`
inner_function(x) = x
outer_function(x) = x
const Tag2 = typeof(ForwardDiff.Tag(inner_function, Float64))
const Tag1 = typeof(ForwardDiff.Tag(outer_function, Dual{Tag2, Float64, 1}))

expand_tolerance(tol::Number, n) = fill(tol, n)
expand_tolerance(tol, n) = vec(collect(tol))

function reference_residuals(ũ, u₀, u₁, α, ρ, t)
    n = length(ũ)
    αs = expand_tolerance(α, n)
    ρs = expand_tolerance(ρ, n)
    return [
        ũ[i] / (αs[i] + max(ODE_DEFAULT_NORM(u₀[i], t), ODE_DEFAULT_NORM(u₁[i], t)) * ρs[i])
            for i in 1:n
    ]
end

# Allocations of the `Array` method of `calculate_residuals!` used by the integrators
# (explicit `thread`). The arguments are explicit: splatted varargs are
# not specialized on Julia 1.10, and the call through them allocates even for `Float64`.
function allocations(out, U, U₀, U₁, α, ρ, internalnorm::F, t) where {F}
    return @allocated calculate_residuals!(
        out, U, U₀, U₁, α, ρ, internalnorm, t, DiffEqBase.Serial()
    )
end

@testset "ArrayPartition residuals ($layout): $(nameof(typeof(α))) abstol, $(nameof(typeof(ρ))) reltol" for (layout, partition) in (
            ("Vector, Matrix", v -> ArrayPartition(v[1:2], reshape(v[3:6], 2, 2))),
            ("Vector, Vector", v -> ArrayPartition(v[1:3], v[4:6])),
        ),
        α in (1.0e-3, partition(collect(1.0:6.0)), collect(1.0:6.0)),
        ρ in (0.5, partition(collect(0.1:0.1:0.6)), collect(0.1:0.1:0.6))

    ũ = partition([0.5, -1.0, 2.0, 1.5, -0.25, 3.0])
    u₀ = partition([1.0, 2.0, -3.0, 0.5, 4.0, -1.0])
    u₁ = partition([-2.0, 1.0, 1.0, 2.0, -5.0, 0.25])
    out = zero(ũ)
    calculate_residuals!(out, ũ, u₀, u₁, α, ρ, ODE_DEFAULT_NORM, 0.0)
    @test collect(out) ≈ reference_residuals(ũ, u₀, u₁, α, ρ, 0.0)
end

# Components of the sensitivity system, in the order of the memory layout of duals. The
# components of a complex number of duals are the complex numbers formed by the values and by
# the partials of its real and imaginary parts.
components(x::Number) = [x]
function components(x::Dual)
    return vcat(components(x.value), mapreduce(components, vcat, x.partials.values; init = Float64[]))
end
components(z::Complex{<:Dual}) = complex.(map(components, reim(z))...)
components(x::AbstractArray) = isempty(x) ? Float64[] : reduce(vcat, map(components, vec(x)))

scalar_residual(x, y, z, α, ρ) = x / (α + max(abs(y), abs(z)) * ρ)

@testset "ForwardDiff.Dual residuals equal the sensitivity system's" begin
    α, ρ, t = 1.0e-8, 1.0e-3, 0.0
    ũ = Dual{Tag1}(0.3, -2.0, 5.0e-4)
    u₀ = Dual{Tag1}(1.5, 1.0e3, -0.2)
    u₁ = Dual{Tag1}(-1.2, 7.0, 1.0e-6)
    reference = scalar_residual.(components(ũ), components(u₀), components(u₁), α, ρ)

    @test componentwise(/, 1.0, 2.0) == 0.5
    @test components(componentwise(/, ũ, u₀)) ≈ components(ũ) ./ components(u₀)

    @test components(calculate_residuals(ũ, u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)) ≈ reference
    @test components(calculate_residuals(u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)) ≈
        scalar_residual.(components(u₁ - u₀), components(u₀), components(u₁), α, ρ)
    δ = 0.7
    E₂ = Dual{Tag1}(-0.1, 0.4, 2.0)
    @test components(calculate_residuals(ũ, E₂, u₀, u₁, α, ρ, δ, ODE_DEFAULT_NORM, t)) ≈
        scalar_residual.(components(muladd(δ, ũ, E₂)), components(u₀), components(u₁), α, ρ)

    # the norm of a dual is the RMS norm over its components
    @test ODE_DEFAULT_NORM(ũ, t) ≈ sqrt(sum(abs2, components(ũ)) / 3)
    @test ODE_DEFAULT_NORM(ũ, Dual{Tag1}(t, 1.0, 0.0)) == ODE_DEFAULT_NORM(ũ, t)

    # nested duals: every component of every level is scaled separately
    nest(x, y) = Dual{Tag1}(Dual{Tag2}(x, 2x), Dual{Tag2}(y, -y))
    ñ, n₀, n₁ = nest(0.3, 0.1), nest(1.5, -4.0e2), nest(-1.2, 3.0)
    @test components(calculate_residuals(ñ, n₀, n₁, α, ρ, ODE_DEFAULT_NORM, t)) ≈
        scalar_residual.(components(ñ), components(n₀), components(n₁), α, ρ)
    @test ODE_DEFAULT_NORM(ñ, t) ≈ sqrt(sum(abs2, components(ñ)) / 4)

    # arrays: the norm of the residuals is the RMS over all components
    U = [ũ, u₀, u₁]
    U₀ = [u₀, u₁, ũ]
    U₁ = [u₁, ũ, u₀]
    out = similar(U)
    calculate_residuals!(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)
    # the `Array` method used by the integrators (explicit `thread`) does not allocate
    allocations(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)
    @test allocations(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t) == 0
    @test @inferred(calculate_residuals(U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)) == out
    flat = scalar_residual.(components(U), components(U₀), components(U₁), α, ρ)
    @test ODE_DEFAULT_NORM(out, t) ≈ sqrt(sum(abs2, flat) / length(flat))
end

@testset "Complex ForwardDiff.Dual residuals equal the sensitivity system's" begin
    cdual(v, ps...) = complex(Dual{Tag1}(real(v), real.(ps)...), Dual{Tag1}(imag(v), imag.(ps)...))

    α, ρ, t = 1.0e-8, 1.0e-3, 0.0
    ũ = cdual(0.3 - 0.1im, -2.0 + 1.0im, 5.0e-4im)
    u₀ = cdual(1.5 + 2.0im, 1.0e3 - 1.0im, -0.2 + 0.0im)
    u₁ = cdual(-1.2 + 0.0im, 7.0 + 7.0im, 1.0e-6 - 1.0e-6im)
    reference = scalar_residual.(components(ũ), components(u₀), components(u₁), α, ρ)

    @test components(componentwise(/, ũ, u₀)) ≈ components(ũ) ./ components(u₀)
    # results of real type, e.g. scales, are duals
    scale = componentwise(x -> α + abs(x) * ρ, u₀)
    @test scale isa Dual{Tag1, Float64, 2}
    @test components(scale) ≈ α .+ abs.(components(u₀)) .* ρ
    # real and complex duals can be combined
    @test components(componentwise(/, ũ, scale)) ≈ components(ũ) ./ components(scale)

    r = @inferred calculate_residuals(ũ, u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)
    @test r isa Complex{Dual{Tag1, Float64, 2}}
    @test components(r) ≈ reference
    @test components(calculate_residuals(u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)) ≈
        scalar_residual.(components(u₁ - u₀), components(u₀), components(u₁), α, ρ)
    δ = 0.7
    E₂ = cdual(-0.1 + 0.2im, 0.4 + 0.0im, 2.0 - 3.0im)
    @test components(@inferred(calculate_residuals(ũ, E₂, u₀, u₁, α, ρ, δ, ODE_DEFAULT_NORM, t))) ≈
        scalar_residual.(components(muladd(δ, ũ, E₂)), components(u₀), components(u₁), α, ρ)

    # nested duals: every component of every level is scaled separately
    nest(x, y) = complex(
        Dual{Tag1}(Dual{Tag2}(real(x), 2real(x)), Dual{Tag2}(real(y), -real(y))),
        Dual{Tag1}(Dual{Tag2}(imag(x), 2imag(x)), Dual{Tag2}(imag(y), -imag(y)))
    )
    ñ, n₀, n₁ = nest(0.3 + 1.0im, 0.1im), nest(1.5 - 2.0im, -4.0e2), nest(-1.2im, 3.0 + 3.0im)
    @test length(components(ñ)) == 4
    @test components(calculate_residuals(ñ, n₀, n₁, α, ρ, ODE_DEFAULT_NORM, t)) ≈
        scalar_residual.(components(ñ), components(n₀), components(n₁), α, ρ)

    # AD values of tolerances and `δ` are dropped: they are constants, not states
    @test calculate_residuals(ũ, u₀, u₁, Dual{Tag1}(α, 1.0, 0.0), ρ, ODE_DEFAULT_NORM, t) ==
        calculate_residuals(ũ, u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)
    @test calculate_residuals(u₀, u₁, α, Dual{Tag1}(ρ, 0.0, 1.0), ODE_DEFAULT_NORM, t) ==
        calculate_residuals(u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)
    @test calculate_residuals(ũ, E₂, u₀, u₁, α, ρ, Dual{Tag1}(δ, 1.0, 1.0), ODE_DEFAULT_NORM, t) ==
        calculate_residuals(ũ, E₂, u₀, u₁, α, ρ, δ, ODE_DEFAULT_NORM, t)

    # arrays: the residuals are the ones of all components
    U = [ũ, u₀, u₁]
    U₀ = [u₀, u₁, ũ]
    U₁ = [u₁, ũ, u₀]
    out = similar(U)
    calculate_residuals!(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)
    flat = scalar_residual.(components(U), components(U₀), components(U₁), α, ρ)
    @test components(out) ≈ flat
    allocations(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)
    @test allocations(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t) == 0

    # the norm used by the integrators is the RMS norm over all components
    norm = StepControlNorm(ODE_DEFAULT_NORM)
    @test @inferred(norm(ũ, t)) isa Float64
    @test norm(ũ, t) ≈ sqrt(sum(abs2, components(ũ)) / 3)
    @test norm(ñ, t) ≈ sqrt(sum(abs2, components(ñ)) / 4)
    @test norm(ñ, Dual{Tag1}(t, 1.0, 0.0)) == norm(ñ, t)
    @test @inferred(norm(out, t)) isa Float64
    @test norm(out, t) ≈ sqrt(sum(abs2, flat) / length(flat))
    @test norm(view(out, :), t) ≈ norm(out, t)
    @test norm(out, Dual{Tag1}(t, 1.0, 0.0)) == norm(out, t)
    @test norm([ñ, n₀], t) ≈ sqrt(sum(abs2, components([ñ, n₀])) / 8)
end

function stepcontrol_norm_allocations(norm::N, x::X, t::T) where {N, X, T}
    return @allocated norm(x, t)
end

# The checks must be inside of compiled functions, see `ode_default_norm.jl`
@testset "StepControlNorm preserves NaN/Inf through isnan/isfinite" begin
    norm = StepControlNorm(ODE_DEFAULT_NORM)
    isnan_norm(x) = isnan(norm(x, 0.0))
    isfinite_norm(x) = isfinite(norm(x, 0.0))
    for T in (Float32, Float64), v in (T(NaN), T(Inf)),
            d in (Dual{Tag1}(v, one(T)), Dual{Tag1}(one(T), v))

        z = complex(one(d), d)
        for x in (d, [d], view([d], :), SVector(d), [z], SVector(z))
            @test isnan_norm(x) == isnan(v)
            @test !isfinite_norm(x)
        end
    end
end

@testset "StepControlNorm evaluates norms on the sensitivity system" begin
    rms(x, t) = sqrt(sum(abs2, x) / max(length(x), 1))
    maxnorm(x, t) = isempty(x) ? 0.0 : maximum(abs, x)
    maxnorm(x::Number, t) = abs(x)
    td = Dual{Tag1}(0.5, 1.0, 2.0)

    d = Dual{Tag1}(0.3, -2.0, 5.0e-4)
    nested = Dual{Tag1}(Dual{Tag2}(1.0, 2.0), Dual{Tag2}(3.0, 4.0))
    cd = complex(Dual{Tag1}(1.0, 2.0, 3.0), Dual{Tag1}(-4.0, 5.0, -6.0))
    states = (
        "Float64" => [1.0, -2.0],
        "dual" => d,
        "dual without partials" => Dual{Tag1}(-3.0),
        "nested dual" => nested,
        "complex dual" => cd,
        "Vector{Dual}" => [d, 2d, -d],
        "Vector{Dual} without partials" => [Dual{Tag1}(1.0), Dual{Tag1}(-2.0)],
        "Vector{nested Dual}" => [nested, -nested],
        "Matrix{Dual}" => [d 2d; -d 3d],
        "Vector{Complex{Dual}}" => [cd, 2cd],
        "SVector{Dual}" => SVector(d, 2d, -d),
        "SVector{Complex{Dual}}" => SVector(cd, -cd),
        "view of Vector{Dual}" => view([d, 2d, -d], 1:2),
        "empty Vector{Dual}" => typeof(d)[],
    )
    @testset "$name" for (name, x) in states
        flat = eltype(x) <: Float64 ? x : components(x)
        for inner in (ODE_DEFAULT_NORM, rms, maxnorm)
            norm = StepControlNorm(inner)
            @test StepControlNorm(norm) === norm
            @test norm(x, 0.5) ≈ inner(flat, 0.5)
            @test norm(x, td) == norm(x, 0.5)
            stepcontrol_norm_allocations(norm, x, 0.5)
            stepcontrol_norm_allocations(norm, x, td)
            # custom norms need a copy of the components of arrays of complex duals
            if inner === ODE_DEFAULT_NORM || !(x isa Vector{<:Complex})
                @test stepcontrol_norm_allocations(norm, x, 0.5) == 0
                @test stepcontrol_norm_allocations(norm, x, td) == 0
            end
        end
    end

    # Every norm is evaluated on a flat vector with the same order of the components. Only
    # arrays of complex duals and arrays with different types of elements are copied.
    r = [d, 2d, -d]
    partition = ArrayPartition(r, [d 3d])
    mixed = ArrayPartition(r, [7.0])
    for (x, elements, T) in (
            (d, [d], AbstractVector), (cd, [cd], AbstractVector),
            (r, r, Base.ReinterpretArray), ([nested, -nested], [nested, -nested], Base.ReinterpretArray),
            ([d 2d; 3d 4d], [d, 3d, 2d, 4d], AbstractVector),
            (view(r, 1:2), r[1:2], Base.ReinterpretArray), (view(r, [3, 1]), r[[3, 1]], Base.ReinterpretArray),
            (partition, [r; d; 3d], ArrayPartition), (mixed, [r; 7.0], ArrayPartition),
            (ArrayPartition(d, r), [d; r], ArrayPartition), (ArrayPartition(7.0, r), [7.0; r], ArrayPartition),
            (SVector(d, 2d), [d, 2d], SVector), ([cd, 2cd], [cd, 2cd], Vector),
            (Dual{Tag1}.(big.([1.0, 2.0]), big.([3.0, 4.0])), Dual{Tag1}.(big.([1.0, 2.0]), big.([3.0, 4.0])), Vector),
        )
        flat = StepControlNorm((x, t) -> x)(x, 0.5)
        @test flat isa T
        @test flat isa AbstractVector
        @test flat == components(elements)
        @test StepControlNorm(ODE_DEFAULT_NORM)(x, 0.5) ≈ rms(flat, 0.5)
    end

    # An `SVector` has no methods if StaticArrays is not loaded
    @test !(StepControlNorm((x, t) -> x)(d, 0.5) isa SVector)

    # partitions are preserved
    nested_partition = ArrayPartition(r, ArrayPartition([d 3d], [7.0]))
    flat = StepControlNorm((x, t) -> x)(nested_partition, 0.5)
    @test flat.x[1] isa Base.ReinterpretArray
    @test flat.x[1] == components(r)
    @test flat.x[2] isa ArrayPartition
    @test flat.x[2].x[1] == components([d, 3d])
    @test flat.x[2].x[2] == [7.0, 0.0, 0.0]

    # names are preserved and refer to all components, also in partitions
    named_norm(x, t) = max(sum(abs2, x.a), sum(abs2, x.b), sum(abs2, x.c.d), sum(abs2, x.c.e))
    @testset "ComponentVector of $(typeof(y))" for y in (d, nested, cd)
        x = ComponentArray(; a = [y, 2y], b = 3y, c = (d = [4y 5y; 6y 7y], e = 8y), p = [(q = 9y, r = 10y), (q = 11y, r = 12y)])
        norm = StepControlNorm((x, t) -> x)
        for flat in (norm(x, 0.5), norm(ArrayPartition(x, [y]), 0.5).x[1])
            @test flat isa ComponentVector
            @test getdata(flat) == components(getdata(x))
            @test keys(flat) == keys(x)
            @test flat.a == components([y, 2y])
            @test flat.b == components(3y)
            @test flat.c.d == components([4y, 6y, 5y, 7y])
            @test flat.c.e == components(8y)
            @test length(flat.p) == 2
            @test flat.p[1].q == components(9y)
            @test flat.p[2].r == components(12y)
        end
        @test @inferred(StepControlNorm(named_norm)(x, 0.5)) ≈ sum(abs2, components([4y, 5y, 6y, 7y]))
        @test StepControlNorm(ODE_DEFAULT_NORM)(x, 0.5) ≈ rms(components(getdata(x)), 0.5)
        # The components of real duals are not copied
        y isa Dual && @test getdata(norm(x, 0.5)) isa Base.ReinterpretArray
        # The view of a nested component has its own names
        @test norm(x.c, 0.5).e == components(8y)
    end
    x = ArrayPartition(ComponentArray(a = [d, 2d], b = 3d), [d 2d])
    partition_norm(x, t) = max(sum(abs2, x.x[1].a), sum(abs2, x.x[1].b), sum(abs2, x.x[2]))
    norm = StepControlNorm(partition_norm)
    @test @inferred(norm(x, 0.5)) ≈ sum(abs2, components([3d]))
    # states without names, and matrices, are flat vectors
    for axes in ((FlatAxis(),), (Axis(a = 1:3), FlatAxis()))
        data = length(axes) == 1 ? r : [r r]
        flat = StepControlNorm((x, t) -> x)(ComponentArray(data, axes...), 0.5)
        @test flat == components(data)
        @test flat isa AbstractVector
    end

    # arrays on the CPU whose axes are not `Base.OneTo`
    @testset "$(typeof(x).name.name) with $(ndims(x)) dimension(s)" for (x, elements) in (
            (fill(d), [d]),
            (OffsetArray([d, 2d], -1:0), [d, 2d]),
            (OffsetArray([d 2d; 3d 4d], 0:1, 2:3), [d, 3d, 2d, 4d]),
            (SizedVector{2}([d, 2d]), [d, 2d]),
            (SizedMatrix{2, 2}([d 2d; 3d 4d]), [d, 3d, 2d, 4d]),
        )
        flat = StepControlNorm((x, t) -> x)(x, 0.5)
        @test flat isa AbstractVector
        @test axes(flat) == (Base.OneTo(3 * length(elements)),)
        @test flat == components(elements)
        for inner in (ODE_DEFAULT_NORM, rms, maxnorm)
            @test StepControlNorm(inner)(x, 0.5) ≈ inner(components(elements), 0.5)
        end
    end

    # names of empty fields refer to no components
    @testset "ComponentVector with an empty $name" for (name, a) in (
            ("vector", typeof(d)[]), ("matrix", Matrix{typeof(d)}(undef, 0, 2)),
        )
        x = ComponentArray(; a, b = [d, 2d])
        flat = StepControlNorm((x, t) -> x)(x, 0.5)
        @test isempty(flat.a)
        @test flat.b == components([d, 2d])
        @test getdata(flat) == components([d, 2d])
        @test StepControlNorm(rms)(x, 0.5) ≈ rms(components([d, 2d]), 0.5)
    end

    # names can be in a different order than the elements, and the last ones can be empty
    @testset "ComponentVector with $name" for (name, axis, fields) in (
            ("reversed names", Axis(a = 3:4, b = 1:2), (x -> x.a => 3:4, x -> x.b => 1:2)),
            ("empty last name", Axis(a = 1:4, b = 1:0), (x -> x.a => 1:4, x -> x.b => 1:0)),
            (
                "reversed nested names", Axis(a = 1:1, b = ViewAxis(2:4, Axis(c = 3:3, d = 1:2))),
                (x -> x.a => 1:1, x -> x.b.c => 4:4, x -> x.b.d => 2:3),
            ),
            (
                "reversed names in a vector", Axis(a = ViewAxis(1:4, PartitionedAxis(2, Axis(b = 2, c = 1)))),
                (x -> x.a[1].b => 2:2, x -> x.a[1].c => 1:1, x -> x.a[2].b => 4:4, x -> x.a[2].c => 3:3),
            ),
        )
        elements = [d, 2d, 3d, 4d]
        x = ComponentArray(elements, axis)
        flat = StepControlNorm((x, t) -> x)(x, 0.5)
        @test getdata(flat) == components(elements)
        for field in fields
            value, indices = field(flat)
            @test value == components(elements[indices])
        end
        @test StepControlNorm(rms)(x, 0.5) ≈ rms(components(elements), 0.5)

        # the norm does not change the state, and sees changes of the state between calls
        @test getdata(x) === elements
        @test components(elements) == components([d, 2d, 3d, 4d])
        elements[1] = 5d
        @test getdata(StepControlNorm((x, t) -> x)(x, 0.5)) == components([5d, 2d, 3d, 4d])
        @test StepControlNorm(rms)(x, 0.5) ≈ rms(components([5d, 2d, 3d, 4d]), 0.5)
    end

    # names can refer to elements that are not contiguous
    @testset "ComponentVector with $name" for (name, axis, fields) in (
            ("strided elements", Axis(p = 1:2:7), (x -> x.p => 1:2:7,)),
            ("reversed elements", Axis(p = 4:-1:1), (x -> x.p => 4:-1:1,)),
            ("strided matrix", Axis(p = ViewAxis(1:2:7, ShapedAxis((2, 2)))), (x -> x.p => 1:2:7,)),
            (
                "strided nested components", Axis(p = ViewAxis(1:2:7, Axis(a = 1:3, b = 4))),
                (x -> x.p.a => [1, 3, 5], x -> x.p.b => 7:7),
            ),
            (
                "strided names in strided components", Axis(p = ViewAxis(2:2:8, Axis(a = 1:2:3, b = 4:-2:2))),
                (x -> x.p.a => [2, 6], x -> x.p.b => [8, 4]),
            ),
            (
                "permuted nested components", Axis(p = ViewAxis(SVector(1, 3, 2, 4), Axis(a = 1, b = 2:3))),
                (x -> x.p.a => 1:1, x -> x.p.b => [3, 2]),
            ),
            (
                "strided arrays of components", Axis(p = ViewAxis(1:2:7, PartitionedAxis(2, Axis(b = 1, c = 2)))),
                (x -> x.p[1].b => 1:1, x -> x.p[1].c => 3:3, x -> x.p[2].b => 5:5, x -> x.p[2].c => 7:7),
            ),
            (
                "permuted arrays of components",
                Axis(p = ViewAxis(SVector(1, 3, 2, 4), PartitionedAxis(2, Axis(b = 1, c = 2)))),
                (x -> x.p[1].b => 1:1, x -> x.p[1].c => 3:3, x -> x.p[2].b => 2:2, x -> x.p[2].c => 4:4),
            ),
            (
                "empty array of components",
                Axis(p = ViewAxis(1:0, PartitionedAxis(2, Axis(b = 1, c = 2))), q = 1:3),
                (x -> x.p => 1:0, x -> x.q => 1:3),
            ),
        )
        elements = collect(1:8) .* d
        x = ComponentArray(elements, axis)
        flat = @inferred StepControlNorm((x, t) -> x)(x, 0.5)
        @test getdata(flat) == components(elements)
        for field in fields
            value, indices = field(flat)
            @test value == components(elements[indices])
        end
    end
    # the norm is called with plain time
    seen = Ref{Any}()
    StepControlNorm((x, t) -> (seen[] = t; 0.0))(1.0, Dual{Tag1}(Dual{Tag2}(0.5, 1.0), Dual{Tag2}(0.0, 0.0)))
    @test seen[] === 0.5
end

using DiffEqBase: stepcontrol_value
using ReverseDiff: ReverseDiff
using Tracker: Tracker

@testset "Step control of reverse-mode tracked states is based on values" begin
    t = 0.5
    ũ, u₀, u₁ = [1.0e-3, -2.0e-3], [1.0, -2.0], [1.5, 0.0]
    E₁, E₂ = [1.0e-4, 2.0e-4], [-3.0e-4, 1.0e-4]
    α, ρ, δ = 1.0e-6, 1.0e-3, 1 / 6

    # other types, including dual states, are not changed
    @test stepcontrol_value(u₀, t) === u₀
    @test stepcontrol_value(1.0, t) === 1.0
    d = Dual{Tag1}(1.0, 2.0, 3.0)
    @test stepcontrol_value(d, t) === d

    # ReverseDiff.track(x::Real) is not tracked on a tape and the result is a TrackedReal
    for (track, untrack, name) in (
            (ReverseDiff.track, ReverseDiff.value, "ReverseDiff"),
            (Tracker.param, Tracker.data, "Tracker"),
        )
        @testset "$name" begin
            tracked_array = track(u₀)
            tracked_reals = [x for x in tracked_array]
            tracked_real = first(tracked_reals)
            tracked_t = track(t)

            @test stepcontrol_value(tracked_array, t) == u₀
            @test stepcontrol_value(tracked_array, t) isa Vector{Float64}
            @test stepcontrol_value(tracked_reals, t) == u₀
            @test stepcontrol_value(tracked_reals, t) isa Vector{Float64}
            @test stepcontrol_value(tracked_real, t) === u₀[1]
            # also for tracked time: step sizes are not differentiated
            @test stepcontrol_value(tracked_array, tracked_t) == u₀
            @test stepcontrol_value(tracked_reals, tracked_t) isa Vector{Float64}
            @test stepcontrol_value(tracked_real, tracked_t) === u₀[1]
            r = calculate_residuals(track(ũ), track(u₀), track(u₁), α, ρ, ODE_DEFAULT_NORM, tracked_t)
            @test r == calculate_residuals(ũ, u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)

            # residuals of tracked states are the plain residuals of their values
            for xs in ((track(ũ), track(u₀), track(u₁)), (track(ũ), u₀, track(u₁)))
                r = calculate_residuals(xs..., α, ρ, ODE_DEFAULT_NORM, t)
                @test r isa Vector{Float64}
                @test r == calculate_residuals(ũ, u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)
                r = calculate_residuals(xs[2:3]..., α, ρ, ODE_DEFAULT_NORM, t)
                @test r isa Vector{Float64}
                @test r == calculate_residuals(u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)
            end
            r = calculate_residuals(
                track(E₁), track(E₂), track(u₀), track(u₁), α, ρ, δ, ODE_DEFAULT_NORM, t
            )
            @test r isa Vector{Float64}
            @test r == calculate_residuals(E₁, E₂, u₀, u₁, α, ρ, δ, ODE_DEFAULT_NORM, t)

            # elements of arrays of tracked numbers
            r = calculate_residuals(
                [x for x in track(ũ)], tracked_reals, [x for x in track(u₁)],
                α, ρ, ODE_DEFAULT_NORM, t
            )
            @test untrack.(r) == calculate_residuals(ũ, u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)
        end
    end
end
