using Test, RecursiveArrayTools
using StaticArrays: SVector
using DiffEqBase: DiffEqBase, calculate_residuals, calculate_residuals!, componentwise,
    ODE_DEFAULT_NORM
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
# (explicit `thread`), and of the norm. The arguments are explicit: splatted varargs are
# not specialized on Julia 1.10, and the call through them allocates even for `Float64`.
function allocations(out, U, U₀, U₁, α, ρ, internalnorm::F, t) where {F}
    return @allocated calculate_residuals!(
        out, U, U₀, U₁, α, ρ, internalnorm, t, DiffEqBase.Serial()
    )
end
norm_allocations(u::A, t) where {A} = @allocated ODE_DEFAULT_NORM(u, t)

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

@testset "ForwardDiff.Dual residuals equal the sensitivity system's" begin
    components(x::Real) = [x]
    components(x::Dual) = vcat(components(x.value), mapreduce(components, vcat, x.partials.values))
    scalar_residual(x, y, z, α, ρ) = x / (α + max(abs(y), abs(z)) * ρ)

    α, ρ, t = 1.0e-8, 1.0e-3, 0.0
    ũ = Dual{Tag1}(0.3, -2.0, 5.0e-4)
    u₀ = Dual{Tag1}(1.5, 1.0e3, -0.2)
    u₁ = Dual{Tag1}(-1.2, 7.0, 1.0e-6)
    reference = scalar_residual.(components(ũ), components(u₀), components(u₁), α, ρ)

    @test componentwise(/, 1.0, 2.0) == 0.5
    @test components(componentwise(/, ũ, u₀)) ≈ components(ũ) ./ components(u₀)
    # other arguments, such as tolerances, are constants of all components
    @test components(componentwise((x, a) -> a + abs(x) * ρ, u₀, α)) ≈
        α .+ abs.(components(u₀)) .* ρ
    # arrays are processed elementwise, with the components given by their element type
    @test componentwise(/, [ũ, u₀], [u₀, u₁]) == componentwise.(/, [ũ, u₀], [u₀, u₁])
    @test componentwise((x, a) -> x / a, [ũ, u₀], [2.0, 4.0]) ==
        componentwise.((x, a) -> x / a, [ũ, u₀], [2.0, 4.0])
    @test componentwise(/, [1.0, 2.0], [4.0, 8.0]) == [0.25, 0.25]
    # the components of a dual without partials are its value
    @test componentwise(/, Dual{Tag1}(1.5), Dual{Tag1}(2.0)) === Dual{Tag1}(0.75)
    @test ODE_DEFAULT_NORM(Dual{Tag1}(-1.5), t) == 1.5
    @test calculate_residuals(Dual{Tag1}(0.3), Dual{Tag1}(1.5), Dual{Tag1}(-1.2), α, ρ, ODE_DEFAULT_NORM, t) ==
        Dual{Tag1}(scalar_residual(0.3, 1.5, -1.2, α, ρ))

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
    flat = scalar_residual.(
        mapreduce(components, vcat, U), mapreduce(components, vcat, U₀),
        mapreduce(components, vcat, U₁), α, ρ
    )
    @test ODE_DEFAULT_NORM(out, t) ≈ sqrt(sum(abs2, flat) / length(flat))
end

@testset "Complex ForwardDiff.Dual residuals equal the sensitivity system's" begin
    # The components of a complex number of duals are the complex numbers formed by the
    # values and by the partials of its real and imaginary parts.
    components(x::Number) = [x]
    components(x::Dual) = vcat(components(x.value), mapreduce(components, vcat, x.partials.values))
    function components(z::Complex{<:Dual})
        return vcat(
            components(complex(real(z).value, imag(z).value)),
            mapreduce(vcat, 1:ForwardDiff.npartials(real(z))) do i
                components(complex(real(z).partials[i], imag(z).partials[i]))
            end
        )
    end
    scalar_residual(x, y, z, α, ρ) = x / (α + max(abs(y), abs(z)) * ρ)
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

    # tolerances and `δ` must not be duals
    @test_throws ArgumentError calculate_residuals(ũ, u₀, u₁, Dual{Tag1}(α, 0.0, 0.0), ρ, ODE_DEFAULT_NORM, t)
    @test_throws ArgumentError calculate_residuals(ũ, E₂, u₀, u₁, α, ρ, Dual{Tag1}(δ, 0.0, 0.0), ODE_DEFAULT_NORM, t)

    # norms: of a scalar, over all components as for real duals; of an array, the RMS
    # over all components of all elements
    @test ODE_DEFAULT_NORM(ũ, t) isa Float64
    @test ODE_DEFAULT_NORM(ũ, t) ≈ sqrt(sum(abs2, components(ũ)) / 3)
    @test ODE_DEFAULT_NORM(ñ, t) ≈ sqrt(sum(abs2, components(ñ)) / 4)
    @test ODE_DEFAULT_NORM(ñ, Dual{Tag1}(t, 1.0, 0.0)) == ODE_DEFAULT_NORM(ñ, t)
    U = [ũ, u₀, u₁]
    U₀ = [u₀, u₁, ũ]
    U₁ = [u₁, ũ, u₀]
    out = similar(U)
    calculate_residuals!(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)
    flat = scalar_residual.(
        mapreduce(components, vcat, U), mapreduce(components, vcat, U₀),
        mapreduce(components, vcat, U₁), α, ρ
    )
    @test mapreduce(components, vcat, out) ≈ flat
    allocations(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)
    @test allocations(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t) == 0
    norm_allocations(out, t)
    @test norm_allocations(out, t) == 0
    @test @inferred(ODE_DEFAULT_NORM(out, t)) isa Float64
    @test ODE_DEFAULT_NORM(out, t) ≈ sqrt(sum(abs2, flat) / length(flat))
    @test ODE_DEFAULT_NORM(view(out, :), t) ≈ ODE_DEFAULT_NORM(out, t)
    @test ODE_DEFAULT_NORM(out, Dual{Tag1}(t, 1.0, 0.0)) ≈ ODE_DEFAULT_NORM(out, t)
    @test ODE_DEFAULT_NORM([ñ, n₀], t) ≈
        sqrt(sum(abs2, mapreduce(components, vcat, [ñ, n₀])) / 8)

    # static arrays use the same norm, also for dual time
    S = SVector(ũ, u₀, u₁)
    for τ in (t, Dual{Tag1}(t, 1.0, 0.0))
        @test @inferred(ODE_DEFAULT_NORM(S, τ)) isa Float64
        @test ODE_DEFAULT_NORM(S, τ) ≈ ODE_DEFAULT_NORM([ũ, u₀, u₁], t)
    end

    # complex numbers of duals without partials
    z = complex(Dual{Tag1}(1.0), Dual{Tag1}(2.0))
    @test ODE_DEFAULT_NORM(z, t) ≈ sqrt(5.0)
    @test componentwise(/, z, Dual{Tag1}(2.0)) == complex(Dual{Tag1}(0.5), Dual{Tag1}(1.0))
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
            # tracking is kept for tracked time, as in `ODE_DEFAULT_NORM`
            @test stepcontrol_value(tracked_array, tracked_t) === tracked_array
            @test stepcontrol_value(tracked_reals, tracked_t) === tracked_reals
            @test stepcontrol_value(tracked_real, tracked_t) === tracked_real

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

            # for tracked time, residuals are tracked and differentiated as plain numbers:
            # the derivatives with respect to `ũ` are the inverse scales
            r = calculate_residuals(track(ũ), track(u₀), track(u₁), α, ρ, ODE_DEFAULT_NORM, tracked_t)
            @test [untrack(x) for x in r] ≈ calculate_residuals(ũ, u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)
            scales = α .+ max.(abs.(u₀), abs.(u₁)) .* ρ
            loss(x) = sum(calculate_residuals(x[1:2], x[3:4], x[5:6], α, ρ, ODE_DEFAULT_NORM, x[7]))
            g = name == "ReverseDiff" ? ReverseDiff.gradient(loss, vcat(ũ, u₀, u₁, t)) :
                Tracker.data(only(Tracker.gradient(loss, vcat(ũ, u₀, u₁, t))))
            @test all(isfinite, g)
            @test g[1:2] ≈ inv.(scales)
        end
    end
end
