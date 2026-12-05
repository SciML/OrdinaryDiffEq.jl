using Test, RecursiveArrayTools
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

    @test components(calculate_residuals(ũ, u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)) ≈ reference
    @test components(calculate_residuals(u₀, u₁, α, ρ, ODE_DEFAULT_NORM, t)) ≈
        scalar_residual.(components(u₁ - u₀), components(u₀), components(u₁), α, ρ)
    δ = 0.7
    E₂ = Dual{Tag1}(-0.1, 0.4, 2.0)
    @test components(calculate_residuals(ũ, E₂, u₀, u₁, α, ρ, δ, ODE_DEFAULT_NORM, t)) ≈
        scalar_residual.(components(muladd(δ, ũ, E₂)), components(u₀), components(u₁), α, ρ)

    # nested duals: every component of every level is scaled separately
    nest(x, y) = Dual{Tag1}(Dual{Tag2}(x, 2x), Dual{Tag2}(y, -y))
    ñ, n₀, n₁ = nest(0.3, 0.1), nest(1.5, -4.0e2), nest(-1.2, 3.0)
    @test components(calculate_residuals(ñ, n₀, n₁, α, ρ, ODE_DEFAULT_NORM, t)) ≈
        scalar_residual.(components(ñ), components(n₀), components(n₁), α, ρ)

    # arrays: the norm of the residuals is the RMS over all components
    U = [ũ, u₀, u₁]
    U₀ = [u₀, u₁, ũ]
    U₁ = [u₁, ũ, u₀]
    out = similar(U)
    calculate_residuals!(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)
    # the `Array` method used by the integrators (explicit `thread`) does not allocate
    allocations(args...) = @allocated calculate_residuals!(args..., DiffEqBase.Serial())
    allocations(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)
    @test allocations(out, U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t) == 0
    @test @inferred(calculate_residuals(U, U₀, U₁, α, ρ, ODE_DEFAULT_NORM, t)) == out
    flat = scalar_residual.(
        mapreduce(components, vcat, U), mapreduce(components, vcat, U₀),
        mapreduce(components, vcat, U₁), α, ρ
    )
    @test ODE_DEFAULT_NORM(out, t) ≈ sqrt(sum(abs2, flat) / length(flat))
end
