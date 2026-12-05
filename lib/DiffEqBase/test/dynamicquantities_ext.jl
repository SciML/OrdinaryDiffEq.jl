using Test
using DiffEqBase
using DynamicQuantities
using LinearAlgebra
import RecursiveArrayTools: recursive_unitless_bottom_eltype, recursive_unitless_eltype
import SciMLBase: value

@testset "Quantity values and unitless element types" begin
    for T in (Float32, BigFloat)
        payload = T(0.5)
        t = Quantity(payload, dimension(1u"s"))
        @test value(t) isa T
        @test value(t) == payload
        @test value(typeof(t)) === T
        @test eps(value(t)) == eps(payload)
        @test recursive_unitless_eltype(typeof(t)) === T
        @test recursive_unitless_bottom_eltype(typeof(t)) === T
        @test recursive_unitless_eltype([t]) === T
        @test recursive_unitless_bottom_eltype([t]) === T
    end
end

@testset "DiffEqBaseDynamicQuantitiesExt" begin
    # Basic quantity hooks
    q = 3.0u"m"
    @test DiffEqBase.ODE_DEFAULT_NORM(q, 0.0) == 3.0

    qc = (3.0 + 4.0im)u"m"
    @test DiffEqBase.UNITLESS_ABS2(qc) == 25.0

    r = DiffEqBase._rate_prototype(2.0u"m", 4.0u"s", 1)
    @test isapprox(ustrip(r), 2.0)
    @test oneunit(r) == oneunit(1.0u"m") / oneunit(1.0u"s")

    dt = DiffEqBase.timedepentdtmin(1.0u"s", 1.0u"ms")
    @test isapprox(ustrip(dt), 0.001)
    @test oneunit(dt) == oneunit(1.0u"s")

    # Factorization bridge for Quantity matrices
    A = [2.0u"m" 0.0u"m"; 0.0u"m" 4.0u"m"]
    b = [4.0u"m", 8.0u"m"]

    W = DiffEqBase.default_factorize(A)
    x = W \ b
    @test maximum(abs.(ustrip.(A * x .- b))) ≤ 1.0e-12

    x2 = similar(b)
    ldiv!(x2, W, b)
    @test maximum(abs.(ustrip.(A * x2 .- b))) ≤ 1.0e-12

    # _infer_ut fallback when all entries are zero
    Az = fill(0.0u"m", 2, 2)
    Wz = DiffEqBase.default_factorize(Az)
    @test Wz.ut == oneunit(1.0)

    # empty-matrix path (coverage + sanity)
    A0 = Matrix{typeof(1.0u"m")}(undef, 0, 0)
    W0 = DiffEqBase.default_factorize(A0)
    b0 = typeof(1.0u"m")[]
    @test length(W0 \ b0) == 0
end
