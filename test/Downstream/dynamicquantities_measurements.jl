using OrdinaryDiffEq
using DynamicQuantities
using Measurements
using Test

@testset "DynamicQuantities units + Measurements uncertainty" begin
    u0 = (1.0 ± 0.1) * (1.0u"m")
    tspan = (0.0u"s", 1.0u"s")

    f(u, p, t) = u / (1u"s")
    prob = ODEProblem(f, u0, tspan)

    integrator = init(prob, Tsit5(); abstol = 1.0e-9, reltol = 1.0e-9)
    @test integrator.disco_checkpoint == zero(first(tspan))
    @test typeof(integrator.disco_checkpoint) == typeof(first(tspan))

    sol = solve!(integrator)

    @test sol.u[end] isa typeof(u0)
    @test eltype(sol.u) == typeof(u0)

    uend_m = ustrip(u"m", sol.u[end])
    @test isapprox(Measurements.value(uend_m), exp(1); atol = 1.0e-6)
    @test Measurements.uncertainty(uend_m) > 0
end

@testset "Out-of-place Tsit5 with a vector of runtime quantities" begin
    u0 = [1.0u"m", 2.0u"m"]
    decay(u, p, t) = -u ./ (1.0u"s")
    prob = ODEProblem(decay, u0, (0.0u"s", 1.0u"s"))
    @testset "adaptive=$adaptive" for adaptive in (false, true)
        sol = solve(
            prob, Tsit5(); adaptive, dt = 0.0625u"s", abstol = 1.0e-9, reltol = 1.0e-9
        )
        @test successful_retcode(sol)
        @test dimension(first(sol.u[end])) == dimension(1.0u"m")
        @test ustrip.(u"m", sol.u[end]) ≈ [1.0, 2.0] .* exp(-1) rtol = 2.0e-8
    end
end
