using OrdinaryDiffEqExtrapolation: ImplicitEulerExtrapolation
using Test

@testset "Implicit Euler extrapolation keywords" begin
    adjusted = @test_logs (
        :warn, "ImplicitEulerExtrapolation adjusted invalid orders: min_order 1 → 3, init_order 2 → 4, max_order 3 → 5.",
    ) ImplicitEulerExtrapolation(min_order = 1, init_order = 2, max_order = 3)
    @test (adjusted.min_order, adjusted.init_order, adjusted.max_order) == (3, 4, 5)

    for sequence in (:harmonic, :romberg, :bulirsch)
        alg = @test_logs ImplicitEulerExtrapolation(;
            min_order = 4, init_order = 6, max_order = 8, sequence
        )
        @test (alg.min_order, alg.init_order, alg.max_order) == (4, 6, 8)
        @test alg.sequence === sequence
    end

    fallback = @test_logs (
        :warn, r"The `sequence` given to the `ImplicitEulerExtrapolation` algorithm",
    ) ImplicitEulerExtrapolation(sequence = :invalid)
    @test fallback.sequence === :harmonic
end
