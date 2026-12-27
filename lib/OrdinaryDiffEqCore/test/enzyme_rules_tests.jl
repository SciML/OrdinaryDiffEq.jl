using OrdinaryDiffEqCore
using SciMLBase
using Enzyme
using EnzymeCore
using Test

@testset "OrdinaryDiffEqCore Enzyme rules" begin
    @testset "Inactive hooks" begin
        for f in (
                OrdinaryDiffEqCore.increment_nf!,
                OrdinaryDiffEqCore.increment_accept!,
                OrdinaryDiffEqCore.increment_reject!,
                OrdinaryDiffEqCore.init_progress,
                OrdinaryDiffEqCore.log_step!,
                OrdinaryDiffEqCore.final_progress,
                OrdinaryDiffEqCore.ode_determine_initdt,
                OrdinaryDiffEqCore.finalize_callbacks_on_exception!,
                SciMLBase.log_numerical_instability,
            )
            @test EnzymeCore.EnzymeRules.inactive(f)
        end

        function stats_loss(x)
            stats = SciMLBase.DEStats(0)
            OrdinaryDiffEqCore.increment_nf!(stats, 1)
            OrdinaryDiffEqCore.increment_accept!(stats)
            OrdinaryDiffEqCore.increment_reject!(stats)
            return sum(abs2, x) + stats.naccept
        end

        x = [1.5, -2.0]
        dx = zero(x)
        Enzyme.autodiff(Enzyme.Reverse, stats_loss, Active, Duplicated(x, dx))
        @test dx ≈ 2 .* x
    end

    @testset "_shadow_like with Const and Duplicated arrays" begin
        mutable struct ActiveBox
            arr::Vector{Float64}
            val::Float64
        end

        function box_loss(x, c)
            # Storing a Const `Array` into an active mutable struct normally triggers
            # a runtime-activity error without `_shadow_like`.
            b = ActiveBox(OrdinaryDiffEqCore._shadow_like(c, x), sum(x))
            return b.val * sum(b.arr)
        end

        x = [1.0, 2.0]
        c = [3.0, 4.0]
        dx = zero(x)
        Enzyme.autodiff(Enzyme.Reverse, box_loss, Active, Duplicated(x, dx), Const(c))
        @test dx ≈ fill(sum(c), 2)

        # When `c` is Duplicated, gradients flow through both `x` and `c`.
        dx2 = zero(x)
        dc2 = zero(c)
        Enzyme.autodiff(
            Enzyme.Reverse, box_loss, Active, Duplicated(x, dx2), Duplicated(c, dc2)
        )
        @test dx2 ≈ fill(sum(c), 2)
        @test dc2 ≈ fill(sum(x), 2)

        # Forward and BatchForward
        df, fval = Enzyme.autodiff(
            Enzyme.ForwardWithPrimal, box_loss, Duplicated,
            Duplicated(x, [1.0, -0.5]), Const(c)
        )
        @test fval ≈ sum(x) * sum(c)
        @test df ≈ 0.5 * sum(c)

        df2, fval2 = Enzyme.autodiff(
            Enzyme.ForwardWithPrimal, box_loss, Duplicated,
            Duplicated(x, [1.0, 0.0]), Duplicated(c, [0.0, 2.0])
        )
        @test fval2 ≈ sum(x) * sum(c)
        @test df2 ≈ sum(c) + 2.0 * sum(x)

        bdf, bfval = Enzyme.autodiff(
            Enzyme.ForwardWithPrimal, box_loss, BatchDuplicated,
            BatchDuplicated(x, ([1.0, 0.0], [0.0, 1.0])),
            BatchDuplicated(c, ([0.0, 2.0], [3.0, 0.0]))
        )
        @test bfval ≈ sum(x) * sum(c)
        @test bdf[1] ≈ sum(c) + 2.0 * sum(x)
        @test bdf[2] ≈ sum(c) + 3.0 * sum(x)
    end
end
