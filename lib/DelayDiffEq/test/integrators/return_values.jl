using DelayDiffEq, DiffEqBase, SciMLBase
using Test

function f!(du, u, h, p, t)
    du .= -u
    return nothing
end
h(p, t) = [1.0, 2.0]
prob = DDEProblem(f!, [1.0, 2.0], h, (0.0, 1.0))
integrator = init(prob)

@testset "integrator return values" begin
    out = fill(NaN, 2)
    @test DiffEqBase.get_du!(out, integrator) === out
    @test out == DiffEqBase.get_du(integrator)

    for flag in (true, false)
        @test SciMLBase.derivative_discontinuity!(integrator, flag) === flag
        @test integrator.derivative_discontinuity === flag
    end
end
