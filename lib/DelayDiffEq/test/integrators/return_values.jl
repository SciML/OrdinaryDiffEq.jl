using DelayDiffEq, SciMLBase
using Test

function f!(du, u, h, p, t)
    du .= -u
    return nothing
end
h(p, t) = [1.0, 2.0]
prob = DDEProblem(f!, [1.0, 2.0], h, (0.0, 1.0))
integrator = init(prob)
step!(integrator)

@testset "integrator return values" begin
    out = fill(NaN, 2)
    @test SciMLBase.get_du!(out, integrator) === out
    @test out == SciMLBase.get_du(integrator)
    @test out == -integrator.u

    for flag in (true, false)
        @test SciMLBase.derivative_discontinuity!(integrator, flag) === flag
        @test integrator.derivative_discontinuity === flag
    end
end
