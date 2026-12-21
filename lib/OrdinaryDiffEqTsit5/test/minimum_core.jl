using OrdinaryDiffEqCore: OrdinaryDiffEqCore
using OrdinaryDiffEqTsit5: ODEProblem, ReturnCode, Tsit5, solve
using Test

function unit_rhs!(du, u, p, t)
    fill!(du, 1)
    return nothing
end

@testset "Tsit5 with minimum Core" begin
    @test pkgversion(OrdinaryDiffEqCore) == VersionNumber(only(ARGS))

    scalar = solve(ODEProblem(unit_rhs!, [0.0], (0.0, 1.0)), Tsit5())
    @test scalar.retcode == ReturnCode.Success
    @test last(scalar.u) ≈ [1.0]

    t0, tf = [0.0, 1.0], [1.0, 0.0]
    batch = solve(ODEProblem(unit_rhs!, zeros(1, 2), (t0, tf)), Tsit5(); dt = 0.25)
    @test batch.retcode == ReturnCode.Success
    @test last(batch.t) == tf
    @test last(batch.u) ≈ [1.0 -1.0]
end
