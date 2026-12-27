# Run in an isolated project with Core and NonlinearSolve pinned to the compat floors.
using OrdinaryDiffEqStabilizedIRK, OrdinaryDiffEqCore, OrdinaryDiffEqNonlinearSolve
using TOML, Test

@testset "Adaptive IRKC at the Core and NonlinearSolve compat floors" begin
    compat = TOML.parsefile(joinpath(pkgdir(OrdinaryDiffEqStabilizedIRK), "Project.toml"))["compat"]
    @test pkgversion(OrdinaryDiffEqCore) == VersionNumber(compat["OrdinaryDiffEqCore"])
    @test pkgversion(OrdinaryDiffEqNonlinearSolve) == VersionNumber(compat["OrdinaryDiffEqNonlinearSolve"])

    f1(u, p, t) = -2 * u
    f2(u, p, t) = zero(u)
    f1!(du, u, p, t) = (du .= -2 .* u; nothing)
    f2!(du, u, p, t) = (fill!(du, 0); nothing)

    for (implicit, explicit) in ((f1!, f2!), (f1, f2))
        @testset "in-place = $(implicit === f1!)" begin
            prob = SplitODEProblem(implicit, explicit, [1.0], (0.0, 1.0))
            sol = solve(prob, IRKC(); adaptive = true)
            @test SciMLBase.successful_retcode(sol)
            @test only(sol.u[end]) ≈ exp(-2) rtol = 1.0e-3
        end
    end
end
