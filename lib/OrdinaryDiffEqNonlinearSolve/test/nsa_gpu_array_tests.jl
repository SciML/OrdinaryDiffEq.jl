using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqNonlinearSolve, NonlinearSolve,
    JLArrays, SciMLBase, Test
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg

# A stage that starts at an equilibrium never moves the iterate, so `NonlinearSolveAlg` asks
# the residual whether the stage is solved. `JLArray` rejects scalar indexing as a GPU does.
@testset "NonlinearSolveAlg at an equilibrium of a GPU-emulated state" begin
    logistic!(du, u, p, t) = (du .= 100 .* u .* (1 .- u); nothing)
    prob = ODEProblem(logistic!, jl(ones(4)), (0.0, 1.0))
    @testset "$(nameof(alg))" for alg in (FBDF, QNDF, TRBDF2, KenCarp4)
        sol = solve(prob, alg(nlsolve = NonlinearSolveAlg(NewtonRaphson())))
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] isa JLArray
        @test Array(sol.u[end]) ≈ ones(4)
    end
end
