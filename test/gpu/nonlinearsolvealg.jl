using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqNonlinearSolve,
    CUDA, SciMLBase, Test
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, NewtonRaphson

CUDA.allowscalar(false)

# A stage that starts at an equilibrium never moves the iterate, so `NonlinearSolveAlg` asks
# the residual whether the stage is solved.
@testset "NonlinearSolveAlg at an equilibrium, $T" for T in (Float32, Float64)
    logistic!(du, u, p, t) = (du .= 100 .* u .* (1 .- u); nothing)
    prob = ODEProblem(logistic!, CUDA.ones(T, 8), (T(0), T(1)))
    @testset "$(nameof(alg))" for alg in (FBDF, QNDF, TRBDF2, KenCarp4)
        sol = solve(prob, alg(nlsolve = NonlinearSolveAlg(NewtonRaphson())))
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] isa CuArray{T}
        @test Array(sol.u[end]) ≈ ones(T, 8)
    end
end
