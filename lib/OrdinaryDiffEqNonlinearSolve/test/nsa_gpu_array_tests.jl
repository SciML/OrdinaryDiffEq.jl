using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqNonlinearSolve, NonlinearSolve,
    JLArrays, SciMLBase, Test
using LinearSolve: KrylovJL_GMRES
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

@testset "vector absolute tolerances on GPU-emulated arrays" begin
    JLArrays.allowscalar(false)
    try
        for T in (Float32, Float64)
            result = OrdinaryDiffEqNonlinearSolve._tol_extrema(
                T(0.5), jl(T[0.25, 0.5]), jl(T[2, -4])
            )
            @test result === (T(1.25), T(2.5))
        end

        u0 = jl(ones(2))
        prob = ODEProblem((du, u, p, t) -> (du .= 1 .- u; nothing), u0, (0.0, 1.0))
        sol = solve(
            prob,
            ImplicitEuler(;
                nlsolve = NonlinearSolveAlg(NewtonRaphson(); max_iter = 1),
                linsolve = KrylovJL_GMRES()
            );
            dt = 0.25, adaptive = false, reltol = 1.0e-6,
            abstol = jl([1.0e-8, 2.0e-8])
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test Array(sol.u[end]) == ones(2)
    finally
        JLArrays.allowscalar(true)
    end
end
