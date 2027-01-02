using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqNonlinearSolve, NonlinearSolve,
    JLArrays, SciMLBase, Test
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using LinearSolve, LinearAlgebra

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

struct CachedDiagonal{C, D}
    weight::C
    device_weight::D
end
Base.eltype(P::CachedDiagonal) = eltype(P.device_weight)
Base.size(P::CachedDiagonal, i::Int) = length(P.weight)
Base.:*(P::CachedDiagonal, x::JLArray) = P.device_weight .* x
LinearAlgebra.mul!(y, P::CachedDiagonal, x) = (y .= P.device_weight .* x)

@testset "custom preconditioner with separate host and device storage" begin
    decay!(du, u, p, t) = (du .= .-u; nothing)
    jvp!(out, v, u, p, t) = (out .= .-v; nothing)
    prob = ODEProblem(ODEFunction(decay!; jvp = jvp!), jl([1.0, 2.0]), (0.0, 1.0))
    d = fill(1.0e-12, 2)
    precs = Returns((LinearSolve.InvPreconditioner(CachedDiagonal(d, jl(d))), I))
    sol = solve(prob, FBDF(; linsolve = KrylovJL_GMRES(; precs)); reltol = 1.0e-7, abstol = 1.0e-10)
    @test SciMLBase.successful_retcode(sol)
    @test Array(sol.u[end]) ≈ [1.0, 2.0] .* exp(-1) rtol = 1.0e-5
end
