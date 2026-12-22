using OrdinaryDiffEqBDF, OrdinaryDiffEqNonlinearSolve, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using NonlinearSolve: NewtonRaphson, SimpleNewtonRaphson
using ADTypes: AutoForwardDiff
using SciMLBase: SplitODEProblem, solve, successful_retcode
using Test

# `f1` is stiff and implicit, `f2` explicit. A stage residual that also held `f2` would
# integrate `u' = f1 + 2 f2`, which decays to `exp(-6)` instead of `exp(-5)`.
f1(u, p, t) = -4 .* u
f2(u, p, t) = -u
f1(du, u, p, t) = (du .= -4 .* u; nothing)
f2(du, u, p, t) = (du .= .-u; nothing)

const U0 = [1.0, 2.0]
const EXACT = exp(-5) .* U0

const PROBLEMS = (
    "in-place" => SplitODEProblem{true}(f1, f2, U0, (0.0, 1.0)),
    "out-of-place" => SplitODEProblem{false}(f1, f2, U0, (0.0, 1.0)),
)

const INNER = (
    "NewtonRaphson" => NewtonRaphson(autodiff = AutoForwardDiff()),
    "SimpleNewtonRaphson" => SimpleNewtonRaphson(autodiff = AutoForwardDiff()),
)

@testset "The stage residual holds only the implicit part" begin
    @testset "$name, $inner_name" for (name, prob) in PROBLEMS, (inner_name, inner) in INNER
        nlsolve = NonlinearSolveAlg(inner)
        sol = solve(prob, KenCarp4(; nlsolve); reltol = 1.0e-8, abstol = 1.0e-8)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ EXACT rtol = 1.0e-5

        sol = solve(prob, SBDF2(; nlsolve); dt = 1.0e-3)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ EXACT rtol = 1.0e-3
    end
end
