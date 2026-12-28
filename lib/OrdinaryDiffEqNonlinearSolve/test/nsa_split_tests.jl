using OrdinaryDiffEqBDF, OrdinaryDiffEqNonlinearSolve, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using NonlinearSolve: NewtonRaphson, SimpleNewtonRaphson
using ADTypes: AutoForwardDiff
using LinearAlgebra: Diagonal
using SciMLBase: SplitFunction, SplitODEProblem, solve, successful_retcode
using Test

# `f1` is stiff and implicit, `f2` explicit. A stage residual that also holds `f2` counts the
# explicit part twice in the solved stages. The exact solution at `t = 1` is `exp(-5) * U0`.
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

# `0.25 u' = -u`. The mass matrix belongs to the `SplitFunction`; `f1` has none of its own.
decay(u, p, t) = -u
decay(du, u, p, t) = (du .= .-u; nothing)
nothing_explicit(u, p, t) = zero(u)
nothing_explicit(du, u, p, t) = (du .= 0; nothing)

@testset "The stage residual keeps the problem's mass matrix" begin
    @testset "iip = $iip, $inner_name, dt = $dt" for iip in (true, false),
            (inner_name, inner) in INNER, dt in (0.01, 0.005)

        f = SplitFunction{iip}(decay, nothing_explicit; mass_matrix = Diagonal([0.25]))
        sol = solve(
            SplitODEProblem(f, [1.0], (0.0, 1.0)), KenCarp4(; nlsolve = NonlinearSolveAlg(inner));
            adaptive = false, dt, reltol = 1.0e-9, abstol = 1.0e-11, save_everystep = false
        )
        @test successful_retcode(sol)
        @test sol.u[end][1] ≈ exp(-4) atol = 1.0e-8
    end
end

@testset "AutoAlgSwitch split member keeps its own nlsolve_f" begin
    import OrdinaryDiffEqCore
    prob = SplitODEProblem((u, p, t) -> -u, (u, p, t) -> zero(u), [1.0], (0.0, 0.125))
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(
        KenCarp4(nlsolve = NonlinearSolveAlg()),
        ImplicitEuler(nlsolve = NonlinearSolveAlg())
    )
    it = init(prob, alg; dt = 0.125, adaptive = false)
    OrdinaryDiffEqCore.perform_step!(it, it.cache.caches[1])
    @test it.u ≈ [exp(-0.125)] rtol = 1.0e-4
end
