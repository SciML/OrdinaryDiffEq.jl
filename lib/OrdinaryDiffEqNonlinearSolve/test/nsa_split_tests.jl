using OrdinaryDiffEqBDF, OrdinaryDiffEqNonlinearSolve, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using NonlinearSolve: NewtonRaphson, SimpleNewtonRaphson
using ADTypes: AutoForwardDiff
using LinearAlgebra: Diagonal
using LinearSolve: KrylovJL_GMRES
using SciMLBase: SplitFunction, SplitODEProblem, init, resize!, solve, successful_retcode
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

@testset "Matrix-free GMRES differentiates only the implicit part and keeps mass matrix" begin
    u0 = [1.0, 2.0]
    cancel_f1!(du, u, p, t) = (du .= 1 .- 100 .* (u .- u0 .- t); nothing)
    cancel_f2!(du, u, p, t) = (du .= 100 .* (u .- u0 .- t); nothing)
    cancel_prob = SplitODEProblem(cancel_f1!, cancel_f2!, copy(u0), (0.0, 0.2))
    nlsolve = NonlinearSolveAlg(NewtonRaphson())

    for concrete_jac in (false, true)
        alg = concrete_jac ?
            KenCarp4(; nlsolve, linsolve = KrylovJL_GMRES(), concrete_jac = true) :
            KenCarp4(; nlsolve, linsolve = KrylovJL_GMRES())
        integ = init(
            cancel_prob, alg;
            adaptive = false, dt = 0.1, maxiters = 15, reltol = 1.0e-8, abstol = 1.0e-10
        )
        W = integ.cache.nlsolver.cache.W
        @test W.jacvec.f === cancel_prob.f.f1
        @test W.mass_matrix === cancel_prob.f.mass_matrix

        sol = solve(
            cancel_prob, alg;
            adaptive = false, dt = 0.1, maxiters = 15, reltol = 1.0e-8, abstol = 1.0e-10
        )
        @test successful_retcode(sol)
        @test sol.u[end] ≈ [1.2, 2.2] atol = 1.0e-8
    end

    f_mm = SplitFunction{true}(decay, nothing_explicit; mass_matrix = Diagonal([0.25]))
    prob_mm = SplitODEProblem(f_mm, [1.0], (0.0, 1.0))
    alg_mf = KenCarp4(; nlsolve, linsolve = KrylovJL_GMRES())
    integ_mm = init(
        prob_mm, alg_mf;
        adaptive = false, dt = 0.01, reltol = 1.0e-9, abstol = 1.0e-11, save_everystep = false
    )
    W_mm = integ_mm.cache.nlsolver.cache.W
    @test W_mm.J.f === f_mm.f1
    @test W_mm.jacvec.f === f_mm.f1
    @test W_mm.mass_matrix === f_mm.mass_matrix

    sol_mm = solve(
        prob_mm, alg_mf;
        adaptive = false, dt = 0.01, reltol = 1.0e-9, abstol = 1.0e-11, save_everystep = false
    )
    @test successful_retcode(sol_mm)
    @test sol_mm.u[end][1] ≈ exp(-4) atol = 1.0e-8

    resize_prob = SplitODEProblem{true}(f1, f2, copy(U0), (0.0, 0.2))
    integ_r = init(resize_prob, alg_mf; adaptive = false, dt = 0.1)
    resize!(integ_r, 3)
    W_r = integ_r.cache.nlsolver.cache.W
    @test W_r.J.f === resize_prob.f.f1
    @test W_r.jacvec.f === resize_prob.f.f1
    @test W_r.mass_matrix === resize_prob.f.mass_matrix
end
