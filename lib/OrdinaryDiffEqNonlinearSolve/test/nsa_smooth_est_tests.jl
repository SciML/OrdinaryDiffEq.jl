using SciMLBase: LinearProblem
using LinearAlgebra: Diagonal
using OrdinaryDiffEqSDIRK
import OrdinaryDiffEqDifferentiation
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using LinearSolve: KrylovJL_GMRES, LUFactorization
using NonlinearSolve: NewtonRaphson
using ADTypes, LinearAlgebra, SciMLBase
using StaticArrays: SVector
using Test

# Van der Pol μ=1e5: the smoothed (W⁻¹-filtered) SDIRK error estimate and the raw
# embedded estimate differ by orders of magnitude in accepted step counts here, which
# makes it a sharp detector for whether the smoothing is actually active. Before the
# fix the smoothing was `isnewton`-gated, so NonlinearSolveAlg silently error-controlled
# on the raw estimate: `smooth_est` had no effect and step counts diverged ~40x from
# NLNewton on the same `TRBDF2()` call.
function vdp!(du, u, p, t)
    du[1] = u[2]
    du[2] = p[1] * ((1 - u[1]^2) * u[2] - u[1])
    return nothing
end

@testset "SDIRK smoothing can borrow an explicit LU cache" begin
    function linear_system!(du, u, p, t)
        du[1] = -u[1]
        du[2] = u[1] - u[2]
        return nothing
    end
    linear_prob = ODEProblem(linear_system!, [1.0, 0.0], (0.0, 1.0))
    linear_alg = TRBDF2(; nlsolve = NonlinearSolveAlg(NewtonRaphson(; linsolve = LUFactorization())))
    sol = solve(linear_prob, linear_alg; reltol = 1.0e-11, abstol = 1.0e-13)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test sol.u[end] ≈ fill(exp(-1.0), 2) rtol = 1.0e-6
end
prob = ODEProblem(vdp!, [2.0, 0.0], (0.0, 6.3), [1.0e5])
nsa() = NonlinearSolveAlg(NewtonRaphson(; autodiff = AutoForwardDiff()))

@testset "smooth_est is active under NonlinearSolveAlg W-reuse" begin
    for ALG in (TRBDF2, KenCarp4)
        s_smooth = solve(
            prob, ALG(nlsolve = nsa()); reltol = 1.0e-8, abstol = 1.0e-11
        )
        s_raw = solve(
            prob, ALG(smooth_est = false, nlsolve = nsa());
            reltol = 1.0e-8, abstol = 1.0e-11
        )
        @test SciMLBase.successful_retcode(s_smooth)
        @test SciMLBase.successful_retcode(s_raw)
        # smoothing must change the error control (pre-fix these were identical)
        @test s_smooth.stats.naccept < s_raw.stats.naccept / 2

        # and NSA must now track NLNewton under the same estimator settings
        s_nln = solve(prob, ALG(); reltol = 1.0e-8, abstol = 1.0e-11)
        @test s_smooth.stats.naccept < 3 * s_nln.stats.naccept
        s_nln_raw = solve(
            prob, ALG(smooth_est = false); reltol = 1.0e-8, abstol = 1.0e-11
        )
        @test 0.5 < s_raw.stats.naccept / s_nln_raw.stats.naccept < 2
    end
end

@testset "the smoothing solve owns its result" begin
    integ = init(
        ODEProblem((u, p, t) -> [-u[1], u[1] - 3u[2]], [1.0, 0.0], (0.0, 1.0)),
        TRBDF2(nlsolve = nsa())
    )
    step!(integ)
    W = OrdinaryDiffEqNonlinearSolve.get_W(integ.cache.nlsolver)
    b = [1.0, 2.0]
    x = W \ b
    x_saved = copy(x)
    W \ [5.0, -7.0]
    @test b == [1.0, 2.0]
    @test x == x_saved
    @test integ.cache.nlsolver.cache.W[] * x ≈ b
end

@testset "a new `W` replaces the factorization, $name, $n states" for (name, iip) in (
            ("in place", true), ("out of place", false),
        ), n in (2, 30)

    A = [i == j ? -1.0 : 0.3 / (1 + abs(i - j)) for i in 1:n, j in 1:n]
    f(u, p, t) = A * u
    f(du, u, p, t) = (mul!(du, A, u); nothing)
    integ = init(ODEProblem{iip}(f, ones(n), (0.0, 1.0)), TRBDF2(nlsolve = nsa()); dt = 0.1)
    step!(integ)
    nlsolver = integ.cache.nlsolver
    b = collect(1.0:n)
    for dtgamma in (0.2, 0.5)
        OrdinaryDiffEqDifferentiation.update_W!(
            nlsolver, integ, integ.cache, dtgamma, false, (true, true)
        )
        x = OrdinaryDiffEqNonlinearSolve.get_W(nlsolver) \ b
        @test (A - I / dtgamma) * x ≈ b
    end
end

# With the current Jacobian Newton can reach a root with a negative second component, which the
# smoothed estimate of `TRBDF2` does not see. The plain estimate rejects it.
@testset "GMRES out of place, $name, $(typeof(u0))" for u0 in ([1.0, 0.0, 0.0], SVector(1.0, 0.0, 0.0)),
        (name, linsolve, inner) in (
            ("outer", KrylovJL_GMRES(), NewtonRaphson()),
            ("inner", nothing, NewtonRaphson(linsolve = KrylovJL_GMRES())),
        )

    function rober(u, p, t)
        a, b, c = 0.04u[1], 1.0e4 * u[2] * u[3], 3.0e7 * u[2]^2
        return typeof(u)(SVector(b - a, a - b - c, c))
    end
    sol = solve(
        ODEProblem(rober, u0, (0.0, 1.0e3)), TRBDF2(; linsolve, nlsolve = NonlinearSolveAlg(inner))
    )
    @test sol.retcode === ReturnCode.Success
    @test sol.u[end][1] ≈ 0.33687 rtol = 2.0e-3
end

@testset "get_W(nlsolver) \\ b rejects failed iterative solves" begin
    b = [1.0, 2.0]
    W_good = Diagonal([2.0, -1.0])
    ls_good = init(LinearProblem(W_good, copy(b)), KrylovJL_GMRES())
    x = OrdinaryDiffEqNonlinearSolve.InnerFactorization(ls_good) \ b
    @test W_good * x ≈ b

    W_bad = Diagonal([0.0, -1.0])
    ls_bad = init(LinearProblem(W_bad, copy(b)), KrylovJL_GMRES())
    @test_throws ErrorException OrdinaryDiffEqNonlinearSolve.InnerFactorization(ls_bad) \ b
end

@testset "SVector TRBDF2 avoids recurring Jacobian allocations" begin
    p_sv = ODEProblem((u, p, t) -> -u, SVector(1.0, 2.0), (0.0, 10.0))
    alg_sv = TRBDF2(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())))
    run_sv() = solve(p_sv, alg_sv; dt = 0.01, adaptive = false, save_everystep = false)
    run_sv()
    @test (@allocated run_sv()) < 20_000
    sol_lu = solve(
        p_sv,
        TRBDF2(
            linsolve = LUFactorization(),
            nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff()))
        );
        dt = 0.01, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol_lu)
    @test sol_lu.u[end] ≈ SVector(1.0, 2.0) * exp(-10.0) rtol = 1.0e-4
end

@testset "KenCarp4 bypasses singular smoothing solve on zero error estimate" begin
    prob_eq = ODEProblem((u, p, t) -> 4u, [0.0], (0.0, 1.0))
    alg_eq = KenCarp4(nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = LUFactorization())))
    sol_eq = solve(prob_eq, alg_eq; dt = 1.0)
    @test SciMLBase.successful_retcode(sol_eq)
    @test sol_eq.u[end] == [0.0]
end
