using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, _inner_lintol
using NonlinearSolve, NonlinearSolveBase
using LinearSolve, LinearAlgebra, ADTypes, SciMLBase
using SciMLBase.SciMLOperators: MatrixOperator
using Test

# 1D Allen-Cahn: stiff enough that the Newton path takes several Krylov iterations, and
# small enough to build a dense reference from.
const N = 24
const DX = 1 / (N + 1)
function allencahn!(du, u, p, t)
    for i in 1:N
        um = i == 1 ? -one(eltype(u)) : u[i - 1]
        up = i == N ? one(eltype(u)) : u[i + 1]
        du[i] = 1.0e-3 * (um - 2u[i] + up) / DX^2 + u[i] - u[i]^3
    end
    return nothing
end
u0 = [tanh((i * DX - 0.5) / 0.1) for i in 1:N]
prob = ODEProblem(allencahn!, u0, (0.0, 0.5))

nsa() = NonlinearSolveAlg(NewtonRaphson(; autodiff = AutoFiniteDiff()))
inner_lincache(integ) = NonlinearSolveBase.get_linear_cache(integ.cache.nlsolver.cache.cache)

function reltol_after(alg, tol; nsteps = 5, kwargs...)
    integ = init(prob, alg; reltol = tol, abstol = tol, kwargs...)
    for _ in 1:nsteps
        step!(integ)
    end
    return inner_lincache(integ).reltol
end

@testset "the integrator tolerance reaches NonlinearSolveAlg's Krylov descent" begin
    # `build_nlsolver` zeroes the inner nonlinear tolerances and restores a fixed
    # `_inner_lintol` for the linear solve alone, so without the per-step update every
    # Krylov descent runs to ~1e-13 however loose the integrator is.
    for tol in (1.0e-3, 1.0e-6, 1.0e-9)
        @test reltol_after(FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()), tol) == tol
    end
    @test reltol_after(KenCarp4(linsolve = KrylovJL_GMRES(), nlsolve = nsa()), 1.0e-7) == 1.0e-7

    # LinearSolve's default is a Krylov solver too when `W` is an operator.
    linear = ODEProblem(ODEFunction(MatrixOperator([-2.0 1.0; 1.0 -2.0])), ones(2), (0.0, 1.0))
    integ = init(linear, FBDF(nlsolve = nsa()); reltol = 1.0e-5)
    step!(integ)
    @test inner_lincache(integ).reltol == 1.0e-5
    @test iszero(inner_lincache(integ).abstol)

    # A fixed-step run has no `reltol` to inherit, and GMRES cannot reach `eps`.
    @test reltol_after(
        FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()), 1.0e-6;
        adaptive = false, dt = 0.01
    ) == _inner_lintol(Float64)

    # `resize!` builds a new inner solver.
    decay = ODEProblem((du, u, p, t) -> (du .= .-u; nothing), ones(2), (0.0, 1.0))
    integ = init(
        decay, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()); adaptive = false, dt = 0.01
    )
    step!(integ)
    resize!(integ, 3)
    integ.u[3] = 1.0
    step!(integ)
    @test inner_lincache(integ).reltol == _inner_lintol(Float64)
end

@testset "direct inner solves keep the fixed tolerance" begin
    # A factorization has no tolerance to set, and `update_tolerances!` throws for one.
    alg = FBDF(linsolve = LUFactorization(), nlsolve = nsa())
    @test reltol_after(alg, 1.0e-3) == _inner_lintol(Float64)
end

@testset "loosening the Krylov tolerance costs no accuracy" begin
    ref = solve(prob, Rodas5P(); reltol = 1.0e-13, abstol = 1.0e-15)
    for tol in (1.0e-6, 1.0e-9)
        sol = solve(
            prob, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa());
            reltol = tol, abstol = tol
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.nnonlinconvfail == 0
        @test norm(sol.u[end] .- ref.u[end]) / norm(ref.u[end]) < 100tol
    end
end

@testset "a Krylov descent has no absolute tolerance, $(iip ? "in-place" : "out-of-place")" for iip in (true, false)
    f(u, p, t) = -u
    f(du, u, p, t) = (du .= .-u; nothing)
    sol = solve(
        ODEProblem{iip}(f, fill(1.0e-15, 2), (0.0, 1.0)),
        FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa());
        dt = 0.05, abstol = 1.0e-23, reltol = 1.0e-5, maxiters = 500
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ./ 1.0e-15 ≈ fill(exp(-1), 2) rtol = 1.0e-4
end
