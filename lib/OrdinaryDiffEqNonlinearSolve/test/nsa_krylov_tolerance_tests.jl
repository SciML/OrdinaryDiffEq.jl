using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, _inner_lintol
using NonlinearSolve, NonlinearSolveBase
using LinearSolve, LinearAlgebra, ADTypes, SciMLBase
using SciMLOperators: MatrixOperator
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

    # A fixed-step run has no `reltol` to inherit; `NLNewton`'s `compute_step!` uses `eps`.
    @test reltol_after(
        FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()), 1.0e-6;
        adaptive = false, dt = 0.01
    ) == eps(Float64)
end

@testset "direct inner solves keep the fixed tolerance" begin
    # A factorization has no tolerance to set, and `update_tolerances!` throws for one.
    for ls in (LUFactorization(), nothing)
        alg = ls === nothing ? FBDF(nlsolve = nsa()) : FBDF(linsolve = ls, nlsolve = nsa())
        @test reltol_after(alg, 1.0e-3) == _inner_lintol(Float64)
    end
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

@testset "Float32 NonlinearSolveAlg is invariant to the time scale" begin
    decay!(du, u, p, t) = (du .= .-u ./ p; nothing)
    for τ in (1.0f0, 1.0f8), tol in (1.0f-5, 1.0f-6)
        f = ODEFunction(decay!; jac_prototype = MatrixOperator(Diagonal(fill(-inv(τ), 2))))
        decay = ODEProblem(f, Float32[1, 2], (0.0f0, τ), τ)
        alg = FBDF(;
            linsolve = KrylovJL_GMRES(; warm_start = LinearSolve.WarmStart.None),
            nlsolve = NonlinearSolveAlg(NewtonRaphson(; autodiff = AutoFiniteDiff()))
        )
        sol = solve(decay, alg; dt = τ / 100, reltol = tol, abstol = 1.0f-7, maxiters = 1000)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.t[end] == τ
        @test sol.u[end] ≈ decay.u0 .* exp(-1.0f0) rtol = 1.0e-3
    end
end

@testset "user preconditioners keep the inner relative-only path" begin
    decay!(du, u, p, t) = (du .= .-u; nothing)
    decay = ODEProblem(decay!, [1.0, 2.0], (0.0, 1.0))
    owned = init(
        decay, FBDF(; linsolve = KrylovJL_GMRES(), nlsolve = nsa());
        reltol = 1.0e-7, abstol = 1.0e-10
    )
    step!(owned)
    @test iszero(inner_lincache(owned).abstol)
    weight = copy(owned.cache.nlsolver.cache.weight)
    precs = Returns((LinearSolve.InvPreconditioner(Diagonal(copy(weight))), I))
    user = init(
        decay,
        FBDF(; linsolve = KrylovJL_GMRES(; precs), nlsolve = nsa(), concrete_jac = true);
        reltol = 1.0e-7, abstol = 1.0e-10
    )
    step!(user)
    @test iszero(inner_lincache(user).abstol)
    @test inner_lincache(user).reltol == 1.0e-7

    tiny = Returns((LinearSolve.InvPreconditioner(Diagonal(fill(1.0e-12, 2))), I))
    sol = solve(
        decay,
        FBDF(; linsolve = KrylovJL_GMRES(; precs = tiny), nlsolve = nsa(), concrete_jac = true);
        reltol = 1.0e-7, abstol = 1.0e-10, maxiters = 1000
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ decay.u0 .* exp(-1) rtol = 1.0e-5
end
