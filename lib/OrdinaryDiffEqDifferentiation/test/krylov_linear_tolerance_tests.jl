using OrdinaryDiffEqDifferentiation: set_linear_reltol!
using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using LinearSolve, LinearAlgebra, SciMLBase, Test
using SciMLOperators: MatrixOperator

# 1D Allen-Cahn: stiff enough that the Newton path takes several Krylov iterations.
const N = 24
const dx = 1 / (N + 1)
function allencahn!(du, u, p, t)
    for i in 1:N
        um = i == 1 ? -one(eltype(u)) : u[i - 1]
        up = i == N ? one(eltype(u)) : u[i + 1]
        du[i] = 1.0e-3 * (um - 2u[i] + up) / dx^2 + u[i] - u[i]^3
    end
    return nothing
end
u0 = [tanh((i * dx - 0.5) / 0.1) for i in 1:N]
prob = ODEProblem(allencahn!, u0, (0.0, 0.5))

newton_cache(integrator) = integrator.cache.nlsolver.cache.linsolve

@testset "integrator tolerance reaches the Krylov cache" begin
    # Newton path: `build_nlsolver` builds the `LinearCache` without tolerances, so
    # `dolinsolve` is the only thing that can put the integrator's `reltol` there.
    for tol in (1.0e-6, 1.0e-10)
        integrator = init(prob, FBDF(linsolve = KrylovJL_GMRES()); reltol = tol, abstol = tol)
        for _ in 1:5
            step!(integrator)
        end
        @test newton_cache(integrator).reltol == tol
    end

    integrator = init(prob, KenCarp4(linsolve = KrylovJL_GMRES()); reltol = 1.0e-7, abstol = 1.0e-7)
    for _ in 1:5
        step!(integrator)
    end
    @test newton_cache(integrator).reltol == 1.0e-7

    integrator = init(prob, KenCarp4(); reltol = 1.0e-5, abstol = 1.0e-5)
    for _ in 1:5
        step!(integrator)
    end
    @test newton_cache(integrator).reltol == 1.0e-5

    # Rosenbrock already sets the relative tolerance at `init`.
    integrator = init(prob, Rodas5P(linsolve = KrylovJL_GMRES()); reltol = 1.0e-7, abstol = 1.0e-7)
    for _ in 1:5
        step!(integrator)
    end
    @test integrator.cache.linsolve.reltol == 1.0e-7
    @test iszero(integrator.cache.linsolve.abstol)
end

@testset "set_linear_reltol! only touches solvers that have a tolerance" begin
    A = Matrix(SymTridiagonal(fill(2.0, 8), fill(-1.0, 7)))
    b = ones(8)

    krylov = init(LinearProblem(copy(A), copy(b)), KrylovJL_GMRES())
    @test set_linear_reltol!(krylov, 1.0e-5).reltol == 1.0e-5
    @test iszero(krylov.abstol)

    # Fixed-step Newton uses eps as its linear relative tolerance.
    for tol in (0.0, eps(Float64))
        absolute = init(LinearProblem(copy(A), copy(b)), KrylovJL_GMRES(); abstol = 1.0e-9)
        set_linear_reltol!(absolute, tol)
        @test (absolute.abstol, absolute.reltol) == (1.0e-9, tol)
    end

    # An absolute floor below eps is kept when reltol is exactly eps: the old
    # fixed-step guard `reltol > eps` must not be dropped by the adaptive rule.
    tiny_floor = init(LinearProblem(copy(A), copy(b)), KrylovJL_GMRES(); abstol = eps(Float64) / 2)
    set_linear_reltol!(tiny_floor, eps(Float64))
    @test (tiny_floor.abstol, tiny_floor.reltol) == (eps(Float64) / 2, eps(Float64))

    # A factorization has no tolerance to update; `update_tolerances!` throws for one,
    # so the guard must keep it out.
    lu = init(LinearProblem(copy(A), copy(b)), LUFactorization())
    before = (lu.abstol, lu.reltol)
    set_linear_reltol!(lu, 1.0e-5)
    @test (lu.abstol, lu.reltol) == before

    # Per-component tolerances have no scalar to hand a `LinearCache`.
    vec_tol = init(LinearProblem(copy(A), copy(b)), KrylovJL_GMRES())
    before = (vec_tol.abstol, vec_tol.reltol)
    set_linear_reltol!(vec_tol, fill(1.0e-5, 8))
    @test (vec_tol.abstol, vec_tol.reltol) == before
end

@testset "GMRES resolves small left-preconditioned residuals" begin
    # Scaling the identity preserves the condition number but shrinks the residual.
    precs = Returns((Diagonal(fill(1.0e12, 2)), I))
    linsolve = KrylovJL_GMRES(; precs)
    decay!(du, u, p, t) = (du .= .-u)
    decay = ODEProblem(decay!, [1.0, 2.0], (0.0, 1.0))
    for method in (Rodas5P, FBDF, NordsieckBDF)
        alg = method(; linsolve, concrete_jac = true)
        sol = solve(decay, alg; reltol = 1.0e-7, abstol = 1.0e-10, maxiters = 1000)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ decay.u0 .* exp(-1) rtol = 1.0e-5
    end

    tiny = Returns((LinearSolve.InvPreconditioner(Diagonal(fill(1.0e-12, 2))), I))
    tiny_linsolve = KrylovJL_GMRES(; precs = tiny)
    for method in (Rodas5P, FBDF, NordsieckBDF), (rtol, atol) in ((1.0e-7, 1.0e-10), (1.0e-9, 1.0e-11))
        alg = method(; linsolve = tiny_linsolve, concrete_jac = true)
        sol = solve(decay, alg; reltol = rtol, abstol = atol, maxiters = 1000)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == decay.tspan[end]
        @test sol.u[end] ≈ decay.u0 .* exp(-1) rtol = 1.0e-5
    end
end

@testset "small GMRES right-hand side is independent of cache history" begin
    A = Matrix(1.0I, 2, 2)
    b = [1.0e-12, 2.0e-12]
    alg = KrylovJL_GMRES(; warm_start = LinearSolve.WarmStart.None)
    fresh = init(LinearProblem(A, b), alg)
    reused = init(LinearProblem(A, b), alg)
    set_linear_reltol!(reused, 1.0e-5)
    solve!(reused)
    SciMLBase.reinit!(reused; A, b, u = zero(b))
    for cache in (fresh, reused)
        set_linear_reltol!(cache, 1.0e-9)
        sol = solve!(cache)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u ≈ b rtol = 1.0e-9
    end
end

@testset "default GMRES is invariant to the time scale" begin
    decay!(du, u, p, t) = (du .= .-u ./ p; nothing)
    for τ in (1.0, 1.0e13), tol in (1.0e-5, 1.0e-9)
        f = ODEFunction(decay!; jac_prototype = MatrixOperator(Diagonal(fill(-inv(τ), 2))))
        decay = ODEProblem(f, [1.0, 2.0], (0.0, τ), τ)
        sol = solve(decay, FBDF(); dt = τ / 100, reltol = tol, abstol = 1.0e-7, maxiters = 1000)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.t[end] == τ
        @test sol.u[end] ≈ decay.u0 .* exp(-1) rtol = 1.0e-3
    end
end

@testset "a value-equal user diagonal keeps the user tolerance path" begin
    decay!(du, u, p, t) = (du .= .-u; nothing)
    decay = ODEProblem(decay!, [1.0, 2.0], (0.0, 1.0))
    owned = init(decay, FBDF(; linsolve = KrylovJL_GMRES()); reltol = 1.0e-7, abstol = 1.0e-10)
    step!(owned)
    @test iszero(newton_cache(owned).abstol)
    weight = copy(owned.cache.nlsolver.cache.weight)
    precs = Returns((LinearSolve.InvPreconditioner(Diagonal(copy(weight))), I))
    user = init(
        decay, FBDF(; linsolve = KrylovJL_GMRES(; precs), concrete_jac = true);
        reltol = 1.0e-7, abstol = 1.0e-10
    )
    step!(user)
    @test iszero(newton_cache(user).abstol)
    @test newton_cache(user).reltol == 1.0e-7
end
