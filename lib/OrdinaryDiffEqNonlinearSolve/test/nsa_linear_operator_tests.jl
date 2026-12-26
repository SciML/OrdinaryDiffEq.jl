using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, NLNewton
using LineSearch: BackTracking
using NonlinearSolve: NewtonRaphson, SimpleNewtonRaphson, TrustRegion
using ADTypes: AutoForwardDiff
using LinearAlgebra, Test
using LinearSolve: KrylovJL_GMRES, LUFactorization
using NonlinearSolveBase: get_linear_cache
using SciMLBase: ODEFunction, ODEProblem, NullParameters, init, reinit!, solve, solve!,
    successful_retcode
using SciMLBase.SciMLOperators: AbstractSciMLOperator, FunctionOperator, MatrixOperator,
    update_coefficients!

# A linear operator `f` gives an operator `W` that the default linear solver hands to GMRES.
# Its right-hand side is the stage residual, so an absolute tolerance would end the linear solve
# with a zero increment before the stage is solved.
@testset "linear operator f, $(nameof(alg)), $(nameof(typeof(linsolve)))" for alg in (FBDF, QNDF, TRBDF2, KenCarp4),
        linsolve in (nothing, LUFactorization())

    A = [-50.0 1.0; 1.0 -1.0]
    u0 = [1.0, 1.0]
    prob = ODEProblem(ODEFunction(MatrixOperator(A)), u0, (0.0, 1.0))
    ref, sol = map((NLNewton(), NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())))) do nlsolve
        solve(prob, alg(; nlsolve, linsolve); reltol = 1.0e-6, abstol = 1.0e-9, maxiters = 2000)
    end
    @test successful_retcode(sol)
    @test sol.stats.naccept ≈ ref.stats.naccept rtol = 0.1
    @test sol.stats.nnonlinconvfail == 0
    @test sol.u[end] ≈ exp(A) * u0 rtol = 2.0e-4
end

@testset "operator Jacobian of a nonlinear f, $(nameof(alg)), $(nameof(typeof(linsolve)))" for alg in
        (TRBDF2, KenCarp4), linsolve in (nothing, LUFactorization())

    A = [-100.0 1.0 0.0; 1.0 -50.0 1.0; 0.0 1.0 -1.0]
    f!(du, u, p, t) = (mul!(du, A, u); du[1] -= 0.1 * u[1]^3; nothing)
    jac!(J, u, p, t) = (copyto!(J, A); J[1, 1] -= 0.3 * u[1]^2; nothing)
    f = ODEFunction(f!; jac_prototype = MatrixOperator(copy(A); update_func! = jac!))
    prob = ODEProblem(f, [1.0, 2.0, 3.0], (0.0, 1.0))
    ref, sol = map((NLNewton(), NonlinearSolveAlg())) do nlsolve
        solve(prob, alg(; nlsolve, linsolve); reltol = 1.0e-8, abstol = 1.0e-8, maxiters = 2000)
    end
    @test successful_retcode(sol)
    @test sol.stats.naccept ≈ ref.stats.naccept rtol = 0.1
    @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-6
end

@testset "an operator W is assembled without a temporary" begin
    n = 200
    A = [i == j ? -2.0 * i : 1 / (i + j) for i in 1:n, j in 1:n]
    prob = ODEProblem(ODEFunction(MatrixOperator(copy(A))), ones(n), (0.0, 1.0))
    integrator = init(
        prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(), linsolve = LUFactorization()); dt = 0.1
    )
    (; W, cache) = integrator.cache.nlsolver.cache
    jac = cache.prob.f.jac
    out = zeros(n, n)
    jac(out, nothing, nothing)
    for γΔt in (0.1, 0.02)
        update_coefficients!(W; gamma = γΔt)
        @test (@allocated jac(out, nothing, nothing)) < 1000
        @test out ≈ A - I / γΔt
    end
    @test W.J.A == A
end

@testset "reinit! with new parameters, $(nameof(typeof(linsolve)))" for linsolve in
    (nothing, LUFactorization(), KrylovJL_GMRES())

    op = MatrixOperator([-1.0;;]; update_func! = (A, u, k, t) -> (A .= -k * t))
    prob = ODEProblem(ODEFunction(op), [1.0], (0.0, 1.0), 1.0)
    integrator = init(
        prob, FBDF(; nlsolve = NonlinearSolveAlg(), linsolve); reltol = 1.0e-9, abstol = 1.0e-9
    )
    for k in (1.0, 2.0, 1.0)
        integrator.p = k
        reinit!(integrator)
        solve!(integrator)
        @test integrator.u[1] ≈ exp(-k / 2) rtol = 1.0e-6
    end
    @test prob.u0 == [1.0]
end

@testset "Jacobian-vector products count in stats.nf, $(nameof(typeof(nlsolve)))" for nlsolve in (
        NLNewton(), NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())),
    )
    calls = Ref(0)
    function f!(du, u, p, t)
        calls[] += 1
        for i in eachindex(u)
            left = i == firstindex(u) ? zero(eltype(u)) : u[i - 1]
            right = i == lastindex(u) ? zero(eltype(u)) : u[i + 1]
            du[i] = 100 * (left - 2u[i] + right) - u[i]^3
        end
        return nothing
    end
    prob = ODEProblem(f!, ones(16), (0.0, 1.0))
    sol = solve(prob, FBDF(; linsolve = KrylovJL_GMRES(), nlsolve))
    @test sol.stats.nf ≈ calls[] rtol = 0.05
end

# The retry after a failed stage asks for a new Jacobian, which a linear `f` never takes.
@testset "a failed stage of a linear f ends, $(nameof(typeof(nlsolve)))" for nlsolve in (
        NLNewton(), NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())),
    )
    op = MatrixOperator([-1.0;;]; update_func! = (A, u, p, t) -> (A .= t > 0.5 ? NaN : -1.0))
    prob = ODEProblem(ODEFunction(op), [1.0], (0.0, 1.0))
    sol = solve(prob, TRBDF2(; nlsolve, linsolve = LUFactorization()); maxiters = 300)
    @test !successful_retcode(sol)
end

# The inner solver's own linear solver decides whether `W` is assembled, not the outer one.
@testset "an explicit inner linear solver" begin
    A = [-2.0 1.0; 1.0 -2.0]
    f!(du, u, p, t) = mul!(du, A, u)
    Av(v, u, p, t) = A * v
    Av(w, v, u, p, t) = mul!(w, A, v)
    matrix_free = FunctionOperator(
        Av, zeros(2), zeros(2); u = ones(2), p = NullParameters(), islinear = true
    )
    gmres, lu = KrylovJL_GMRES(), LUFactorization()
    for (f, outer, inner) in (
            (ODEFunction(f!; jac_prototype = matrix_free), lu, gmres),
            (ODEFunction(MatrixOperator(A)), lu, gmres),
            (ODEFunction(MatrixOperator(A)), nothing, lu),
            (ODEFunction(MatrixOperator(A)), gmres, lu),
        )
        nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = inner, autodiff = AutoForwardDiff()))
        integ = init(ODEProblem(f, ones(2), (0.0, 1.0)), FBDF(; linsolve = outer, nlsolve))
        nlcache = integ.cache.nlsolver.cache
        @test (get_linear_cache(nlcache.cache).A isa AbstractSciMLOperator) == (inner === gmres)
        @test successful_retcode(solve!(integ))
        @test integ.u ≈ fill(exp(-1), 2) rtol = 1.0e-3
    end
end

# A line search and a trust region multiply by the transpose of `W`, and `SimpleNewtonRaphson`
# works on a matrix. The operator `W` offers neither.
@testset "operator W, $(nameof(typeof(inner))), $(nameof(alg))" for alg in (TRBDF2, FBDF),
        inner in (
            TrustRegion(autodiff = AutoForwardDiff()),
            NewtonRaphson(autodiff = AutoForwardDiff(), linesearch = BackTracking()),
            SimpleNewtonRaphson(autodiff = AutoForwardDiff()),
        )

    A = [-50.0 1.0; 1.0 -1.0]
    f!(du, u, p, t) = mul!(du, A, u)
    @testset "$fname" for (fname, f) in (
            "operator f" => ODEFunction(MatrixOperator(A)),
            "sum of operators" => ODEFunction(MatrixOperator(A / 2) + MatrixOperator(A / 2)),
            "operator jac_prototype" => ODEFunction(f!; jac_prototype = MatrixOperator(A)),
        )
        prob = ODEProblem(f, [1.0, 1.0], (0.0, 1.0))
        sol = solve(
            prob, alg(; nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-6, abstol = 1.0e-9
        )
        @test successful_retcode(sol)
        @test sol.u[end] ≈ exp(A) * [1.0, 1.0] rtol = 2.0e-4
    end
end
