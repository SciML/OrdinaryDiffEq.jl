using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqDifferentiation: update_W!
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, NLNewton, initialize!
using JLArrays, SparseArrays
using LineSearch: BackTracking, GoldenSection, LiFukushimaLineSearch, NoLineSearch, RobustNonMonotoneLineSearch
using NonlinearSolve: LevenbergMarquardt, NewtonRaphson, PseudoTransient, RobustMultiNewton,
    SimpleNewtonRaphson, TrustRegion, TrustRegionSubproblem
using ADTypes: AutoFiniteDiff, AutoForwardDiff
using LinearAlgebra, Test
using LinearSolve: KrylovJL_GMRES, LHLFactorization, LUFactorization
using NonlinearSolveBase: get_linear_cache
using SciMLBase: ODEFunction, ODEProblem, NullParameters, init, reinit!, solve, solve!, step!,
    successful_retcode
using SciMLBase.SciMLOperators: AbstractSciMLOperator, FunctionOperator, MatrixOperator,
    jacobian_stale, update_coefficients!

# A linear operator `f` gives an operator `W`, which the default linear solver hands to GMRES
# when it is small and dense. Its right-hand side is the stage residual, so an absolute tolerance
# would end the linear solve with a zero increment before the stage is solved.
@testset "linear operator f, $(nameof(alg)), $(nameof(typeof(linsolve)))" for alg in (FBDF, KenCarp4),
        linsolve in (nothing, LUFactorization())

    A = [-50.0 1.0; 1.0 -1.0]
    mass_matrix = Diagonal([2.0, 1.0])
    u0 = [1.0, 1.0]
    prob = ODEProblem(ODEFunction(MatrixOperator(A); mass_matrix), u0, (0.0, 1.0))
    ref, sol = map((NLNewton(), NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())))) do nlsolve
        solve(prob, alg(; nlsolve, linsolve); reltol = 1.0e-6, abstol = 1.0e-9, maxiters = 2000)
    end
    @test successful_retcode(sol)
    @test sol.stats.naccept ≈ ref.stats.naccept rtol = 0.1
    @test sol.stats.nnonlinconvfail == 0
    @test sol.u[end] ≈ exp(mass_matrix \ A) * u0 rtol = 2.0e-4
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

# A linear solver may keep its reduction of the Jacobian for as long as the operator is constant.
@testset "a $name operator" for (name, scale) in (
        ("constant", nothing), ("time-dependent", t -> 1 + 1000t^2),
    )
    A = [i == j ? -2.0 : 0.5 / (1 + abs(i - j))^2 for i in 1:40, j in 1:40]
    op = scale === nothing ? MatrixOperator(A) :
        MatrixOperator(copy(A); update_func! = (M, u, p, t) -> (M .= scale(t) .* A; nothing))
    prob = ODEProblem(ODEFunction(op), ones(40), (0.0, 1.0))
    alg = ImplicitEuler(linsolve = LHLFactorization(), nlsolve = NonlinearSolveAlg())
    integrator = init(prob, alg; dt = 0.1, adaptive = false)
    step!(integrator)
    nlsolver = integrator.cache.nlsolver
    (; W) = nlsolver.cache
    @test !jacobian_stale(W)
    integrator.dt = 0.05
    initialize!(nlsolver, integrator)
    update_W!(nlsolver, integrator, nlsolver.cache, 0.05, false)
    @test W.gamma == 0.05
    @test jacobian_stale(W) == (scale !== nothing)
    for linsolve in (nothing, LHLFactorization())
        sol = solve(
            prob, FBDF(; linsolve, nlsolve = NonlinearSolveAlg()); reltol = 1.0e-6, abstol = 1.0e-8
        )
        @test successful_retcode(sol)
        @test sol.stats.nnonlinconvfail == 0
        @test sol.u[end] ≈ exp((scale === nothing ? 1 : 1 + 1000 / 3) * A) * ones(40) atol = 1.0e-4
    end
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
    (nothing, LUFactorization())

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
    # A matrix-free `W` cannot be assembled; NonlinearSolve says so.
    nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = lu, autodiff = AutoForwardDiff()))
    @test_throws ArgumentError solve(
        ODEProblem(f!, ones(2), (0.0, 1.0)), FBDF(; linsolve = gmres, nlsolve)
    )
end

# `TrustRegion` keeps an operator `W` (relying on `w_linear_cache` for `smooth_est`), while
# line-search, simple, and default-linsolve damped solvers assemble convertible operator `W`.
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

@testset "operator W stays matrix-free for Krylov trust-region, NoLineSearch, and sparse TrustRegion" begin
    A = [-50.0 2.0; -1.0 -1.0]
    f!(du, u, p, t) = mul!(du, A, u)
    u0 = [1.0, 1.0]
    prob_op = ODEProblem(ODEFunction(MatrixOperator(A)), u0, (0.0, 1.0))
    prob_jac = ODEProblem(ODEFunction(f!; jac_prototype = MatrixOperator(A)), u0, (0.0, 1.0))
    ref = solve(prob_op, FBDF(); reltol = 1.0e-10, abstol = 1.0e-12)

    for prob in (prob_op, prob_jac),
            inner in (
                TrustRegion(linsolve = KrylovJL_GMRES(), autodiff = AutoForwardDiff()),
                NewtonRaphson(
                    linsolve = KrylovJL_GMRES(), linesearch = NoLineSearch(),
                    autodiff = AutoForwardDiff()
                ),
            )
        sol = solve(prob, FBDF(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-6, abstol = 1.0e-9)
        @test successful_retcode(sol)
        @test isapprox(sol.u[end], ref.u[end]; rtol = 2.0e-4)
    end

    # NoLineSearch keeps an operator W.
    integ = init(
        prob_op,
        FBDF(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(linesearch = NoLineSearch(), autodiff = AutoForwardDiff())
            )
        )
    )
    @test get_linear_cache(integ.cache.nlsolver.cache.cache).A isa AbstractSciMLOperator

    # GPU/JLArray TrustRegion with KrylovJL_GMRES stays matrix-free without scalar indexing.
    JLArrays.allowscalar(false)
    try
        jprob = ODEProblem(ODEFunction(MatrixOperator(jl(Float32.(A)))), jl(Float32.(u0)), (0.0f0, 1.0f0))
        jsol = solve(
            jprob,
            FBDF(
                nlsolve = NonlinearSolveAlg(
                    TrustRegion(linsolve = KrylovJL_GMRES(), autodiff = AutoForwardDiff())
                )
            );
            reltol = 1.0f-4, abstol = 1.0f-6
        )
        @test successful_retcode(jsol)
        @test isapprox(Array(jsol.u[end]), Float32.(ref.u[end]); rtol = 2.0e-2)
    finally
        JLArrays.allowscalar(true)
    end

    # Fixed-step ImplicitEuler + TrustRegion on a sparse MatrixOperator succeeds.
    As = sparse([-50.0 1.0 0.0; 1.0 -10.0 1.0; 0.0 1.0 -1.0])
    sprob = ODEProblem(ODEFunction(MatrixOperator(As)), ones(3), (0.0, 1.0))
    sref = solve(sprob, ImplicitEuler(); dt = 0.01, adaptive = false)
    ssol = solve(
        sprob,
        ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AutoForwardDiff())));
        dt = 0.01, adaptive = false
    )
    @test successful_retcode(ssol)
    @test isapprox(ssol.u[end], sref.u[end]; rtol = 1.0e-2)

    # PseudoTransient assembles the operator W instead of throwing copyto!.
    psol = solve(
        prob_op,
        FBDF(nlsolve = NonlinearSolveAlg(PseudoTransient(autodiff = AutoForwardDiff())));
        reltol = 1.0e-6, abstol = 1.0e-9
    )
    @test successful_retcode(psol)
    @test isapprox(psol.u[end], ref.u[end]; rtol = 2.0e-4)

    # TRBDF2 + LevenbergMarquardt(disable_geodesic = true) does not feed its 2n×n cache to smooth_est.
    lmsol = solve(
        prob_op,
        TRBDF2(
            nlsolve = NonlinearSolveAlg(
                LevenbergMarquardt(disable_geodesic = true, autodiff = AutoForwardDiff())
            )
        );
        reltol = 1.0e-6, abstol = 1.0e-9
    )
    @test successful_retcode(lmsol)
    @test isapprox(lmsol.u[end], ref.u[end]; rtol = 2.0e-4)
end

@testset "Krylov PseudoTransient, RobustMultiNewton, BT+GMRES, and Dogleg+LU on operator W" begin
    A = [-50.0 2.0; -1.0 -1.0]
    f!(du, u, p, t) = mul!(du, A, u)
    u0 = [1.0, 1.0]
    prob_op = ODEProblem(ODEFunction(MatrixOperator(A)), u0, (0.0, 1.0))
    ref = solve(prob_op, FBDF(); reltol = 1.0e-10, abstol = 1.0e-12)

    for alg in (FBDF, TRBDF2),
            inner in (
                PseudoTransient(linsolve = KrylovJL_GMRES(), autodiff = AutoForwardDiff()),
                RobustMultiNewton(linsolve = KrylovJL_GMRES(), autodiff = AutoForwardDiff()),
            )
        sol = solve(prob_op, alg(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-6, abstol = 1.0e-9)
        @test successful_retcode(sol)
        @test isapprox(sol.u[end], ref.u[end]; rtol = 2.0e-4)
    end

    # PseudoTransient + Krylov + AutoFiniteDiff keeps operator W instead of running FD JVPs.
    calls = Ref(0)
    f_cnt!(du, u, p, t) = (calls[] += 1; mul!(du, A, u))
    p_cnt = ODEProblem(ODEFunction(f_cnt!; jac_prototype = MatrixOperator(A)), u0, (0.0, 1.0))
    integ_pt = init(
        p_cnt,
        FBDF(
            nlsolve = NonlinearSolveAlg(
                PseudoTransient(linsolve = KrylovJL_GMRES(), autodiff = AutoFiniteDiff())
            )
        );
        reltol = 1.0e-6, abstol = 1.0e-9
    )
    @test get_linear_cache(integ_pt.cache.nlsolver.cache.cache).A isa AbstractSciMLOperator
    sol_pt = solve!(integ_pt)
    @test successful_retcode(sol_pt)
    @test isapprox(sol_pt.u[end], ref.u[end]; rtol = 2.0e-4)

    # JLArray (allowscalar(false)) stays matrix-free for Krylov PseudoTransient and RobustMultiNewton.
    JLArrays.allowscalar(false)
    try
        jprob = ODEProblem(ODEFunction(MatrixOperator(jl(Float32.(A)))), jl(Float32.(u0)), (0.0f0, 1.0f0))
        for inner in (
                PseudoTransient(linsolve = KrylovJL_GMRES(), autodiff = AutoForwardDiff()),
                RobustMultiNewton(linsolve = KrylovJL_GMRES(), autodiff = AutoForwardDiff()),
            )
            jsol = solve(
                jprob, FBDF(nlsolve = NonlinearSolveAlg(inner));
                reltol = 1.0f-4, abstol = 1.0f-6
            )
            @test successful_retcode(jsol)
            @test isapprox(Array(jsol.u[end]), Float32.(ref.u[end]); rtol = 2.0e-2)
        end
    finally
        JLArrays.allowscalar(true)
    end

    # Assembled W with Krylov line search uses WReuseJac (concrete_jac = Val(true)), and Dogleg
    # exposes newton_descent.linsolve so LUFactorization assembles W.
    for inner in (
            NewtonRaphson(
                linesearch = BackTracking(), linsolve = KrylovJL_GMRES(),
                autodiff = AutoForwardDiff()
            ),
            TrustRegion(
                subproblem = TrustRegionSubproblem.Dogleg, linsolve = LUFactorization(),
                autodiff = AutoForwardDiff()
            ),
        )
        sol = solve(prob_op, FBDF(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-6, abstol = 1.0e-9)
        @test successful_retcode(sol)
        @test isapprox(sol.u[end], ref.u[end]; rtol = 2.0e-4)
    end
end

@testset "operator W stays matrix-free for derivative-free line searches and assembles for LM no-geodesic" begin
    A = [-50.0 2.0; -1.0 -1.0]
    u0 = [1.0, 1.0]
    prob_op = ODEProblem(ODEFunction(MatrixOperator(A)), u0, (0.0, 1.0))
    ref = solve(prob_op, FBDF(nlsolve = NLNewton()); reltol = 1.0e-6, abstol = 1.0e-9)

    # LevenbergMarquardt(disable_geodesic = true) sets concrete_jac = Val(true), so it must
    # assemble W even though it uses DampedNewtonDescent with a Krylov linear solver.
    lm_ng = LevenbergMarquardt(
        disable_geodesic = true, linsolve = KrylovJL_GMRES(), autodiff = AutoForwardDiff()
    )
    sol_lm = solve(prob_op, FBDF(nlsolve = NonlinearSolveAlg(lm_ng)); reltol = 1.0e-6, abstol = 1.0e-9)
    @test successful_retcode(sol_lm)
    @test isapprox(sol_lm.u[end], ref.u[end]; rtol = 2.0e-4)

    # Derivative-free line searches do not build a derivative operator and must stay matrix-free.
    for ls in (LiFukushimaLineSearch(), RobustNonMonotoneLineSearch(), GoldenSection())
        inner = NewtonRaphson(linesearch = ls, linsolve = KrylovJL_GMRES(), autodiff = AutoForwardDiff())
        integ = init(prob_op, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner)); dt = 0.05, adaptive = false)
        lc = get_linear_cache(integ.cache.nlsolver.cache.cache)
        @test lc.A isa AbstractSciMLOperator
    end

    # Float32 Diagonal MatrixOperator with LiFukushimaLineSearch + KrylovJL_GMRES succeeds on
    # CPU and JLArray without scalar indexing when W stays matrix-free.
    d = Float32.(-collect(1.0:20.0))
    inner_lf = NewtonRaphson(
        linesearch = LiFukushimaLineSearch(), linsolve = KrylovJL_GMRES(), autodiff = AutoForwardDiff()
    )
    prob_f32 = ODEProblem(ODEFunction(MatrixOperator(Diagonal(d))), ones(Float32, 20), (0.0f0, 0.1f0))
    sol_f32 = solve(prob_f32, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner_lf)); dt = 0.05f0, adaptive = false)
    @test successful_retcode(sol_f32)

    JLArrays.allowscalar(false)
    try
        jprob_f32 = ODEProblem(
            ODEFunction(MatrixOperator(Diagonal(jl(d)))), jl(ones(Float32, 20)), (0.0f0, 0.1f0)
        )
        jsol_f32 = solve(jprob_f32, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner_lf)); dt = 0.05f0, adaptive = false)
        @test successful_retcode(jsol_f32)
        @test isapprox(Array(jsol_f32.u[end]), sol_f32.u[end]; rtol = 1.0f-5)
    finally
        JLArrays.allowscalar(true)
    end
end
