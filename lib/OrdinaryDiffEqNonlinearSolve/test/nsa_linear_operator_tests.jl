using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqDifferentiation: do_newJW, update_W!
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, NLNewton, initialize!
using NonlinearSolve: NewtonRaphson
using ADTypes: AutoForwardDiff
using LinearAlgebra, Test
using LinearSolve: KrylovJL_GMRES, LHLFactorization, LUFactorization
using NonlinearSolveBase: get_linear_cache
using SciMLBase: DiscreteCallback, ODEFunction, ODEProblem, NullParameters, init, reinit!,
    solve, solve!, step!, successful_retcode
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

# `W` has to follow an operator that moves with `t` although `γΔt` stays the same.
@testset "a time-dependent operator at fixed steps, $(nameof(alg)), $(nameof(typeof(nlsolve)))" for
    alg in (ImplicitEuler, TRBDF2, ABDF2), nlsolve in (NLNewton(), NonlinearSolveAlg())

    a(t) = [-1.0 - 1000t^2 0.5; 0.0 -1.0 - 50t]
    op = MatrixOperator(a(0.0); update_func! = (M, u, p, t) -> copyto!(M, a(t)))
    f!(du, u, p, t) = mul!(du, a(t), u)
    linsolve = LUFactorization()
    ref, sol = map((f!, op)) do f
        prob = ODEProblem(ODEFunction(f), [1.0, 1.0], (0.0, 2.0))
        solve(prob, alg(; nlsolve, linsolve); dt = 0.02, adaptive = false)
    end
    @test successful_retcode(sol)
    @test sol.u ≈ ref.u rtol = 1.0e-3
end

# A linear solver may keep its reduction of the Jacobian for as long as the operator is constant.
@testset "a $name operator, $(nameof(typeof(nlsolve)))" for nlsolve in (
            NLNewton(), NonlinearSolveAlg(),
        ), (name, scale) in (
            ("constant", nothing), ("time-dependent", t -> 1 + 1000t^2),
        )
    A = [i == j ? -2.0 : 0.5 / (1 + abs(i - j))^2 for i in 1:40, j in 1:40]
    op = scale === nothing ? MatrixOperator(A) :
        MatrixOperator(copy(A); update_func! = (M, u, p, t) -> (M .= scale(t) .* A; nothing))
    prob = ODEProblem(ODEFunction(op), ones(40), (0.0, 1.0))
    alg = ImplicitEuler(; linsolve = LHLFactorization(), nlsolve)
    integrator = init(prob, alg; dt = 0.1, adaptive = false)
    # Two steps move past `do_newJW`'s `iter <= 1` initial Jacobian refresh.
    step!(integrator)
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
        sol = solve(prob, FBDF(; linsolve, nlsolve); reltol = 1.0e-6, abstol = 1.0e-8)
        @test successful_retcode(sol)
        @test sol.stats.nnonlinconvfail == 0
        @test sol.u[end] ≈ exp((scale === nothing ? 1 : 1 + 1000 / 3) * A) * ones(40) atol = 1.0e-4
    end
end

# A constant operator belongs to the user, who may still change it in a callback.
@testset "a callback changes the operator, $(nameof(typeof(nlsolve))), adaptive = $adaptive" for nlsolve in (
            NLNewton(), NonlinearSolveAlg(),
        ), adaptive in (true, false)

    A = [i == j ? -2.0 : 0.5 / (1 + abs(i - j))^2 for i in 1:40, j in 1:40]
    op = MatrixOperator(copy(A))
    speed_up = DiscreteCallback((u, t, integrator) -> t == 0.5, integrator -> (op.A .*= 1000; nothing))
    sol = solve(
        ODEProblem(ODEFunction(op), ones(40), (0.0, 1.0)), TRBDF2(; linsolve = LHLFactorization(), nlsolve);
        callback = speed_up, tstops = [0.5], reltol = 1.0e-6, abstol = 1.0e-8, dt = 0.01, adaptive
    )
    @test successful_retcode(sol)
    @test sol.stats.nnonlinconvfail == 0
    @test norm(sol.u[end]) < 1.0e-4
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


@testset "constant MatrixOperator refreshes LHLFactorization after reinit!" begin
    A = [i == j ? -2.0 : 0.5 / (1 + abs(i - j))^2 for i in 1:20, j in 1:20]
    op = MatrixOperator(copy(A))
    prob = ODEProblem(ODEFunction(op), ones(20), (0.0, 1.0))
    alg = ImplicitEuler(linsolve = LHLFactorization(), nlsolve = NLNewton())
    integ = init(prob, alg; dt = 0.1, adaptive = false)
    solve!(integ)
    op.A .*= 10.0
    reinit!(integ)
    solve!(integ)
    ref = solve(
        ODEProblem(ODEFunction(MatrixOperator(10.0 .* A)), ones(20), (0.0, 1.0)),
        alg; dt = 0.1, adaptive = false
    )
    @test successful_retcode(integ.sol)
    @test integ.u ≈ ref.u[end] rtol = 1.0e-12
end

@testset "CompositeAlgorithm reinit! refreshes mutated constant MatrixOperator with LHL" begin
    A = [-2.0 0.5; 0.5 -3.0]
    A2 = 20.0 .* A
    choice_fun(integ) = integ.iter < 2 ? 1 : 2
    for nlsolve in (NLNewton(), NonlinearSolveAlg())
        op = MatrixOperator(copy(A))
        prob = ODEProblem(ODEFunction(op), [1.0, 2.0], (0.0, 1.0))
        alg = OrdinaryDiffEqCore.CompositeAlgorithm(
            (ImplicitEuler(), ImplicitEuler(; linsolve = LHLFactorization(), nlsolve)), choice_fun
        )
        integ = init(prob, alg; dt = 0.1, adaptive = false)
        solve!(integ)
        copyto!(op.A, A2)
        reinit!(integ)
        solve!(integ)

        ref_alg = OrdinaryDiffEqCore.CompositeAlgorithm(
            (ImplicitEuler(), ImplicitEuler(; linsolve = LHLFactorization(), nlsolve)), choice_fun
        )
        ref = solve(
            ODEProblem(ODEFunction(MatrixOperator(copy(A2))), [1.0, 2.0], (0.0, 1.0)),
            ref_alg; dt = 0.1, adaptive = false
        )
        @test successful_retcode(integ.sol)
        @test norm(integ.u - ref.u[end]) / norm(ref.u[end]) < 1.0e-10
    end
end

@testset "CompositeAlgorithm refreshes constant MatrixOperator with LHL after callback in other member" begin
    n = 10
    B1 = Matrix(Diagonal(vcat([-0.1], fill(-1.0, n - 1))))
    H = [i == j ? -1.0 : 0.3 / (1 + abs(i - j)) for i in 1:n, j in 1:n]
    Q = Matrix(qr(H).Q)
    B2 = Q * Diagonal(vcat([-0.1], fill(-1000.0, n - 1))) * Q'
    exact_ad = exp(1.5 * B2) * exp(0.5 * B1) * ones(n)
    cf_ad(integ) = (integ.t < 0.1 || integ.t >= 0.6) ? 2 : 1

    for stiff_alg in (FBDF, TRBDF2), nlsolve in (NLNewton(), NonlinearSolveAlg())
        op = MatrixOperator(copy(B1))
        cb = DiscreteCallback((u, t, i) -> t == 0.5, i -> (copyto!(op.A, B2); nothing))
        alg = OrdinaryDiffEqCore.CompositeAlgorithm(
            (ImplicitEuler(), stiff_alg(; linsolve = LHLFactorization(), nlsolve)), cf_ad
        )
        sol = solve(
            ODEProblem(ODEFunction(op), ones(n), (0.0, 2.0)), alg;
            callback = cb, tstops = [0.1, 0.5, 0.6], reltol = 1.0e-6, abstol = 1.0e-8
        )
        @test successful_retcode(sol)
        @test norm(sol.u[end] - exact_ad) / norm(exact_ad) < 1.0e-3
        @test sol.stats.nnonlinconvfail == 0
    end

    # Fixed-step switch-back after a callback mutated `op.A` during phase 1.
    A1 = [-2.0 0.5; 0.5 -3.0]
    A2 = 20.0 .* A1
    cf_fix(integ) = (integ.t < 0.2 || integ.t >= 0.6) ? 2 : 1
    for nlsolve in (NLNewton(), NonlinearSolveAlg())
        op_ref = MatrixOperator(copy(A1))
        cb_ref = DiscreteCallback((u, t, i) -> t == 0.4, i -> (copyto!(op_ref.A, A2); nothing))
        ref_alg = OrdinaryDiffEqCore.CompositeAlgorithm(
            (ImplicitEuler(), ImplicitEuler(; linsolve = LUFactorization())), cf_fix
        )
        ref = solve(
            ODEProblem(ODEFunction(op_ref), [1.0, 2.0], (0.0, 1.0)), ref_alg;
            callback = cb_ref, tstops = [0.2, 0.4, 0.6], dt = 0.1, adaptive = false
        )

        op = MatrixOperator(copy(A1))
        cb = DiscreteCallback((u, t, i) -> t == 0.4, i -> (copyto!(op.A, A2); nothing))
        alg = OrdinaryDiffEqCore.CompositeAlgorithm(
            (ImplicitEuler(), ImplicitEuler(; linsolve = LHLFactorization(), nlsolve)), cf_fix
        )
        sol = solve(
            ODEProblem(ODEFunction(op), [1.0, 2.0], (0.0, 1.0)), alg;
            callback = cb, tstops = [0.2, 0.4, 0.6], dt = 0.1, adaptive = false
        )
        @test successful_retcode(sol)
        @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-10
        @test sol.stats.nnonlinconvfail == 0
    end
end

@testset "time-dependent MatrixOperator refreshes between TRBDF2 stages" begin
    a(t) = [-1 - 1000max(t - 1, 0)^12;;]
    for nlsolve in (NonlinearSolveAlg(NewtonRaphson()), NLNewton())
        op = MatrixOperator(a(0.0); update_func! = (M, u, p, t) -> copyto!(M, a(t)))
        sol = solve(
            ODEProblem(ODEFunction(op), [1.0], (0.0, 2.0)),
            TRBDF2(; nlsolve, linsolve = LUFactorization()); dt = 1.0, adaptive = false
        )
        @test successful_retcode(sol)
        @test sol.t[end] == 2.0
        @test sol.stats.nw == 4
    end
end

@testset "CompositeAlgorithm without switches reuses constant MatrixOperator" begin
    A = [-2.0 0.5; 0.5 -3.0]
    op = MatrixOperator(copy(A))
    inner = ImplicitEuler(;
        nlsolve = NonlinearSolveAlg(NewtonRaphson()), linsolve = LHLFactorization()
    )
    alg = OrdinaryDiffEqCore.CompositeAlgorithm((inner, ImplicitEuler()), _ -> 1)
    integ = init(
        ODEProblem(ODEFunction(op), [1.0, 2.0], (0.0, 1.0)), alg;
        dt = 0.1, adaptive = false
    )
    step!(integ)
    step!(integ)
    new_jac, _ = do_newJW(
        integ, integ.alg, integ.cache.caches[1].nlsolver, false
    )
    @test !new_jac
end

@testset "always_new ImplicitMidpoint evaluates Jacobian at stage time" begin
    g(u, p, t) = (-2 + 4t) .* u
    g!(du, u, p, t) = (du .= g(u, p, t); nothing)
    gj(u, p, t) = [-2 + 4t;;]
    gj!(J, u, p, t) = (J[1, 1] = -2 + 4t; nothing)
    for iip in (true, false)
        prob = ODEProblem(
            ODEFunction{iip}(iip ? g! : g; jac = iip ? gj! : gj), [1.0], (0.0, 1.0)
        )
        alg = ImplicitMidpoint(;
            nlsolve = NonlinearSolveAlg(NewtonRaphson(); always_new = true),
            linsolve = LUFactorization()
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false)
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test sol.u[end] ≈ [1.0]
    end
end

@testset "Rosenbrock LHLFactorization refreshes after composite switch" begin
    for method in (Rodas4,)
        op_ref = MatrixOperator([-2.0 0.5; 0.5 -3.0])
        cb_ref = DiscreteCallback((u, t, i) -> t == 0.4, i -> (op_ref.A .*= 20; nothing))
        alg_ref = OrdinaryDiffEqCore.CompositeAlgorithm(
            (ImplicitEuler(), method(linsolve = LUFactorization())),
            i -> (i.t < 0.2 || i.t >= 0.6) ? 2 : 1,
        )
        ref = solve(
            ODEProblem(ODEFunction(op_ref), [1.0, 2.0], (0.0, 1.0)), alg_ref;
            callback = cb_ref, tstops = [0.2, 0.4, 0.6], dt = 0.1, adaptive = false,
        )

        op = MatrixOperator([-2.0 0.5; 0.5 -3.0])
        cb = DiscreteCallback((u, t, i) -> t == 0.4, i -> (op.A .*= 20; nothing))
        alg = OrdinaryDiffEqCore.CompositeAlgorithm(
            (ImplicitEuler(), method(linsolve = LHLFactorization())),
            i -> (i.t < 0.2 || i.t >= 0.6) ? 2 : 1,
        )
        sol = solve(
            ODEProblem(ODEFunction(op), [1.0, 2.0], (0.0, 1.0)), alg;
            callback = cb, tstops = [0.2, 0.4, 0.6], dt = 0.1, adaptive = false,
        )
        @test successful_retcode(sol)
        @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-10
    end
end


@testset "constant linear operator with varying mass matrix refreshes W" begin
    M = MatrixOperator([1.0;;]; update_func! = (A, u, p, t) -> (A[1, 1] = exp(-5t)))
    f_mm = ODEFunction{true}(MatrixOperator([-1.0;;]); mass_matrix = M)
    alg_mm = ImplicitEuler(
        nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())),
        linsolve = LUFactorization(),
    )
    sol_mm = solve(ODEProblem(f_mm, [1.0], (0.0, 0.1)), alg_mm; dt = 0.01, adaptive = false)
    @test successful_retcode(sol_mm)
    @test sol_mm.stats.nw == 10
end

@testset "convertible mass operator without linear indexing assembles cleanly" begin
    using OrdinaryDiffEqCore: ArrayInterface
    import SciMLBase.SciMLOperators: isconvertible

    struct _ProductMass <: AbstractSciMLOperator{Float64}
        A::Matrix{Float64}
    end
    Base.size(M::_ProductMass) = size(M.A)
    Base.axes(M::_ProductMass) = axes(M.A)
    Base.iterate(M::_ProductMass, args...) = iterate(M.A, args...)
    Base.getindex(M::_ProductMass, i::Int, j::Int) = M.A[i, j]
    Base.getindex(::_ProductMass, ::Int) = error("mass operator forbids linear indexing")
    Base.convert(::Type{AbstractMatrix}, M::_ProductMass) = M.A
    Base.:-(M::_ProductMass) = -M.A
    isconvertible(::_ProductMass) = true
    ArrayInterface.issingular(M::_ProductMass) = ArrayInterface.issingular(M.A)
    LinearAlgebra.mul!(y::AbstractVector, M::_ProductMass, x::AbstractVector) = mul!(y, M.A, x)

    M = _ProductMass([2.0 0.0; 0.0 3.0])
    f_pm = ODEFunction(MatrixOperator([-2.0 1.0; 1.0 -2.0]); mass_matrix = M)
    alg_pm = ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = (\))))
    sol_pm = solve(ODEProblem(f_pm, ones(2), (0.0, 0.1)), alg_pm; dt = 0.1, adaptive = false)
    @test successful_retcode(sol_pm)
    @test sol_pm.u[end] ≈ [0.9530583214793741, 0.9672830725462305] atol = 1.0e-12
end

@testset "ScalarOperator with explicit backslash stays on scalar path" begin
    using SciMLOperators: ScalarOperator
    prob_sc = ODEProblem(ODEFunction{true}(ScalarOperator(-2.0)), ones(2), (0.0, 0.5))
    alg_sc = ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = (\))))
    sol_sc = solve(prob_sc, alg_sc; dt = 0.125, adaptive = false)
    @test successful_retcode(sol_sc)
    @test sol_sc.u[end] ≈ [0.4096, 0.4096]
end

@testset "WReuseJac handles AbstractMatrix mass matrix without linear indexing" begin
    struct _CartesianMass <: AbstractMatrix{Float64}
        A::Matrix{Float64}
    end
    Base.size(M::_CartesianMass) = size(M.A)
    Base.getindex(M::_CartesianMass, i::Int, j::Int) = M.A[i, j]
    Base.getindex(::_CartesianMass, ::Int) = error("CartesianMass forbids linear indexing")
    Base.:-(M::_CartesianMass) = -M.A
    ArrayInterface.issingular(M::_CartesianMass) = ArrayInterface.issingular(M.A)
    LinearAlgebra.mul!(y::AbstractVector, M::_CartesianMass, x::AbstractVector) = mul!(y, M.A, x)

    M_mat = [2.0 0.0; 0.0 3.0]
    A_mat = [-2.0 1.0; 1.0 -2.0]
    f_cm = ODEFunction(MatrixOperator(A_mat); mass_matrix = _CartesianMass(M_mat))
    alg_cm = ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = (\))))
    sol_cm = solve(ODEProblem(f_cm, ones(2), (0.0, 0.1)), alg_cm; dt = 0.1, adaptive = false)
    @test sol_cm.retcode == SciMLBase.ReturnCode.Success
    @test sol_cm.u[end] ≈ (M_mat - 0.1 * A_mat) \ (M_mat * ones(2))
end

@testset "WReuseJac handles Unsigned mass matrix without negation wraparound" begin
    A = [-2.0 1.0; 1.0 -2.0]
    f = ODEFunction(MatrixOperator(A); mass_matrix = UInt[1 0; 0 1])
    prob = ODEProblem(f, ones(2), (0.0, 0.1))
    for ls in (LUFactorization(), (\))
        alg = ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls)))
        sol = solve(prob, alg; dt = 0.1, adaptive = false)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end] ≈ [10 / 11, 10 / 11]
    end
end
