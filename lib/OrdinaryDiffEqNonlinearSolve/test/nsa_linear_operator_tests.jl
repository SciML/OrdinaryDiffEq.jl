using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqDifferentiation: update_W!
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, NLNewton, initialize!
using NonlinearSolve: NewtonRaphson
using ADTypes: AutoForwardDiff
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
