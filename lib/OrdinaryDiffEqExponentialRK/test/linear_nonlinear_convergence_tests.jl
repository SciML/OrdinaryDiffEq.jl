using OrdinaryDiffEqExponentialRK, Test, DiffEqDevTools, Random, LinearAlgebra, LinearSolve
using OrdinaryDiffEqVerner, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqCore: alg_order
using OrdinaryDiffEqExponentialRK: expRK_operators, phi
using ADTypes: AutoForwardDiff
using DiffEqBase: OrdinaryDiffEqTag
using SciMLBase: successful_retcode
using SciMLOperators: SciMLOperators, AbstractSciMLOperator, MatrixOperator,
    ScalarOperator, FunctionOperator, DiagonalOperator, cache_operator, has_concretization

@testset "Caching Out-of-place" begin
    println("Caching Out-of-place")
    μ = 1.01
    linnonlin_f2 = (u, p, t) -> μ * u
    linnonlin_f1 = ScalarOperator(μ)
    linnonlin_fun = SplitFunction(
        linnonlin_f1, linnonlin_f2;
        analytic = (u0, p, t) -> u0 .* exp.(2μ * t)
    )
    prob = SplitODEProblem(linnonlin_fun, 1 / 2, (0.0, 1.0))

    Random.seed!(100)
    dts = 1 ./ 2 .^ (7:-1:4) #14->7 good plot
    for Alg in [
            LawsonEuler,
            NorsettEuler,
            ETDRK2,
            ETDRK3,
            ETDRK4,
            HochOst4,
            Friedli,
            ERK32ZB,
            ERK43ZB,
            ETD2,
            KenCarp3,
            CFNLIRK3,
        ]
        sim = test_convergence(dts, prob, Alg())
        @test sim.𝒪est[:l2] ≈ alg_order(Alg()) atol = 0.2
    end

    # Use larger steps so the sixth-order errors stay above roundoff.
    sim = test_convergence(1 ./ 2 .^ (5:-1:2), prob, ExpRK6s16())
    @test sim.𝒪est[:l2] ≈ 6 atol = 0.2

    # Dense test
    sim = test_convergence(dts, prob, ETDRK4(), dense_errors = true)
    @test abs(sim.𝒪est[:l2] - 4) < 0.2
end

@testset "Caching Inplace" begin
    println("Caching Inplace")
    μ = 1.01
    u0 = rand(2)
    A = [2.0 -1.0; -1.0 2.0]
    linnonlin_f1 = MatrixOperator(A)
    linnonlin_f2 = (du, u, p, t) -> du .= μ .* u
    linnonlin_fun_iip = SplitFunction(
        linnonlin_f1, linnonlin_f2;
        analytic = (u0, p, t) -> exp((A + μ * I) * t) * u0
    )
    prob = SplitODEProblem(linnonlin_fun_iip, u0, (0.0, 1.0))

    dts = 1 ./ 2 .^ (8:-1:4)
    for Alg in [
            LawsonEuler(),
            NorsettEuler(),
            ETDRK2(),
            ETDRK3(),
            ETDRK4(),
            HochOst4(),
            Friedli(),
            ERK32ZB(),
            ERK43ZB(),
            ETD2(),
        ]
        sim = test_convergence(dts, prob, Alg)
        @test sim.𝒪est[:l2] ≈ alg_order(Alg) atol = 0.15
    end

    sim = test_convergence(1 ./ 2 .^ (5:-1:2), prob, ExpRK6s16())
    @test sim.𝒪est[:l2] ≈ 6 atol = 0.15

    dts = 1 ./ 2 .^ (13:-1:9)
    Alg = KenCarp3(linsolve = LinearSolve.KrylovJL_GMRES())
    sim = test_convergence(dts, prob, Alg, reltol = 1.0e-16)
    @test sim.𝒪est[:l2] ≈ alg_order(Alg) atol = 0.5

    dts = 1 ./ 2 .^ (8:-1:4)
    sim = test_convergence(dts, prob, ETDRK4(), dense_errors = true)
    @test sim.𝒪est[:l2] ≈ 4 atol = 0.1
    @test sim.𝒪est[:L2] ≈ 4 atol = 0.1
end

@testset "ExpRK6s16 reaction-diffusion convergence" begin
    n = 32
    x = (1:n) ./ (n + 1)
    dx = inv(n + 1)
    A = diagm(
        -1 => fill(inv(dx^2), n - 1), 0 => fill(-2inv(dx^2), n),
        1 => fill(inv(dx^2), n - 1),
    )
    exact(t) = x .* (1 .- x) .* exp(t)
    source(t) = exact(t) - A * exact(t) .- inv.(1 .+ exact(t) .^ 2)
    f2 = (u, p, t) -> inv.(1 .+ u .^ 2) .+ source(t)
    prob = SplitODEProblem(SplitFunction(MatrixOperator(A), f2), exact(0), (0.0, 1.0))

    # The endpoint error at dt = 1/32 is near Float64 roundoff and its order is BLAS-kernel sensitive.
    dts = 1 ./ 2 .^ (1:4)
    errors = map(dts) do dt
        sol = solve(prob, ExpRK6s16(); dt, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        norm(sol.u[end] - exact(1))
    end
    orders = log2.(errors[1:(end - 1)] ./ errors[2:end])
    @test all(orders .> 5.4)
end

struct ExpRKConvertibleOperator{T, F} <: AbstractSciMLOperator{T}
    matrix::Matrix{T}
    trait::F
end

Base.size(L::ExpRKConvertibleOperator) = size(L.matrix)
Base.size(L::ExpRKConvertibleOperator, d::Integer) = size(L.matrix, d)
Base.convert(::Type{AbstractMatrix}, L::ExpRKConvertibleOperator) = L.matrix
Base.:*(L::ExpRKConvertibleOperator, u::AbstractVector) = L.matrix * u
(L::ExpRKConvertibleOperator)(u, p, t) = L * u
LinearAlgebra.mul!(y::AbstractVector, L::ExpRKConvertibleOperator, u::AbstractVector) =
    mul!(y, L.matrix, u)
LinearAlgebra.ishermitian(L::ExpRKConvertibleOperator) = ishermitian(L.matrix)
LinearAlgebra.opnorm(L::ExpRKConvertibleOperator, p::Real = 2) = opnorm(L.matrix, p)
SciMLOperators.has_concretization(L::ExpRKConvertibleOperator{T, F}) where {T, F <: Function} =
    L.trait()

@testset "Convertible SciMLOperator split" begin
    A = [-1.0 8.0 0.0; 0.0 -3.0 0.0; 0.0 0.0 -6.0]
    u0 = [1.0, 0.4, -0.7]
    L = ExpRKConvertibleOperator(A, nothing)
    @test !has_concretization(L)

    prob = SplitODEProblem(L, (u, p, t) -> zero(u), u0, (0.0, 0.2))
    expected = exp(0.2 * A) * u0
    for alg in (ETDRK4(m = 1), ETDRK4(krylov = false, m = 1))
        sol = solve(prob, alg; dt = 0.01)
        @test successful_retcode(sol)
        @test sol.alg.krylov === false
        @test norm(sol.u[end] - expected) / norm(expected) < 1.0e-12
    end

    L = ExpRKConvertibleOperator(A, () -> throw(UndefVarError(:exprk_sentinel)))
    prob = SplitODEProblem(L, (u, p, t) -> zero(u), u0, (0.0, 0.2))
    @test_throws UndefVarError(:exprk_sentinel) init(prob, ETDRK4(krylov = :auto); dt = 0.01)
end

@testset "Matrix-free SciMLOperator split" begin
    u0 = ComplexF64[1.0 + 0.5im, -0.5 + 0.25im, 0.75 - 0.125im, -0.25 - 0.5im]
    λ = ComplexF64[-1.0, -2.0, -3.0, -4.0]
    F = FunctionOperator(
        (v, u, p, t) -> v, u0;
        T = ComplexF64,
        isconstant = true,
        islinear = true,
        op_inverse = (v, u, p, t) -> v,
        opnorm = (_ -> 1.0)
    )
    L = cache_operator(F \ DiagonalOperator(λ) * F, u0)
    @test !has_concretization(L)

    prob = SplitODEProblem(L, (u, p, t) -> zero(u), u0, (0.0, 0.1))
    for Alg in (LawsonEuler, NorsettEuler, ETDRK2, ETDRK3, ETDRK4, HochOst4, Friedli)
        sol = solve(prob, Alg(krylov = :auto); dt = 0.01, save_everystep = false)
        @test successful_retcode(sol)
        @test sol.alg.krylov === true
        @test sol.u[end] ≈ exp.(0.1 .* λ) .* u0 rtol = 1.0e-6
    end
end

@testset "HochOst4 matrix-free split convergence" begin
    negative_identity(v, u, p, t) = -v
    negative_identity(du, v, u, p, t) = (du .= -v)
    u0 = [1.0]
    tspan = (0.0, 0.5)
    L = FunctionOperator(
        negative_identity, u0; u = u0, p = 0.0, isconstant = true, islinear = true, opnorm = (_ -> 1.0)
    )
    alg = HochOst4(krylov = :auto)

    time_forcing!(du, u, p, t) = (du .= t)
    prob = SplitODEProblem(L, time_forcing!, u0, tspan, 0.0)
    sol = solve(prob, alg; dt = 0.1)
    @test successful_retcode(sol)
    @test sol.alg.krylov === true
    @test only(sol.u[end]) ≈ 0.5 - 1 + 2exp(-0.5) atol = 1.0e-12

    linear_remainder(u, p, t) = -u
    linear_remainder!(du, u, p, t) = (du .= -u)
    for f2 in (linear_remainder, linear_remainder!)
        prob = SplitODEProblem(L, f2, u0, tspan, 0.0)
        errors = map((0.1, 0.05)) do dt
            sol = solve(prob, alg; dt)
            @test successful_retcode(sol)
            return abs(only(sol.u[end]) - exp(-1.0))
        end
        @test 3.8 < log2(errors[1] / errors[2]) < 4.2
    end
end

@testset "ExpRK automatic selection for scalar and concrete split operators" begin
    scalar_prob = SplitODEProblem(ScalarOperator(-2.0), (u, p, t) -> zero(u), 1.0, (0.0, 0.2))
    scalar_sol = solve(scalar_prob, ETDRK4(krylov = :auto); dt = 0.01)
    @test successful_retcode(scalar_sol)
    @test scalar_sol.alg.krylov === false
    @test scalar_sol.u[end] ≈ exp(-0.4)

    A = [-1.0 2.0; 0.0 -3.0]
    u0 = [1.0, 0.4]
    prob = SplitODEProblem(MatrixOperator(A), (u, p, t) -> zero(u), u0, (0.0, 0.2))
    sol = solve(prob, ETDRK4(krylov = :auto, m = 1); dt = 0.01)
    @test successful_retcode(sol)
    @test sol.alg.krylov === false
    @test sol.u[end] ≈ exp(0.2 * A) * u0
end

@testset "ExpRK automatic selection rejects unsupported inputs" begin
    update_matrix(A, u, p, t) = fill(t, size(A))
    A = MatrixOperator(zeros(1, 1); update_func = update_matrix)
    prob = SplitODEProblem(A, (u, p, t) -> zero(u), [1.0], (0.0, 1.0))
    @test_throws ArgumentError("krylov = :auto requires a constant split operator") init(
        prob, LawsonEuler(krylov = :auto); dt = 0.1
    )

    F = FunctionOperator(
        (v, u, p, t) -> (1 + t) * v, [1.0]; islinear = true, opnorm = (_ -> 2.0)
    )
    @test !has_concretization(F)
    prob = SplitODEProblem(F, (u, p, t) -> zero(u), [1.0], (0.0, 1.0))
    @test_throws ArgumentError("krylov = :auto requires a constant split operator") init(
        prob, ETDRK4(krylov = :auto); dt = 0.1
    )

    rhs!(du, u, p, t) = du .= -u
    prob = ODEProblem(rhs!, ones(2, 2), (0.0, 1.0))
    @test_throws ArgumentError("krylov = :auto requires a vector state when selecting Krylov") init(
        prob, ETDRK4(krylov = :auto); dt = 0.1
    )

    prob = ODEProblem((u, p, t) -> -2u, 1.0, (0.0, 1.0))
    @test_throws ArgumentError("krylov = :auto with a scalar state requires a split problem with a scalar linear operator") init(
        prob, ETDRK4(krylov = :auto); dt = 0.1
    )

    @test_throws MethodError ETDRK4(krylov = :atuo)

    alg = ETDRK4()
    @test_throws MethodError ETDRK4(
        alg.step_limiter!, :atuo, alg.m, alg.iop, alg.autodiff, alg.concrete_jac
    )
end

@testset "ExpRK prepares autodiff for in-place nonsplit problems" begin
    A = [-1.0 2.0; 0.0 -3.0]
    u0 = [1.0, 0.4]
    rhs!(du, u, p, t) = mul!(du, p, u)
    f = ODEFunction{true, SciMLBase.AutoSpecialize}(rhs!)
    prob = ODEProblem(f, u0, (0.0, 0.2), A)
    expected = exp(0.2 * A) * u0
    for Alg in (LawsonEuler, NorsettEuler, ETDRK2, ETDRK3, ETDRK4, HochOst4, Friedli)
        for krylov in (true, :auto)
            alg = Alg(; krylov)
            integrator = init(prob, alg; dt = 0.01)
            @test integrator.alg.krylov === true
            @test integrator.alg.autodiff isa AutoForwardDiff{1}
            @test typeof(integrator.alg.autodiff.tag).parameters[1] === OrdinaryDiffEqTag
            sol = solve(prob, alg; dt = 0.01)
            @test successful_retcode(sol)
            @test sol.u[end] ≈ expected rtol = 1.0e-12
        end
    end
end

@info "CFNLIRK3() is broken"

@testset "EPIRK Out-of-place" begin
    println("EPIRK Out-of-place")
    # Setup nonlinear problem
    A = [-2.0 1.0; 1.0 -2.0]
    f = (u, p, t) -> A * u - u .^ 3
    jac = (u, p, t) -> A - [3u[1]^2 0.0; 0.0 3u[2]^2]
    fun = ODEFunction(f; jac)
    Random.seed!(0)
    u0 = rand(2)
    tspan = (0.0, 1.0)
    prob = ODEProblem(fun, u0, tspan)
    # Setup approximate solution
    test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-16, :abstol => 1.0e-16)
    # Convergence simulation
    dts = 1 ./ 2 .^ (7:-1:4)
    Algs = [Exp4, EPIRK4s3A, EPIRK4s3B, EPIRK5s3, EXPRB53s3, EPIRK5P1, EPIRK5P2]
    for Alg in Algs
        sim = analyticless_test_convergence(
            dts, prob, Alg(adaptive_krylov = false),
            test_setup
        )
        if Alg == EPIRK5s3
            @test_broken sim.𝒪est[:l2] ≈ alg_order(Alg()) atol = 0.1
        else
            @test sim.𝒪est[:l2] ≈ alg_order(Alg()) atol = 0.1
        end
    end
end

@testset "EPIRK Inplace" begin
    println("EPIRK Inplace")
    # Setup nonlinear problem
    A = [-2.0 1.0; 1.0 -2.0]
    f = (du, u, p, t) -> (mul!(du, A, u); du .-= u .^ 3)
    jac_update! = (J, u, p, t) -> (copyto!(J, A); J[1, 1] -= 3u[1]^2; J[2, 2] -= 3u[2]^2)
    jac_prototype = MatrixOperator(zeros(2, 2); update_func! = jac_update!)
    fun = ODEFunction(f; jac_prototype)
    Random.seed!(0)
    u0 = rand(2)
    tspan = (0.0, 1.0)
    prob = ODEProblem(fun, u0, tspan)
    # Setup approximate solution
    test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-16, :abstol => 1.0e-16)
    # Convergence simulation
    dts = 1 ./ 2 .^ (7:-1:4)
    Algs = [Exp4, EPIRK4s3A, EPIRK4s3B, EPIRK5s3, EXPRB53s3, EPIRK5P1, EPIRK5P2]
    for Alg in Algs
        sim = analyticless_test_convergence(
            dts, prob, Alg(adaptive_krylov = false),
            test_setup
        )
        if Alg == EPIRK5s3
            @test_broken sim.𝒪est[:l2] ≈ alg_order(Alg()) atol = 0.1
        else
            @test sim.𝒪est[:l2] ≈ alg_order(Alg()) atol = 0.1
        end
    end
end

@testset "ExpRK Autodiff" begin
    println("ExpRK Autodiff")
    # Setup nonlinear problem (without explicit jacobian)
    A = [-2.0 1.0; 1.0 -2.0]
    f = (u, p, t) -> A * u - u .^ 3
    f_ip = (du, u, p, t) -> (mul!(du, A, u); du .-= u .^ 3)
    fun = ODEFunction(f)
    fun_ip = ODEFunction(f_ip)
    Random.seed!(0)
    u0 = rand(2)
    tspan = (0.0, 1.0)
    prob = ODEProblem(fun, u0, tspan)
    prob_ip = ODEProblem(fun_ip, u0, tspan)
    # Setup approximate solution
    test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-16, :abstol => 1.0e-16)
    # Convergence simulation
    dts = 1 ./ 2 .^ (7:-1:4)
    sim = analyticless_test_convergence(dts, prob, HochOst4(krylov = true), test_setup)
    @test sim.𝒪est[:l2] ≈ 4 atol = 0.1
    sim = analyticless_test_convergence(dts, prob_ip, HochOst4(krylov = true), test_setup)
    @test sim.𝒪est[:l2] ≈ 4 atol = 0.1
    sim = analyticless_test_convergence(
        dts, prob, EPIRK5P1(adaptive_krylov = false),
        test_setup
    )
    @test sim.𝒪est[:l2] ≈ 5 atol = 0.1
    sim = analyticless_test_convergence(
        dts, prob_ip, EPIRK5P1(adaptive_krylov = false),
        test_setup
    )
    @test sim.𝒪est[:l2] ≈ 5 atol = 0.1
end

@testset "Adaptive Exprb Out-of-place" begin
    println("Adaptive Exprb Out-of-place")
    # Setup nonlinear problem
    A = [-2.0 1.0; 1.0 -2.0]
    f = (u, p, t) -> A * u - u .^ 3
    jac = (u, p, t) -> A - [3u[1]^2 0.0; 0.0 3u[2]^2]
    fun = ODEFunction(f; jac)
    Random.seed!(0)
    u0 = rand(2)
    tspan = (0.0, 1.0)
    prob = ODEProblem(fun, u0, tspan)
    # Setup approximate solution
    test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-16, :abstol => 1.0e-16)
    # Convergence simulation
    dts = 1 ./ 2 .^ (7:-1:4)
    Algs = [Exprb32, Exprb43]
    for Alg in Algs
        sim = analyticless_test_convergence(dts, prob, Alg(), test_setup)
        @test sim.𝒪est[:l2] ≈ alg_order(Alg()) atol = 0.1
    end
end

@testset "Adaptive Exprb Inplace" begin
    println("Adaptive Exprb Inplace")
    # Setup nonlinear problem
    A = [-2.0 1.0; 1.0 -2.0]
    f = (du, u, p, t) -> (mul!(du, A, u); du .-= u .^ 3)
    jac_update! = (J, u, p, t) -> (copyto!(J, A); J[1, 1] -= 3u[1]^2; J[2, 2] -= 3u[2]^2)
    jac_prototype = MatrixOperator(zeros(2, 2); update_func! = jac_update!)
    fun = ODEFunction(f; jac_prototype)
    Random.seed!(0)
    u0 = rand(2)
    tspan = (0.0, 1.0)
    prob = ODEProblem(fun, u0, tspan)
    # Setup approximate solution
    test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-16, :abstol => 1.0e-16)
    # Convergence simulation
    dts = 1 ./ 2 .^ (7:-1:4)
    Algs = [Exprb32, Exprb43]
    for Alg in Algs
        sim = analyticless_test_convergence(dts, prob, Alg(), test_setup)
        @test sim.𝒪est[:l2] ≈ alg_order(Alg()) atol = 0.1
    end
end

@testset "Exprb methods with the default in-place problem specialization" begin
    f! = (du, u, p, t) -> (du .= -u .+ u .^ 2 ./ 10)
    prob = ODEProblem(f!, [1.0, 0.5], (0.0, 1.0))
    prob_full = ODEProblem{true, SciMLBase.FullSpecialize}(f!, [1.0, 0.5], (0.0, 1.0))
    for alg in (Exprb32(), Exprb43())
        sol = solve(prob, alg; abstol = 1.0e-8, reltol = 1.0e-8)
        sol_full = solve(prob_full, alg; abstol = 1.0e-8, reltol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ sol_full.u[end]
    end
end

@testset "Embedded ExpRK pair tableaus" begin
    # Both estimates of a pair have row sum phi_1(hA), so the weights of their
    # difference sum to zero, and each internal stage row sums to
    # c_i * phi_1(c_i * hA).
    A = [-3.0 1.0; 1.0 -4.0]
    dt = 0.3
    p1(c) = phi(c * dt * A, 1)[2]
    Z = zeros(2, 2)

    A21, A31, A32, B1, B2, B3, E1, E2, E3, E4 = expRK_operators(ERK32ZB(), dt, A)
    @test A21 ≈ (1 / 2) * p1(1 / 2)
    @test A31 + A32 ≈ (3 / 4) * p1(3 / 4)
    @test B1 + B2 + B3 ≈ p1(1)
    @test E1 + E2 + E3 + E4 ≈ Z atol = 1.0e-12

    ops = expRK_operators(ERK43ZB(), dt, A)
    A21, A31, A32, A41, A42, A43, A51, A52, A53, A54 = ops[1:10]
    B1, B2, B3, B4, B5 = ops[11:15]
    E1, E2, E3, E4, E5 = ops[16:20]
    @test A21 ≈ (1 / 6) * p1(1 / 6)
    @test A31 + A32 ≈ (1 / 2) * p1(1 / 2)
    @test A41 + A42 + A43 ≈ (1 / 2) * p1(1 / 2)
    @test A51 + A52 + A53 + A54 ≈ p1(1)
    @test B1 + B2 + B3 + B4 + B5 ≈ p1(1)
    @test E1 + E2 + E3 + E4 + E5 ≈ Z atol = 1.0e-12
end

@testset "Embedded ExpRK pairs adaptive" begin
    println("Embedded ExpRK pairs adaptive")
    μ = 1.01
    A = [2.0 -1.0; -1.0 2.0]
    u0 = [0.3, -0.2]
    analytic = (u0, p, t) -> exp((A + μ * I) * t) * u0
    prob = SplitODEProblem(
        SplitFunction(
            MatrixOperator(A), (du, u, p, t) -> du .= μ .* u; analytic
        ), u0, (0.0, 1.0)
    )
    exact = analytic(u0, nothing, 1.0)

    for Alg in (ERK32ZB, ERK43ZB)
        loose = solve(prob, Alg(); abstol = 1.0e-4, reltol = 1.0e-4)
        tight = solve(prob, Alg(); abstol = 1.0e-9, reltol = 1.0e-9)
        @test SciMLBase.successful_retcode(tight)
        @test norm(tight.u[end] - exact) < norm(loose.u[end] - exact)
        @test norm(tight.u[end] - exact) < 1.0e-6
        # the operators are rebuilt whenever dt moves, so a step size that really
        # varies is what exercises that path
        interior = diff(tight.t)[1:(end - 1)]
        @test maximum(interior) / minimum(interior) > 1.5
        # Krylov and cached operators are two routes to the same step
        kry = solve(prob, Alg(krylov = true); abstol = 1.0e-9, reltol = 1.0e-9)
        @test kry.t ≈ tight.t
        @test kry.u[end] ≈ tight.u[end]
    end
end

# https://github.com/SciML/DifferentialEquations.jl/issues/1041
@testset "f2 writing only part of du" begin
    N = 3
    K = [1.0 -1.0 0.0; -1.0 2.0 -1.0; 0.0 -1.0 2.0]
    F0 = [20.0, 20.0, 0.0]
    Amat = [zeros(N, N) I; -K -0.01K]
    A = MatrixOperator(Amat)

    f2_partial!(du, u, p, t) = (du[(N + 1):end] .= F0)
    function f2_full!(du, u, p, t)
        fill!(du, false)
        du[(N + 1):end] .= F0
    end

    u0 = zeros(2N)
    tspan = (0.0, 1.0)
    # u' = Au + b with constant b and u(0) = 0, so the augmented matrix exponential is
    # the exact solution and the two callbacks cannot agree on a shared error
    b = [zeros(N); F0]
    aug = [Amat b; zeros(1, 2N + 1)]
    exact(t) = (exp(t * aug) * [zeros(2N); 1.0])[1:(2N)]

    for Alg in (ETDRK2, ETDRK3, ETDRK4, HochOst4, Friedli), krylov in (false, true)
        prob_partial = SplitODEProblem(A, f2_partial!, u0, tspan)
        prob_full = SplitODEProblem(A, f2_full!, u0, tspan)
        sol_partial = solve(prob_partial, Alg(; krylov); dt = 0.1)
        sol_full = solve(prob_full, Alg(; krylov); dt = 0.1)
        @test sol_partial.u[end] ≈ sol_full.u[end]
        @test sol_partial(0.55) ≈ sol_full(0.55)
        @test norm(sol_partial.u[end] - exact(1.0), Inf) < 1.0e-10
        @test norm(sol_partial(0.55) - exact(0.55), Inf) < 1.0e-4
    end

    # the embedded pairs reuse their stage buffers as scratch as well, and their second
    # estimate reads the nonlinearity at the new solution, which only runs while the
    # step size is adapting
    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true)
        prob_partial = SplitODEProblem(A, f2_partial!, u0, tspan)
        prob_full = SplitODEProblem(A, f2_full!, u0, tspan)
        sol_partial = solve(prob_partial, Alg(; krylov); abstol = 1.0e-9, reltol = 1.0e-9)
        sol_full = solve(prob_full, Alg(; krylov); abstol = 1.0e-9, reltol = 1.0e-9)
        @test sol_partial.t == sol_full.t
        @test sol_partial.u[end] ≈ sol_full.u[end]
        @test norm(sol_partial.u[end] - exact(1.0), Inf) < 1.0e-10
    end

    # A forcing term can also move which component it writes from one step to the next, so
    # a component that was written earlier has to go back to zero. With a zero linear part
    # LawsonEuler is Euler on a piecewise constant forcing, which makes the answer exact.
    Z = MatrixOperator(zeros(2, 2))
    switch_partial!(du, u, p, t) = t < 0.5 ? (du[1] = 1.0) : (du[2] = 1.0)
    function switch_full!(du, u, p, t)
        fill!(du, false)
        return t < 0.5 ? (du[1] = 1.0) : (du[2] = 1.0)
    end

    for krylov in (false, true)
        sol_partial = solve(
            SplitODEProblem(Z, switch_partial!, zeros(2), tspan),
            LawsonEuler(; krylov); dt = 0.25
        )
        sol_full = solve(
            SplitODEProblem(Z, switch_full!, zeros(2), tspan),
            LawsonEuler(; krylov); dt = 0.25
        )
        @test sol_partial.u[end] ≈ sol_full.u[end]
        @test sol_partial.u[end] ≈ [0.5, 0.5]
    end
end
