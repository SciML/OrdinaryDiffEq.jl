using OrdinaryDiffEqExponentialRK, Test, DiffEqDevTools, Random, LinearAlgebra, LinearSolve
using OrdinaryDiffEqVerner, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqCore: alg_order
using OrdinaryDiffEqExponentialRK: expRK_operators, phi
using ADTypes: AutoForwardDiff
using DiffEqBase: OrdinaryDiffEqTag
using ExponentialUtilities: ExpMethodHigham2005Base, exponential!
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
            ExpRK6s16,
            ERK32ZB,
            ERK43ZB,
            ETD2,
            KenCarp3,
            CFNLIRK3,
        ]
        # Sixth-order errors reach roundoff on the smaller steps used above.
        alg_dts = Alg === ExpRK6s16 ? 1 ./ 2 .^ (5:-1:2) : dts
        sim = test_convergence(alg_dts, prob, Alg())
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
            ExpRK6s16(),
            ERK32ZB(),
            ERK43ZB(),
            ETD2(),
        ]
        alg_dts = Alg isa ExpRK6s16 ? 1 ./ 2 .^ (5:-1:2) : dts
        sim = test_convergence(alg_dts, prob, Alg)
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
    for Alg in (LawsonEuler, NorsettEuler, ETDRK2, ETDRK3, ETDRK4, HochOst4, Friedli, ExpRK6s16)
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
    for Alg in (LawsonEuler, NorsettEuler, ETDRK2, ETDRK3, ETDRK4, HochOst4, Friedli, ExpRK6s16)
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

struct FixedScalarLinear <: Function
    coefficient::Float64
end
(A::FixedScalarLinear)(u, p, t) = A.coefficient * u
Base.size(::FixedScalarLinear) = ()
Base.convert(::Type{Number}, A::FixedScalarLinear) = A.coefficient
Base.:*(A::FixedScalarLinear, u::Number) = A.coefficient * u

@testset "Embedded ExpRK pairs with a nonlinear scalar split" begin
    nonlinear = (u, p, t) -> 5u - 2u^2
    prob = SplitODEProblem(ScalarOperator(-3.0), nonlinear, 0.2, (0.0, 2.0))
    updating_operator = ScalarOperator(0.0; update_func = (a, u, p, t) -> -3.0)
    updating_prob = SplitODEProblem(updating_operator, nonlinear, 0.2, (0.0, 2.0))
    exact = inv(1 + 4exp(-4))

    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true)
        @testset "$Alg krylov=$krylov" begin
            alg = Alg(; krylov)
            loose = solve(prob, alg; abstol = 1.0e-4, reltol = 1.0e-4)
            tight = solve(prob, alg; abstol = 1.0e-9, reltol = 1.0e-9)
            @test SciMLBase.successful_retcode(loose)
            @test SciMLBase.successful_retcode(tight)
            @test all(u -> u isa Real, loose.u)
            @test all(u -> u isa Real, tight.u)
            @test abs(tight.u[end] - exact) < abs(loose.u[end] - exact)
            @test abs(tight.u[end] - exact) < 1.0e-6
            updated = solve(updating_prob, alg; abstol = 1.0e-9, reltol = 1.0e-9)
            @test SciMLBase.successful_retcode(updated)
            @test abs(updated.u[end] - exact) < 1.0e-6
        end
    end

    callable_prob = SplitODEProblem(FixedScalarLinear(-3.0), nonlinear, 0.2, (0.0, 2.0))
    for Alg in (ERK32ZB, ERK43ZB)
        @testset "$Alg fixed callable" begin
            sol = solve(callable_prob, Alg(); abstol = 1.0e-9, reltol = 1.0e-9)
            @test SciMLBase.successful_retcode(sol)
            @test all(u -> u isa Real, sol.u)
            @test sol.u[end] ≈ exact atol = 1.0e-6
        end
    end
end

@testset "Embedded ExpRK pairs with updating scalar coefficients" begin
    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true)
        alg = Alg(; krylov)
        @testset "$Alg krylov=$krylov" begin
            @testset "Constant coefficient callbacks" begin
                for update_func in ((a, u, p, t) -> p, (a, u, p, t) -> a)
                    A = ScalarOperator(-1.0; update_func)
                    prob = SplitODEProblem(A, (u, p, t) -> 0.5, 0.8, (0.0, 1.0), -1.0)
                    sol = solve(prob, alg; adaptive = false, dt = 0.125)
                    @test SciMLBase.successful_retcode(sol)
                    @test all(abs.(sol.u .- (0.5 .+ 0.3 .* exp.(-sol.t))) .< 100eps(Float64))
                end
            end

            @testset "Time-dependent coefficient" begin
                A = ScalarOperator(-1.0; update_func = (a, u, p, t) -> -(1 + t))
                prob = SplitODEProblem(A, (u, p, t) -> zero(u), 0.8, (0.0, 1.0))
                exact(t) = 0.8exp(-t - t^2 / 2)
                errors = map((1 / 16, 1 / 32)) do dt
                    sol = solve(prob, alg; adaptive = false, dt)
                    @test SciMLBase.successful_retcode(sol)
                    return maximum(abs.(sol.u .- exact.(sol.t)))
                end
                @test errors[2] < 1.0e-6
                @test log2(errors[1] / errors[2]) > alg_order(alg) - 0.5
            end

            @testset "State- and parameter-dependent coefficient with step rejection" begin
                A = ScalarOperator(0.0; update_func = (a, u, p, t) -> p * u)
                prob = SplitODEProblem(A, (u, p, t) -> zero(u), 0.8, (0.0, 1.0), -2.0)
                exact(t) = prob.u0 / (1 - prob.p * prob.u0 * t)
                sol = solve(prob, alg; dt = 0.8, abstol = 1.0e-9, reltol = 1.0e-9)
                @test SciMLBase.successful_retcode(sol)
                @test sol.stats.nreject > 0
                @test maximum(abs.(sol.u .- exact.(sol.t))) < 1.0e-6
            end
        end
    end
end

@testset "Embedded ExpRK pairs with changing exact scalar rates" begin
    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true)
        alg = Alg(; krylov)
        @testset "$Alg krylov=$krylov" begin
            for (start_rate, end_rate) in ((UInt(2), UInt(1)), (Int8(1) // Int8(17), Int8(1) // Int8(16)))
                @testset "$(typeof(start_rate)) rate change" begin
                    function solve_split(a, b)
                        A = ScalarOperator(a; update_func = (a, u, p, t) -> t < 0.02 ? a : b)
                        prob = SplitODEProblem(A, (u, p, t) -> zero(u), 1.0, (0.0, 0.1))
                        return solve(prob, alg; adaptive = false, dt = 0.0125)
                    end
                    sol = solve_split(start_rate, end_rate)
                    reference = solve_split(Float64(start_rate), Float64(end_rate))
                    @test successful_retcode(sol)
                    @test successful_retcode(reference)
                    @test sol.u ≈ reference.u rtol = 1.0e-13
                end
            end

            @testset "Decreasing unsigned rational rate" begin
                A = ScalarOperator(
                    UInt(2) // UInt(1);
                    update_func = (a, u, p, t) -> UInt(2) - Rational{UInt}(t)
                )
                prob = SplitODEProblem(A, (u, p, t) -> zero(u), 1.0, (0.0, 1.0))
                exact(t) = exp(2t - t^2 / 2)
                errors = map((1 / 32, 1 / 64)) do dt
                    sol = solve(prob, alg; adaptive = false, dt)
                    @test successful_retcode(sol)
                    return maximum(abs.(sol.u .- exact.(sol.t)))
                end
                @test errors[2] < 1.0e-6
                @test log2(errors[1] / errors[2]) > alg_order(alg) - 0.5
            end
        end
    end
end

@testset "Embedded ExpRK updating scalar cache-hit allocations" begin
    function cached_step_bytes(integrator)
        return @allocated(
            for _ in 1:64
                step!(integrator)
            end
        )
    end
    cases = (
        (0.8, -1 / 4096, 0.125), (0.8f0, -1.0f0 / 4096, 0.125),
        (complex(0.8, 0.25), complex(-1 / 4096, 1 / 16384), 0.125),
        (1.0, -1, 1 / 32768), (1.0, -3 // 17, 1 / 32768),
        (complex(1.0, 0.25), complex(-1, 1), 1 / 32768),
        (1.0, UInt(1), 1 / 32768), (1.0, Int8(1) // Int8(17), 1 / 32768),
    )
    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true), (u0, rate, dt) in cases
        @testset "$Alg krylov=$krylov rate=$(typeof(rate))" begin
            op = ScalarOperator(rate; update_func = (a, u, p, t) -> p)
            prob = SplitODEProblem(op, (u, p, t) -> zero(u), u0, (0.0, 20.0), rate)
            integ = init(
                prob, Alg(; krylov); dt, adaptive = false, dense = false,
                save_everystep = false, save_start = false, save_end = false
            )
            cached_step_bytes(integ)
            @test cached_step_bytes(integ) == 0
            @test integ.t == 128dt
            @test integ.u ≈ u0 * exp(rate * integ.t) rtol = 32eps(real(u0))
        end
    end
end

@testset "Embedded ExpRK pairs with a typed parameter in a scalar coefficient" begin
    specializations = @static if isdefined(SciMLBase, :AutoDespecialize)
        (SciMLBase.FullSpecialize, SciMLBase.AutoDespecialize)
    else
        (SciMLBase.FullSpecialize,)
    end
    A = ScalarOperator(-2.0; update_func = (a, u, p::Float64, t) -> p)
    g(u, p, t) = 0.7
    exact(t) = 0.35 + 0.45exp(-2t)

    for specialize in specializations
        f = SplitFunction{false, specialize}(ODEFunction{false}(A), ODEFunction{false}(g))
        prob = SplitODEProblem(f, 0.8, (0.0, 1.0), -2.0)
        for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true), adaptive in (false, true)
            @testset "$specialize $Alg krylov=$krylov adaptive=$adaptive" begin
                alg = Alg(; krylov)
                sol = if adaptive
                    solve(prob, alg; abstol = 1.0e-9, reltol = 1.0e-9)
                else
                    solve(prob, alg; adaptive = false, dt = 0.125)
                end
                @test SciMLBase.successful_retcode(sol)
                @test maximum(abs.(sol.u .- exact.(sol.t))) < 100eps(Float64)
            end
        end
    end
end

@testset "Embedded ExpRK pairs with a scalar coefficient initialized by a callback" begin
    A = ScalarOperator(
        -1.0; update_func = (a, u, p, t) -> begin
            p[] || error("coefficient queried before callback initialization")
            return a
        end
    )
    initialize = (cb, u, t, integrator) -> (integrator.p[] = true; nothing)
    callback = DiscreteCallback((u, t, integrator) -> false, identity; initialize)
    exact(t) = 0.5 + 0.3exp(-t)

    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true), adaptive in (false, true)
        @testset "$Alg krylov=$krylov adaptive=$adaptive" begin
            p = Ref(false)
            prob = SplitODEProblem(A, (u, p, t) -> 0.5, 0.8, (0.0, 1.0), p)
            sol = solve(
                prob, Alg(; krylov); adaptive, dt = 0.125, callback,
                abstol = 1.0e-9, reltol = 1.0e-9
            )
            @test p[]
            @test SciMLBase.successful_retcode(sol)
            @test maximum(abs.(sol.u .- exact.(sol.t))) < 100eps(Float64)
        end
    end
end

struct CountedExpRKCoefficient{T} <: Number
    value::T
end
const EXP_RK_TABLEAU_BUILDS = Ref(0)
Base.:*(a::CountedExpRKCoefficient, u::Number) = a.value * u
Base.:-(a::CountedExpRKCoefficient, b::CountedExpRKCoefficient) = a.value - b.value
Base.isequal(a::CountedExpRKCoefficient, b::CountedExpRKCoefficient) =
    isequal(a.value, b.value)
Base.promote_rule(::Type{CountedExpRKCoefficient{Int}}, ::Type{Float64}) = Float64
Base.convert(::Type{Float64}, a::CountedExpRKCoefficient{Int}) = Float64(a.value)

for Alg in (ERK32ZB, ERK43ZB)
    @eval function OrdinaryDiffEqExponentialRK.expRK_operators(alg::$Alg, dt, a::CountedExpRKCoefficient)
        EXP_RK_TABLEAU_BUILDS[] += 1
        return expRK_operators(alg, dt, a.value)
    end
    @eval function OrdinaryDiffEqExponentialRK.expRK_operators(alg::$Alg, dt, a::CountedExpRKCoefficient{Int})
        return expRK_operators(alg, dt, CountedExpRKCoefficient(complex(a.value)))
    end
end

@testset "Embedded ExpRK pairs reuse scalar tableaus" begin
    update_func = (a, u, phase, t) -> begin
        phase[] == 1 && return CountedExpRKCoefficient(-1.0)
        phase[] == 2 && return CountedExpRKCoefficient(-2.0)
        return CountedExpRKCoefficient(-2.0f0)
    end
    A = ScalarOperator(-1.0; update_func)
    callback = DiscreteCallback(
        (u, t, integrator) -> t == 0.25 || t == 0.375,
        integrator -> (integrator.p[] += 1);
        save_positions = (false, false)
    )
    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true)
        @testset "$Alg krylov=$krylov" begin
            EXP_RK_TABLEAU_BUILDS[] = 0
            p = Ref(1)
            prob = SplitODEProblem(A, (u, p, t) -> zero(u), 0.8, (0.0, 0.6875), p)
            integrator = init(prob, Alg(; krylov); dt = 0.125, adaptive = false, callback, tstops = [0.25, 0.375])
            @test EXP_RK_TABLEAU_BUILDS[] == 0
            # Refresh when the coefficient's value or type changes and for the shortened final step.
            for expected in (1, 1, 2, 3, 3, 4)
                step!(integrator)
                @test EXP_RK_TABLEAU_BUILDS[] == expected
            end
            exact(t) = 0.8exp(-min(t, 0.25) - 2max(t - 0.25, 0))
            @test maximum(abs.(integrator.sol.u .- exact.(integrator.sol.t))) < 100eps(Float64)

            EXP_RK_TABLEAU_BUILDS[] = 0
            op = ScalarOperator(-1; update_func = (a, u, p, t) -> p)
            wrapped = CountedExpRKCoefficient(-1)
            problem = SplitODEProblem(op, (u, p, t) -> zero(u), 1.0 + 0.25im, (0.0, 1.0), wrapped)
            solution = solve(problem, Alg(; krylov); dt = 0.125, adaptive = false)
            @test EXP_RK_TABLEAU_BUILDS[] == 1
            @test solution.u[end] ≈ problem.u0 * exp(-1) rtol = 32eps(Float64)
        end
    end
end

struct WidenedExpRKInteger <: Signed
    value::Int
end
const EXP_RK_WIDENED_PRODUCTS = Ref(0)
Base.promote_rule(::Type{WidenedExpRKInteger}, ::Type{Float32}) = Float32
Base.convert(::Type{Float32}, a::WidenedExpRKInteger) = Float32(a.value)
Base.isequal(a::WidenedExpRKInteger, b::WidenedExpRKInteger) = isequal(a.value, b.value)
Base.:-(a::WidenedExpRKInteger, b::WidenedExpRKInteger) = a.value - b.value
Base.:*(a::WidenedExpRKInteger, u::Float64) = a.value * u
function Base.:*(dt::Float32, a::WidenedExpRKInteger)
    EXP_RK_WIDENED_PRODUCTS[] += 1
    return Float64(dt) * a.value
end

@testset "Embedded ExpRK pairs reuse widened integer tableaus" begin
    a = WidenedExpRKInteger(-1)
    A = ScalarOperator(0.0f0; update_func = (a₀, u, p, t) -> a)
    u0, dt = 1.0, 1 / 32.0f0
    prob = SplitODEProblem(A, (u, p, t) -> zero(u), u0, (0.0f0, 2.0f0))
    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true)
        EXP_RK_WIDENED_PRODUCTS[] = 0
        integrator = init(prob, Alg(; krylov); dt, adaptive = false, save_everystep = false)
        step!(integrator)
        @test EXP_RK_WIDENED_PRODUCTS[] > 0
        EXP_RK_WIDENED_PRODUCTS[] = 0
        for _ in 1:8
            step!(integrator)
        end
        @test EXP_RK_WIDENED_PRODUCTS[] == 0
        @test integrator.t == 9dt
        @test integrator.u ≈ u0 * exp(-Float64(integrator.t)) rtol = 32eps(u0)
    end
end

# The older BLAS-only exponential backend does not support BigFloat phi functions.
if hasmethod(exponential!, Tuple{Matrix{BigFloat}, ExpMethodHigham2005Base})
    @testset "Embedded ExpRK pairs reuse high-precision scalar tableaus" begin
        for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true), T in (Float64, BigFloat), complex_rate in (false, true)
            @testset "$Alg krylov=$krylov time=$T complex=$complex_rate" begin
                setprecision(BigFloat, 128) do
                    rate(x) = complex_rate ? complex(BigFloat(x), BigFloat(0.5)) : BigFloat(x)
                    initial_rate, next_rate = rate(-1), rate(-2)
                    p = Ref(initial_rate)
                    A = ScalarOperator(initial_rate; update_func = (a, u, p, t) -> p[])
                    callback = DiscreteCallback(
                        (u, t, integrator) -> t == 0.25 || t == 0.5,
                        integrator -> begin
                            if integrator.t == 0.25
                                integrator.p[] = next_rate
                            elseif complex_rate
                                integrator.p[] = complex(real(next_rate), BigFloat(imag(next_rate); precision = 192))
                            else
                                integrator.p[] = BigFloat(next_rate; precision = 192)
                            end
                        end;
                        save_positions = (false, false)
                    )
                    u0 = oftype(initial_rate, BigFloat("0.8"))
                    prob = SplitODEProblem(A, (u, p, t) -> zero(u), u0, (T(0), T(1.0625)), p)
                    integrator = init(prob, Alg(; krylov); dt = T(0.125), adaptive = false, callback, tstops = T[0.25, 0.5])
                    tableau_step!() = (step!(integrator); integrator.cache.ops[])

                    @test integrator.cache.ops[] === nothing
                    initial = tableau_step!()
                    @test initial !== nothing && initial.a !== p[]
                    @test initial !== nothing && (T === Float64 || initial.dt !== integrator.dt)
                    @test tableau_step!() === initial
                    changed_rate = tableau_step!()
                    @test changed_rate !== initial
                    @test tableau_step!() === changed_rate
                    changed_input_precision = tableau_step!()
                    @test changed_input_precision !== changed_rate

                    setprecision(BigFloat, 160) do
                        changed_precision = tableau_step!()
                        @test changed_precision !== changed_input_precision
                        @test tableau_step!() === changed_precision
                        setrounding(BigFloat, RoundDown) do
                            changed_rounding = tableau_step!()
                            @test changed_rounding !== changed_precision
                            @test tableau_step!() !== changed_rounding # shortened final step
                        end
                    end
                    exact(t) = u0 * exp(initial_rate * min(t, 0.25) + next_rate * max(t - 0.25, 0))
                    @test maximum(abs.(integrator.sol.u .- exact.(integrator.sol.t))) < big"1e-28"
                end
            end
        end
    end

    @testset "Embedded ExpRK pairs refresh fixed scalar tableaus after reinit" begin
        for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true),
                (A, T) in ((BigFloat, Float64), (BigFloat, BigFloat), (Float64, BigFloat))
            @testset "$Alg krylov=$krylov rate=$A time=$T" begin
                setprecision(BigFloat, 256) do
                    alg = Alg(; krylov)
                    a, u0, dt = A(-1), BigFloat("0.8"), T(0.125)
                    prob = SplitODEProblem(ScalarOperator(a), (u, p, t) -> zero(u), u0, (zero(dt), dt))
                    integrator = setprecision(BigFloat, 64) do
                        integrator = init(prob, alg; dt, adaptive = false)
                        step!(integrator)
                        return integrator
                    end

                    reinit!(integrator)
                    step!(integrator)
                    fresh = solve(prob, alg; dt, adaptive = false)
                    @test SciMLBase.successful_retcode(fresh)
                    @test integrator.u == fresh.u[end]
                    @test abs(integrator.u - u0 * exp(-BigFloat(dt))) < 128eps(BigFloat)

                    setprecision(BigFloat, 64) do
                        reinit!(integrator)
                        step!(integrator)
                        setrounding(BigFloat, RoundDown) do
                            reinit!(integrator)
                            step!(integrator)
                            fresh = solve(prob, alg; dt, adaptive = false)
                            @test SciMLBase.successful_retcode(fresh)
                            @test integrator.u == fresh.u[end]
                            @test abs(integrator.u - u0 * exp(-BigFloat(dt))) < 128eps(BigFloat)
                        end
                    end
                end
            end
        end
    end
end

mutable struct MutableExpRKRate{T <: AbstractFloat} <: Number
    value::T
end

struct WrappedExpRKRate{T <: AbstractFloat} <: Number
    inner::MutableExpRKRate{T}
end

const SharedExpRKRate = Union{MutableExpRKRate, WrappedExpRKRate}
exp_rk_rate(a::MutableExpRKRate) = a.value
exp_rk_rate(a::WrappedExpRKRate) = exp_rk_rate(a.inner)
Base.:*(a::SharedExpRKRate, u::Real) = exp_rk_rate(a) * u
Base.:*(u::Real, a::SharedExpRKRate) = u * exp_rk_rate(a)
Base.:-(a::SharedExpRKRate, b::SharedExpRKRate) = exp_rk_rate(a) - exp_rk_rate(b)
Base.isequal(a::SharedExpRKRate, b::SharedExpRKRate) = isequal(exp_rk_rate(a), exp_rk_rate(b))

if hasmethod(exponential!, Tuple{Matrix{BigFloat}, ExpMethodHigham2005Base})
    @testset "Embedded ExpRK pairs refresh a fixed high-precision scalar mutated by a callback" begin
        for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true)
            @testset "$Alg krylov=$krylov" begin
                setprecision(BigFloat, 256) do
                    u0 = BigFloat("0.8")
                    rate = MutableExpRKRate(BigFloat(-1))
                    A = ScalarOperator(rate)
                    callback = DiscreteCallback(
                        (u, t, integrator) -> t == 0.25,
                        integrator -> (integrator.p.value = BigFloat(-2));
                        save_positions = (false, false)
                    )
                    prob = SplitODEProblem(A, (u, p, t) -> zero(u), u0, (0.0, 0.5), rate)
                    sol = solve(prob, Alg(; krylov); dt = 0.125, adaptive = false, tstops = [0.25], callback)
                    exact(t) = u0 * exp(-min(BigFloat(t), BigFloat(0.25)) - 2max(BigFloat(t) - BigFloat(0.25), 0))
                    @test SciMLBase.successful_retcode(sol)
                    @test rate.value == -2
                    @test maximum(abs.(sol.u .- exact.(sol.t))) < 128eps(BigFloat)
                end
            end
        end
    end
end

@testset "Embedded ExpRK pairs with a scalar coefficient mutated by a callback" begin
    A = ScalarOperator(-1.0; update_func = (a, u, p, t) -> p.rate)
    callback = DiscreteCallback(
        (u, t, integrator) -> t == 0.25,
        integrator -> (integrator.p.storage.value = -2.0);
        save_positions = (false, false)
    )
    exact(t) = 0.8exp(-min(t, 0.25) - 2max(t - 0.25, 0))
    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true), wrap in (identity, WrappedExpRKRate)
        @testset "$Alg krylov=$krylov wrap=$wrap" begin
            storage = MutableExpRKRate(-1.0)
            p = (; rate = wrap(storage), storage)
            prob = SplitODEProblem(A, (u, p, t) -> zero(u), 0.8, (0.0, 0.5), p)
            sol = solve(prob, Alg(; krylov); dt = 0.125, adaptive = false, tstops = [0.25], callback)
            @test SciMLBase.successful_retcode(sol)
            @test storage.value == -2.0
            @test maximum(abs.(sol.u .- exact.(sol.t))) < 1.0e-12
        end
    end
end

@testset "Embedded ExpRK pairs with a scalar coefficient reused across stages" begin
    exact(t) = 0.8exp(-t - t^2 / 2)
    reuse_rate = (a, u, p, t) -> begin
        p.storage.value = -(1 + t)
        return p.rate
    end
    for Alg in (ERK32ZB, ERK43ZB), krylov in (false, true), wrap in (identity, WrappedExpRKRate)
        fresh_rate = (a, u, p, t) -> wrap(MutableExpRKRate(-(1 + t)))
        for (label, update_func) in (("fresh", fresh_rate), ("reused", reuse_rate))
            @testset "$Alg krylov=$krylov wrap=$wrap $label" begin
                alg = Alg(; krylov)
                storage = MutableExpRKRate(-1.0)
                p = (; rate = wrap(storage), storage)
                A = ScalarOperator(-1.0; update_func)
                prob = SplitODEProblem(A, (u, p, t) -> zero(u), 0.8, (0.0, 1.0), p)
                errors = map((1 / 16, 1 / 32)) do dt
                    sol = solve(prob, alg; dt, adaptive = false)
                    @test SciMLBase.successful_retcode(sol)
                    return maximum(abs.(sol.u .- exact.(sol.t)))
                end
                @test errors[2] < 1.0e-6
                @test log2(errors[1] / errors[2]) > alg_order(alg) - 0.5
            end
        end
    end
end
