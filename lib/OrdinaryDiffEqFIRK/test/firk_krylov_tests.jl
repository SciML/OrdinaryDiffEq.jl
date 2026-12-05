using OrdinaryDiffEqFIRK, LinearSolve, LinearAlgebra, SciMLOperators, Test
using SciMLOperators: AbstractSciMLOperator
using ADTypes: AutoForwardDiff, AutoFiniteDiff
using OrdinaryDiffEqFIRK: ComplexWOperator, set_W_gamma!

# 1D Brusselator: the diffusion coupling gives GMRES a system worth iterating on
const N_KRYLOV = 20

function brusselator_1d!(du, u, p, t)
    α = p[1]
    n = length(u) ÷ 2
    for i in 1:n
        x = u[i]
        y = u[n + i]
        xm = u[i == 1 ? n : i - 1]
        xp = u[i == n ? 1 : i + 1]
        ym = u[i == 1 ? 2n : n + i - 1]
        yp = u[i == n ? n + 1 : n + i + 1]
        du[i] = 1 + x^2 * y - 4x + α * (xm - 2x + xp)
        du[n + i] = 3x - x^2 * y + α * (ym - 2y + yp)
    end
    return nothing
end

u0_krylov = vcat(
    [1 + 0.5sinpi(2i / N_KRYLOV) for i in 1:N_KRYLOV],
    [3 + 0.3cospi(2i / N_KRYLOV) for i in 1:N_KRYLOV]
)
mm_krylov = Matrix(Diagonal(vcat(fill(1.0, N_KRYLOV), fill(2.0, N_KRYLOV))))
prob_krylov = ODEProblem(brusselator_1d!, u0_krylov, (0.0, 1.0), (10.0,))
prob_krylov_mm = ODEProblem(
    ODEFunction(brusselator_1d!; mass_matrix = mm_krylov), u0_krylov, (0.0, 1.0), (10.0,)
)
ref_krylov = solve(prob_krylov, RadauIIA5(), reltol = 1.0e-14, abstol = 1.0e-14).u[end]
ref_krylov_mm = solve(prob_krylov_mm, RadauIIA5(), reltol = 1.0e-14, abstol = 1.0e-14).u[end]

firk_algs = (RadauIIA3, RadauIIA5, RadauIIA9, AdaptiveRadau)

@testset "ComplexWOperator agrees with its dense form" begin
    n = 7
    J = randn(n, n)
    x = randn(ComplexF64, n)
    γ = 0.3 - 1.7im
    for mass_matrix in (I, 2.5I, Matrix(Diagonal(rand(n) .+ 1)), randn(n, n))
        W = ComplexWOperator(mass_matrix, complex(1.0), J, zeros(n))
        set_W_gamma!(W, γ)
        dense = -γ * (mass_matrix isa UniformScaling ? Matrix(mass_matrix, n, n) : mass_matrix) + J
        @test size(W) == (n, n)
        @test eltype(W) == ComplexF64
        @test W * x ≈ dense * x
        @test mul!(similar(x), W, x) ≈ dense * x
    end
end

@testset "$alg with a matrix-free linsolve" for alg in firk_algs
    integ = init(prob_krylov, alg(linsolve = KrylovJL_GMRES()))
    @test integ.cache.J isa AbstractSciMLOperator
    # RadauIIA3's single stage pair makes W1 itself the complex operator
    complex_W = if alg === RadauIIA3
        integ.cache.W1
    elseif alg === AdaptiveRadau
        integ.cache.W2[1]
    else
        integ.cache.W2
    end
    @test complex_W isa ComplexWOperator

    kry = solve(prob_krylov, alg(linsolve = KrylovJL_GMRES()), reltol = 1.0e-10, abstol = 1.0e-10)
    @test SciMLBase.successful_retcode(kry)
    # measured worst case over these methods is 4.8e-9; the margin is for CI variation
    @test norm(kry.u[end] - ref_krylov, Inf) < 1.0e-6

    mm = solve(
        prob_krylov_mm, alg(linsolve = KrylovJL_GMRES()), reltol = 1.0e-10, abstol = 1.0e-10
    )
    @test SciMLBase.successful_retcode(mm)
    @test norm(mm.u[end] - ref_krylov_mm, Inf) < 1.0e-5
end

@testset "$alg with concrete_jac" for alg in firk_algs
    # concrete J behind a Krylov solve: products go through the JVP, J is kept for preconditioning
    kry = solve(
        prob_krylov, alg(linsolve = KrylovJL_GMRES(), concrete_jac = true),
        reltol = 1.0e-10, abstol = 1.0e-10
    )
    @test SciMLBase.successful_retcode(kry)
    @test norm(kry.u[end] - ref_krylov, Inf) < 1.0e-6

    # concrete J behind a factorization: FIRK assembles and factorizes its own W
    lu = solve(prob_krylov, alg(concrete_jac = true), reltol = 1.0e-10, abstol = 1.0e-10)
    @test SciMLBase.successful_retcode(lu)
    @test norm(lu.u[end] - ref_krylov, Inf) < 1.0e-6
end

@testset "$alg with an operator jac_prototype" for alg in firk_algs
    n = 12
    A = -50 * Matrix(SymTridiagonal(fill(2.0, n), fill(-1.0, n - 1)))
    linear!(du, u, p, t) = mul!(du, A, u)
    prob = ODEProblem(
        ODEFunction(linear!; jac_prototype = MatrixOperator(copy(A))), ones(n), (0.0, 0.5)
    )
    sol = solve(prob, alg(linsolve = KrylovJL_GMRES()), reltol = 1.0e-10, abstol = 1.0e-10)
    @test SciMLBase.successful_retcode(sol)
    @test norm(sol.u[end] - exp(A * 0.5) * ones(n), Inf) < 1.0e-8

    @test_throws "requires a concrete matrix" solve(prob, alg())
end

@testset "GaussLegendre reports that it has no matrix-free path" begin
    @test_throws "does not support a matrix-free Jacobian" solve(
        prob_krylov, GaussLegendre(num_stages = 3, linsolve = KrylovJL_GMRES())
    )
end

@testset "AdaptiveRadau reuses stage solvers with fixed steps" begin
    n = 12
    A = -50 * Matrix(SymTridiagonal(fill(2.0, n), fill(-1.0, n - 1)))
    u0 = ones(n)
    tspan = (0.0, 1 / 8)
    exact = exp(A * last(tspan)) * u0
    linear!(du, u, p, t) = mul!(du, A, u)
    for (name, f) in (
            ("operator RHS", ODEFunction(MatrixOperator(A))),
            ("operator Jacobian", ODEFunction(linear!; jac_prototype = MatrixOperator(copy(A)))),
        )
        @testset "$name" begin
            prob = ODEProblem(f, u0, tspan)
            precs_calls = Ref(0)
            function precs(W, p)
                precs_calls[] += 1
                return I, I
            end
            integ = init(
                prob, AdaptiveRadau(linsolve = KrylovJL_GMRES(; precs));
                dt = 1 / 1024, adaptive = false, reltol = 1.0e-10, abstol = 1.0e-10
            )
            step!(integ)
            @test integ.stats.naccept == 1
            calls_after_first_step = precs_calls[]
            @test calls_after_first_step == 6

            solve!(integ)
            @test SciMLBase.successful_retcode(integ.sol)
            @test integ.stats.naccept == 128
            @test precs_calls[] == calls_after_first_step
            @test norm(integ.u - exact, Inf) < 1.0e-8
        end
    end
end

function stage_diagonal_preconditioner(W)
    T = eltype(W)
    return Diagonal([(W * T[1, 0])[1], (W * T[0, 1])[2]]), I
end

@testset "AdaptiveRadau refreshes stage preconditioners on a shortened fixed step" begin
    rates = [1.0, 265.8]
    rhs!(du, u, p, t) = (@. du = rates * (u - (1 + t)) + 1; nothing)
    linear_rates = [-1.0, -8.0]
    tf = 15 / 512
    cases = (
        ("operator RHS", ODEFunction(MatrixOperator(Diagonal(linear_rates))), exp.(linear_rates .* tf)),
        (
            "operator Jacobian", ODEFunction(rhs!; jac_prototype = MatrixOperator(Diagonal(rates))),
            fill(1 + tf, 2),
        ),
    )
    @testset "$name" for (name, f, exact) in cases
        prob = ODEProblem(f, ones(2), (0.0, tf))
        precs_calls = Ref(0)
        function precs(W, p)
            precs_calls[] += 1
            return stage_diagonal_preconditioner(W)
        end
        alg = AdaptiveRadau(
            max_order = 5, maxiters = 2, extrapolant = :constant,
            linsolve = KrylovJL_GMRES(; precs, itmax = 1)
        )
        dt = 1 / 64
        integ = init(prob, alg; dt, adaptive = false, reltol = 1.0e-10, abstol = 1.0e-10)
        step!(integ)
        @test integ.t == dt
        calls_after_first_step = precs_calls[]

        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        @test integ.t == tf
        @test integ.stats.naccept == 2
        @test integ.stats.nnonlinconvfail == 0
        @test precs_calls[] == calls_after_first_step + 2
        @test norm(integ.u - exact, Inf) < 1.0e-8
    end
end

@testset "AdaptiveRadau refreshes stage preconditioners when a fixed-step operator changes" begin
    rates = [-1.0, -8.0]
    slope = [-128.0, -256.0]
    dt = 1 / 64
    tf = 1 / 32
    function update_rates!(A, u, p, t; kwargs...)
        @. A.diag = rates + t * slope
        return nothing
    end
    varying = ODEFunction(MatrixOperator(Diagonal(copy(rates)); update_func! = update_rates!))
    A = Diagonal(copy(rates))
    piecewise = ODEFunction(MatrixOperator(A))
    change_rates = SciMLBase.DiscreteCallback(
        (u, t, integrator) -> t == dt,
        integrator -> (integrator.p.diag .+= dt .* slope; nothing)
    )
    cases = (
        ("time-varying RHS", varying, nothing, nothing, exp.(rates * tf + slope * tf^2 / 2)),
        ("callback changes coefficients", piecewise, A, change_rates, exp.(rates * tf + slope * dt^2)),
    )
    @testset "$name" for (name, f, p, callback, exact) in cases
        prob = ODEProblem(f, ones(2), (0.0, tf), p)
        precs_calls = Ref(0)
        function precs(W, p)
            precs_calls[] += 1
            return stage_diagonal_preconditioner(W)
        end
        alg = AdaptiveRadau(
            max_order = 5, extrapolant = :constant,
            linsolve = KrylovJL_GMRES(; precs, itmax = 1)
        )
        integ = init(prob, alg; dt, adaptive = false, callback, reltol = 1.0e-10, abstol = 1.0e-10)
        step!(integ)
        @test integ.t == dt
        @test integ.dt == dt
        @test precs_calls[] == 4

        sol = solve!(integ)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test integ.t == tf
        @test integ.stats.naccept == 2
        @test integ.stats.nnonlinconvfail == 0
        @test precs_calls[] == 6
        @test norm(integ.u - exact, Inf) < 1.0e-6
    end
end

@testset "$alg counts matrix-free Jacobian-vector products" for alg in firk_algs
    nf = Ref(0)
    counted!(du, u, p, t) = (nf[] += 1; brusselator_1d!(du, u, p, t))
    prob = ODEProblem(counted!, u0_krylov, (0.0, 1.0), (10.0,))
    for ad in (AutoForwardDiff(), AutoFiniteDiff())
        nf[] = 0
        sol = solve(
            prob, alg(linsolve = KrylovJL_GMRES(), autodiff = ad),
            reltol = 1.0e-8, abstol = 1.0e-8
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.nf == nf[]
    end
end

@testset "$alg with a matrix-shaped state" for alg in firk_algs
    A = [-30.0 1.0; 2.0 -40.0]
    function matstate!(du, u, p, t)
        mul!(du, A, u)
        du .-= 0.1 .* u .^ 2
        return nothing
    end
    prob = ODEProblem(matstate!, [1.0 2.0 3.0; 4.0 5.0 6.0], (0.0, 0.2))
    ref = solve(prob, RadauIIA5(), reltol = 1.0e-13, abstol = 1.0e-13).u[end]
    sol = solve(prob, alg(linsolve = KrylovJL_GMRES()), reltol = 1.0e-10, abstol = 1.0e-10)
    @test SciMLBase.successful_retcode(sol)
    @test maximum(abs, sol.u[end] - ref) < 1.0e-8
end

@testset "Threaded AdaptiveRadau stages own their JVP operators" begin
    n = 60
    A = Tridiagonal(fill(1.0, n - 1), fill(-2.0, n), fill(1.0, n - 1)) .* (n + 1)^2
    f! = (du, u, p, t) -> mul!(du, A, u)
    u0 = [sin(pi * i / (n + 1)) for i in 1:n]
    prob = ODEProblem(f!, u0, (0.0, 0.1))
    kw = (; min_order = 9, max_order = 9, linsolve = KrylovJL_GMRES())
    integ = init(prob, AdaptiveRadau(; threading = true, kw...); abstol = 1.0e-7, reltol = 1.0e-7)
    W2 = integ.cache.W2
    @test W2[1].jacvec !== W2[2].jacvec
    @test W2[1].jacvec !== integ.cache.W1.jacvec
    threaded = [solve(prob, AdaptiveRadau(; threading = true, kw...); abstol = 1.0e-7, reltol = 1.0e-7) for _ in 1:4]
    serial = solve(prob, AdaptiveRadau(; threading = false, kw...); abstol = 1.0e-7, reltol = 1.0e-7)
    @test all(sol -> sol.u[end] == threaded[1].u[end], threaded)
    @test threaded[1].u[end] ≈ serial.u[end] rtol = 1.0e-6
    @test threaded[1].stats.nf == serial.stats.nf
end

@testset "Radau keeps stage preconditioners through small fixed-step dt changes" begin
    n = 12
    A = -50 * Matrix(SymTridiagonal(fill(2.0, n), fill(-1.0, n - 1)))
    u0 = ones(n)
    tspan = (0.0, 0.5)
    exact = exp(A * last(tspan)) * u0
    prob = ODEProblem(ODEFunction(MatrixOperator(A)), u0, tspan)
    # dt = 0.011 lands on every tstop in one step: on the regular grid dt = tstop - t
    # differs from 0.01 only by roundoff, the second grid alternates 0.0095 and 0.0105
    grids = (0.01:0.01:0.5, cumsum(repeat([0.0095, 0.0105], 25))[1:(end - 1)])
    for alg in (RadauIIA3, RadauIIA5, RadauIIA9), tstops in grids
        precs_calls = Ref(0)
        function precs(W, p)
            precs_calls[] += 1
            return I, I
        end
        integ = init(
            prob, alg(linsolve = KrylovJL_GMRES(; precs)); dt = 0.011, adaptive = false,
            tstops, reltol = 1.0e-10, abstol = 1.0e-10
        )
        step!(integ)
        calls_after_first_step = precs_calls[]
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        @test integ.stats.naccept == 50
        @test precs_calls[] == calls_after_first_step
        @test norm(integ.u - exact, Inf) < 1.0e-6

        # a step that halves dt still refreshes them
        precs_calls[] = 0
        sol = solve(
            prob, alg(linsolve = KrylovJL_GMRES(; precs)); dt = 0.01, adaptive = false,
            tstops = [0.01:0.01:0.5; 0.255], reltol = 1.0e-10, abstol = 1.0e-10
        )
        @test SciMLBase.successful_retcode(sol)
        @test precs_calls[] > calls_after_first_step
    end
end
