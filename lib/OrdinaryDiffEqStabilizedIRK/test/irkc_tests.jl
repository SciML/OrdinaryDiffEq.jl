using OrdinaryDiffEqStabilizedIRK, Test, LinearAlgebra, Random
using OrdinaryDiffEqStabilizedIRK: maxeig!
import OrdinaryDiffEqCore
using OrdinaryDiffEqNonlinearSolve: NLNewton, NonlinearSolveAlg
using SciMLBase: successful_retcode

@testset "alg_can_repeat_jac extends OrdinaryDiffEqCore" begin
    @test OrdinaryDiffEqCore.alg_can_repeat_jac(IRKC()) == false
end

@testset "Power Iteration of Runge-Kutta-Chebyshev Tests" begin
    Random.seed!(123)
    eigen_est = (integrator) -> integrator.eigen_est = 1.5e2
    for iip in [true, false], Alg in [IRKC]
        alg = Alg()
        println(typeof(alg))
        A = randn(20, 20)
        B = randn(20, 20)
        test_f1 = !iip ? (u, p, t) -> A * u : (du, u, p, t) -> mul!(du, A, u)
        test_f2 = !iip ? (u, p, t) -> B * u : (du, u, p, t) -> mul!(du, B, u)
        ff_split = SplitFunction{iip}(test_f1, test_f2)
        prob = SplitODEProblem{iip}(ff_split, randn(20, 1), (0.0, 1.0))
        integrator = init(prob, alg)
        eigm = maximum(abs.(eigvals(A)))
        maxeig!(integrator, integrator.cache)
        eigest = integrator.eigen_est
        @test eigest ≈ eigm rtol = 0.1eigm

        A = A - 1.0e2I
        test_f1 = !iip ? (u, p, t) -> A * u : (du, u, p, t) -> mul!(du, A, u)
        prob = SplitODEProblem{iip}(
            SplitFunction{iip}(test_f1, test_f2), ones(20),
            (0.0, 1.0)
        )
        @test_nowarn solve(prob, alg)
    end
end

@testset "IRKC in-place matches out-of-place" begin
    A1 = [-100.0 0.0; 0.0 -50.0]
    A2 = [0.0 1.0; -1.0 0.0]
    u0 = [1.0, 1.0]
    tspan = (0.0, 0.1)
    exact = exp((A1 + A2) * 0.1) * u0

    f1! = (du, u, p, t) -> (mul!(du, A1, u); nothing)
    f2! = (du, u, p, t) -> (mul!(du, A2, u); nothing)
    f1 = (u, p, t) -> A1 * u
    f2 = (u, p, t) -> A2 * u
    prob_iip = SplitODEProblem(f1!, f2!, u0, tspan)
    prob_oop = SplitODEProblem(f1, f2, u0, tspan)

    dts = [0.1 / 2^i for i in 3:7]
    err(prob) = [
        maximum(abs.(solve(prob, IRKC(); dt = dt, adaptive = false).u[end] .- exact))
            for dt in dts
    ]
    eiip = err(prob_iip)
    eoop = err(prob_oop)

    @test maximum(abs.(eiip .- eoop)) < 1.0e-10

    orders = [log2(eiip[i] / eiip[i + 1]) for i in 1:(length(dts) - 1)]
    @test minimum(orders) > 1.5
end

# The estimate is filtered with a `W` at another step size than the stages use.
@testset "adaptive IRKC solves with the current `W`, $(nameof(typeof(nlsolve)))" for nlsolve in
    (NLNewton(), NonlinearSolveAlg())

    n = 10
    D = 6.0 .* Matrix(SymTridiagonal(fill(-2.0, n), fill(1.0, n - 1)))
    R = [i == j ? -10.0 : 0.6 for i in 1:n, j in 1:n]
    r = -R * ones(n)
    f1!(du, u, p, t) = (mul!(du, D, u); nothing)
    f2!(du, u, p, t) = (mul!(du, R, u); du .+= r; nothing)
    u0 = [1 + sinpi(i / (n + 1)) for i in 1:n]
    steady = -((D + R) \ r)
    exact = steady + exp(D + R) * (u0 - steady)

    probs = (
        SplitODEProblem(f1!, f2!, u0, (0.0, 1.0)),
        SplitODEProblem((u, p, t) -> D * u, (u, p, t) -> R * u + r, u0, (0.0, 1.0)),
    )
    sols = map(probs) do prob
        solve(prob, IRKC(; nlsolve); reltol = 1.0e-5, abstol = 1.0e-5, maxiters = 200)
    end
    @test all(successful_retcode, sols)
    @test sols[1].stats.naccept == sols[2].stats.naccept
    @test sols[1].stats.nreject == sols[2].stats.nreject
    @test sols[1].u[end] ≈ sols[2].u[end] rtol = 1.0e-3
    # `NonlinearSolveAlg` counts `f2` twice in the stages of a split problem.
    nlsolve isa NLNewton && @test sols[1].u[end] ≈ exact rtol = 1.0e-2
end


@testset "IRKC with MatrixOperator f1, $(nameof(typeof(nlsolve)))" for nlsolve in
    (NLNewton(), NonlinearSolveAlg())

    D = [-2.0 0.5; 0.5 -3.0]
    f2!(du, u, p, t) = (du .= -0.1 .* u; nothing)
    prob = SplitODEProblem(
        ODEFunction(SciMLBase.SciMLOperators.MatrixOperator(D)), f2!, [1.0, 2.0], (0.0, 1.0)
    )
    Random.seed!(1)
    sol = solve(prob, IRKC(; nlsolve); reltol = 1.0e-5, abstol = 1.0e-5)
    @test successful_retcode(sol)
    # `NonlinearSolveAlg` counts `f2` twice in split problems until that fix merges.
    nlsolve isa NLNewton && @test sol.u[end] ≈ exp(D - 0.1I) * [1.0, 2.0] rtol = 1.0e-1
end
