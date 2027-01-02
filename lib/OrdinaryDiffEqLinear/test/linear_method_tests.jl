using OrdinaryDiffEqLinear, Test, DiffEqDevTools
using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqVerner, OrdinaryDiffEqTsit5
using LinearAlgebra, Random, SparseArrays, Unitful, ReverseDiff
using SciMLBase: DiscreteCallback, derivative_discontinuity!
using SciMLOperators: MatrixOperator

# Linear exponential solvers
A = MatrixOperator([2.0 -1.0; -1.0 2.0])
u0 = ones(2)
prob = ODEProblem(A, u0, (0.0, 1.0))
solve(prob, LinearExponential(krylov = :off))

sol1 = solve(prob, LinearExponential(krylov = :off))(1.0)
sol2 = solve(prob, LinearExponential(krylov = :simple))(1.0)
sol3 = solve(prob, LinearExponential(krylov = :adaptive))(1.0)
sol4 = solve(prob, Rosenbrock23(), reltol = 1.0e-12, abstol = 1.0e-12)(1.0)
sol_analytic = exp(1.0 * Matrix(A)) * u0

@test isapprox(sol1, sol_analytic, rtol = 1.0e-10)
@test isapprox(sol2, sol_analytic, rtol = 1.0e-10)
@test isapprox(sol3, sol_analytic, rtol = 1.0e-10)
@test isapprox(sol4, sol_analytic, rtol = 1.0e-8)

let
    A = MatrixOperator(randn(MersenneTwister(1), 50, 50))
    u0 = ones(50)
    prob = ODEProblem(A, u0, (0.0, 1.0))
    integrator = init(prob, LinearExponential(krylov = :off); dt = 0.01)
    step!(integrator)
    step!(integrator)
    bytes = @allocated step!(integrator)
    @test bytes < 20_000
end

let
    A = MatrixOperator(randn(MersenneTwister(1), 100, 100))
    prob = ODEProblem(A, ones(100), (0.0, 1.0))
    alg = LinearExponential(krylov = :off)
    init(prob, alg; dt = 0.01)
    bytes = @allocated init(prob, alg; dt = 0.01)
    @test bytes < 50_000
end

let
    A = MatrixOperator(Float32[100;;])
    prob = ODEProblem(A, [1.0e-30], (0.0f0, 2.0f0))
    integrator = init(prob, LinearExponential(krylov = :off); dt = 1.0f0)
    step!(integrator)
    step!(integrator)
    @test integrator.u[1] ≈ 1.0e-30 * exp(200.0) rtol = 1.0e-12
end

let
    A = MatrixOperator([0.0 1.0; -1.0 0.0])
    u0 = [1.0, 0.0]
    prob = ODEProblem(A, u0, (0.0, 1.0))
    sol = solve(prob, LinearExponential(krylov = :off); dt = 0.1, tstops = [0.35])
    @test sol.u[end] ≈ exp(1.0 * Matrix(A)) * u0 rtol = 1.0e-14
end

let
    A0 = [0.0 1.0; -1.0 0.0]
    A = MatrixOperator(copy(A0))
    u0 = [1.0, 0.0]
    affect! = function (integrator)
        integrator.f.f.A .*= 2
        return derivative_discontinuity!(integrator, true)
    end
    callback = DiscreteCallback((u, t, integrator) -> t == 0.5, affect!)
    sol = solve(
        ODEProblem(A, u0, (0.0, 1.0)), LinearExponential(krylov = :off);
        dt = 0.25, tstops = [0.5], callback
    )
    expected = exp(0.5 * (2A0)) * exp(0.5 * A0) * u0
    @test sol.u[end] ≈ expected rtol = 1.0e-14
end

@testset "LinearExponential cache across reinit!" begin
    A0 = [0.0 1.0; -1.0 0.0]
    A = MatrixOperator(copy(A0))
    u0 = [1.0, 0.0]
    integrator = init(
        ODEProblem(A, copy(u0), (0.0, 1.0)), LinearExponential(krylov = :off);
        dt = 0.25
    )
    step!(integrator)
    A.A .*= 2
    reinit!(integrator, copy(u0); reset_dt = false)
    step!(integrator)
    @test integrator.u ≈ exp(0.25 * (2A0)) * u0 rtol = 1.0e-14
end

@testset "LinearExponential ReverseDiff equal step sizes" begin
    function endpoint(d)
        t0 = d[1] * 0
        prob = ODEProblem(MatrixOperator([1.0;;]), [t0 + 1], (t0, t0 + 1))
        i = init(prob, LinearExponential(); dt = d[1], save_everystep = false)
        step!(i)
        set_proposed_dt!(i, d[2])
        step!(i)
        return i.u[1]
    end

    g = ReverseDiff.gradient(endpoint, [0.25, 0.25])
    @test isapprox(g[1], exp(0.5), rtol = 1.0e-12)
    @test isapprox(g[2], exp(0.5), rtol = 1.0e-12)
end

if isempty(VERSION.prerelease)
    using Enzyme

    @testset "LinearExponential Enzyme equal step sizes" begin
        if VERSION < v"1.12" || Base.JLOptions().check_bounds != 1
            function second_step(i, dt)
                set_proposed_dt!(i, dt)
                step!(i)
                return i.u[1]
            end

            function run_enzyme_second_step(dt)
                i = init(
                    ODEProblem(MatrixOperator([1.0;;]), [1.0], (0.0, 1.0)),
                    LinearExponential(); dt = 0.25, save_everystep = false,
                )
                step!(i)
                return Enzyme.autodiff(
                    Enzyme.set_runtime_activity(Enzyme.Forward), second_step,
                    Enzyme.Duplicated, Enzyme.Duplicated(i, Enzyme.make_zero(i)),
                    Enzyme.Duplicated(dt, 1.0),
                )
            end

            control_err = nothing
            control_val = nothing
            try
                control_val = run_enzyme_second_step(0.2)
            catch e
                if e isa Union{
                        Enzyme.Compiler.EnzymeNoDerivativeError,
                        Enzyme.Compiler.IllegalTypeAnalysisException,
                    }
                    control_err = e
                else
                    rethrow()
                end
            end

            if control_err !== nothing
                @test_throws typeof(control_err) run_enzyme_second_step(0.25)
            else
                @test isapprox(control_val[1], exp(0.45), rtol = 1.0e-12)
                @test isapprox(run_enzyme_second_step(0.25)[1], exp(0.5), rtol = 1.0e-12)
            end
        end

        A = [1.0;;]
        exp_cache = OrdinaryDiffEqLinear.LinearExponentialMatrixCache(
            0.25, [exp(0.25);;], copy(A), true
        )
        @test OrdinaryDiffEqLinear._can_reuse_exp_matrix(exp_cache, 0.25, A)

        function cached_exp_probe(c, dt, M)
            return OrdinaryDiffEqLinear._can_reuse_exp_matrix(c, dt, M) ?
                c.matrix[1, 1] : exp(dt * M[1, 1])
        end

        for mode in (Enzyme.Forward, Enzyme.set_runtime_activity(Enzyme.Forward))
            df_dt = Enzyme.autodiff(
                mode, cached_exp_probe, Enzyme.Duplicated,
                Enzyme.Duplicated(exp_cache, Enzyme.make_zero(exp_cache)),
                Enzyme.Duplicated(0.25, 1.0),
                Enzyme.Const(A),
            )[1]
            @test isapprox(df_dt, exp(0.25), rtol = 1.0e-12)

            df_A = Enzyme.autodiff(
                mode, cached_exp_probe, Enzyme.Duplicated,
                Enzyme.Duplicated(exp_cache, Enzyme.make_zero(exp_cache)),
                Enzyme.Const(0.25),
                Enzyme.Duplicated(A, [1.0;;]),
            )[1]
            @test isapprox(df_A, 0.25 * exp(0.25), rtol = 1.0e-12)
        end

        for mode in (Enzyme.Reverse, Enzyme.set_runtime_activity(Enzyme.Reverse))
            dA = [0.0;;]
            dr = Enzyme.autodiff(
                mode, cached_exp_probe, Enzyme.Active,
                Enzyme.Duplicated(exp_cache, Enzyme.make_zero(exp_cache)),
                Enzyme.Active(0.25),
                Enzyme.Duplicated(A, dA),
            )[1]
            @test isapprox(dr[2], exp(0.25), rtol = 1.0e-12)
            @test isapprox(dA[1, 1], 0.25 * exp(0.25), rtol = 1.0e-12)
        end
    end
end

@testset "LinearExponential scheduled discontinuity matrix update" begin
    A = MatrixOperator([1.0;;])
    prob = ODEProblem(A, [1.0], (0.0, 1.0))
    i = init(prob, LinearExponential(); dt = 0.25, d_discontinuities = (0.25,))
    step!(i)
    A[1, 1] = 2.0
    step!(i)
    @test i.u[1] ≈ exp(0.75) rtol = 1.0e-12
end

# Adaptive LinearExponential must not require `opnorm` on the operator: it feeds
# ExponentialUtilities an explicit abstol and initial tau instead. Wrap the
# operator in a type whose `opnorm` throws to guard against regressions (some
# operator types, e.g. sparse GPU matrices, do not support `opnorm`).
struct BrokenOpnormMatrix{T, M <: AbstractMatrix{T}} <: AbstractMatrix{T}
    A::M
end
Base.size(A::BrokenOpnormMatrix) = size(A.A)
Base.getindex(A::BrokenOpnormMatrix, I...) = getindex(A.A, I...)
LinearAlgebra.mul!(y::AbstractVecOrMat, A::BrokenOpnormMatrix, x::AbstractVecOrMat) =
    mul!(y, A.A, x)
LinearAlgebra.ishermitian(A::BrokenOpnormMatrix) = ishermitian(A.A)
LinearAlgebra.opnorm(::BrokenOpnormMatrix, ::Real) =
    error("opnorm intentionally unsupported")

A_broken = MatrixOperator(BrokenOpnormMatrix([2.0 -1.0; -1.0 2.0]))
prob_broken = ODEProblem(A_broken, copy(u0), (0.0, 1.0))
sol_broken = solve(prob_broken, LinearExponential(krylov = :adaptive))(1.0)
@test isapprox(sol_broken, sol_analytic, rtol = 1.0e-6)

# u' = A(t)u solvers
function update_func!(A, u, p, t)
    A[1, 1] = 0
    A[2, 1] = sin(u[1])
    A[1, 2] = -1
    A[2, 2] = 0
    return
end
A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (10, 50.0))
sol1 = solve(prob, Vern9(), dt = 1 / 4)
sol2 = solve(prob, RKMK2(), dt = 1 / 4)
dts = 1 ./ 2 .^ (10:-1:5)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, RKMK2(), test_setup)
@test sim.𝒪est[:l2] ≈ 2 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0, 30.0))
sol1 = solve(prob, Vern9(), dt = 1 / 4)
sol2 = solve(prob, RKMK4(), dt = 1 / 4)
dts = (0.38) .^ (6:-1:1)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, RKMK4(), test_setup)
@test sim.𝒪est[:l2] ≈ 4 atol = 0.22

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0, 30.0))
sol1 = solve(prob, Vern9(), dt = 1 / 4)
sol2 = solve(prob, LieRK4(), dt = 1 / 4)
dts = 1 ./ 2 .^ (7:-1:1)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, LieRK4(), test_setup)
@test sim.𝒪est[:l2] ≈ 5 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0, 30.0))
sol1 = solve(prob, Vern9(), dt = 1 / 4)
sol2 = solve(prob, CG2(), dt = 1 / 4)
dts = 1 ./ 2 .^ (7:-1:1)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, CG2(), test_setup)
@test sim.𝒪est[:l2] ≈ 2 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0, 20.0))
sol1 = solve(prob, Vern6(), dt = 1 / 8)
sol2 = solve(prob, CG3(), dt = 1 / 8)
dts = 1 ./ 2 .^ (10:-1:3)
test_setup = Dict(:alg => Vern6(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, CG3(), test_setup)
@test sim.𝒪est[:l2] ≈ 3 atol = 0.2

# CG4a is a commutator-free Magnus method, derived for `u' = A(t) u`. It is fourth order
# there, and this measures that on a non-commuting `A(t)`.
function cg4a_time_dependent!(A, u, p, t)
    A[1, 1] = 0
    A[2, 1] = sin(t)
    A[1, 2] = -1
    A[2, 2] = 0
    return
end
A = MatrixOperator(ones(2, 2); update_func! = cg4a_time_dependent!)
prob = ODEProblem(A, ones(2), (0, 5.0))
dts = 1 ./ 2 .^ (7:-1:2)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, CG4a(), test_setup)
@test sim.𝒪est[:l2] ≈ 4 atol = 0.1

# On the state-dependent `A(u)` above it drops to third order, which is the usual order
# reduction for a Lie group method outside the problem class it was derived for. This grid is
# inside the asymptotic regime; the previous one reached dt = 0.38, where the error is 24 and
# the least-squares slope is a fit to the pre-asymptotic tail rather than an order (#3466).
A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0, 30.0))
dts = 1 ./ 2 .^ (11:-1:8)
sim = analyticless_test_convergence(dts, prob, CG4a(), test_setup)
@test sim.𝒪est[:l2] ≈ 3 atol = 0.1

function update_func!(A, u, p, t)
    A[1, 1] = 0
    A[2, 1] = 1
    A[1, 2] = -2 * (1 - cos(u[2]) - u[2] * sin(u[2]))
    A[2, 2] = 0
    return
end
A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (30, 150.0))
dts = 1 ./ 2 .^ (7:-1:1)
test_setup = Dict(:alg => Tsit5(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, MagnusAdapt4(), test_setup)
@test sim.𝒪est[:l2] ≈ 4 atol = 0.2

function update_func!(A, u, p, t)
    A[1, 1] = cos(t)
    A[2, 1] = sin(t)
    A[1, 2] = -sin(t)
    A[2, 2] = cos(t)
    return
end
A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0.0, 5.0))
dts = 1 ./ 2 .^ (10:-1:1)
sol = solve(prob, MagnusMidpoint(), dt = 1 / 4)

dts = 1 ./ 2 .^ (10:-1:1)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, MagnusMidpoint(), test_setup)
@test sim.𝒪est[:l2] ≈ 2 atol = 0.2
sim = analyticless_test_convergence(dts, prob, MagnusMidpoint(krylov = true), test_setup)
@test sim.𝒪est[:l2] ≈ 2 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0.0, 5.0))
dts = 1 ./ 2 .^ (10:-1:1)
sol = solve(prob, MagnusLeapfrog(), dt = 1 / 4)

dts = 1 ./ 2 .^ (10:-1:1)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, MagnusLeapfrog(), test_setup)
@test sim.𝒪est[:l2] ≈ 2 atol = 0.2
sim = analyticless_test_convergence(dts, prob, MagnusLeapfrog(krylov = true), test_setup)
@test sim.𝒪est[:l2] ≈ 2 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0.5, 5.0))
dts = 1 ./ 2 .^ (10:-1:1)
sol = solve(prob, LieEuler(), dt = 1 / 4)

dts = 1 ./ 2 .^ (10:-1:1)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, LieEuler(), test_setup)
@test sim.𝒪est[:l2] ≈ 1 atol = 0.2
sim = analyticless_test_convergence(dts, prob, LieEuler(krylov = true), test_setup)
@test sim.𝒪est[:l2] ≈ 1 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (1.0, 6.0))
dts = 1 ./ 2 .^ (10:-1:1)
sol = solve(prob, MagnusGauss4(), dt = 1 / 4)

dts = 1 ./ 2 .^ (7:-1:1)
test_setup = Dict(:alg => Vern6(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, MagnusGauss4(), test_setup)
@test sim.𝒪est[:l2] ≈ 4 atol = 0.2
sim = analyticless_test_convergence(dts, prob, MagnusGauss4(krylov = true), test_setup)
@test sim.𝒪est[:l2] ≈ 4 atol = 0.2

# The A(t) = cos(t) I + sin(t) J above commutes with itself, so it cannot see the sign of
# MagnusGauss4's commutator term (#4965). A(t) = R(t) A0 R(t)ᵀ with R(t) = exp(tJ) and
# A0 = [1 0; 0 -1] does not commute; in the frame rotating with R(t) the generator is the
# nilpotent A0 - J, so u(t) = R(t) (I + t (A0 - J)) u0. Dense operators use the preallocated
# stages and `Tridiagonal`/sparse ones the out-of-place path.
function gauss4_noncommuting!(A, u, p, t)
    A[1, 1] = cos(2t)
    A[2, 1] = sin(2t)
    A[1, 2] = sin(2t)
    A[2, 2] = -cos(2t)
    return
end
gauss4_analytic(u0, p, t) = [cos(t) -sin(t); sin(t) cos(t)] * [1 + t t; -t 1 - t] * u0
dts = 1 ./ 2 .^ (6:-1:2)
@testset "MagnusGauss4 order, non-commuting A(t), $(nameof(M)) krylov=$(alg.krylov)" for (M, alg) in (
        (Matrix, MagnusGauss4()),
        (Matrix, MagnusGauss4(krylov = true)),
        (Tridiagonal, MagnusGauss4()),
        (sparse, MagnusGauss4(krylov = true)),
    )
    A = MatrixOperator(M(ones(2, 2)); update_func! = gauss4_noncommuting!)
    prob = ODEProblem(ODEFunction(A; analytic = gauss4_analytic), ones(2), (0.0, 2.0))
    sim = test_convergence(dts, prob, alg)
    @test sim.𝒪est[:l2] ≈ 4 atol = 0.1
end

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (1.0, 6.0))
dts = 1 ./ 2 .^ (4:-1:1)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, MagnusNC6(), test_setup)
@test sim.𝒪est[:l2] ≈ 6 atol = 0.2
sim = analyticless_test_convergence(dts, prob, MagnusNC6(krylov = true), test_setup)
@test sim.𝒪est[:l2] ≈ 6 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (1.0, 6.0))
sol = solve(prob, MagnusGL6(), dt = 1 / 10)
dts = 1 ./ 2 .^ (4:-1:1)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, MagnusGL6(), test_setup)
@test sim.𝒪est[:l2] ≈ 6 atol = 0.3
sim = analyticless_test_convergence(dts, prob, MagnusGL6(krylov = true), test_setup)
@test sim.𝒪est[:l2] ≈ 6 atol = 0.3

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0.0, 100.0))
dts = 1.775 .^ (5:-1:0)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, MagnusGL8(), test_setup)
@test sim.𝒪est[:l2] ≈ 8 atol = 0.2
sim = analyticless_test_convergence(dts, prob, MagnusGL8(krylov = true), test_setup)
@test sim.𝒪est[:l2] ≈ 8 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0.0, 100.0))
dts = 1.773 .^ (5:-1:0)
test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, MagnusNC8(), test_setup)
@test sim.𝒪est[:l2] ≈ 8 atol = 0.2
sim = analyticless_test_convergence(dts, prob, MagnusNC8(krylov = true), test_setup)
@test sim.𝒪est[:l2] ≈ 8 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (1.0, 6.0))
dts = 1 ./ 2 .^ (7:-1:1)
test_setup = Dict(:alg => Vern6(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, MagnusGL4(), test_setup)
@test sim.𝒪est[:l2] ≈ 4 atol = 0.2
sim = analyticless_test_convergence(dts, prob, MagnusGL4(krylov = true), test_setup)
@test sim.𝒪est[:l2] ≈ 4 atol = 0.2

A = MatrixOperator(ones(2, 2); update_func!)
prob = ODEProblem(A, ones(2), (0, 20.0))
sol1 = solve(prob, Vern6(), dt = 1 / 8)
sol2 = solve(prob, CG3(), dt = 1 / 8)
dts = 1 ./ 2 .^ (10:-1:3)
test_setup = Dict(:alg => Vern6(), :reltol => 1.0e-14, :abstol => 1.0e-14)
sim = analyticless_test_convergence(dts, prob, CG3(), test_setup)
@test sim.𝒪est[:l2] ≈ 3 atol = 0.2

function B(y::AbstractMatrix)
    b = similar(y)
    N = size(b, 1)
    for l in 1:N
        for k in 1:l
            if k < l
                @inbounds b[k, l] = y[k, l - 1] - y[k + 1, l]
            else
                @inbounds b[k, l] = 0
            end
        end
    end
    for l in 1:N
        for k in (l + 1):N
            @inbounds b[k, l] = -b[l, k]
        end
    end

    return b
end

function update_func(A, u, p, t)
    return B(u)
end

function update_func!(A, u, p, t)
    A .= B(u)
    return nothing
end

@testset "CayleyEuler requires a square matrix state" begin
    A = MatrixOperator([0.0 -1.0; 1.0 0.0])
    for u0 in (ones(2), ones(2, 3)), isinplace in (false, true), t0 in (0.0, 1.0)
        prob = ODEProblem{isinplace}(A, u0, (t0, t0 + 1.0))
        @test_throws ArgumentError("CayleyEuler requires a square matrix state for its two-sided Cayley update.") init(prob, CayleyEuler(); dt = 0.1)
        sol = solve(remake(prob; tspan = (t0, t0)), CayleyEuler(); dt = 0.1)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] == u0
    end
end

η = diagm([1.0, 2, 3, 4, 5])
A = MatrixOperator(
    Matrix{eltype(η)}(I(size(η, 1))); update_func,
    update_func!
)
dts = 1 ./ 2 .^ (10:-1:2)
tspan = (0.0, 20.0)

# IIP
f = SplitFunction(A, (du, u, p, t) -> du .= -u * B(u), _func_cache = similar(η))
prob = SplitODEProblem(f, η, tspan)
sol = solve(prob, CayleyEuler(), dt = 1 / 10)

@test sol.retcode == ReturnCode.Success
eig_err = [norm(eigvals(sol.u[i]) - eigvals(η)) for i in eachindex(sol.u)]
@test all(≈(e, 0, atol = 1.0e-13) for e in eig_err)

test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)

sim = analyticless_test_convergence(dts, prob, CayleyEuler(), test_setup)
@test sim.𝒪est[:l2] ≈ 1 atol = 0.2

# OOP
f = SplitFunction(A, (u, p, t) -> -u * B(u), _func_cache = similar(η))
prob = SplitODEProblem(f, η, tspan)
sol = solve(prob, CayleyEuler(), dt = 1 / 10)

@test sol.retcode == ReturnCode.Success
eig_err = [norm(eigvals(sol.u[i]) - eigvals(η)) for i in eachindex(sol.u)]
@test all(≈(e, 0, atol = 1.0e-13) for e in eig_err)

test_setup = Dict(:alg => Vern9(), :reltol => 1.0e-14, :abstol => 1.0e-14)

sim = analyticless_test_convergence(dts, prob, CayleyEuler(), test_setup)
@test sim.𝒪est[:l2] ≈ 1 atol = 0.2

@testset "MagnusNC6 and MagnusGauss4 operator matrix types" begin
    Au = [-0.1 0.0; 0.0 -0.2]
    prob_unitful = ODEProblem(MatrixOperator(Au), [1.0, 2.0]u"m", (0.0, 1.0))
    @testset "unitful state, $(nameof(typeof(alg)))" for alg in (MagnusNC6(), MagnusGauss4())
        sol = solve(prob_unitful, alg; dt = 0.1, adaptive = false)
        @test sol.retcode == ReturnCode.Success
        @test ustrip.(u"m", sol.u[end]) ≈ exp(Au) * [1.0, 2.0]
    end

    function tridiag_update!(A, u, p, t)
        for j in axes(A, 2), i in max(1, j - 1):min(size(A, 1), j + 1)
            A[i, j] = i == j ? -0.1 * i : (i < j ? 0.01 : 0.01 * sin(t))
        end
        return nothing
    end
    N = 300
    pattern = spdiagm(-1 => ones(N - 1), 0 => ones(N), 1 => ones(N - 1))
    tridiag_prob(A) = ODEProblem(
        MatrixOperator(A; update_func! = tridiag_update!), ones(N), (0.0, 0.1)
    )
    prob_dense = tridiag_prob(Matrix(pattern))
    @testset "$(nameof(typeof(A))) operator, $(nameof(typeof(alg))) krylov=$(alg.krylov)" for (A, alg) in (
            (pattern, MagnusNC6(krylov = true)),
            (pattern, MagnusGauss4(krylov = true)),
            (Tridiagonal(Matrix(pattern)), MagnusNC6()),
            (Tridiagonal(Matrix(pattern)), MagnusGauss4()),
        )
        integrator = init(tridiag_prob(A), alg; dt = 0.01, adaptive = false)
        if A isa SparseMatrixCSC
            # The cache already holds one dense N×N matrix (`W`); the stages must not add more.
            @test Base.summarysize(integrator.cache) < 2 * N^2 * sizeof(Float64)
        end
        solve!(integrator)
        sol_dense = solve(prob_dense, alg; dt = 0.01, adaptive = false)
        @test integrator.sol.u[end] ≈ sol_dense.u[end] rtol = 1.0e-12
    end
end
