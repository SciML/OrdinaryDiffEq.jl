using OrdinaryDiffEq, DiffEqDevTools, Test
import ODEProblemLibrary: prob_ode_linear, prob_ode_2Dlinear
using OrdinaryDiffEqExplicitRK, OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqBDF
using OrdinaryDiffEqSDIRK: TRBDF2
import ForwardDiff
import OrdinaryDiffEqExplicitTableaus

prob = prob_ode_linear
sol = solve(prob, Rosenbrock32())
dt₀ = sol.t[2]

prob = prob_ode_2Dlinear
sol = solve(prob, ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.BogakiShampine3()))
dt₀ = sol.t[2]

@test 1.0e-7 < dt₀ < 0.1
@test_throws ArgumentError local sol = solve(prob, Euler())
#dt₀ = sol.t[2]

sol3 = solve(prob, ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.DormandPrince8_64bit()))
dt₀ = sol3.t[2]

@test 1.0e-7 < dt₀ < 0.3

T = Float32
u0 = T.([1.0; 0.0; 0.0])

tspan = T.((0, 70))
prob = remake(prob; u0, tspan)
@test_nowarn solve(prob, Euler(); dt = T(0.0001))

tspan = T.((2000, 2100))
prob = remake(prob; tspan)
# set maxiters to prevent infinite loop on test failure
@test solve(prob, Euler(); dt = T(0.0001), maxiters = 10).retcode ==
    SciMLBase.ReturnCode.MaxIters

function rober(du, u, p, t)
    y₁, y₂, y₃ = u
    k₁, k₂, k₃ = p
    du[1] = -k₁ * y₁ + k₃ * y₂ * y₃
    du[2] = k₁ * y₁ - k₂ * y₂^2 - k₃ * y₂ * y₃
    du[3] = k₂ * y₂^2
    return nothing
end
u0 = Float32[1.0, 0.0, 0.0]
tspan = (0.0f0, 1.0f5)
params = (4.0f-2, 3.0f7, 1.0f4)
prob = ODEProblem(rober, u0, tspan, params)
sol = solve(prob, Rosenbrock23())

# https://github.com/SciML/DifferentialEquations.jl/issues/743

using LinearAlgebra
function f(du, u, p, t)
    du[1] = -p[1] * u[1] + p[2] * u[2] * u[3]
    du[2] = p[1] * u[1] - p[2] * u[2] * u[3] - p[3] * u[2] * u[2]
    du[3] = u[1] + u[2] + u[3] - 1.0
    return
end
M = Diagonal([1, 1, 0])
p = [0.04, 10^4, 3.0e7]
u0 = [1.0, 0.0, 0.0]
tspan = (0.0, 1.0e6)
prob = ODEProblem(ODEFunction(f, mass_matrix = M), u0, tspan, p)
sol = solve(prob, Rodas5())
@test sol.t[end] == 1.0e6

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/5248
# The initial dt of M u' = f(u) must match that of the equivalent u' = M⁻¹ f(u).
using LinearSolve: KLUFactorization, KrylovJL_GMRES, LinearSolveFunction, LUFactorization
using SciMLOperators: MatrixOperator, ScalarOperator
using StaticArrays: SA, SMatrix
let f! = (du, u, p, t) -> (du .= -u; nothing), f = (u, p, t) -> -u, u0 = [1.0, 1.0]
    for alg in (Rodas5P(), Rosenbrock23())
        ref = init(ODEProblem((u, p, t) -> -u / 2, u0, (0.0, 1.0)), alg).dt
        for M in (Matrix(2.0I, 2, 2), Diagonal([2.0, 2.0]), 2.0I, MatrixOperator(Matrix(2.0I, 2, 2))),
                fun in (f!, f)
            integ = init(ODEProblem(ODEFunction(fun; mass_matrix = M), u0, (0.0, 1.0)), alg)
            @test integ.dt ≈ ref
            # The solve must not overwrite the FSAL derivative f(u0) with M⁻¹ f(u0). The
            # in-place estimate evaluates f in `fsallast`.
            if alg isa Rosenbrock23
                @test integ.fsalfirst ≈ -u0
                fun === f! && @test integ.fsallast ≈ -u0
            end
        end
    end

    M = [2.0 1.0; 0.0 1.0]
    A = -inv(M)
    ref = init(ODEProblem((u, p, t) -> A * u, u0, (0.0, 1.0)), Rodas5P()).dt
    for fun in (f!, f)
        @test init(ODEProblem(ODEFunction(fun; mass_matrix = M), u0, (0.0, 1.0)), Rodas5P()).dt ≈ ref
    end

    # In-place methods use the `linsolve` of the algorithm, once for each of the two solves
    solved = Matrix{Float64}[]
    linsolve = LinearSolveFunction(
        (A, b, u, p, newA, Pl, Pr, solverdata; kwargs...) -> begin
            push!(solved, copy(A))
            copyto!(u, A \ b)
        end
    )
    prob_M = ODEProblem(ODEFunction(f!; mass_matrix = M), u0, (0.0, 1.0))
    @test init(prob_M, Rodas5P(; linsolve)).dt ≈ ref
    @test solved == [M, M]
    # KLU does not support the dense M, so `lu` is used instead
    for linsolve in (LUFactorization(), KrylovJL_GMRES(), KLUFactorization())
        @test init(prob_M, Rodas5P(; linsolve)).dt ≈ ref rtol = 1.0e-6
    end

    # Iterative solvers must not return zero for a small right-hand side
    u0_small = [1.0e-9, 2.0e-9]
    ref_small = init(ODEProblem((u, p, t) -> A * u, u0_small, (0.0, 1.0)), Rodas5P()).dt
    prob_small = ODEProblem(ODEFunction(f!; mass_matrix = M), u0_small, (0.0, 1.0))
    @test init(prob_small, Rodas5P(; linsolve = KrylovJL_GMRES())).dt ≈ ref_small rtol = 1.0e-6

    # Scalar problems
    for T in (Float64, Float32)
        tspan = (zero(T), one(T))
        ref_scalar = init(ODEProblem((u, p, t) -> -u / 2, one(T), tspan), TRBDF2()).dt
        dt = init(ODEProblem(ODEFunction(f; mass_matrix = 2.0I), one(T), tspan), TRBDF2()).dt
        @test dt isa T
        @test dt ≈ ref_scalar
    end

    # If `linsolve` fails only for the second solve, `lu` is used for it
    M = [1.0 0.1; 0.0 2.0]
    mass_solves = Ref(0)
    linsolve = LinearSolveFunction(
        (A, b, u, p, newA, Pl, Pr, solverdata; kwargs...) -> begin
            if A isa AbstractMatrix && A == M
                mass_solves[] += 1
                mass_solves[] == 2 && error("second solve with the mass matrix fails")
            end
            copyto!(u, A \ b)
        end
    )
    prob_M = ODEProblem(
        ODEFunction((du, u, p, t) -> (du .= (-u[1], -u[2] + t); nothing); mass_matrix = M),
        [1.0, 0.0], (0.0, 1.0)
    )
    @test init(prob_M, Rodas5P(; linsolve)).dt ≈ init(prob_M, Rodas5P()).dt
    @test mass_solves[] == 2

    # A Float64 M with Float32 states must not change the buffer type `f` is called with
    f32! = (du::Vector{Float32}, u, p, t) -> (du .= -u; nothing)
    jac32! = (J, u, p, t) -> (copyto!(J, -I(2)); nothing)
    prob32 = ODEProblem(
        ODEFunction(f32!; mass_matrix = [2.0 0.0; 0.0 2.0], jac = jac32!),
        Float32[1, 2], (0.0f0, 1.0f0)
    )
    sol = solve(prob32, Rodas5P(autodiff = AutoFiniteDiff()); reltol = 1.0f-6, abstol = 1.0f-7)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ exp(-0.5f0) .* Float32[1, 2] rtol = 1.0f-5

    # The same for out-of-place `f`, whose argument must keep its type as well
    f32 = (u::Vector{Float32}, p, t) -> -u
    for alg in (Rodas5P(), DefaultODEAlgorithm())
        ref = init(ODEProblem((u, p, t) -> -u / 2, Float32[1, 2], (0.0f0, 1.0f0)), alg).dt
        for M in (2.0I, Diagonal([2.0, 2.0]), [2.0 0.0; 0.0 2.0])
            prob32 = ODEProblem(ODEFunction(f32; mass_matrix = M), Float32[1, 2], (0.0f0, 1.0f0))
            dt = init(prob32, alg).dt
            @test dt isa Float32
            @test dt ≈ ref
        end
    end

    # Nor is a `M` whose element type does not fit the states mistaken for a singular one
    for (x, err) in ((ForwardDiff.Dual(2.0, 1.0), MethodError), (2.0 + 1.0im, InexactError)),
            M in (Diagonal([x, x]), [x 0; 0 x]), fun in (f!, f)
        prob_M = ODEProblem(ODEFunction(fun; mass_matrix = M), u0, (0.0, 1.0))
        @test_throws err init(prob_M, Rodas5P(autodiff = AutoFiniteDiff()))
    end

    # Matrix-shaped state: M acts on vec(u)
    U0 = [1.0 2.0; 3.0 4.0]
    ref = init(ODEProblem((u, p, t) -> -u / 2, U0, (0.0, 1.0)), Rodas5P()).dt
    for M in (Diagonal(fill(2.0, 4)), Matrix(2.0I, 4, 4)), fun in (f!, f)
        @test init(ODEProblem(ODEFunction(fun; mass_matrix = M), U0, (0.0, 1.0)), Rodas5P()).dt ≈ ref
    end

    # Rosenbrock23 does not support a `ScalarOperator` mass matrix (`find_algebraic_vars_eqs`)
    ref = init(ODEProblem((u, p, t) -> -u / 2, u0, (0.0, 1.0)), Rodas5P()).dt
    for M in (ScalarOperator(2.0), ScalarOperator(1.0; update_func = (a, u, p, t) -> 2.0)),
            fun in (f!, f)
        @test init(ODEProblem(ODEFunction(fun; mass_matrix = M), u0, (0.0, 1.0)), Rodas5P()).dt ≈ ref
    end

    # The mass matrix is updated for both evaluations of `f`
    ref = init(ODEProblem((u, p, t) -> -u / (2 + 10t), u0, (0.0, 1.0)), Rodas5P()).dt
    for M in (
                ScalarOperator(1.0; update_func = (a, u, p, t) -> 2 + 10t),
                MatrixOperator(Matrix(1.0I, 2, 2); update_func = (A, u, p, t) -> (2 + 10t) * I(2)),
                MatrixOperator(
                    Matrix(1.0I, 2, 2); update_func! = (A, u, p, t) -> copyto!(A, (2 + 10t) * I(2))
                ),
            ), fun in (f!, f)
        @test init(ODEProblem(ODEFunction(fun; mass_matrix = M), u0, (0.0, 1.0)), Rodas5P()).dt ≈ ref
    end

    # Errors of user code are not mistaken for a mass matrix that cannot be factorized
    M = MatrixOperator(Matrix(2.0I, 2, 2); update_func = (A, u, p, t) -> error("user error"))
    @test_throws ErrorException("user error") init(
        ODEProblem(ODEFunction(f!; mass_matrix = M), u0, (0.0, 1.0)), Rodas5P()
    )

    s0 = SA[1.0, 1.0]
    ref = init(ODEProblem((u, p, t) -> -u / 2, s0, (0.0, 1.0)), Rodas5P()).dt
    prob = ODEProblem(ODEFunction(f; mass_matrix = SMatrix{2, 2}(2.0I)), s0, (0.0, 1.0))
    @test init(prob, Rodas5P()).dt ≈ ref
end

# test that dtmin is set based on timespan
prob = ODEProblem((u, p, t) -> 1.0e20 * sin(1.0e20 * t), 0.1, (0, 1.0e-19))
@test solve(prob, Tsit5()).retcode == ReturnCode.Success

#test that we are robust to u0=0, t0!=0
integ = init(ODEProblem(((u, p, t) -> u), 0.0f0, (20.0f0, 0.0f0)), Tsit5())
@test abs(integ.dt) > eps(integ.t)
integ = init(ODEProblem(((du, u, p, t) -> du .= u), [0.0f0], (20.0f0, 0.0f0)), Tsit5())
@test abs(integ.dt) > eps(integ.t)

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/3779
# Automatic dt selection must not index into an empty state vector (zero
# continuous unknowns), which arises e.g. for purely-discrete/clocked models.
let
    empty_iip = ODEProblem((du, u, p, t) -> nothing, Float64[], (0.0, 0.5))
    empty_oop = ODEProblem((u, p, t) -> u, Float64[], (0.0, 0.5))
    for prob in (empty_iip, empty_oop)
        # in-place and out-of-place init-dt paths
        integ = init(prob, Tsit5())
        @test isfinite(integ.dt) && integ.dt > 0
        @test SciMLBase.successful_retcode(solve(prob, Tsit5()))
        # the default algorithm is a CompositeAlgorithm and used to BoundsError here
        @test SciMLBase.successful_retcode(solve(prob, DefaultODEAlgorithm()))
    end
end

# https://github.com/SciML/DifferentialEquations.jl/issues/908
# Automatic initial dt for DAEProblem on a reversed tspan must have tdir sign.
@testset "DAE reversed tspan automatic initdt (#908)" begin
    function dae_lin!(resid, du, u, p, t)
        resid[1] = du[1] + u[1]
        resid[2] = u[2] - u[1]
        return nothing
    end
    u0b = [exp(-5), exp(-5)]
    du0b = [-exp(-5), -exp(-5)]
    prob_b = DAEProblem(
        dae_lin!, du0b, u0b, (5.0, 0.0); differential_vars = [true, false]
    )
    for alg in (DImplicitEuler(), DABDF2(), DFBDF())
        # Core #908 regression: auto initdt must be negative for tspan[1] > tspan[2].
        integ = init(prob_b, alg)
        @test integ.dt < 0
        # Tighter tols so endpoint accuracy is not confounded with default adaptive error.
        sol = solve(prob_b, alg; abstol = 1.0e-8, reltol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 0.0
        @test sol.u[end][1] ≈ 1.0 atol = 1.0e-2
    end
end

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/1404
# OOP initdt must route through DiffEqBase.NAN_CHECK (not nested any(isnan, ·))
# so custom array types can overload it, matching the IIP intent.
@testset "OOP initdt NaN handling (#1404)" begin
    f_nan(u, p, t) = [NaN]
    prob = ODEProblem(f_nan, [1.0], (0.0, 1.0))
    sol = solve(prob, Tsit5())
    # NAN_CHECK triggers early exit with dtmin; subsequent stepping aborts as
    # Unstable (tiny dt). Must not MethodError on any(isnan, ·).
    @test sol.retcode in (ReturnCode.DtNaN, ReturnCode.Unstable)

    f_ok(u, p, t) = -u
    sol_ok = solve(ODEProblem(f_ok, [1.0], (0.0, 1.0)), Tsit5())
    @test SciMLBase.successful_retcode(sol_ok)
end

@testset "Initial dt probe respects the first tstop" begin
    for (tspan, tstop) in (((0.0, 10.0), 1.0e-3), ((10.0, 0.0), 9.999))
        tdir = sign(tspan[2] - tspan[1])
        for stop_keyword in (:tstops, :d_discontinuities)
            options = NamedTuple{(stop_keyword,)}(([tstop],))
            for isinplace in (false, true)
                evaluated = Float64[]
                f = if isinplace
                    (du, u, p, t) -> (push!(p, t); du .= -u)
                else
                    (u, p, t) -> (push!(p, t); -u)
                end
                prob = ODEProblem(f, [1.0], tspan, evaluated)
                init(prob, Tsit5(); options...)
                @test maximum(tdir .* (evaluated .- tstop)) <= 0
            end
        end
    end
end

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/4601
function lorenz!(du, u, p, t)
    du[1] = 10 * (u[2] - u[1])
    du[2] = u[1] * (28 - u[3]) - u[2]
    du[3] = u[1] * u[2] - (8 / 3) * u[3]
    return nothing
end
dt32 = init(ODEProblem(lorenz!, Float32[1, 0, 0], (0.0f0, 1.0f0)), Tsit5()).dt
dt64 = init(ODEProblem(lorenz!, [1.0, 0.0, 0.0], (0.0, 1.0)), Tsit5()).dt
@test dt32 ≈ dt64 rtol = 1.0e-4
relax!(du, u, p, t) = (du .= 1 .- u; nothing)
dt32 = init(ODEProblem(relax!, Float32[0], (0.0f0, 1.0f0)), Tsit5()).dt
dt64 = init(ODEProblem(relax!, [0.0], (0.0, 1.0)), Tsit5()).dt
@test dt32 ≈ dt64 rtol = 1.0e-4
# A refined step still below machine epsilon falls back to the default.
stiff_decay = ODEProblem((du, u, p, t) -> (du .= -1.0e16 .* u; nothing), [1.0], (0.0, 1.0))
@test init(stiff_decay, Rodas5P()).dt == 1.0e-6
