using OrdinaryDiffEqBDF, LinearSolve, ADTypes, SciMLBase, Test
import IterativeSolvers
import OrdinaryDiffEqDifferentiation
using SciMLOperators: MatrixOperator
using LinearAlgebra: LinearAlgebra, I, Diagonal, SymTridiagonal, mul!
using Random: Random
import ForwardDiff
using ADTypes: AutoForwardDiff, AutoFiniteDiff

# Forward differences destabilize stiff DAEs through the matrix-free operator, so the
# finite-difference tests use the centered stencil.
const centered_fd = AutoFiniteDiff(; fdtype = Val(:central))
using SciMLBase: DAEProblem, successful_retcode

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/1673

function decay!(res, du, u, p, t)
    @. res = du + u
    return nothing
end

# Semi-explicit index-1 DAE: u[3] is algebraic, so ∂F/∂du is singular.
function semi_explicit!(res, du, u, p, t)
    res[1] = du[1] + u[1] - u[2]^2
    res[2] = du[2] + 2u[2] - u[3]
    res[3] = u[3] - sin(u[1])
    return nothing
end

@testset "DFBDF with a matrix-free linear solver on a DAEProblem" begin
    prob = DAEProblem(decay!, -ones(4), ones(4), (0.0, 1.0))
    sol = solve(prob, DFBDF(; linsolve = KrylovJL_GMRES()); abstol = 1.0e-8, reltol = 1.0e-8)
    @test successful_retcode(sol)
    @test sol.u[end] ≈ fill(exp(-1), 4) rtol = 1.0e-5
    # Matrix-free: no Jacobian is ever formed.
    @test sol.stats.njacs == 0

    u0 = [1.0, 0.5, sin(1.0)]
    du0 = [-1.0 + 0.25, -1.0 + sin(1.0), 0.0]
    prob = DAEProblem(
        semi_explicit!, du0, u0, (0.0, 2.0); differential_vars = [true, true, false]
    )
    opts = (; abstol = 1.0e-8, reltol = 1.0e-8)
    reference = solve(prob, DFBDF(); opts...)
    # Independent of the DAE path: eliminate `u[3] = sin(u[1])` and solve the two-state ODE.
    reduced = solve(
        ODEProblem((u, p, t) -> [u[2]^2 - u[1], sin(u[1]) - 2u[2]], u0[1:2], (0.0, 2.0)),
        FBDF(); abstol = 1.0e-12, reltol = 1.0e-12
    )
    exact = [reduced.u[end]; sin(reduced.u[end][1])]
    @test reference.u[end] ≈ exact rtol = 1.0e-6
    for autodiff in (AutoForwardDiff(), centered_fd)
        sol = solve(prob, DFBDF(; autodiff, linsolve = KrylovJL_GMRES()); opts...)
        @test successful_retcode(sol)
        @test sol.stats.njacs == 0
        @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-6
        @test sol.u[end] ≈ exact rtol = 1.0e-6
    end

    # User `precs` replace the error-weight preconditioner.
    linsolve = KrylovJL_GMRES(; precs = Returns((I, I)))
    sol = solve(prob, DFBDF(; linsolve); opts...)
    @test successful_retcode(sol)
    @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-5
end

# Krylov solvers also stop on absolute floors, which a residual in small units would pass
# with no correction.
@testset "Matrix-free DAE solve of a uniformly scaled residual" begin
    opts = (; abstol = 1.0e-8, reltol = 1.0e-8)
    for s in (1.0, 1.0e-14, 1.0e-16), autodiff in (AutoForwardDiff(), centered_fd)
        scaled! = (r, du, u, p, t) -> (@. r = s * (du + u); nothing)
        prob = DAEProblem(scaled!, -ones(4), ones(4), (0.0, 1.0))
        sol = solve(prob, DFBDF(; autodiff, linsolve = KrylovJL_GMRES()); opts...)
        @test successful_retcode(sol)
        @test sol.stats.njacs == 0
        @test sol.u[end] ≈ fill(exp(-1), 4) rtol = 1.0e-5
    end
    prob = DAEProblem(decay!, zeros(3), zeros(3), (0.0, 1.0))
    sol = solve(prob, DFBDF(; linsolve = KrylovJL_GMRES()); opts...)
    @test successful_retcode(sol)
    @test sol.u[end] == zeros(3)
end

# Nonlinear in `du`, with exact solution `[exp(-t), exp(-2t)]` (the second factor of the
# first residual is positive).
function manufactured!(r, d, u, p, t)
    r[1] = (d[1] + u[1]) * (1 + d[1]^2 + u[2]^2)
    r[2] = u[2] - u[1]^2
    return nothing
end

@testset "Matrix-free DAE Newton solve with a large cj" begin
    prob = DAEProblem(
        manufactured!, [-1.0, -2.0], [1.0, 1.0], (0.0, 1.0); differential_vars = [true, false]
    )
    maxerr(sol) = maximum(maximum(abs, u .- [exp(-t), exp(-2t)]) for (u, t) in zip(sol.u, sol.t))
    for autodiff in (AutoForwardDiff(), centered_fd)
        alg = DFBDF(; autodiff, linsolve = KrylovJL_GMRES())
        sol = solve(prob, alg; abstol = 1.0e-7, reltol = 1.0e-7)
        @test successful_retcode(sol)
        @test maxerr(sol) < 1.0e-6
        # At this tolerance the step size collapses; the solve must not report `Success`
        # with a wrong state.
        sol = solve(prob, alg; abstol = 1.0e-8, reltol = 1.0e-8)
        @test !successful_retcode(sol) || maxerr(sol) < 1.0e-6
    end
end

function swapped!(res, du, u, p, t)
    res[1] = du[2] + 2u[1] - sin(t)
    res[2] = du[1] + 2u[2] - cos(t)
    return nothing
end

@testset "Krylov solvers on the matrix-free DAE path" begin
    prob = DAEProblem(swapped!, [0.0, 0.0], [0.0, 0.5], (0.0, 1.0); differential_vars = [true, true])
    opts = (; abstol = 1.0e-8, reltol = 1.0e-8)
    reference = solve(prob, DFBDF(); opts...)
    for linsolve in (KrylovJL_GMRES(), KrylovJL_FGMRES(), KrylovJL_BICGSTAB())
        sol = solve(prob, DFBDF(; linsolve); opts...)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-5
    end
end

# `concrete_jac = true` and an out-of-place `DAEProblem` once reached the ODE operator form
# `M/(γΔt) - J` and threw a `FieldError` for the missing `mass_matrix`. A factorization takes
# the assembled DAE Newton matrix; a Krylov solve is matrix-free and in place only.
@testset "concrete_jac and out-of-place DAEProblems with a Krylov linsolve" begin
    prob = DAEProblem(decay!, [-1.0], [1.0], (0.0, 1.0))
    for alg in (
            DFBDF(; concrete_jac = true), DFBDF(; concrete_jac = true, linsolve = LUFactorization()),
            DImplicitEuler(; concrete_jac = true), DABDF2(; concrete_jac = true),
        )
        sol = solve(prob, alg; abstol = 1.0e-8, reltol = 1.0e-8)
        @test successful_retcode(sol)
        @test only(sol.u[end]) ≈ exp(-1) rtol = 1.0e-3
    end
    @test_throws ArgumentError init(prob, DFBDF(; concrete_jac = true, linsolve = KrylovJL_GMRES()))
    oop = DAEProblem((du, u, p, t) -> du .+ u, [-1.0], [1.0], (0.0, 1.0))
    @test only(solve(oop, DFBDF(); abstol = 1.0e-8, reltol = 1.0e-8).u[end]) ≈ exp(-1) rtol = 1.0e-5
    for alg in (DFBDF, DImplicitEuler, DABDF2)
        @test_throws ArgumentError init(oop, alg(; linsolve = KrylovJL_GMRES()))
    end
end

@testset "Vector reltol on the matrix-free DAE path" begin
    prob = DAEProblem(decay!, -ones(2), ones(2), (0.0, 1.0))
    sol = solve(
        prob, DFBDF(; linsolve = KrylovJL_GMRES()); abstol = 1.0e-8, reltol = [1.0e-8, 1.0e-6]
    )
    @test successful_retcode(sol)
    @test sol.u[end] ≈ fill(exp(-1), 2) atol = 1.0e-5
end

function scaled_decay!(r, du, u, p, t)
    @. r = du + (1:3) * u
    return nothing
end

@testset "Vector reltol with a zero component" begin
    prob = DAEProblem(scaled_decay!, -[1.0, 2.0, 3.0], ones(3), (0.0, 1.0))
    exact = exp.(-[1.0, 2.0, 3.0])
    for linsolve in (KrylovJL_GMRES(), KrylovJL_FGMRES(), KrylovJL_BICGSTAB()),
            autodiff in (AutoForwardDiff(), centered_fd)
        autodiff isa AutoFiniteDiff && linsolve isa LinearSolve.KrylovJL &&
            nameof(linsolve.KrylovAlg) == :bicgstab! && continue
        sol = solve(
            prob, DFBDF(; linsolve, autodiff); abstol = 1.0e-8, reltol = [0.0, 1.0e-7, 1.0e-7]
        )
        @test successful_retcode(sol)
        @test sol.u[end] ≈ exact atol = 1.0e-6
        @test sol.stats.njacs == 0
    end
end

# `precs` is refreshed against the unscaled Newton matrix, and the residual is normalized with
# the refreshed left preconditioner.
@testset "Matrix-free DAE solve with a refreshed preconditioner" begin
    F! = (r, du, u, p, t) -> (r[1] = du[1] + u[1] - 1000t; r[2] = u[2] - 1000t; nothing)
    prob = DAEProblem(F!, zeros(2), zeros(2), (0.0, 0.04); differential_vars = [true, false])
    opts = (;
        dt = 0.01, adaptive = false, abstol = 1.0e-8, reltol = 1.0e-8,
        initializealg = SciMLBase.NoInit(),
    )
    reference = solve(prob, DFBDF(); opts...)
    precs = (A, p) -> (p[4] == 0 ? Diagonal(fill(1.0e-9, 2)) : Diagonal(ones(2)), I)
    for warm_start in (LinearSolve.WarmStart.None, LinearSolve.WarmStart.Auto)
        sol = solve(prob, DFBDF(; linsolve = KrylovJL_GMRES(; precs, warm_start)); opts...)
        @test successful_retcode(sol)
        @test sol.t[end] == 0.04
        @test sol.u[end][2] ≈ 40
        @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-8
        @test sol.stats.njacs == 0
    end

    G! = (r, du, u, p, t) -> (r .= u .- 1 .- t; nothing)
    prob = DAEProblem(G!, zeros(2), fill(1.0e-3, 2), (0.0, 1.0); differential_vars = [false, false])
    actions = Vector{Float64}[]
    precs = (A, p) -> (push!(actions, mul!(zeros(2), A, ones(2))); (I, I))
    sol = solve(
        prob, DFBDF(; linsolve = KrylovJL_GMRES(; precs)); initializealg = SciMLBase.NoInit()
    )
    @test successful_retcode(sol)
    @test length(actions) > 1
    @test all(==(ones(2)), actions)

    throw_in_jvp = Ref(false)
    H! = function (r, du, u, p, t)
        throw_in_jvp[] && eltype(u) <: ForwardDiff.Dual && error("JVP failure")
        r .= u .- 1 .- t
        return nothing
    end
    prob = DAEProblem(H!, zeros(2), fill(1.0e-3, 2), (0.0, 1.0); differential_vars = [false, false])
    integrator = init(
        prob, DFBDF(; linsolve = KrylovJL_GMRES()); initializealg = SciMLBase.NoInit()
    )
    step!(integrator)
    throw_in_jvp[] = true
    @test_throws ErrorException step!(integrator)
    throw_in_jvp[] = false
    @test mul!(zeros(2), integrator.cache.nlsolver.cache.W, ones(2)) == ones(2)
end

# Forward differences destabilize the matrix-free operator on stiff DAEs, so finite
# differences are limited to the centered stencil (issue #1673's Robertson DAE).
function robertson!(r, du, u, p, t)
    r[1] = du[1] + 0.04u[1] - 1.0e4 * u[2] * u[3]
    r[2] = du[2] - 0.04u[1] + 1.0e4 * u[2] * u[3] + 3.0e7 * u[2]^2
    r[3] = u[1] + u[2] + u[3] - 1
    return nothing
end

@testset "Robertson DAE with a matrix-free Krylov solve" begin
    prob = DAEProblem(
        robertson!, [-0.04, 0.04, 0.0], [1.0, 0.0, 0.0], (0.0, 1.0e5);
        differential_vars = [true, true, false]
    )
    reference = solve(prob, DFBDF(); abstol = 1.0e-12, reltol = 1.0e-10)
    supported = (
        (KrylovJL_GMRES(), AutoForwardDiff()), (KrylovJL_FGMRES(), AutoForwardDiff()),
        (KrylovJL_BICGSTAB(), AutoForwardDiff()),
        (KrylovJL_GMRES(), centered_fd), (KrylovJL_FGMRES(), centered_fd),
    )
    for (linsolve, autodiff) in supported
        sol = solve(prob, DFBDF(; linsolve, autodiff); abstol = 1.0e-9, reltol = 1.0e-6)
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0e5
        @test sol.stats.njacs == 0
        @test maximum(abs(sum(u) - 1) for u in sol.u) < 1.0e-5
        @test maximum(abs, sol.u[end] - reference.u[end]) < 1.0e-5
    end
    unsupported = (
        (KrylovJL_GMRES(), AutoFiniteDiff()), (KrylovJL_FGMRES(), AutoFiniteDiff()),
        (KrylovJL_BICGSTAB(), AutoFiniteDiff()),
        (KrylovJL_GMRES(), AutoFiniteDiff(; fdtype = Val(:complex))),
    )
    for (linsolve, autodiff) in unsupported
        @test_throws ArgumentError init(prob, DFBDF(; linsolve, autodiff))
    end
end

# IterativeSolvers backends need LinearSolve's tolerance update,
# https://github.com/SciML/LinearSolve.jl/pull/1484; earlier releases throw from
# `update_tolerances!`. `bicgstabl` draws a random shadow residual, so every seed is checked.
const coupling = SymTridiagonal(fill(2.5, 20), fill(-1.0, 19))
coupled!(r, du, u, p, t) = (mul!(r, coupling, u); r .+= du; nothing)
struct TwoArgLdiv{V}
    d::V
end
LinearAlgebra.ldiv!(P::TwoArgLdiv, x::AbstractVector) = (x ./= P.d; x)
const iterativesolvers_supported = pkgversion(LinearSolve) >= v"5.19.1"
@testset "IterativeSolvers backends on the matrix-free DAE path" begin
    u0 = collect(range(0.4, 2.0; length = 20))
    prob = DAEProblem(coupled!, -coupling * u0, u0, (0.0, 0.2))
    exact = exp(-0.2 * Matrix(coupling)) * u0
    twoarg = Returns((TwoArgLdiv(fill(2.0, 20)), I))
    linsolves = (
        IterativeSolversJL_BICGSTAB(), IterativeSolversJL_BICGSTAB(; precs = twoarg),
        IterativeSolversJL_GMRES(; precs = twoarg),
    )
    if iterativesolvers_supported
        for linsolve in linsolves, seed in 1:12
            Random.seed!(seed)
            sol = solve(prob, DFBDF(; linsolve); abstol = 1.0e-9, reltol = 1.0e-6)
            @test successful_retcode(sol)
            @test sol.t[end] == 0.2
            @test sol.stats.njacs == 0
            @test maximum(abs, sol.u[end] - exact) < 1.0e-6
        end
    else
        @test_skip successful_retcode(solve(prob, DFBDF(; linsolve = first(linsolves))))
    end
end

# The error-weight preconditioner does not equilibrate the rows of `F`; a `precs` that does
# resolves a row scaled far below the other (the example in docs/src/implicit/BDF.md).
@testset "Row-equilibrating precs on the matrix-free DAE path" begin
    F! = (r, du, u, p, t) -> (r[1] = 1.0e16 * (u[1] - 1 - t); r[2] = u[2] - 1 - t; nothing)
    prob = DAEProblem(F!, zeros(2), ones(2), (0.0, 1.0); differential_vars = [false, false])
    linsolve = KrylovJL_GMRES(; precs = Returns((Diagonal([1.0e16, 1.0]), I)))
    sol = solve(prob, DFBDF(; linsolve); initializealg = SciMLBase.NoInit())
    @test successful_retcode(sol)
    @test sol.u[end] ≈ [2.0, 2.0] rtol = 1.0e-8
end

# Complex states are supported with centered finite differences (ForwardDiff cannot dual a
# complex number, and throws).
@testset "Complex states on the matrix-free DAE path" begin
    for T in (ComplexF64, ComplexF32)
        u0 = T[1 + 2im, 0.5 - 1im]
        prob = DAEProblem(decay!, -u0, u0, (real(T)(0), real(T)(1)))
        sol = solve(
            prob, DFBDF(; autodiff = centered_fd, linsolve = KrylovJL_GMRES());
            abstol = 1.0e-6, reltol = 1.0e-6
        )
        @test successful_retcode(sol)
        @test sol.u[end] ≈ u0 * exp(-1) rtol = (T == ComplexF64 ? 1.0e-6 : 1.0e-4)
        @test_throws ArgumentError solve(prob, DFBDF(; linsolve = KrylovJL_GMRES()))
    end
end

@testset "Fixed-step implicit Euler with two Krylov iterations" begin
    prob = DAEProblem(
        (r, du, u, p, t) -> (r[1] = du[1] + u[1] - t; r[2] = u[2] - t; nothing),
        [0.0, 0.0], [0.0, 0.0], (0.0, 0.1); differential_vars = [true, false]
    )
    cold = KrylovJL_GMRES(; precs = Returns((I, I)), warm_start = LinearSolve.WarmStart.None)
    for linsolve in (KrylovJL_GMRES(), cold)
        sol = solve(
            prob, DFBDF(; linsolve); initializealg = SciMLBase.NoInit(), dt = 0.1, adaptive = false
        )
        @test successful_retcode(sol)
        @test sol.t[end] == 0.1
        @test sol.u[end] ≈ [0.1 / 11, 0.1] rtol = 1.0e-10
    end
end

# The matrix-free path never forms the Newton matrix: a SciMLOperator `jac_prototype` is
# rejected, and a supplied `jac` or `jvp` is not called while stepping.
@testset "DAEFunction Jacobian fields on the matrix-free path" begin
    linsolve = KrylovJL_GMRES()
    prob = DAEProblem(
        DAEFunction(
            decay!; jac = (J, du, u, p, γ, t) -> nothing,
            jac_prototype = MatrixOperator(zeros(1, 1))
        ), [-1.0], [1.0],
        (0.0, 1.0)
    )
    @test_throws ArgumentError init(prob, DFBDF(; linsolve))
    @test_throws ArgumentError init(prob, DFBDF())

    calls = Ref(0)
    jac!(J, du, u, p, γ, t) = (calls[] += 1; J .= (1 + γ) .* one.(J); nothing)
    jvp!(Jv, v, du, u, p, γ, t) = (calls[] += 1; @. Jv = (1 + γ) * v; nothing)
    prob = DAEProblem(DAEFunction(decay!; jac = jac!, jvp = jvp!), [-1.0], [1.0], (0.0, 1.0))
    sol = solve(
        prob, DFBDF(; linsolve); abstol = 1.0e-8, reltol = 1.0e-8,
        initializealg = SciMLBase.NoInit()
    )
    @test successful_retcode(sol)
    @test only(sol.u[end]) ≈ exp(-1) rtol = 1.0e-5
    @test calls[] == 0

    # `Wfact` and `Wfact_t` are not called either, and `W` still takes the step's `cj`.
    for kw in ((; Wfact_t = (W, u, p, γ, t) -> (calls[] += 1; nothing)), (; Wfact = (W, u, p, γ, t) -> (calls[] += 1; nothing)))
        calls[] = 0
        prob = DAEProblem(DAEFunction(decay!; kw...), [-1.0], [1.0], (0.0, 1.0))
        integrator = init(
            prob, DFBDF(; linsolve, max_order = Val(1)); dt = 1.0e-3, abstol = 1.0e-8,
            reltol = 1.0e-8, initializealg = SciMLBase.NoInit()
        )
        step!(integrator)
        W = integrator.cache.nlsolver.cache.W
        @test only(mul!([0.0], W, [1.0])) ≈ 1 + 1 / (integrator.t - integrator.tprev) rtol = 1.0e-12
        sol = solve(
            prob, DFBDF(; linsolve); abstol = 1.0e-8, reltol = 1.0e-8,
            initializealg = SciMLBase.NoInit()
        )
        @test successful_retcode(sol)
        @test only(sol.u[end]) ≈ exp(-1) rtol = 1.0e-5
        @test calls[] == 0
    end
end

# `cj` is a scalar, so the matrix-free `W` takes the current one every stage rather than when
# the step size moves past the cutoff that schedules a `precs` refresh. It once kept the
# first step's `cj` on a 10% step-size change.
@testset "Matrix-free W takes the current BDF coefficient" begin
    for autodiff in (AutoForwardDiff(), centered_fd)
        prob = DAEProblem(decay!, [-1.0], [1.0], (0.0, 1.0))
        integrator = init(
            prob, DFBDF(; linsolve = KrylovJL_GMRES(), autodiff, max_order = Val(1));
            dt = 1.0e-3, initializealg = SciMLBase.NoInit()
        )
        rtol = autodiff isa AutoFiniteDiff ? 1.0e-8 : 1.0e-12
        for h in (1.0e-3, 1.1e-3)
            set_proposed_dt!(integrator, h)
            step!(integrator)
            @test integrator.t - integrator.tprev ≈ h
            W = integrator.cache.nlsolver.cache.W
            @test only(mul!([0.0], W, [1.0])) ≈ 1 + 1 / (integrator.t - integrator.tprev) rtol = rtol
        end
        @test integrator.stats.njacs == 0
    end
end

# A centered finite-difference product evaluates both perturbed points of each of its two
# pushforwards; `stats.nf` once charged one evaluation per pushforward.
@testset "stats.nf counts every residual evaluation of a matrix-free DAE step" begin
    for autodiff in (AutoForwardDiff(), centered_fd)
        calls = Ref(0)
        counted!(r, du, u, p, t) = (calls[] += 1; @. r = du + u; nothing)
        prob = DAEProblem(counted!, [-1.0], [1.0], (0.0, 1.0))
        integrator = init(
            prob, DFBDF(; linsolve = KrylovJL_GMRES(), autodiff); dt = 0.01,
            initializealg = SciMLBase.NoInit()
        )
        calls₀, nf₀ = calls[], integrator.stats.nf
        step!(integrator)
        step!(integrator)
        @test calls[] - calls₀ == integrator.stats.nf - nf₀
    end
end
