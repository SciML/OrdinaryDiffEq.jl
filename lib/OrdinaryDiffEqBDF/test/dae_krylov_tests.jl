using OrdinaryDiffEqBDF, LinearSolve, ADTypes, SciMLBase, Test
import IterativeSolvers
import OrdinaryDiffEqDifferentiation
using SciMLOperators: MatrixOperator
using LinearAlgebra: LinearAlgebra, I, Diagonal, SymTridiagonal, mul!
using Random: Random
import ForwardDiff
using ADTypes: AutoForwardDiff, AutoFiniteDiff, AutoFiniteDifferences, AutoSparse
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
    sol = solve(prob, DFBDF(; linsolve = KrylovJL_GMRES()); opts...)
    @test successful_retcode(sol)
    @test sol.stats.njacs == 0
    @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-6
    @test sol.u[end] ≈ exact rtol = 1.0e-6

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
    for s in (1.0, 1.0e-14, 1.0e-16)
        scaled! = (r, du, u, p, t) -> (@. r = s * (du + u); nothing)
        prob = DAEProblem(scaled!, -ones(4), ones(4), (0.0, 1.0))
        sol = solve(prob, DFBDF(; linsolve = KrylovJL_GMRES()); opts...)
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
    alg = DFBDF(; linsolve = KrylovJL_GMRES())
    for tol in (1.0e-7, 1.0e-8)
        sol = solve(prob, alg; abstol = tol, reltol = tol)
        @test successful_retcode(sol)
        @test maxerr(sol) < 1.0e-6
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

# The operator has no adjoint product, and LinearSolve hands some solvers no preconditioner,
# which drops the row scaling: MINARES returned `Success` with a wrong algebraic variable.
@testset "Unsupported linear solvers on the matrix-free DAE path" begin
    prob = DAEProblem(decay!, -ones(2), ones(2), (0.0, 1.0))
    for linsolve in (
                KrylovJL_MINARES(), KrylovJL_LSMR(), KrylovJL_CRAIGMR(), SimpleGMRES(),
                IterativeSolversJL_MINRES(),
            ), alg in (DImplicitEuler, DABDF2, DFBDF, DNordsieckBDF)

        @test_throws "KrylovJL_GMRES()" init(prob, alg(; linsolve))
    end
    # CG and MINRES take the row scaling; `decay!` has a symmetric Newton matrix.
    for linsolve in (KrylovJL_CG(), KrylovJL_MINRES())
        sol = solve(prob, DFBDF(; linsolve); abstol = 1.0e-8, reltol = 1.0e-8)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ fill(exp(-1), 2) rtol = 1.0e-5
    end
end

# The default `precs` of IterativeSolvers.jl is the identity, with which GMRES, CG and
# BiCGSTAB(l) returned `Success` with wrong values here. IDRS needs `W * x`.
@testset "IterativeSolvers solvers without precs on the matrix-free DAE path" begin
    F! = (r, du, u, p, t) -> (r[1] = 1.0e30 * (u[1] - 1.0e-14 * t); r[2] = u[2] - t; nothing)
    prob = DAEProblem(F!, zeros(2), zeros(2), (0.0, 1.0); differential_vars = [false, false])
    opts = (; dt = 0.1, adaptive = false, initializealg = SciMLBase.NoInit())
    for linsolve in (
                IterativeSolversJL_GMRES(), IterativeSolversJL_CG(), IterativeSolversJL_BICGSTAB(),
                IterativeSolversJL_IDRS(), IterativeSolversJL_IDRS(; precs = nothing),
            ), alg in (DImplicitEuler, DABDF2, DFBDF, DNordsieckBDF)

        @test_throws "KrylovJL_GMRES()" init(prob, alg(; linsolve); opts...)
    end
    for precs in (nothing, Returns((Diagonal([1.0e30, 1.0]), I)))
        sol = solve(prob, DImplicitEuler(; linsolve = IterativeSolversJL_GMRES(; precs)); opts...)
        @test successful_retcode(sol)
        @test sol.u[end][1] ≈ 1.0e-14 rtol = 1.0e-6
        @test sol.u[end][2] ≈ 1 rtol = 1.0e-6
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
    for linsolve in (KrylovJL_GMRES(), KrylovJL_FGMRES(), KrylovJL_BICGSTAB())
        sol = solve(
            prob, DFBDF(; linsolve); abstol = 1.0e-8, reltol = [0.0, 1.0e-7, 1.0e-7]
        )
        @test successful_retcode(sol)
        @test sol.u[end] ≈ exact atol = 1.0e-6
        @test sol.stats.njacs == 0
    end
end

# `precs` is refreshed against the Newton matrix of the current step.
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
    prob = DAEProblem(G!, zeros(2), ones(2), (0.0, 1.0); differential_vars = [false, false])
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
    prob = DAEProblem(H!, zeros(2), ones(2), (0.0, 1.0); differential_vars = [false, false])
    integrator = init(
        prob, DFBDF(; linsolve = KrylovJL_GMRES()); initializealg = SciMLBase.NoInit()
    )
    step!(integrator)
    throw_in_jvp[] = true
    @test_throws ErrorException step!(integrator)
    throw_in_jvp[] = false
    @test mul!(zeros(2), integrator.cache.nlsolver.cache.W, ones(2)) == ones(2)
end

# With `ldiv = false` Krylov.jl applies the left preconditioner with `mul!`.
struct MulOnlyPrec{V}
    d::V
end
LinearAlgebra.mul!(y::AbstractVector, P::MulOnlyPrec, x::AbstractVector) = (y .= P.d .* x; y)
@testset "Matrix-free DAE solve with an ldiv = false preconditioner" begin
    F! = (r, du, u, p, t) -> (r[1] = du[1] + u[1]^2; nothing)
    prob = DAEProblem(F!, [-1.0], [1.0], (0.0, 1.0))
    linsolve = KrylovJL_GMRES(; precs = Returns((MulOnlyPrec([0.5]), I)), ldiv = false)
    sol = solve(prob, DFBDF(; linsolve); abstol = 1.0e-8, reltol = 1.0e-8)
    @test successful_retcode(sol)
    @test sol.u[end] ≈ [0.5] rtol = 1.0e-5
end

# `precs` is first called for the first Newton iterate. DNordsieckBDF's predictor starts Newton
# at `du0`, where `F` is defined; DFBDF's starts at `du = 0`, outside the domain of `F`.
@testset "Matrix-free DAE precs first called at a stage" begin
    F! = (r, du, u, p, t) -> (r[1] = log(du[1] - 0.5) - log(0.5); nothing)
    prob = DAEProblem(F!, [1.0], [1.0], (0.0, 1.0))
    precs = (A, p) -> (Diagonal(mul!(zeros(1), A, ones(1))), I)
    sol = solve(
        prob, DNordsieckBDF(; linsolve = KrylovJL_GMRES(; precs));
        initializealg = SciMLBase.NoInit()
    )
    @test successful_retcode(sol)
    @test sol.u[end] ≈ [2.0] rtol = 1.0e-6

    # With a fixed step the first `precs` sees the first step's `cj = 1/dt` and `du0`:
    # `W = cj - 1 = 9` for `F = du - u`, which `cj = 1` would make singular.
    G! = (r, du, u, p, t) -> (r[1] = du[1] - u[1]; nothing)
    prob = DAEProblem(G!, [1.0], [1.0], (0.0, 1.0))
    seen = Tuple{Float64, Float64}[]
    precs = function (A, p)
        a = only(mul!(zeros(1), A, ones(1)))
        push!(seen, (a, only(p[1])))
        return (LinearAlgebra.lu(fill(a, 1, 1)), I)
    end
    sol = solve(
        prob, DImplicitEuler(; linsolve = KrylovJL_GMRES(; precs)); dt = 0.1,
        adaptive = false, initializealg = SciMLBase.NoInit()
    )
    @test successful_retcode(sol)
    @test sol.u[end] ≈ [inv(0.9)^10] rtol = 1.0e-8
    @test first(seen)[1] ≈ 9
    @test first(seen)[2] == 1
end

# Issue #1673's Robertson DAE.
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
    for linsolve in (KrylovJL_GMRES(), KrylovJL_FGMRES(), KrylovJL_BICGSTAB())
        sol = solve(prob, DFBDF(; linsolve); abstol = 1.0e-9, reltol = 1.0e-6)
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0e5
        @test sol.stats.njacs == 0
        @test maximum(abs(sum(u) - 1) for u in sol.u) < 1.0e-5
        @test maximum(abs, sol.u[end] - reference.u[end]) < 1.0e-5
    end
end

# A finite-difference product steps the whole state by one length, set by its norm. A
# component of 1e9 made the step in `u[2]` about 6e3, and the centered stencil returned
# `Success` with `u[2] ≈ 3e-9`.
@testset "Finite differences are rejected on the matrix-free DAE path" begin
    F! = (r, du, u, p, t) -> (r[1] = u[1] - 1.0e9; r[2] = u[2] + u[2]^3 - t; nothing)
    prob = DAEProblem(F!, zeros(2), [1.0e9, 0.0], (0.0, 0.1); differential_vars = [false, false])
    opts = (;
        dt = 0.1, abstol = 1.0e-6, reltol = 1.0e-6, initializealg = SciMLBase.NoInit(),
    )
    exact = 0.0990288524
    central = AutoFiniteDiff(; fdtype = Val(:central))
    finite_differences = (
        central, AutoSparse(central), AutoFiniteDiff(),
        AutoFiniteDiff(; fdtype = Val(:backward)), AutoFiniteDiff(; fdtype = Val(:complex)),
        AutoFiniteDifferences(; fdm = nothing),
    )
    for alg in (DImplicitEuler, DABDF2, DFBDF, DNordsieckBDF)
        for autodiff in finite_differences
            @test_throws ArgumentError init(
                prob, alg(; autodiff, linsolve = KrylovJL_GMRES()); opts...
            )
        end
        sol = solve(prob, alg(; linsolve = KrylovJL_GMRES()); opts...)
        @test successful_retcode(sol)
        @test sol.u[end][2] ≈ exact rtol = 1.0e-6
    end
    sol = solve(prob, DFBDF(; autodiff = central); opts...)
    @test successful_retcode(sol)
    @test sol.u[end][2] ≈ exact rtol = 1.0e-6
end

# Requires LinearSolve >= 5.19.1 (https://github.com/SciML/LinearSolve.jl/pull/1484), where
# `update_tolerances!` accepts `reltol` alone for IterativeSolvers backends. `bicgstabl` draws a random shadow residual, so every seed is checked.
const coupling = SymTridiagonal(fill(2.5, 20), fill(-1.0, 19))
coupled!(r, du, u, p, t) = (mul!(r, coupling, u); r .+= du; nothing)
struct TwoArgLdiv{V}
    d::V
end
LinearAlgebra.ldiv!(P::TwoArgLdiv, x::AbstractVector) = (x ./= P.d; x)
@testset "IterativeSolvers backends on the matrix-free DAE path" begin
    u0 = collect(range(0.4, 2.0; length = 20))
    prob = DAEProblem(coupled!, -coupling * u0, u0, (0.0, 0.2))
    exact = exp(-0.2 * Matrix(coupling)) * u0
    twoarg = Returns((TwoArgLdiv(fill(2.0, 20)), I))
    linsolves = (
        IterativeSolversJL_BICGSTAB(; precs = nothing),
        IterativeSolversJL_BICGSTAB(; precs = twoarg),
        IterativeSolversJL_GMRES(; precs = twoarg),
    )
    for linsolve in linsolves, seed in 1:12
        Random.seed!(seed)
        sol = solve(prob, DFBDF(; linsolve); abstol = 1.0e-9, reltol = 1.0e-6)
        @test successful_retcode(sol)
        @test sol.t[end] == 0.2
        @test sol.stats.njacs == 0
        @test maximum(abs, sol.u[end] - exact) < 1.0e-6
    end
end

# A user `precs` replaces the default row scaling and has to scale the rows of `F` itself.
@testset "Row-equilibrating precs on the matrix-free DAE path" begin
    F! = (r, du, u, p, t) -> (r[1] = 1.0e16 * (u[1] - 1 - t); r[2] = u[2] - 1 - t; nothing)
    prob = DAEProblem(F!, zeros(2), ones(2), (0.0, 1.0); differential_vars = [false, false])
    linsolve = KrylovJL_GMRES(; precs = Returns((Diagonal([1.0e16, 1.0]), I)))
    sol = solve(prob, DFBDF(; linsolve); initializealg = SciMLBase.NoInit())
    @test successful_retcode(sol)
    @test sol.u[end] ≈ [2.0, 2.0] rtol = 1.0e-8
end

# A residual norm sees the rows of `F` at the scale of the largest. Without row scaling GMRES
# returned `Success` with `u[2] ≈ 1`. The exact solution is `[1 + t, 1 + t]`.
@testset "Rows of F at disparate scales without precs" begin
    fixed! = (r, du, u, p, t) -> (r[1] = 1.0e16 * (u[1] - 1 - t); r[2] = u[2] - 1 - t; nothing)
    # The separation grows after the first step, so scales taken there would not do.
    growing! = (r, du, u, p, t) -> (r[1] = exp10(16t) * (u[1] - 1 - t); r[2] = u[2] - 1 - t; nothing)
    for F! in (fixed!, growing!), alg in (DImplicitEuler, DABDF2, DFBDF, DNordsieckBDF)
        prob = DAEProblem(F!, zeros(2), ones(2), (0.0, 1.0); differential_vars = [false, false])
        for linsolve in (KrylovJL_GMRES(), KrylovJL_FGMRES(), KrylovJL_BICGSTAB()),
                kw in ((;), (; dt = 0.1, adaptive = false))

            sol = solve(prob, alg(; linsolve); initializealg = SciMLBase.NoInit(), kw...)
            @test successful_retcode(sol)
            @test sol.t[end] ≈ 1
            @test sol.u[end] ≈ [2.0, 2.0] rtol = 1.0e-6
        end
    end
end

# One implicit Euler step of 1 from zero, without `precs`.
@testset "Default row scaling of a matrix-free DAE solve" begin
    function onestep(F!, linsolve; n = 2)
        prob = DAEProblem(F!, zeros(n), zeros(n), (0.0, 1.0); differential_vars = falses(n))
        return solve(
            prob, DImplicitEuler(; linsolve); dt = 1.0, adaptive = false, abstol = 1.0e-6,
            initializealg = SciMLBase.NoInit()
        )
    end
    # Krylov.jl multiplies by the preconditioners with `ldiv = false`. With `ldiv = true` a
    # warm-started GMRES broke down in the second Newton iteration.
    F! = (r, du, u, p, t) -> (r[1] = 1.0e16 * (u[1] - 1.0e-14 * t); r[2] = u[2] - t; nothing)
    for ldiv in (true, false), krylov in (KrylovJL_GMRES, KrylovJL_FGMRES, KrylovJL_BICGSTAB)
        sol = onestep(F!, krylov(; ldiv))
        @test successful_retcode(sol)
        @test sol.u[end] ≈ [1.0e-14, 1.0] rtol = 1.0e-6
        @test sol.u[end][1] ≈ 1.0e-14 rtol = 1.0e-6
    end
    # The first row is orthogonal, exactly or to rounding, to one of the vectors that
    # `DAERowPrecs` estimates the row sizes with.
    probes = ([1 + cos(1.0), cos(4.0) - 1], [1 + sin(1.0), 1 + sin(8.0)])
    for (a, b) in probes, δ in (0, 1.0e-15, 1.0e-12), c in (0, 1)
        F! = (r, du, u, p, t) -> begin
            r[1] = b * (1 + δ) * u[1] - a * u[2] - 10t
            r[2] = u[2] - c * t
            nothing
        end
        sol = onestep(F!, KrylovJL_GMRES())
        @test successful_retcode(sol)
        @test sol.u[end] ≈ [(10 + a * c) / (b * (1 + δ)), c] rtol = 1.0e-6
    end
    # `H` is exactly zero on both vectors.
    a, b = [map(j -> f(j) + copysign(1, f(j)), 1:3) for f in (j -> cos(j^2), j -> sin(j^3))]
    minor(x, i) = a[1] * x[i] - a[i] * x[1]
    H(x) = minor(b, 2) * minor(x, 3) - minor(b, 3) * minor(x, 2)
    @test iszero(H(a)) && iszero(H(b))
    for s in (1, 1.0e-10, 1.0e-20), c in (0, 1), linsolve in (KrylovJL_GMRES(), KrylovJL_BICGSTAB())
        F! = (r, du, u, p, t) -> begin
            r[1] = u[1] - c * t
            r[2] = u[2] - c * t
            r[3] = s * (H(u) - 10t)
            nothing
        end
        sol = onestep(F!, linsolve; n = 3)
        correct = isapprox(
            sol.u[end], [c, c, (10 - H([c, c, 0])) / H([0, 0, 1])]; rtol = 1.0e-6
        )
        # BiCGStab may fail on the unscaled row in tiny units, but not with `Success`.
        @test successful_retcode(sol) ? correct : s == 1.0e-20
    end
    # A row that is zero at the first iterate cannot be solved for, however small its residual.
    for s in (1, 1.0e-20)
        F! = (r, du, u, p, t) -> (r[1] = u[1] + u[1]^2 - t; r[2] = s * (u[2]^2 - 1); nothing)
        @test !successful_retcode(onestep(F!, KrylovJL_GMRES()))
    end
end

# With automatic step selection no step size exists when the linear solver is built; `cj = 1`
# there made this Newton matrix `cj - 1` zero and the factorization threw.
@testset "Matrix-free DAE precs with an automatic first step" begin
    F! = (r, du, u, p, t) -> (r[1] = du[1] - u[1] + 1 + t; nothing)
    prob = DAEProblem(F!, [0.0], [1.0], (0.0, 1.0))
    for alg in (DImplicitEuler, DABDF2, DFBDF, DNordsieckBDF)
        seen = Float64[]
        precs = function (A, p)
            push!(seen, only(mul!(zeros(1), A, ones(1))))
            return (LinearAlgebra.lu(fill(last(seen), 1, 1)), I)
        end
        sol = solve(prob, alg(; linsolve = KrylovJL_GMRES(; precs)); abstol = 1.0e-6, reltol = 1.0e-6)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ [3 - exp(1)] rtol = 1.0e-2
        # `W = cj - 1`, and the first step is far below 1.
        @test first(seen) > 1.0e3
    end
end

# Float32 has little room between the scales of `F` and the error weights and GMRES's absolute
# breakdown threshold (6e-6), and `inv` of a subnormal residual norm overflows.
@testset "Float32 matrix-free DAE solves near the floating point limits" begin
    opts = (; adaptive = false, initializealg = SciMLBase.NoInit())
    F! = (r, du, u, p, t) -> (r[1] = du[1] - 1; nothing)
    prob = DAEProblem(F!, Float32[1], Float32[0], (0.0f0, 1.0f0))
    sol = solve(prob, DImplicitEuler(; linsolve = KrylovJL_GMRES()); dt = 1.0f0, abstol = 1.0f-6, opts...)
    @test successful_retcode(sol)
    @test sol.u[end] ≈ Float32[1]

    # The first residual is `[-1f-40, 0]`, subnormal, with error weights near one.
    G! = (r, du, u, p, t) -> (r[1] = 1.0f-38 * (u[1] - t); r[2] = 1.0f-38 * u[2]; nothing)
    prob = DAEProblem(
        G!, zeros(Float32, 2), zeros(Float32, 2), (0.0f0, 0.01f0); differential_vars = [false, false]
    )
    sol = solve(prob, DImplicitEuler(; linsolve = KrylovJL_GMRES()); dt = 0.01f0, abstol = 1.0f0, opts...)
    @test successful_retcode(sol)
    @test sol.u[end] ≈ Float32[0.01, 0] rtol = 1.0f-3
end

# ForwardDiff cannot dual a complex number and finite differences are rejected, so complex
# states take the assembled Newton matrix.
@testset "Complex states on the matrix-free DAE path" begin
    for T in (ComplexF64, ComplexF32)
        u0 = T[1 + 2im, 0.5 - 1im]
        prob = DAEProblem(decay!, -u0, u0, (real(T)(0), real(T)(1)))
        central = AutoFiniteDiff(; fdtype = Val(:central))
        @test_throws ArgumentError solve(prob, DFBDF(; linsolve = KrylovJL_GMRES()))
        @test_throws ArgumentError init(
            prob, DFBDF(; autodiff = central, linsolve = KrylovJL_GMRES())
        )
        sol = solve(prob, DFBDF(; autodiff = central); abstol = 1.0e-6, reltol = 1.0e-6)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ u0 * exp(-1) rtol = (T == ComplexF64 ? 1.0e-5 : 1.0e-4)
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
    prob = DAEProblem(decay!, [-1.0], [1.0], (0.0, 1.0))
    integrator = init(
        prob, DFBDF(; linsolve = KrylovJL_GMRES(), max_order = Val(1));
        dt = 1.0e-3, initializealg = SciMLBase.NoInit()
    )
    for h in (1.0e-3, 1.1e-3)
        set_proposed_dt!(integrator, h)
        step!(integrator)
        @test integrator.t - integrator.tprev ≈ h
        W = integrator.cache.nlsolver.cache.W
        @test only(mul!([0.0], W, [1.0])) ≈ 1 + 1 / (integrator.t - integrator.tprev) rtol = 1.0e-12
    end
    @test integrator.stats.njacs == 0
end

@testset "stats.nf counts every residual evaluation of a matrix-free DAE step" begin
    calls = Ref(0)
    counted!(r, du, u, p, t) = (calls[] += 1; @. r = du + u; nothing)
    prob = DAEProblem(counted!, [-1.0], [1.0], (0.0, 1.0))
    integrator = init(
        prob, DFBDF(; linsolve = KrylovJL_GMRES()); dt = 0.01,
        initializealg = SciMLBase.NoInit()
    )
    calls₀, nf₀ = calls[], integrator.stats.nf
    step!(integrator)
    step!(integrator)
    @test calls[] - calls₀ == integrator.stats.nf - nf₀
end
