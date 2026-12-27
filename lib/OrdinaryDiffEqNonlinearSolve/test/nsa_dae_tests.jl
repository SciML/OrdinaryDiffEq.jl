using OrdinaryDiffEqBDF
using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using NonlinearSolve: DFSane, NewtonRaphson, SimpleBroyden, SimpleNewtonRaphson
using ADTypes, LinearAlgebra, SciMLBase
using Test

# Robertson in fully implicit residual form, third equation algebraic. The stage residual of
# a `DAEProblem` goes through `daenlf`/`oopdaenlf`, which are the only callers of the
# `DAEFunction` methods of `_compute_rhs!`/`_compute_rhs` — a signature the adapters used to
# disagree with, so every `NonlinearSolveAlg` call on a true DAE raised a `MethodError`.
function rober_dae!(out, du, u, p, t)
    k₁, k₂, k₃ = p
    out[1] = -k₁ * u[1] + k₃ * u[2] * u[3] - du[1]
    out[2] = k₁ * u[1] - k₂ * u[2]^2 - k₃ * u[2] * u[3] - du[2]
    out[3] = u[1] + u[2] + u[3] - 1.0
    return nothing
end

function rober_dae(du, u, p, t)
    k₁, k₂, k₃ = p
    return [
        -k₁ * u[1] + k₃ * u[2] * u[3] - du[1],
        k₁ * u[1] - k₂ * u[2]^2 - k₃ * u[2] * u[3] - du[2],
        u[1] + u[2] + u[3] - 1.0,
    ]
end

# Equivalent singular-mass-matrix ODE, for a reference independent of the DAE solvers.
function rober_mm!(du, u, p, t)
    k₁, k₂, k₃ = p
    du[1] = -k₁ * u[1] + k₃ * u[2] * u[3]
    du[2] = k₁ * u[1] - k₂ * u[2]^2 - k₃ * u[2] * u[3]
    du[3] = u[1] + u[2] + u[3] - 1.0
    return nothing
end

const P = [0.04, 3.0e7, 1.0e4]
const U0 = [1.0, 0.0, 0.0]
const DU0 = [-0.04, 0.04, 0.0]
const TSPAN = (0.0, 1.0e4)
const DVARS = [true, true, false]

prob_iip = DAEProblem(rober_dae!, DU0, U0, TSPAN, P; differential_vars = DVARS)
prob_oop = DAEProblem(
    DAEFunction{false}(rober_dae), DU0, U0, TSPAN, P; differential_vars = DVARS
)
prob_mm = ODEProblem(
    ODEFunction(rober_mm!; mass_matrix = [1.0 0 0; 0 1.0 0; 0 0 0]), U0, TSPAN, P
)
uref = solve(prob_mm, Rodas5P(); reltol = 1.0e-12, abstol = 1.0e-12).u[end]

nsa(ad) = NonlinearSolveAlg(NewtonRaphson(; autodiff = ad))

@testset "NonlinearSolveAlg solves a true DAEProblem" begin
    @testset "$pname / $aname / $adname" for (pname, prob) in
            (("in-place", prob_iip), ("out-of-place", prob_oop)),
            (aname, ALG) in (("DFBDF", DFBDF), ("DImplicitEuler", DImplicitEuler)),
            (adname, ad) in
            (("AutoFiniteDiff", AutoFiniteDiff()), ("AutoForwardDiff", AutoForwardDiff()))

        sol = solve(prob, ALG(nlsolve = nsa(ad)); reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)

        ref = solve(prob, ALG(); reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(ref)

        # Right answer, not merely a successful retcode: within the accuracy `NLNewton`
        # itself reaches on this problem at this tolerance.
        tol = 4 * maximum(abs, (ref.u[end] .- uref) ./ max.(abs.(uref), 1.0e-8)) + 1.0e-6
        @test maximum(abs, (sol.u[end] .- uref) ./ max.(abs.(uref), 1.0e-8)) < tol

        # And it must get there by taking a comparable number of steps: a stage that never
        # converges still integrates the problem, just with `dt` driven to nothing.
        @test 0.25 < sol.stats.naccept / ref.stats.naccept < 4
    end
end

# An inner solver without an iterator interface solves each stage of the out-of-place residual.
@testset "SimpleNonlinearSolve inner solver on a DAE, $pname" for (pname, prob) in (
        ("in-place", prob_iip), ("out-of-place", prob_oop),
    )

    inner = SimpleNewtonRaphson(autodiff = AutoFiniteDiff())
    sol = solve(prob, DFBDF(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-6, abstol = 1.0e-9)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ uref rtol = 1.0e-3
end

# The stored Jacobians use the inner solver's backend: this residual cannot take dual numbers.
@testset "DAE residual for finite differences only, $(iip ? "in-place" : "out-of-place"), $(nameof(ALG))" for iip in (true, false),
        ALG in (DFBDF, DImplicitEuler)

    f(du::Vector{Float64}, u::Vector{Float64}, p, t) = [du[1] + u[1], u[2] - 2u[1]]
    f(r, du::Vector{Float64}, u::Vector{Float64}, p, t) = (r .= f(du, u, p, t); nothing)
    prob = DAEProblem{iip}(f, [-1.0, -2.0], [1.0, 2.0], (0.0, 1.0); differential_vars = [true, false])
    ref = solve(prob, ALG(autodiff = AutoFiniteDiff()); reltol = 1.0e-6, abstol = 1.0e-8)
    sol = solve(prob, ALG(nlsolve = NonlinearSolveAlg()); reltol = 1.0e-6, abstol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ exp(-1) * [1.0, 2.0] rtol = 1.0e-2
    @test sol.stats.naccept ≈ ref.stats.naccept rtol = 0.1
    @test sol.stats.njacs ≈ ref.stats.njacs atol = 1

    integ = init(prob, ALG(nlsolve = NonlinearSolveAlg(DFSane())))
    @test integ.cache.nlsolver.cache.W === nothing
end

# These inner solvers have no `init`, so each iteration builds its own stage problem. The exact
# solution is `[exp(-t / 2), exp(-t / 2) / 2]`.
@testset "Inner solvers without `init` solve a DAEProblem" begin
    linear(du, u, p, t) = [du[1] + u[1] - u[2], u[2] - u[1] / 2]
    linear!(out, du, u, p, t) = (out .= linear(du, u, p, t); nothing)
    exact = [exp(-0.5), exp(-0.5) / 2]
    @testset "iip = $iip, $(nameof(typeof(inner))), $(nameof(ALG))" for iip in (true, false),
            inner in (SimpleNewtonRaphson(autodiff = AutoForwardDiff()), SimpleBroyden()),
            (ALG, tol) in ((DFBDF, 1.0e-6), (DABDF2, 1.0e-3), (DImplicitEuler, 1.0e-3))

        prob = DAEProblem{iip}(
            iip ? linear! : linear, [-0.5, -0.25], [1.0, 0.5], (0.0, 1.0);
            differential_vars = [true, false]
        )
        kwargs = ALG === DImplicitEuler ? (; dt = 1.0e-3, adaptive = false) :
            (; reltol = 1.0e-8, abstol = 1.0e-8)
        sol = solve(prob, ALG(nlsolve = NonlinearSolveAlg(inner)); kwargs...)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ exact rtol = tol
        ref = solve(prob, ALG(); kwargs...)
        @test sol.stats.naccept < 2 * ref.stats.naccept
    end
end

@testset "In-place ComplexF64 DAEProblem falls back from ForwardDiff" begin
    f!(r, du, u, p, t) = (r[1] = du[1] + 2u[1] - 0.5u[2]; r[2] = u[2] - 0.5u[1]; nothing)
    prob = DAEProblem{true}(
        f!, ComplexF64[-1.75 - 0.875im, -0.875 - 0.4375im],
        ComplexF64[1.0 + 0.5im, 0.5 + 0.25im], (0.0, 1.0);
        differential_vars = [true, false]
    )
    for ALG in (DFBDF, DImplicitEuler, DABDF2),
            inner in (NewtonRaphson(), NewtonRaphson(autodiff = AutoForwardDiff()))

        sol = solve(prob, ALG(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-4, abstol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        ref = solve(prob, ALG(); reltol = 1.0e-4, abstol = 1.0e-6)
        @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-3
    end
end

@testset "with_inner_autodiff keeps same-backend inner options" begin
    outer_fd = AutoFiniteDiff(fdtype = Val(:forward))
    inner_fd = AutoFiniteDiff(fdtype = Val(:central))
    alg_fd = OrdinaryDiffEqNonlinearSolve.with_inner_autodiff(
        DFBDF(autodiff = outer_fd), NonlinearSolveAlg(NewtonRaphson(autodiff = inner_fd))
    )
    @test OrdinaryDiffEqNonlinearSolve.alg_autodiff(alg_fd).fdtype == Val(:central)

    outer_fw = AutoForwardDiff(chunksize = 1)
    inner_fw = AutoForwardDiff(chunksize = 3)
    alg_fw = OrdinaryDiffEqNonlinearSolve.with_inner_autodiff(
        DFBDF(autodiff = outer_fw), NonlinearSolveAlg(NewtonRaphson(autodiff = inner_fw))
    )
    @test OrdinaryDiffEqNonlinearSolve.alg_autodiff(alg_fw) == inner_fw
end
