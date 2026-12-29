using OrdinaryDiffEq, Test
import OrdinaryDiffEqCore
using OrdinaryDiffEqBDF, OrdinaryDiffEqFeagin, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqHighOrderRK, OrdinaryDiffEqSSPRK
using OrdinaryDiffEqLowStorageRK, OrdinaryDiffEqQPRK
using OrdinaryDiffEqStabilizedRK
using OrdinaryDiffEqExplicitRK
using OrdinaryDiffEqFunctionMap
using OrdinaryDiffEqExponentialRK
using OrdinaryDiffEqAdamsBashforthMoulton
using OrdinaryDiffEqExtrapolation
using OrdinaryDiffEqFIRK: AdaptiveRadau, RadauIIA9, RadauIIA5, RadauIIA3
using LinearAlgebra
using SciMLOperators: MatrixOperator

# define the counting variable
const STEP_LIMITER_VAR = Ref(0)
# define the step_limiter! function which just counts the number of step_limiter calls
step_limiter!(u, integrator, p, t) = STEP_LIMITER_VAR[] += 1
stage_limiter!(u, integrator, p, t) = STEP_LIMITER_VAR[] += 1

# This function tests the step limiter functionality of an ODE solver.
function test_step_limiter(alg_type)
    STEP_LIMITER_VAR[] = 0 # reset the counting variable
    prob = ODEProblem((du, u, p, t) -> du .= u, [1.0], (0.0, 1.0))

    sol = solve(prob, alg_type(), dt = 0.1; step_limiter = step_limiter!)

    return @test sol.stats.naccept == STEP_LIMITER_VAR[]
end

@testset "Step_limiter Test" begin
    # it only catches the most basic errors, i.e. if the step_limiter! function is not called
    # or called more then one time

    # test the step_limiter! function on one representative per solver family
    # (solve-level `step_limiter` is applied centrally in OrdinaryDiffEqCore;
    # BDF also calls `cache.step_limiter!` internally).
    alg_types = [
        QNDF, FBDF, ABDF2,
        ImplicitEuler, TRBDF2, KenCarp4,
        Rodas5P,
        RadauIIA5,
        Euler, RK4, OwrenZen3,
        Tsit5, DP8, Feagin10, Vern7, QPRK98,
        SSPRK43,
        CarpenterKennedy2N54, RDPK3SpFSAL35,
        ParsaniKetchesonDeconinck3S32, CKLLSRK54_3C,
        ExplicitRK, FunctionMap,
        ROCK2, RKC, ESERK4, TSRKC2, RKL2,
    ]

    for alg_type in alg_types
        test_step_limiter(alg_type)
    end

    STEP_LIMITER_VAR[] = 0
    prob = ODEProblem((du, u, p, t) -> du .= u, [1.0], (0.0, 1.0))
    integrator = init(
        prob, Tsit5(); dt = 1.0, abstol = 1.0e-12, reltol = 1.0e-12,
        step_limiter = step_limiter!, save_everystep = false
    )
    step!(integrator)
    @test integrator.stats.nreject > 0
    @test integrator.stats.naccept == STEP_LIMITER_VAR[]

    # Supplying `stage_limiter` to a method that does not apply stage limiters
    # errors (by default) rather than silently dropping it.
    STEP_LIMITER_VAR[] = 0
    @test_throws ErrorException solve(
        prob, FunctionMap(), dt = 0.1; stage_limiter = stage_limiter!
    )
    @test STEP_LIMITER_VAR[] == 0

    # The check is gated on the `stage_limiter_unused` verbosity toggle, so it can
    # be lowered (`WarnLevel`) or turned off (`Silent`) to allow the unused limiter.
    STEP_LIMITER_VAR[] = 0
    sol = solve(
        prob, FunctionMap(), dt = 0.1; stage_limiter = stage_limiter!,
        verbose = OrdinaryDiffEqCore.DEVerbosity(
            stage_limiter_unused = OrdinaryDiffEqCore.SciMLLogging.Silent()
        )
    )
    @test sol.retcode == ReturnCode.Success
end

@testset "Solve-level step_limiter Test" begin
    prob = ODEProblem((du, u, p, t) -> du .= u, [1.0], (0.0, 1.0))

    for alg in (AB3(), VCAB3(), AitkenNeville())
        STEP_LIMITER_VAR[] = 0
        sol = solve(prob, alg, dt = 0.1; step_limiter = step_limiter!)
        @test sol.stats.naccept == STEP_LIMITER_VAR[]
    end
end

@testset "Solve-level step_limiter refreshes FSAL derivatives" begin
    f!(du, u, p, t) = (du .= -u)
    prob = ODEProblem(f!, [1.0], (0.0, 1.0))
    function clamp_endpoint!(u, integrator, p, t)
        u[1] = min(u[1], 0.5)
        return nothing
    end

    # The projection is deliberately not part of the embedded error estimate, but
    # it must invalidate an FSAL value computed at the unprojected endpoint.
    for alg in (TRBDF2(), Tsit5())
        integrator = init(
            prob, alg; dt = 0.1, adaptive = true, abstol = 1.0e-8,
            reltol = 1.0e-8, step_limiter = clamp_endpoint!, save_everystep = false
        )
        step!(integrator)
        step!(integrator)

        expected_fsal = similar(integrator.fsalfirst)
        integrator.f(expected_fsal, integrator.uprev, integrator.p, integrator.tprev)
        @test integrator.fsalfirst ≈ expected_fsal
    end

    oop_prob = ODEProblem((u, p, t) -> -u, [1.0], (0.0, 1.0))
    integrator = init(
        oop_prob, Tsit5(); dt = 0.1, adaptive = true, abstol = 1.0e-8,
        reltol = 1.0e-8, step_limiter = clamp_endpoint!, save_everystep = false
    )
    step!(integrator)
    step!(integrator)
    @test integrator.fsalfirst ≈ integrator.f(
        integrator.uprev, integrator.p, integrator.tprev
    )
end

@testset "Non-trivial step_limiter refresh cost" begin
    prob = ODEProblem((du, u, p, t) -> du .= -u, [1.0], (0.0, 0.3))
    no_op_limiter!(u, integrator, p, t) = nothing

    baseline = solve(prob, Tsit5(); dt = 0.1, adaptive = false, save_everystep = false)
    limited = solve(
        prob, Tsit5(); dt = 0.1, adaptive = false,
        step_limiter = no_op_limiter!, save_everystep = false
    )

    @test limited.stats.naccept == baseline.stats.naccept
    # The terminal endpoint needs no refresh because no subsequent step uses it.
    @test limited.stats.nf == baseline.stats.nf + limited.stats.naccept - 1
end

@testset "ExponentialRK step_limiter Test" begin
    A = [-1.0 0.5; 0.0 -2.0]
    L = MatrixOperator(A)
    function nonlinear!(du, u, p, t)
        du .= 0.0
        return nothing
    end
    split_prob = SplitODEProblem(SplitFunction(L, nonlinear!), [1.0, 1.0], (0.0, 0.2))

    for alg_type in (LawsonEuler, ETDRK4, ETD2, EPIRK4s3A, EXPRB53s3)
        STEP_LIMITER_VAR[] = 0
        sol = solve(split_prob, alg_type(), dt = 0.1; step_limiter = step_limiter!)
        @test sol.stats.naccept == STEP_LIMITER_VAR[]
    end

    function clamp_split_endpoint!(u, integrator, p, t)
        u[1] = min(u[1], 0.5)
        return nothing
    end
    integrator = init(
        split_prob, ETD2(); dt = 0.1, step_limiter = clamp_split_endpoint!,
        save_everystep = false
    )
    step!(integrator)
    step!(integrator)
    @test integrator.fsalfirst.lin ≈ A * integrator.uprev
    @test iszero(integrator.fsalfirst.nl)

    nonlinear_oop(u, p, t) = 0.1 .* u
    oop_split_prob = SplitODEProblem(
        SplitFunction(L, nonlinear_oop), [1.0, 1.0], (0.0, 0.2)
    )
    integrator = init(
        oop_split_prob, ETD2(); dt = 0.1, step_limiter = clamp_split_endpoint!,
        save_everystep = false
    )
    step!(integrator)
    step!(integrator)
    @test integrator.fsalfirst.lin ≈ A * integrator.uprev
    @test integrator.fsalfirst.nl ≈ nonlinear_oop(
        integrator.uprev, nothing, integrator.tprev
    )
    @test integrator.fsalfirst.nlprev ≈ nonlinear_oop(oop_split_prob.u0, nothing, 0.0)

    callback = DiscreteCallback(
        (u, t, integrator) -> true,
        integrator -> (integrator.u .= min.(integrator.u, 0.5));
        save_positions = (false, false)
    )
    integrator = init(
        split_prob, ETD2(); dt = 0.1, callback,
        save_everystep = false, dense = false
    )
    step!(integrator)
    step!(integrator)
    @test integrator.fsalfirst.lin ≈ A * integrator.uprev
    @test iszero(integrator.fsalfirst.nl)

    function linear_f!(du, u, p, t)
        mul!(du, A, u)
        return nothing
    end
    function linear_jac!(J, u, p, t)
        J .= A
        return nothing
    end
    exprb_prob = ODEProblem(
        ODEFunction(linear_f!; jac = linear_jac!), [1.0, 1.0],
        (0.0, 0.2)
    )

    for alg_type in (Exprb32, Exprb43)
        STEP_LIMITER_VAR[] = 0
        sol = solve(exprb_prob, alg_type(), dt = 0.1; step_limiter = step_limiter!)
        @test sol.stats.naccept == STEP_LIMITER_VAR[]
    end
end

@testset "Deprecated per-algorithm limiter fields are honored" begin
    prob = ODEProblem((du, u, p, t) -> du .= u, [1.0], (0.0, 1.0))

    # A non-trivial `step_limiter!` field (old API) is routed into the solve-level
    # path and still applied once per accepted step.
    STEP_LIMITER_VAR[] = 0
    sol = solve(prob, SSPRK43(; step_limiter! = step_limiter!), dt = 0.1)
    @test STEP_LIMITER_VAR[] > 0
    @test sol.stats.naccept == STEP_LIMITER_VAR[]

    # A non-trivial `stage_limiter!` field (old API) is still applied.
    STEP_LIMITER_VAR[] = 0
    solve(prob, SSPRK43(; stage_limiter! = stage_limiter!), dt = 0.1)
    @test STEP_LIMITER_VAR[] > 0
end

# Enforce that the `has_stage_limiter` trait matches the implementation and that
# stage limiters receive the integrator and are never handed `uprev` directly.
# All three invariants share one `solve` call per algorithm to avoid redundant compilation.
@testset "has_stage_limiter trait and stage limiter invariants" begin
    prob = ODEProblem((du, u, p, t) -> du .= u, [1.0, 1.0], (0.0, 1.0))
    calls = Ref(0)
    integrator_ok = Ref(true)
    not_uprev = Ref(true)
    slim! = function (u, integrator, p, t)
        calls[] += 1
        integrator isa SciMLBase.DEIntegrator || (integrator_ok[] = false)
        u === integrator.uprev && (not_uprev[] = false)
        return nothing
    end

    # Representative opted-in methods across every stage-limiter-supporting family.
    supported = [
        Euler, Heun, Ralston, Midpoint, RK4, BS3, OwrenZen3, DP5, Tsit5,
        Vern6, Vern9, DP8, TanYam7, TsitPap8, QPRK98, ExplicitRK,
        SSPRK22, SSPRK43, SSPRK104, SSPRK932,
        CarpenterKennedy2N54, ORK256, RDPK3Sp35, NDBLSRK124,
        Rosenbrock23, Rosenbrock32, ROS3P, Rodas4, Rodas5P,
        ROCK2, ROCK4, RKC, RKMC2, ESERK4, ESERK5, SERK2, TSRKC2, TSRKC3,
        RKL1, RKL2, RKG1, RKG2,
    ]
    for A in supported
        alg = A()
        @test OrdinaryDiffEqCore.has_stage_limiter(alg)
        calls[] = 0
        integrator_ok[] = true
        not_uprev[] = true
        solve(prob, alg, dt = 0.1; stage_limiter = slim!)
        @test calls[] > 0
        @test integrator_ok[]
        @test not_uprev[]
    end

    # Methods that do not apply stage limiters (including ones that merely carry a
    # vestigial `stage_limiter!` field) must reject the keyword.
    unsupported = [
        FunctionMap, ImplicitEuler, KenCarp4,
        AB3, AitkenNeville, CKLLSRK54_3C, ParsaniKetchesonDeconinck3S32,
    ]
    for A in unsupported
        alg = A()
        @test !OrdinaryDiffEqCore.has_stage_limiter(alg)
        @test_throws ErrorException solve(prob, alg, dt = 0.1; stage_limiter = slim!)
    end
end

@testset "uprev is stable across one step" begin
    prob = ODEProblem((du, u, p, t) -> du .= u, [-1.0], (0.0, 0.1))
    seen = Float64[]
    positivity! = function (u, integrator, p, t)
        push!(seen, integrator.uprev[1])
        @. u = max(u, 0.0)
        return nothing
    end
    solve(prob, QPRK98(), dt = 0.1, adaptive = false; stage_limiter = positivity!)
    @test !isempty(seen)
    @test all(==(seen[1]), seen)
end
