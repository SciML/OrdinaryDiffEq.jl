using OrdinaryDiffEqCore
using OrdinaryDiffEqTsit5: Tsit5
using DiffEqBase: DEVerbosity
using SciMLBase: SciMLBase, ODEProblem, ReturnCode, init
using SciMLLogging: WarnLevel
using Test

struct VectorSolverCache
    nlsolver::Vector{Int}
end

struct FakeIntegrator
    cache::VectorSolverCache
end

@testset "instability diagnostics with a vector of nonlinear solvers" begin
    integrator = FakeIntegrator(VectorSolverCache([1, 2]))
    @test OrdinaryDiffEqCore.instability_jacobian(integrator) === nothing
end

struct RetryScaleSolver <: OrdinaryDiffEqCore.AbstractNLSolver{Nothing, false}
    coefficient::Float64
end

OrdinaryDiffEqCore._singular_retry_overflows(dt, solver::RetryScaleSolver) =
    !isfinite(inv(dt * solver.coefficient))

@testset "Singular retries check every nonlinear solver's time scale" begin
    cache = (; nlsolvers = [RetryScaleSolver(1.0), RetryScaleSolver(0.125)])
    dt = floatmin(Float64)
    @test isfinite(inv(dt))
    @test OrdinaryDiffEqCore._singular_retry_overflows(dt, cache)
    @test !OrdinaryDiffEqCore._singular_retry_overflows(8dt, cache)
end

@testset "A singular step reports the cause of termination" begin
    prob = ODEProblem((u, p, t) -> -u, [1.0], (1.0, 2.0))
    verbose = DEVerbosity(;
        dt_epsilon = WarnLevel(), dt_min_unstable = WarnLevel(),
        newton_convergence = WarnLevel()
    )
    for (adaptive, dtmin, rejected_dt) in (
            (true, 0.0, eps(1.0) / 2), (true, 0.0, nextfloat(0.0)),
            (true, 0.01, 0.005), (false, 0.0, 0.1),
        )
        integ = init(prob, Tsit5(); adaptive, dtmin, dt = 0.1, verbose)
        integ.dt = rejected_dt
        integ.accept_step = false
        integ.last_stepfail = true
        OrdinaryDiffEqCore.mark_singular_stepfail!(integ)
        retcode = @test_logs (:warn, r"A singular matrix prevented a solver step") SciMLBase.check_error(integ)
        @test retcode === ReturnCode.Singular
    end

    integ = init(prob, Tsit5(); dtmin = 0.0, dt = 0.1, verbose)
    integ.dt = eps(1.0) / 2
    integ.accept_step = false
    retcode = @test_logs (:warn, r"dt was forced below floating point epsilon") SciMLBase.check_error(integ)
    @test retcode === ReturnCode.Unstable
end
