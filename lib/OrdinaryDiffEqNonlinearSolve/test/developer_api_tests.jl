module ExternalNonlinearSolverClient

    using CommonSolve: init, step!
    using DiffEqBase: DEVerbosity
    using LineSearches: BackTracking
    using OrdinaryDiffEqCore:
        AbstractNLSolver, Convergence, Divergence, FastConvergence, SlowConvergence,
        VerySlowConvergence, isfirststage
    using OrdinaryDiffEqDifferentiation: update_W!
    using OrdinaryDiffEqNonlinearSolve:
        NLAnderson, NLFunctional, NLNewton, anderson, anderson!, build_nlsolver,
        can_smooth_est, compute_step!, du_alias_or_new, initial_η, initialize!, markfirststage!,
        nlsolve!, nlsolvefail
    using OrdinaryDiffEqSDIRK: ImplicitEuler
    using SciMLBase: ODEProblem

    function build_solver(prob, nlalg, iip; dt = 0.1)
        alg = ImplicitEuler(nlsolve = nlalg)
        u = copy(prob.u0)
        return build_nlsolver(
            alg, u, copy(u), prob.p, first(prob.tspan), dt, prob.f, zero(u),
            Float64, Float64, Float64, 1.0, 1.0, iip, DEVerbosity()
        )
    end

    function solve_stage(prob, nlalg, iip; dt = 0.1)
        alg = ImplicitEuler(nlsolve = nlalg)
        integrator = init(prob, alg; dt, adaptive = false)
        nlsolver = build_solver(prob, nlalg, iip; dt)
        initial_rate = initial_η(nlsolver, integrator)
        z = nlsolve!(nlsolver, integrator)
        return (; nlsolver, z, initial_rate)
    end

    function solve_integrator_step(prob, nlalg; dt = 0.1)
        integrator = init(prob, ImplicitEuler(nlsolve = nlalg); dt, adaptive = false)
        step!(integrator)
        return integrator.u
    end

    function damped_newton_step(rate, reltol)
        prob = ODEProblem((du, u, p, t) -> (du .= rate .* u), [1.0], (0.0, 1.0))
        half_step(ϕ, dϕ, ϕdϕ, α0, ϕ0, dϕ0) = BackTracking()(ϕ, dϕ, ϕdϕ, α0 / 2, ϕ0, dϕ0)
        alg = ImplicitEuler(nlsolve = NLNewton(relax = half_step))
        integrator = init(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-6, reltol)
        (; cache) = integrator
        (; nlsolver) = cache
        nlsolver.tmp .= prob.u0
        fill!(nlsolver.z, 0)
        nlsolver.iter = 1
        update_W!(nlsolver, integrator, cache, 1.0, false)
        initialize!(nlsolver, integrator)
        increment_norm = compute_step!(nlsolver, integrator, 1.0)
        return nlsolver.ztmp, increment_norm
    end

end

using .ExternalNonlinearSolverClient
using Test

const ExternalClient = ExternalNonlinearSolverClient

@testset "Developer nonlinear-solver API" begin
    oop_prob = ExternalClient.ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    iip_prob = ExternalClient.ODEProblem(
        (du, u, p, t) -> (du .= -u), [1.0], (0.0, 1.0)
    )

    functional = ExternalClient.build_solver(
        iip_prob, ExternalClient.NLFunctional(), Val(true)
    )
    @test functional isa ExternalClient.AbstractNLSolver
    @test !ExternalClient.can_smooth_est(functional)
    @test ExternalClient.markfirststage!(functional) === nothing

    du = ExternalClient.du_alias_or_new(functional, zeros(1))
    du_again = ExternalClient.du_alias_or_new(functional, zeros(1))
    @test du === du_again
    du[1] = 2.0
    @test ExternalClient.du_alias_or_new(functional, zeros(1)) == [2.0]

    newton = ExternalClient.build_solver(iip_prob, ExternalClient.NLNewton(), Val(true))
    @test ExternalClient.can_smooth_est(newton)
    @test ExternalClient.markfirststage!(newton) === nothing
    @test ExternalClient.isfirststage(newton)

    @test !ExternalClient.nlsolvefail(ExternalClient.FastConvergence)
    @test !ExternalClient.nlsolvefail(ExternalClient.Convergence)
    @test ExternalClient.nlsolvefail(ExternalClient.SlowConvergence)
    @test ExternalClient.nlsolvefail(ExternalClient.VerySlowConvergence)
    @test ExternalClient.nlsolvefail(ExternalClient.Divergence)

    alg = ExternalClient.NLFunctional(κ = 1.0e-10, max_iter = 20)
    integrator = ExternalClient.init(
        oop_prob, ExternalClient.ImplicitEuler(nlsolve = alg); dt = 0.1,
        adaptive = false
    )
    single_step_solver = ExternalClient.build_solver(oop_prob, alg, Val(false))
    @test ExternalClient.initial_η(single_step_solver, integrator) >= 0
    @test isfinite(ExternalClient.compute_step!(single_step_solver, integrator))

    oop_result = ExternalClient.solve_stage(oop_prob, alg, Val(false))
    @test !ExternalClient.nlsolvefail(oop_result.nlsolver)
    @test oop_result.initial_rate >= 0
    @test oop_result.z ≈ -1 / 11 atol = 1.0e-10

    anderson_alg = ExternalClient.NLAnderson(
        κ = 1.0e-10, max_iter = 20, max_history = 3, aa_start = 1
    )
    oop_anderson = ExternalClient.solve_stage(oop_prob, anderson_alg, Val(false))
    @test !ExternalClient.nlsolvefail(oop_anderson.nlsolver)
    @test oop_anderson.z ≈ -1 / 11 atol = 1.0e-10

    @test ExternalClient.solve_integrator_step(iip_prob, anderson_alg) ≈ [10 / 11] atol =
        1.0e-10
end

@testset "Callable Newton candidate norm" begin
    candidate, increment_norm = ExternalClient.damped_newton_step(-1.0, 0.0)
    @test candidate == [-0.25]
    @test increment_norm == 250_000.0

    candidate, increment_norm = ExternalClient.damped_newton_step(0.5, 1.0e-3)
    @test candidate == [0.5]
    @test increment_norm == 0.5 / (1.0e-6 + 1.0e-3 * 1.5)
end

@testset "resize_nlsolver! with a solver array" begin
    using OrdinaryDiffEqPDIRK: PDIRK44
    using OrdinaryDiffEqNonlinearSolve: resize_nlsolver!
    prob = ExternalClient.ODEProblem((du, u, p, t) -> (du .= -u), [1.0, 2.0], (0.0, 1.0))
    integrator = ExternalClient.init(prob, PDIRK44(); dt = 0.1)
    @test integrator.cache.nlsolver isa AbstractVector
    ExternalClient.step!(integrator)
    @test !any(nls -> nls.cache.firstcall, integrator.cache.nlsolver)
    resize!(integrator.u, 3)
    resize_nlsolver!(integrator, 3)
    for nls in integrator.cache.nlsolver
        @test axes(nls.z) == axes(integrator.u)
        @test nls.cache.firstcall
    end
end
