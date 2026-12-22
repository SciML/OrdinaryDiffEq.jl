module ExternalNonlinearSolverClient

    using CommonSolve: init, step!
    using DiffEqBase: DEVerbosity
    using OrdinaryDiffEqCore:
        AbstractNLSolver, Convergence, Divergence, FastConvergence, SlowConvergence,
        VerySlowConvergence, isfirststage
    using OrdinaryDiffEqNonlinearSolve: OrdinaryDiffEqNonlinearSolve,
        NLAnderson, NLFunctional, NLNewton, NonlinearSolveAlg, anderson, anderson!, build_nlsolver,
        can_smooth_est, compute_step!, current_jacobian, du_alias_or_new, initial_η, markfirststage!,
        nlsolve!, nlsolvefail
    using OrdinaryDiffEqSDIRK: ImplicitEuler
    using SciMLBase: ODEProblem

    # Nonlinear solvers of another package, with none of the fields of `NLSolver`.
    struct WithoutJacobian <: AbstractNLSolver{Nothing, true} end
    struct WithJacobian{JType} <: AbstractNLSolver{Nothing, true}
        J::JType
    end
    OrdinaryDiffEqNonlinearSolve.current_jacobian(nlsolver::WithJacobian) = nlsolver.J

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
    @test ExternalClient.current_jacobian(functional) === nothing
    @test ExternalClient.markfirststage!(functional) === nothing

    du = ExternalClient.du_alias_or_new(functional, zeros(1))
    du_again = ExternalClient.du_alias_or_new(functional, zeros(1))
    @test du === du_again
    du[1] = 2.0
    @test ExternalClient.du_alias_or_new(functional, zeros(1)) == [2.0]

    newton = ExternalClient.build_solver(iip_prob, ExternalClient.NLNewton(), Val(true))
    @test ExternalClient.can_smooth_est(newton)
    for nlalg in (ExternalClient.NLNewton(), ExternalClient.NonlinearSolveAlg())
        stepped = ExternalClient.init(
            iip_prob, ExternalClient.ImplicitEuler(nlsolve = nlalg); dt = 0.1,
            adaptive = false
        )
        ExternalClient.step!(stepped)
        @test ExternalClient.current_jacobian(stepped.cache.nlsolver) == fill(-1.0, 1, 1)
    end
    oop_newton = ExternalClient.build_solver(oop_prob, ExternalClient.NLNewton(), Val(false))
    @test ExternalClient.current_jacobian(oop_newton) === nothing
    @test ExternalClient.current_jacobian(ExternalClient.WithoutJacobian()) === nothing
    @test ExternalClient.current_jacobian(ExternalClient.WithJacobian([2.0;;])) == [2.0;;]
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

@testset "refactorize_next_solve! refreshes a reused W" begin
    using NonlinearSolve: SimpleNewtonRaphson
    using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, refactorize_next_solve!
    using StaticArrays: SVector

    iip_prob = ExternalClient.ODEProblem(
        (du, u, p, t) -> (du .= -u), [1.0], (0.0, 1.0)
    )
    oop_prob = ExternalClient.ODEProblem((u, p, t) -> -u, SVector(1.0), (0.0, 1.0))
    for (label, prob, nlsolve, concrete_jac) in (
            ("in-place", iip_prob, NonlinearSolveAlg(), nothing),
            ("out-of-place", oop_prob, NonlinearSolveAlg(SimpleNewtonRaphson()), true),
        )
        @testset "$label" begin
            alg = ExternalClient.ImplicitEuler(; nlsolve, concrete_jac)
            integrator = ExternalClient.init(prob, alg; dt = 0.05, adaptive = true)
            ExternalClient.step!(integrator)
            solver = integrator.cache.nlsolver
            @test solver.cache.W !== nothing
            previous = solver.cache.W_γdt
            solver.γ = 1.05 * previous / integrator.dt
            required = solver.γ * integrator.dt
            @test 0 < abs(previous / required - 1) < nlsolve.new_W_dt_cutoff

            ExternalClient.nlsolve!(solver, integrator, integrator.cache)
            @test !ExternalClient.nlsolvefail(solver)
            @test solver.cache.W_γdt == previous

            njacs = integrator.stats.njacs
            @test refactorize_next_solve!(solver) === nothing
            z = ExternalClient.nlsolve!(solver, integrator, integrator.cache)
            @test !ExternalClient.nlsolvefail(solver)
            @test solver.cache.W_γdt ≈ required
            @test z ≈ -integrator.dt * solver.tmp / (1 + required)
            @test integrator.stats.njacs == njacs

            solver.γ *= 1.05
            ExternalClient.nlsolve!(solver, integrator, integrator.cache)
            @test !ExternalClient.nlsolvefail(solver)
            @test solver.cache.W_γdt ≈ required
        end
    end
end

@testset "NLNewton honors explicit refresh when it would reuse W" begin
    using OrdinaryDiffEqNonlinearSolve: NLNewton, refactorize_next_solve!

    iip_prob = ExternalClient.ODEProblem(
        (du, u, p, t) -> (du .= -u), [1.0], (0.0, 1.0)
    )
    oop_prob = ExternalClient.ODEProblem((u, p, t) -> -u, [1.0], (0.0, 1.0))
    for (label, nlsolve, repeat_step) in (
                ("repeat step", NLNewton(), true),
                ("zero cutoff outside the first stage", NLNewton(fast_convergence_cutoff = 0), false),
            ), (mode, prob) in (("in-place", iip_prob), ("out-of-place", oop_prob))
        @testset "$label / $mode" begin
            integrator = ExternalClient.init(
                prob, ExternalClient.ImplicitEuler(; nlsolve); dt = 0.05, adaptive = true
            )
            ExternalClient.step!(integrator)
            ExternalClient.step!(integrator)
            @test integrator.iter > 1
            solver = integrator.cache.nlsolver
            @test !ExternalClient.isfirststage(solver)
            previous = solver.cache.W_γdt
            solver.γ = 1.05 * previous / integrator.dt
            required = solver.γ * integrator.dt

            @test !ExternalClient.nlsolvefail(solver)
            refactorize_next_solve!(solver)
            @test !ExternalClient.nlsolvefail(solver)
            z = ExternalClient.nlsolve!(solver, integrator, integrator.cache, repeat_step)
            @test !ExternalClient.nlsolvefail(solver)
            @test solver.cache.W_γdt ≈ required
            @test z ≈ -integrator.dt * solver.tmp / (1 + required)
        end
    end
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
