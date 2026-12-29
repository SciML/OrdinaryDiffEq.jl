module ExternalNonlinearSolverClient

    using CommonSolve: init, step!
    using DiffEqBase: DEVerbosity
    using OrdinaryDiffEqCore:
        AbstractNLSolver, Convergence, Divergence, FastConvergence, SlowConvergence,
        VerySlowConvergence, isfirststage
    using OrdinaryDiffEqNonlinearSolve:
        NLAnderson, NLFunctional, NLNewton, anderson, anderson!, build_nlsolver,
        can_smooth_est, compute_step!, du_alias_or_new, initial_η, markfirststage!,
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
            # the first step always takes a new `W`
            ExternalClient.step!(integrator)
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

@testset "Two-argument nlsolve! supports NonlinearSolveAlg" begin
    using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
    using NonlinearSolve: NewtonRaphson
    for iip in (true, false)
        f(u, p, t) = -u
        f(du, u, p, t) = (du .= -u; nothing)
        prob = ExternalClient.ODEProblem{iip}(f, [1.0], (0.0, 1.0))
        integ = ExternalClient.init(
            prob, ExternalClient.ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
            dt = 0.1, adaptive = false,
        )
        solver = integ.cache.nlsolver
        solver.tmp = copy(integ.uprev)
        z = ExternalClient.nlsolve!(solver, integ)
        @test z ≈ [-1 / 11]
    end
end


@testset "update_W! preserves positional calc_J overloads" begin
    import OrdinaryDiffEqCore as C
    import OrdinaryDiffEqDifferentiation as D

    mutable struct _UserJacCache
        W::Float64
        J_t::Float64
    end
    struct _UserNewton <: C.AbstractNLSolver{Nothing, false}
        alg::Nothing
        cache::_UserJacCache
    end
    C.isnewton(::_UserNewton) = true
    C.set_new_W!(::_UserNewton, ::Bool) = nothing
    C.set_W_γdt!(::_UserNewton, dtgamma) = nothing
    D.calc_J(i, c::_UserJacCache, next_step::Bool) = -2.0

    integ = ExternalClient.init(
        ExternalClient.ODEProblem((u, p, t) -> -2u, 1.0, (0.0, 1.0)),
        ExternalClient.ImplicitEuler(); dt = 0.1
    )
    ns = _UserNewton(nothing, _UserJacCache(0.0, 0.0))
    D.update_W!(ns, integ, integ.cache, 0.1, false, (true, true))
    @test ns.cache.W == -12.0
end

@testset "always_new=true preserves positional calc_J for extension caches" begin
    import OrdinaryDiffEqCore as _DevC
    import OrdinaryDiffEqDifferentiation as _DevD

    mutable struct _MyAlwaysNewJacCache
        W::Float64
        J_t::Float64
    end
    struct _MyAlwaysNewNewton <: _DevC.AbstractNLSolver{Nothing, false}
        alg::NamedTuple{(:always_new,), Tuple{Bool}}
        cache::_MyAlwaysNewJacCache
    end
    _DevC.isnewton(::_MyAlwaysNewNewton) = true
    _DevC.set_new_W!(::_MyAlwaysNewNewton, ::Bool) = nothing
    _DevC.set_W_γdt!(::_MyAlwaysNewNewton, dtgamma) = nothing
    _DevD.calc_J(i, c::_MyAlwaysNewJacCache, next_step::Bool) = -2.0

    integ = ExternalClient.init(
        ExternalClient.ODEProblem((u, p, t) -> -2u, 1.0, (0.0, 1.0)),
        ExternalClient.ImplicitEuler(); dt = 0.1
    )
    ns = _MyAlwaysNewNewton((always_new = true,), _MyAlwaysNewJacCache(0.0, 0.0))
    _DevD.update_W!(ns, integ, integ.cache, 0.1, false, (true, true))
    @test ns.cache.W == -12.0
end

@testset "always_new=true keeps positional calc_J even when cache has tstep and uf" begin
    import OrdinaryDiffEqCore as _ExtC
    import OrdinaryDiffEqDifferentiation as _ExtD

    mutable struct _ExtAlwaysNewJacCache
        W::Float64
        J_t::Float64
        tstep::Float64
        uf::Nothing
    end
    struct _ExtAlwaysNewNewton <: _ExtC.AbstractNLSolver{Nothing, false}
        alg::NamedTuple{(:always_new,), Tuple{Bool}}
        cache::_ExtAlwaysNewJacCache
    end
    _ExtC.isnewton(::_ExtAlwaysNewNewton) = true
    _ExtC.set_new_W!(::_ExtAlwaysNewNewton, ::Bool) = nothing
    _ExtC.set_W_γdt!(::_ExtAlwaysNewNewton, dtgamma) = nothing
    _ExtD.calc_J(i, c::_ExtAlwaysNewJacCache, next_step::Bool) = -2.0

    integ = ExternalClient.init(
        ExternalClient.ODEProblem((u, p, t) -> -2u, 1.0, (0.0, 1.0)),
        ExternalClient.ImplicitEuler(); dt = 0.1
    )
    ns = _ExtAlwaysNewNewton((always_new = true,), _ExtAlwaysNewJacCache(0.0, 0.0, 0.05, nothing))
    _ExtD.update_W!(ns, integ, integ.cache, 0.1, false, (true, true))
    @test ns.cache.W == -12.0
end

@testset "do_newJW preserves external AbstractNLSolver without stage metadata" begin
    import OrdinaryDiffEqCore as _DoC
    import OrdinaryDiffEqDifferentiation as _DoD
    using OrdinaryDiffEqCore: CompositeAlgorithm
    using OrdinaryDiffEqSDIRK: TRBDF2
    using SciMLOperators: MatrixOperator, ScalarOperator

    mutable struct _MinExtCache
        W::Float64
        J_t::Float64
        W_γdt::Float64
    end
    struct _MinExtNewton <: _DoC.AbstractNLSolver{Nothing, false}
        alg::Nothing
        cache::_MinExtCache
        γ::Float64
        fast_convergence_cutoff::Float64
    end
    _DoC.isnewton(::_MinExtNewton) = true
    _DoC.isfirstcall(::_MinExtNewton) = false
    _DoC.isfirststage(::_MinExtNewton) = true
    _DoC.isJcurrent(::_MinExtNewton, integ) = false
    _DoC.get_new_W_γdt_cutoff(::_MinExtNewton) = 0.0
    _DoC.set_new_W!(::_MinExtNewton, ::Bool) = nothing
    _DoC.set_W_γdt!(ns::_MinExtNewton, dtgamma) = (ns.cache.W_γdt = dtgamma; nothing)
    _DoD.calc_J(i, c::_MinExtCache, next_step::Bool) = -2.0

    # 1. Stale Jacobian with Val(:refactorize_W)
    integ_stale = ExternalClient.init(
        ExternalClient.ODEProblem((u, p, t) -> -2u, 1.0, (0.0, 1.0)),
        ExternalClient.ImplicitEuler(); dt = 0.1, adaptive = true
    )
    ExternalClient.step!(integ_stale)
    ExternalClient.step!(integ_stale)
    ns_stale = _MinExtNewton(nothing, _MinExtCache(0.0, 0.0, 0.05), 1.0, 1.0)
    _DoD.update_W!(ns_stale, integ_stale, integ_stale.cache, 0.1, false, Val(:refactorize_W))
    @test ns_stale.cache.W == -12.0

    # 2. Scalar linear operator with default automatic request
    integ_scal = ExternalClient.init(
        ExternalClient.ODEProblem{false}(ScalarOperator(-2.0), 1.0, (0.0, 1.0)),
        ExternalClient.ImplicitEuler(); dt = 0.1, adaptive = true
    )
    ExternalClient.step!(integ_scal)
    ExternalClient.step!(integ_scal)
    ns_scal = _MinExtNewton(nothing, _MinExtCache(0.0, 0.0, 0.05), 1.0, 1.0)
    @test _DoD.do_newJW(integ_scal, integ_scal.alg, ns_scal, false) == (false, true)

    # 3. Matrix linear operator under CompositeAlgorithm with default automatic request
    ie = ExternalClient.ImplicitEuler()
    comp_alg = CompositeAlgorithm((ie, TRBDF2()), _ -> 1)
    integ_comp = ExternalClient.init(
        ExternalClient.ODEProblem{false}(MatrixOperator([-2.0;;]), [1.0], (0.0, 1.0)),
        comp_alg; dt = 0.1, adaptive = true
    )
    ExternalClient.step!(integ_comp)
    ExternalClient.step!(integ_comp)
    ns_comp = _MinExtNewton(nothing, _MinExtCache(0.0, 0.0, 0.05), 1.0, 1.0)
    @test _DoD.do_newJW(integ_comp, integ_comp.alg, ns_comp, false) == (false, true)

    # Also exercise update_W! end-to-end when the client wraps W in a WOperator
    mutable struct _MinExtOpCache
        W::Any
        J_t::Float64
        W_γdt::Float64
    end
    struct _MinExtOpNewton <: _DoC.AbstractNLSolver{Nothing, false}
        alg::Nothing
        cache::_MinExtOpCache
        γ::Float64
        fast_convergence_cutoff::Float64
    end
    _DoC.isnewton(::_MinExtOpNewton) = true
    _DoC.isfirstcall(::_MinExtOpNewton) = false
    _DoC.isfirststage(::_MinExtOpNewton) = true
    _DoC.isJcurrent(::_MinExtOpNewton, integ) = false
    _DoC.get_new_W_γdt_cutoff(::_MinExtOpNewton) = 0.0
    _DoC.set_new_W!(::_MinExtOpNewton, ::Bool) = nothing
    _DoC.set_W_γdt!(ns::_MinExtOpNewton, dtgamma) = (ns.cache.W_γdt = dtgamma; nothing)
    w_scal = _DoD.WOperator{false}(1.0, 0.05, ScalarOperator(-2.0), 1.0, nothing)
    ns_scal_op = _MinExtOpNewton(nothing, _MinExtOpCache(w_scal, 0.0, 0.05), 1.0, 1.0)
    _DoD.update_W!(ns_scal_op, integ_scal, integ_scal.cache, 0.1, false)
    @test ns_scal_op.cache.W.gamma == 0.1
end

@testset "do_newJW honors property-exposed external status" begin
    import OrdinaryDiffEqCore as _PropC
    import OrdinaryDiffEqDifferentiation as _PropD

    mutable struct _PropStatusCache
        W::Float64
        J_t::Float64
        W_γdt::Float64
    end
    struct _PropStatusNewton <: _PropC.AbstractNLSolver{Nothing, false}
        alg::Nothing
        cache::_PropStatusCache
        γ::Float64
        fast_convergence_cutoff::Float64
        _status::_PropC.NLStatus
    end
    Base.getproperty(ns::_PropStatusNewton, name::Symbol) =
        name === :status ? getfield(ns, :_status) : getfield(ns, name)
    Base.propertynames(::_PropStatusNewton, private::Bool = false) = (:status,)
    _PropC.isnewton(::_PropStatusNewton) = true
    _PropC.isfirstcall(::_PropStatusNewton) = false
    _PropC.isfirststage(::_PropStatusNewton) = false
    _PropC.isJcurrent(::_PropStatusNewton, integ) = false
    _PropC.get_new_W_γdt_cutoff(::_PropStatusNewton) = 0.0
    _PropC.set_new_W!(::_PropStatusNewton, ::Bool) = nothing
    _PropC.set_W_γdt!(ns::_PropStatusNewton, dtgamma) = (ns.cache.W_γdt = dtgamma; nothing)

    integ = ExternalClient.init(
        ExternalClient.ODEProblem((u, p, t) -> -u^2, 1.0, (0.0, 1.0)),
        ExternalClient.ImplicitEuler(); dt = 0.1, adaptive = true
    )
    ExternalClient.step!(integ)
    ExternalClient.step!(integ)
    solver(status) = _PropStatusNewton(
        nothing, _PropStatusCache(0.0, 0.0, integ.dt), 1.0, 1.0, status
    )

    @test _PropD._linear_solver_needs_refresh(solver(_PropC.Divergence))
    @test _PropD._linear_solver_needs_refresh(solver(_PropC.TryAgain))
    @test !_PropD._linear_solver_needs_refresh(solver(_PropC.Convergence))
    @test _PropD.do_newJW(integ, integ.alg, solver(_PropC.TryAgain), false) == (true, true)
    @test _PropD.do_newJW(integ, integ.alg, solver(_PropC.Divergence), false) == (false, true)
    @test _PropD.do_newJW(integ, integ.alg, solver(_PropC.Convergence), false) == (false, false)
end
