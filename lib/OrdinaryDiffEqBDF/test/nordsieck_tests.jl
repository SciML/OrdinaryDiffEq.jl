using OrdinaryDiffEqBDF, OrdinaryDiffEqRosenbrock, ODEProblemLibrary
using SciMLBase: DAEProblem, ODEProblem, ODEFunction, successful_retcode, remake,
    DiscreteCallback, ContinuousCallback, NoInit
using OrdinaryDiffEqNonlinearSolve: NLNewton, NonlinearSolveAlg
using SciMLOperators: MatrixOperator
using LinearAlgebra, Test
using OrdinaryDiffEqCore: get_qmax, get_qmax_first_step
using StaticArrays: SVector, @SMatrix
import SciMLBase

@testset "NordsieckBDF / DNordsieckBDF: default max_iter matches CVODE MAXCOR" begin
    @test NordsieckBDF().nlsolve.max_iter == 3
    @test DNordsieckBDF().nlsolve.max_iter == 3
    @test NordsieckBDF(nlsolve = NLNewton(max_iter = 10)).nlsolve.max_iter == 10
end

@testset "NordsieckBDF: adaptive accuracy" begin
    for (nm, prob) in (
            ("out-of-place", ODEProblemLibrary.prob_ode_linear),
            ("in-place", ODEProblemLibrary.prob_ode_2Dlinear),
        )
        @testset "$nm" begin
            exact = prob.f.analytic(prob.u0, prob.p, prob.tspan[2])
            prev = Inf
            for tol in (1.0e-6, 1.0e-8, 1.0e-10)
                sol = solve(prob, NordsieckBDF(), abstol = tol, reltol = tol)
                @test successful_retcode(sol)
                err = norm(sol.u[end] .- exact) / norm(exact)
                @test err < 100tol
                # tightening the tolerance must not make the answer worse
                @test err <= max(prev, 10eps())
                prev = err
            end
        end
    end
end

@testset "NordsieckBDF: max_order variants" begin
    prob = ODEProblemLibrary.prob_ode_2Dlinear
    exact = prob.f.analytic(prob.u0, prob.p, prob.tspan[2])
    for mo in 1:5
        sol = solve(
            prob, NordsieckBDF(max_order = Val(mo)), abstol = 1.0e-8, reltol = 1.0e-8
        )
        @test successful_retcode(sol)
        # order 1 is legitimately much less accurate at a given tolerance
        @test norm(sol.u[end] .- exact) / norm(exact) < (mo == 1 ? 1.0e-2 : 1.0e-4)
        @test sol.stats.naccept > 0
    end
end

@testset "NordsieckBDF: stiff problems" begin
    probs = (
        ("ROBER", remake(ODEProblemLibrary.prob_ode_rober, tspan = (0.0, 1.0e5))),
        ("HIRES", ODEProblemLibrary.prob_ode_hires),
        ("OREGO", ODEProblemLibrary.prob_ode_orego),
        ("POLLU", ODEProblemLibrary.prob_ode_pollution),
        ("VDPOL", ODEProblemLibrary.prob_ode_vanderpol_stiff),
    )
    for (nm, prob) in probs
        @testset "$nm" begin
            ref = solve(prob, Rodas5P(), abstol = 1.0e-14, reltol = 1.0e-14)
            rv = ref(prob.tspan[2])
            sol = solve(
                prob, NordsieckBDF(), abstol = 1.0e-10, reltol = 1.0e-8,
                save_everystep = false
            )
            @test successful_retcode(sol)
            @test norm(sol.u[end] .- rv) / norm(rv) < 1.0e-4
        end
    end
end

@testset "NordsieckBDF: dense output is the Nordsieck polynomial" begin
    prob = ODEProblemLibrary.prob_ode_hires
    ref = solve(prob, Rodas5P(), abstol = 1.0e-14, reltol = 1.0e-14)
    sol = solve(prob, NordsieckBDF(), abstol = 1.0e-10, reltol = 1.0e-10)
    worst = 0.0
    for t in range(prob.tspan[1], prob.tspan[2], length = 53)
        worst = max(worst, norm(sol(t) .- ref(t)) / max(norm(ref(t)), 1.0e-10))
    end
    @test worst < 1.0e-4
    # interpolating at the step points must reproduce the stored solution
    @test sol(sol.t[end]) ≈ sol.u[end]
    @test sol(sol.t[1]) ≈ sol.u[1]
end

@testset "NordsieckBDF: mass matrix" begin
    # M u' = A u with M singular-free (index-0), analytic solution via M\A
    M = [2.0 0.0; 0.0 4.0]
    A = [-1.0 0.5; 0.25 -2.0]
    f = ODEFunction((du, u, p, t) -> mul!(du, A, u), mass_matrix = M)
    u0 = [1.0, 2.0]
    prob = ODEProblem(f, u0, (0.0, 1.0))
    sol = solve(prob, NordsieckBDF(), abstol = 1.0e-10, reltol = 1.0e-10)
    @test successful_retcode(sol)
    ref = solve(prob, Rodas5P(), abstol = 1.0e-13, reltol = 1.0e-13)
    @test norm(sol.u[end] .- ref.u[end]) / norm(ref.u[end]) < 1.0e-6
end

@testset "NordsieckBDF: callback restarts the history" begin
    # a discontinuity forces the Nordsieck array back to order 1
    f = (du, u, p, t) -> (du[1] = -u[1]; nothing)
    prob = ODEProblem(f, [1.0], (0.0, 2.0))
    cb = DiscreteCallback((u, t, integ) -> t == 1.0, integ -> (integ.u[1] += 1.0))
    sol = solve(
        prob, NordsieckBDF(), abstol = 1.0e-10, reltol = 1.0e-10,
        callback = cb, tstops = [1.0]
    )
    @test successful_retcode(sol)
    # analytic: exp(-t) up to t=1, then (exp(-1)+1)exp(-(t-1))
    want = (exp(-1.0) + 1.0) * exp(-1.0)
    @test isapprox(sol.u[end][1], want, rtol = 1.0e-5)
end

@testset "DNordsieckBDF: index-1 DAE" begin
    # u1' = -u1,  0 = u2 - u1^2  =>  u1 = e^{-t}, u2 = e^{-2t}
    function dae_res!(res, du, u, p, t)
        res[1] = du[1] + u[1]
        res[2] = u[2] - u[1]^2
        return nothing
    end
    dae_res_oop(du, u, p, t) = [du[1] + u[1], u[2] - u[1]^2]
    u0 = [1.0, 1.0]
    du0 = [-1.0, -2.0]
    dvars = [true, false]
    exact = [exp(-2.0), exp(-4.0)]

    prob_iip = DAEProblem(dae_res!, du0, u0, (0.0, 2.0), differential_vars = dvars)
    prob_oop = DAEProblem{false}(
        dae_res_oop, du0, u0, (0.0, 2.0), differential_vars = dvars
    )
    for (nm, prob) in (("in-place", prob_iip), ("out-of-place", prob_oop))
        @testset "$nm" begin
            prev = Inf
            for tol in (1.0e-6, 1.0e-8, 1.0e-10)
                sol = solve(prob, DNordsieckBDF(), abstol = tol, reltol = tol)
                @test successful_retcode(sol)
                err = norm(sol.u[end] .- exact) / norm(exact)
                @test err < 100tol
                @test err <= max(prev, 10eps())
                prev = err
                # the algebraic constraint is enforced to the solver tolerance
                @test isapprox(
                    sol.u[end][2], sol.u[end][1]^2, rtol = max(1.0e-7, 1000tol)
                )
            end
        end
    end
end

@testset "DNordsieckBDF: Robertson DAE" begin
    function rober_dae!(out, du, u, p, t)
        out[1] = -0.04u[1] + 1.0e4 * u[2] * u[3] - du[1]
        out[2] = +0.04u[1] - 3.0e7 * u[2]^2 - 1.0e4 * u[2] * u[3] - du[2]
        out[3] = u[1] + u[2] + u[3] - 1.0
        return nothing
    end
    prob = DAEProblem(
        rober_dae!, [-0.04, 0.04, 0.0], [1.0, 0.0, 0.0], (0.0, 1.0e5),
        differential_vars = [true, true, false]
    )
    sol = solve(prob, DNordsieckBDF(), abstol = 1.0e-8, reltol = 1.0e-8)
    @test successful_retcode(sol)
    # mass conservation is the algebraic constraint
    @test isapprox(sum(sol.u[end]), 1.0, atol = 1.0e-10)
    ref = solve(prob, DFBDF(), abstol = 1.0e-10, reltol = 1.0e-10)
    @test norm(sol.u[end] .- ref.u[end]) / norm(ref.u[end]) < 1.0e-4
end

@testset "NordsieckBDF: loose corrector stays correct" begin
    # `κ` acts as CVODE's NLSCOEF, so the corrector may be solved to a fraction of
    # the local error budget. What must hold regardless of how loose it is: the
    # solve converges and still meets the requested tolerance. This is the property
    # that would break if the tq[2] scaling were lost.
    #
    # The *step count* under a loose corrector is deliberately not asserted. It is a
    # performance characteristic, and the loose iteration sequence is chaotic enough
    # to be platform-dependent — from identical tight runs (312 steps) the same loose
    # run measured 496 steps on one machine and 1491 on CI. That comparison belongs
    # in the benchmarks, not in a correctness test.
    prob = ODEProblemLibrary.prob_ode_hires
    ref = solve(prob, Rodas5P(), abstol = 1.0e-14, reltol = 1.0e-14)
    rv = ref(prob.tspan[2])
    for κ in (1 // 100, 1 // 30, 1 // 10)
        sol = solve(
            prob, NordsieckBDF(nlsolve = NLNewton(; κ)),
            abstol = 1.0e-8, reltol = 1.0e-6, save_everystep = false
        )
        @test successful_retcode(sol)
        # generous bound on purpose: this asserts "still the right answer", and a
        # broken corrector gives O(1) error, not a factor of two
        @test norm(sol.u[end] .- rv) / norm(rv) < 1.0e-2
    end
end

@testset "NordsieckBDF / DNordsieckBDF: a new W restarts the convergence rate" begin
    # A pit between two basins with a withdrawal of 1 (SciML/OrdinaryDiffEq.jl#4983)
    relaxed_sqrt(x, t) = abs(x) < t ? 1 / 4 * (x / sqrt(t)) * (5 - (x / t)^2) :
        sign(x) * sqrt(abs(x))
    function pit!(du, u, p, t)
        h = -0.0164 + (u[1] + u[2] - t) / 119
        du[1] = 36.5 * relaxed_sqrt(0.0004 - h, 1.0e-4)
        du[2] = 36.5 * relaxed_sqrt(0.0 - h, 1.0e-4)
        for k in 3:12
            du[k] = (5.0 * t - u[k]) / 0.05
        end
        return nothing
    end
    pit_dae!(res, du, u, p, t) = (pit!(res, u, p, t); res .= du .- res; nothing)
    u0 = zeros(12)
    du0 = zeros(12)
    pit!(du0, u0, nothing, 0.0)
    tspan = (0.0, 3600.0)
    # RMS norm of a system with 8000 states, the others carrying no error
    rms(u, t) = u isa Number ? abs(u) : sqrt(sum(abs2, u) / 8000)
    for (prob, alg) in (
            (ODEProblem(pit!, u0, tspan), NordsieckBDF()),
            (
                DAEProblem(pit_dae!, du0, u0, tspan, differential_vars = trues(12)),
                DNordsieckBDF(),
            ),
        )
        sol = solve(
            prob, alg, abstol = 0.01, reltol = 0.001, internalnorm = rms,
            save_everystep = false
        )
        @test successful_retcode(sol)
        @test sol.stats.naccept < 100
        # At equilibrium, the sum of the signed flows into the pit equals the imposed
        # withdrawal.
        flows = zeros(12)
        pit!(flows, sol.u[end], nothing, 3600.0)
        @test flows[1] + flows[2] ≈ 1 rtol = 1.0e-2
    end
end

@testset "NordsieckBDF: a linear function keeps its convergence rate" begin
    n = 40
    A = Matrix(Tridiagonal(fill(1.0, n - 1), fill(-2.0, n), fill(1.0, n - 1)))
    A .*= (n + 1)^2 / 10
    u0 = [sin(π * i / (n + 1)) for i in 1:n]
    prob = ODEProblem(ODEFunction(MatrixOperator(A)), u0, (0.0, 2.0))
    sol = solve(prob, NordsieckBDF(), abstol = 1.0e-6, reltol = 1.0e-6)
    @test successful_retcode(sol)
    # W follows the step size, but the rate does not depend on the state, so most
    # steps need one iteration. Restarting the rate on every new W takes two.
    @test sol.stats.nnonliniter < 1.5 * (sol.stats.naccept + sol.stats.nreject)
end

@testset "NordsieckBDF: NonlinearSolveAlg backend" begin
    # The pluggable NonlinearSolve.jl corrector must give the same answer as the
    # built-in Newton, and `has_special_newton_error` is honoured on both paths so
    # `κ` keeps its NLSCOEF meaning either way.
    for (nm, prob) in (
            ("out-of-place", ODEProblemLibrary.prob_ode_linear),
            ("in-place", ODEProblemLibrary.prob_ode_2Dlinear),
        )
        @testset "$nm" begin
            exact = prob.f.analytic(prob.u0, prob.p, prob.tspan[2])
            ref = solve(prob, NordsieckBDF(), abstol = 1.0e-10, reltol = 1.0e-10)
            sol = solve(
                prob, NordsieckBDF(nlsolve = NonlinearSolveAlg()),
                abstol = 1.0e-10, reltol = 1.0e-10
            )
            @test successful_retcode(sol)
            @test norm(sol.u[end] .- exact) / norm(exact) < 1.0e-6
            @test isapprox(sol.u[end], ref.u[end], rtol = 1.0e-6)
        end
    end

    # stiff problem, to exercise the W-reuse path
    prob = ODEProblemLibrary.prob_ode_hires
    sol = solve(
        prob, NordsieckBDF(nlsolve = NonlinearSolveAlg()),
        abstol = 1.0e-10, reltol = 1.0e-8, save_everystep = false
    )
    @test successful_retcode(sol)
    ref = solve(prob, Rodas5P(), abstol = 1.0e-14, reltol = 1.0e-14)
    @test norm(sol.u[end] .- ref(prob.tspan[2])) / norm(ref(prob.tspan[2])) < 1.0e-4
end

@testset "NordsieckBDF: stald and repeated-failure order reduction" begin
    # STALD is off by default (as in CVODE). Enabling it must not change results on
    # problems that are not stability-limited, and must not break anything.
    for prob in (
            ODEProblemLibrary.prob_ode_hires,
            remake(ODEProblemLibrary.prob_ode_rober, tspan = (0.0, 1.0e5)),
        )
        off = solve(
            prob, NordsieckBDF(), abstol = 1.0e-8, reltol = 1.0e-6,
            save_everystep = false
        )
        on = solve(
            prob, NordsieckBDF(stald = true), abstol = 1.0e-8, reltol = 1.0e-6,
            save_everystep = false
        )
        @test successful_retcode(off) && successful_retcode(on)
        @test isapprox(off.u[end], on.u[end], rtol = 1.0e-8)
    end
    @test successful_retcode(
        solve(
            DAEProblem(
                (res, du, u, p, t) -> (res[1] = du[1] + u[1]; nothing),
                [-1.0], [1.0], (0.0, 1.0), differential_vars = [true]
            ),
            DNordsieckBDF(stald = true), abstol = 1.0e-8, reltol = 1.0e-8
        )
    )

    # A jump in the RHS forces corrector failures; the solver must recover rather
    # than only shrinking dt forever.
    f = (du, u, p, t) -> (du[1] = t < 1.0 ? -u[1] : -100 * u[1] + 99; nothing)
    prob = ODEProblem(f, [1.0], (0.0, 2.0))
    sol = solve(prob, NordsieckBDF(), abstol = 1.0e-10, reltol = 1.0e-10)
    @test successful_retcode(sol)
    @test isapprox(sol.u[end][1], 0.99, atol = 1.0e-3)
end

@testset "NordsieckBDF / DNordsieckBDF: dense output over a step truncated by a callback" begin
    # A continuous callback shortens the accepted step. The stored Nordsieck
    # columns must be rebased to the new endpoint, or sol(t) over that step
    # is evaluated with the wrong centre and scaling.
    tol = 1.0e-8
    exact(t) = exp(-t)
    t_ev = log(2.0)
    function check_event_step(sol, first)
        i = findfirst(t -> abs(t - t_ev) < 1.0e-6, sol.t)
        t0, t1 = sol.t[i - 1], sol.t[i]
        @test t1 - t0 > 1.0e-4                          # the step really was truncated
        @test first(sol(t1)) ≈ first(sol.u[i]) atol = 1.0e-10
        for τ in range(t0, t1, length = 11)[2:(end - 1)]
            @test abs(first(sol(τ)) - exact(τ)) < 1.0e-6
        end
        return nothing
    end

    f_oop(u, p, t) = -u
    f_iip(du, u, p, t) = (du[1] = -u[1]; nothing)
    cb_oop = ContinuousCallback((u, t, integ) -> u - 0.5, integ -> nothing)
    cb_iip = ContinuousCallback((u, t, integ) -> u[1] - 0.5, integ -> nothing)
    sol = solve(
        ODEProblem(f_oop, 1.0, (0.0, 3.0)), NordsieckBDF();
        callback = cb_oop, abstol = tol, reltol = tol
    )
    check_event_step(sol, identity)
    sol = solve(
        ODEProblem(f_iip, [1.0], (0.0, 3.0)), NordsieckBDF();
        callback = cb_iip, abstol = tol, reltol = tol
    )
    check_event_step(sol, first)

    # u1' = -u1, 0 = u2 - u1, consistent initial data so no initialization is needed
    dae_res!(res, du, u, p, t) = (res[1] = du[1] + u[1]; res[2] = u[2] - u[1]; nothing)
    prob = DAEProblem(
        dae_res!, [-1.0, -1.0], [1.0, 1.0], (0.0, 3.0); differential_vars = [true, false]
    )
    sol = solve(
        prob, DNordsieckBDF();
        callback = cb_iip, abstol = tol, reltol = tol, initializealg = NoInit()
    )
    check_event_step(sol, first)
end

@testset "NordsieckBDF: mid-step interpolation still sees committed data" begin
    # step_limiter! runs inside perform_step!, while the Nordsieck array is in
    # the predicted (uncommitted) state. Evaluating the integrator or the
    # partially built solution there must still return the committed
    # interpolation, and must not overwrite the saved columns.
    tol = 1.0e-8
    exact(t) = exp(-t)
    scalar(u) = u isa Number ? u : u[1]
    f_oop(u, p, t) = -u
    f_iip(du, u, p, t) = (du[1] = -u[1]; nothing)
    for (nm, prob) in (
            ("out-of-place", ODEProblem(f_oop, 1.0, (0.0, 1.0))),
            ("in-place", ODEProblem(f_iip, [1.0], (0.0, 1.0))),
        )
        nprobes = Ref(0)
        maxerr = Ref(0.0)
        function probe!(u, integrator, p, t)
            t_old = (integrator.tprev + integrator.t) / 2
            if integrator.t > 0.5 && nprobes[] < 4
                maxerr[] = max(
                    maxerr[], abs(scalar(integrator(t_old)) - exact(t_old)),
                    abs(scalar(integrator.sol(t_old)) - exact(t_old))
                )
                nprobes[] += 1
            end
        end
        sol = solve(
            prob, NordsieckBDF();
            step_limiter = probe!, abstol = tol, reltol = tol
        )
        @testset "$nm" begin
            @test nprobes[] > 0
            @test maxerr[] < 1.0e-6
            @test maximum(
                t -> abs(scalar(sol(t)) - exact(t)), range(0.01, 0.99, 99)
            ) < 1.0e-6
        end
    end
end

@testset "NordsieckBDF: a step shortened onto a tstop is recorded at its accepted length" begin
    prob = ODEProblem((u, p, t) -> 1.0, 0.0, (0.0, 1.0))
    for tstop in (2.0^-14, 0.125 + 2.0^-14), resume_dt_after_tstop in (false, true)
        integ = init(
            prob, NordsieckBDF(); dt = 0.125, dtmax = 0.125, tstops = [tstop],
            resume_dt_after_tstop
        )
        while integ.t < tstop
            step!(integ)
        end
        @test integ.t == tstop
        @test integ.cache.tau[1] == integ.t - integ.tprev
        growth_bound = integ.tprev == 0 ? get_qmax_first_step(integ) : get_qmax(integ)
        @test get_proposed_dt(integ) <= growth_bound * (integ.t - integ.tprev)
    end
end

@testset "NordsieckBDF: StaticArrays SVector out-of-place" begin
    function rober_static(u, p, t)
        y1, y2, y3 = u
        k1, k2, k3 = p
        return SVector(
            -k1 * y1 + k3 * y2 * y3,
            k1 * y1 - k2 * y2^2 - k3 * y2 * y3,
            k2 * y2^2,
        )
    end
    function orego_static(u, p, t)
        return SVector(
            77.27 * (u[2] + u[1] * (1.0 - 8.375e-6 * u[1] - u[2])),
            (u[3] - (1.0 + u[1]) * u[2]) / 77.27,
            0.161 * (u[1] - u[3]),
        )
    end
    function lv_static(u, p, t)
        x, y = u
        a, b, c, d = p
        return SVector(a * x - b * x * y, -c * y + d * x * y)
    end

    tol = 1.0e-8
    for (nm, prob) in (
            ("ROBER", ODEProblem(rober_static, SVector(1.0, 0.0, 0.0), (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4))),
            ("Orego", ODEProblem(orego_static, SVector(1.0, 2.0, 3.0), (0.0, 360.0))),
            ("Lotka-Volterra", ODEProblem(lv_static, SVector(1.0, 1.0), (0.0, 10.0), (1.5, 1.0, 3.0, 1.0))),
        )
        @testset "$nm" begin
            sol_nb = solve(prob, NordsieckBDF(); abstol = tol, reltol = tol)
            sol_fb = solve(prob, FBDF(); abstol = tol, reltol = tol)
            @test successful_retcode(sol_nb)
            @test sol_nb.u[end] isa SVector
            @test norm(sol_nb.u[end] - sol_fb.u[end]) / max(1.0, norm(sol_fb.u[end])) < 1.0e-5
            tmid = (prob.tspan[1] + prob.tspan[2]) / 2
            umid = sol_nb(tmid)
            @test umid isa SVector
            @test norm(umid - sol_fb(tmid)) / max(1.0, norm(sol_fb(tmid))) < 1.0e-5
        end
    end

    M = @SMatrix [1.0 0.0; 0.0 0.0]
    f_mm = ODEFunction((u, p, t) -> SVector(-u[1], u[1] - u[2]); mass_matrix = M)
    prob_mm = ODEProblem(f_mm, SVector(1.0, 1.0), (0.0, 1.0))
    sol_mm = solve(prob_mm, NordsieckBDF(); abstol = tol, reltol = tol)
    @test successful_retcode(sol_mm)
    @test sol_mm.u[end] isa SVector
    @test norm(sol_mm.u[end] - SVector(exp(-1.0), exp(-1.0))) < 1.0e-6

    if isdefined(SciMLBase, :alg_spec) && isdefined(SciMLBase, :ODEAlgSpec)
        nb_spec = SciMLBase.alg_spec(NordsieckBDF)
        @test nb_spec.coverage === :core
        @test nb_spec.roles == (:recommended, :reference)
        @test nb_spec.static === true
        dnb_spec = SciMLBase.alg_spec(DNordsieckBDF)
        @test dnb_spec.coverage === :core
        @test dnb_spec.roles == (:recommended, :reference)
    end
end
