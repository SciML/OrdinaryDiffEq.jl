using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, newton_step_negligible
using NonlinearSolve: NewtonRaphson, TrustRegion, LevenbergMarquardt
using LineSearch: BackTracking
using ADTypes, CommonSolve, LinearAlgebra, SciMLBase
using Test

const AD = AutoForwardDiff()

linear(u, p, t) = -50 .* u .+ sin(t)
linear!(du, u, p, t) = (du .= linear(u, p, t); nothing)
constrained!(du, u, p, t) = (du[1] = -50 * u[1] + sin(t); du[2] = u[1] - u[2]; nothing)
dae(du, u, p, t) = du .- linear(u, p, t)

ode_problems = (
    "in-place" => ODEProblem{true}(linear!, [1.0], (1.0, 2.0)),
    "out-of-place" => ODEProblem{false}(linear, [1.0], (1.0, 2.0)),
    "mass matrix" => ODEProblem(
        ODEFunction(constrained!; mass_matrix = Diagonal([1.0, 0.0])), [1.0, 1.0], (1.0, 2.0)
    ),
)
dae_problems = (
    "DAE" => DAEProblem{false}(
        dae, [-50 + sin(1.0)], [1.0], (1.0, 2.0); differential_vars = [true]
    ),
)

# A solved stage is at the roundoff floor of its residual, where a line search or a trust region
# rejects further steps. That used to fail the step, and a fixed-step solve with it.
@testset "A solved stage passes although the next step is rejected" begin
    @testset "$pname, $(nameof(ALG)), $iname" for (problems, ALGS) in (
                (ode_problems, (ImplicitEuler, TRBDF2, FBDF)), (dae_problems, (DFBDF,)),
            ),
            (pname, prob) in problems, ALG in ALGS,
            (iname, inner) in (
                "TrustRegion" => TrustRegion(autodiff = AD),
                "BackTracking" => NewtonRaphson(autodiff = AD, linesearch = BackTracking()),
            )

        kwargs = (; dt = 1.0e-3, adaptive = false)
        ref = solve(prob, ALG(); kwargs...)
        sol = solve(prob, ALG(nlsolve = NonlinearSolveAlg(inner)); kwargs...)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.nnonlinconvfail == 0
        @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-10
    end
end

# These steps are tiny although the stage is far from solved.
@testset "A shortened or damped step does not pass" begin
    @testset "iip = $iip, $(nameof(typeof(inner)))" for iip in (true, false), inner in (
                TrustRegion(autodiff = AD, initial_trust_radius = 1.0e-14),
                LevenbergMarquardt(autodiff = AD, damping_initial = 1.0e20),
            )

        prob = ODEProblem{iip}(iip ? linear! : linear, [1.0], (1.0, 2.0))
        integrator = init(
            prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner)); dt = 0.1, adaptive = false
        )
        nlsolver = integrator.cache.nlsolver
        OrdinaryDiffEqNonlinearSolve.initialize!(nlsolver, integrator)
        nlcache = nlsolver.cache.cache
        CommonSolve.step!(nlcache; recompute_jacobian = true)
        @test 0 < maximum(abs, SciMLBase.get_du(nlcache)) < 1.0e-12
        @test !newton_step_negligible(nlsolver, integrator)
    end
end

@testset "Badly scaled constraint rows are not accepted as solved" begin
    @testset "scale = $s, slope = $k" for (s, k) in ((1.0e-13, 2.0), (1.0e-12, 1.0))
        function g!(du, u, p, t)
            x = u[2] - k * t
            du[1] = 100 * (1 - u[1])
            du[2] = s * (x + x^3)
            return nothing
        end
        prob = ODEProblem(
            ODEFunction(g!; mass_matrix = Diagonal([1.0, 0.0])),
            [2.0, 0.0], (0.0, 0.1)
        )
        alg = ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AutoForwardDiff())))
        sol = solve(prob, alg; dt = 0.1, adaptive = false)
        @test !SciMLBase.successful_retcode(sol)
    end
end


@testset "Stale W, unsupported sparse lu, Inf J, and large jump from zero" begin
    using SparseArrays: sparse
    using ForwardDiff: ForwardDiff

    # Finding 1: stale W/J must not falsely accept an unsolved stage.
    function f_stale!(du, u, p, t)
        du[1] = -20.0 * (u[1] - (t < 0.05 ? 1.0 : -4.0))
        return nothing
    end
    sprob = ODEProblem(f_stale!, [1.0], (0.0, 0.2))
    sref = solve(sprob, FBDF(); reltol = 1.0e-12, abstol = 1.0e-14)
    for (ALG, inner) in (
            (ImplicitEuler, TrustRegion(autodiff = AutoForwardDiff())),
            (FBDF, TrustRegion(autodiff = AutoForwardDiff())),
            (FBDF, NewtonRaphson(autodiff = AutoForwardDiff(), linesearch = BackTracking())),
        )
        ssol = solve(sprob, ALG(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-3, abstol = 1.0e-6)
        @test ssol.retcode == ReturnCode.Success
        @test abs(ssol.u[end][1] - sref.u[end][1]) < 0.2
    end

    # Finding 1b: rescale_stale_W_rhs! compounding must not accept a stale stage.
    f_comp!(du, u, p, t) = (du[1] = 10.0 * u[1] + 5.0; nothing)
    cprob = ODEProblem(f_comp!, [1.0], (0.0, 1.0))
    calg = ImplicitEuler(
        nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AutoForwardDiff()); new_W_dt_cutoff = 1.0e6)
    )
    cinteg = init(cprob, calg; dt = 1.0, reltol = 1.0e-3, abstol = 1.0e-6)
    cnl = cinteg.cache.nlsolver
    cnl.tmp .= cinteg.uprev
    OrdinaryDiffEqNonlinearSolve.nlsolve!(cnl, cinteg, cinteg.cache)
    cnl.status = OrdinaryDiffEqNonlinearSolve.Convergence
    cinteg.t = 0.001
    cinteg.dt = 0.001
    cnl.tmp .= cinteg.uprev
    cnl.z .= 0.0
    cz = OrdinaryDiffEqNonlinearSolve.nlsolve!(cnl, cinteg, cinteg.cache)
    @test isapprox(cz[1], 0.015151515151515152; atol = 1.0e-6)

    # Finding 2: nested ForwardDiff over SparseMatrixCSC must not stack overflow.
    f_sp!(du, u, p, t) = (du[1] = -p[1] * u[1] + sin(t); du[2] = -p[1] * u[2] + cos(t); nothing)
    for inner in (
            TrustRegion(autodiff = AutoForwardDiff()),
            NewtonRaphson(autodiff = AutoForwardDiff(), linesearch = BackTracking()),
        )
        g = ForwardDiff.gradient([50.0]) do p
            T = eltype(p)
            sp_prob = ODEProblem(
                ODEFunction(f_sp!; jac_prototype = sparse(T[1 0; 0 1])),
                T[1.0, 1.0], (T(1.0), T(1.05)), p
            )
            sp_sol = solve(
                sp_prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner));
                reltol = 1.0e-6, abstol = 1.0e-8
            )
            sum(sp_sol.u[end])
        end
        @test isapprox(g[1], -0.008602857818178038; rtol = 1.0e-2)
    end

    # Finding 3: SparseMatrixCSC{BigFloat} must not throw ArgumentError in lu.
    f_bf!(du, u, p, t) = (du .= -50 .* u .+ sin(t); nothing)
    j_bf!(J, u, p, t) = (J .= 0; for i in 1:size(J, 1); J[i, i] = -50; end; nothing)
    bf_prob = ODEProblem(
        ODEFunction(f_bf!; jac = j_bf!, jac_prototype = sparse(Diagonal(ones(BigFloat, 2)))),
        ones(BigFloat, 2), (BigFloat(1.0), BigFloat(1.01))
    )
    for inner in (
            TrustRegion(autodiff = AutoForwardDiff()),
            NewtonRaphson(autodiff = AutoForwardDiff(), linesearch = BackTracking()),
        )
        bf_sol = solve(
            bf_prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner));
            dt = BigFloat(1.0e-3), adaptive = false
        )
        @test bf_sol.retcode == ReturnCode.ConvergenceFailure
    end

    # Finding 4: non-finite J must return false instead of accepting nonzero residual.
    inf_s_prob = ODEProblem{false}((u, p, t) -> -50.0 * u + sin(t), 1.0, (1.0, 2.0))
    inf_s_integ = init(
        inf_s_prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AutoForwardDiff())));
        dt = 0.1, adaptive = false
    )
    inf_s_nl = inf_s_integ.cache.nlsolver
    OrdinaryDiffEqNonlinearSolve.initialize!(inf_s_nl, inf_s_integ)
    inf_s_nl.cache.cache.jac_cache.J = Inf
    inf_s_nl.cache.cache.fu = 1.0
    @test !newton_step_negligible(inf_s_nl, inf_s_integ)

    inf_m_prob = ODEProblem(
        (du, u, p, t) -> (du .= -50 .* u .+ sin(t); nothing), [1.0, 1.0], (1.0, 2.0)
    )
    inf_m_integ = init(
        inf_m_prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AutoForwardDiff())));
        dt = 0.1, adaptive = false
    )
    inf_m_nl = inf_m_integ.cache.nlsolver
    OrdinaryDiffEqNonlinearSolve.initialize!(inf_m_nl, inf_m_integ)
    inf_m_nl.cache.cache.jac_cache.J .= [Inf 0.0; 0.0 1.0]
    inf_m_nl.cache.cache.fu .= [1.0, 0.0]
    @test !newton_step_negligible(inf_m_nl, inf_m_integ)

    # Finding 5: scaling against (uprev, ustep) handles uprev == 0 with large ustep.
    f_jump!(du, u, p, t) = (du[1] = 1.0e13 - u[1]; nothing)
    jprob = ODEProblem(f_jump!, [0.0], (0.0, 0.2))
    for inner in (
            TrustRegion(autodiff = AutoForwardDiff(), initial_trust_radius = 1.0e12),
            NewtonRaphson(autodiff = AutoForwardDiff(), linesearch = BackTracking()),
        )
        jsol = solve(jprob, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner)); dt = 0.1, adaptive = false)
        @test jsol.retcode == ReturnCode.Success
        @test isapprox(jsol.u[end][1], 1.7355371900826448e12; rtol = 1.0e-12)
    end
end
