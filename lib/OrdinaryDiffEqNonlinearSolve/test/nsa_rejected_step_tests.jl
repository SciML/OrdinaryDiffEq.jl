using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, newton_step_negligible
using NonlinearSolve: NewtonRaphson, TrustRegion, LevenbergMarquardt
using LineSearch: BackTracking
using ADTypes, CommonSolve, ForwardDiff, JLArrays, LinearAlgebra, NonlinearSolveBase,
    SciMLBase, SparseArrays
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

@testset "A rejected TrustRegion trial does not solve the stage" begin
    function saturated(u, p, t)
        offset, slope = p
        s = tanh(slope * (u[1] - offset))
        return [t + 0.001 * s + 0.01 * s^2]
    end
    saturated!(du, u, p, t) = (du[1] = only(saturated(u, p, t)); nothing)
    # The shifted case has a Newton correction smaller than the state roundoff,
    # even though its residual stays positive across the sampled neighborhood.
    for iip in (true, false), p in ((0.0, 1.0e12), (1.0, 1.0e20))
        prob = ODEProblem{iip}(iip ? saturated! : saturated, [first(p)], (0.0, 1.0), p)
        alg = ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AD); max_iter = 1))
        sol = solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-3, reltol = 1.0e-3)
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end
end

@testset "Rounding of a stiff stage does not force a step rejection" begin
    λ = 1.0e8
    for mass_matrix in (I, Diagonal([1.0, 1.0]), Diagonal([1.0, 0.0]))
        algebraic = mass_matrix !== I && iszero(mass_matrix[2, 2])
        function tied_modes!(du, u, p, t)
            du[1] = -λ * (u[1] - sin(t))
            du[2] = algebraic ? u[1] - u[2] : -λ * (u[2] - cos(t))
            return nothing
        end
        prob = ODEProblem(
            ODEFunction(tied_modes!; mass_matrix), [0.0, algebraic ? 0.0 : 1.0], (0.0, 1.0)
        )
        alg = FBDF(nlsolve = NonlinearSolveAlg(NewtonRaphson()))
        exact = (λ^2 * sin(1) - λ * cos(1) + λ * exp(-λ)) / (λ^2 + 1)
        for kwargs in (
                (; dt = 0.01, adaptive = false, abstol = 1.0e-12, reltol = 1.0e-10),
                (; abstol = 1.0e-11, reltol = 1.0e-9),
            )
            sol = solve(prob, alg; kwargs...)
            @test sol.retcode == ReturnCode.Success
            @test sol.stats.nnonlinconvfail == 0
            @test sol.u[end][1] ≈ exact atol = 5.0e-10 rtol = 0
        end
    end
end

@testset "A rejected trial with a stale inner Jacobian does not solve the stage" begin
    # At t=1 the residual is strictly positive and the Newton step from zero
    # lands on the plateau. The linearization from zero cannot solve it.
    function plateau(du, u, p, t)
        x = only(u)
        return [(1 - t) * only(du) + t * (1 + 1.0e13 * exp(-2x - 400x^2))]
    end
    prob = DAEProblem(plateau, [0.0], [0.0], (0.0, 1.0); differential_vars = [true])
    alg = DImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AD); max_iter = 2))
    sol = solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-3, reltol = 1.0e-3)
    @test sol.retcode == ReturnCode.ConvergenceFailure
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
    j_bf!(J, u, p, t) = (
        J .= 0; for i in 1:size(J, 1)
            J[i, i] = -50
        end; nothing
    )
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

@testset "Adaptive sparse BigFloat solves succeed" begin
    f_sparse!(du, u, p, t) = (du .= -50 .* u .+ sin(t); nothing)
    jp = sparse(BigFloat[1.0 0.0; 0.0 1.0])
    prob = ODEProblem(
        ODEFunction(f_sparse!; jac_prototype = jp),
        BigFloat[1.0, 1.0], (BigFloat(1), BigFloat(2))
    )
    kwargs = (; abstol = BigFloat("1e-8"), reltol = BigFloat("1e-6"))
    ref = solve(prob, ImplicitEuler(); kwargs...)
    @testset "$iname" for (iname, inner) in (
            "BackTracking" => NewtonRaphson(autodiff = AD, linesearch = BackTracking()),
            "TrustRegion" => TrustRegion(autodiff = AD),
        )
        sol = solve(prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner)); kwargs...)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-4
    end
end

@testset "Stale W rescaling does not compound across rejected TrustRegion steps" begin
    prob = ODEProblem{true}(linear!, [1.0], (1.0, 2.0))
    @testset "$label" for (label, W_γdt_fn, niters) in (
            ("extreme stale W", (nlsolver, int) -> 1.0e6, 5),
            ("default cutoff stale W", (nlsolver, int) -> 1.19 * nlsolver.γ * int.dt, 10),
        )
        integrator = init(
            prob,
            ImplicitEuler(
                nlsolve = NonlinearSolveAlg(
                    TrustRegion(autodiff = AD, initial_trust_radius = 1.0e-14)
                )
            );
            dt = 0.1, adaptive = false
        )
        nlsolver = integrator.cache.nlsolver
        OrdinaryDiffEqNonlinearSolve.initialize!(nlsolver, integrator)
        nlcache = nlsolver.cache.cache
        nlsolver.iter = 1
        OrdinaryDiffEqNonlinearSolve.compute_step!(nlsolver, integrator)
        fu0 = copy(OrdinaryDiffEqNonlinearSolve.get_fu(nlcache))
        nlsolver.cache.W_γdt = W_γdt_fn(nlsolver, integrator)
        nlsolver.cache.new_W = false
        for it in 1:niters
            nlsolver.iter = it
            OrdinaryDiffEqNonlinearSolve.compute_step!(nlsolver, integrator)
            @test OrdinaryDiffEqNonlinearSolve.get_fu(nlcache) ≈ fu0
            @test !newton_step_negligible(nlsolver, integrator)
        end
    end
end

@testset "Coupled stiff and slow ODE is not accepted as solved" begin
    function rotated_stiff_slow!(du, u, p, t)
        k = p
        c = inv(sqrt(2.0))
        dx = u[1] - 1.0
        dy = u[2] - 1.0
        v1 = c * (dx + dy)
        v2 = c * (-dx + dy)
        fv1 = -k * v1 + 0.8 * t + 10.0 * k^4 * v1^4
        fv2 = -v2 + 0.2 * t
        du[1] = c * (fv1 - fv2)
        du[2] = c * (fv1 + fv2)
        return nothing
    end
    prob = ODEProblem(rotated_stiff_slow!, [1.0, 1.0], (0.0, 1.0), 1.0e12)
    alg = ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AD)))
    sol = solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-8, reltol = 1.0e-6)
    @test !SciMLBase.successful_retcode(sol)
end

struct MockNegligibleJacCache{JT}
    J::JT
end
NonlinearSolveBase.reused_jacobian(c::MockNegligibleJacCache, u) = c.J

struct MockNegligibleNLCache{U, F, JC, DC}
    u::U
    fu::F
    jac_cache::JC
    descent_cache::DC
end
NonlinearSolveBase.get_u(c::MockNegligibleNLCache) = c.u
NonlinearSolveBase.get_fu(c::MockNegligibleNLCache) = c.fu
NonlinearSolveBase.refresh_residual!(::MockNegligibleNLCache) = nothing

function mock_stall_solver(nl, integ, mock_inner)
    (; cache) = nl
    mock_cache = OrdinaryDiffEqNonlinearSolve.NonlinearSolveCache(
        cache.ustep, cache.tstep, cache.k, cache.atmp, cache.invγdt, cache.prob, mock_inner,
        nothing, nothing, nothing, nothing, nothing, cache.weight, cache.dz,
        nothing, cache.W_γdt, true, integ.t, false, 0.0, nothing, nothing, false
    )
    return OrdinaryDiffEqNonlinearSolve.NLSolver{true, Float64}(
        nl.z, nl.tmp, nl.ztmp, nl.γ, nl.c, nl.α, nl.alg, nl.κ, nl.fast_convergence_cutoff,
        nl.ηold, 1, nl.maxiters, nl.status, mock_cache
    )
end

@testset "An external cache without a reusable Jacobian falls back" begin
    prob = ODEProblem(linear!, [1.0], (1.0, 2.0))
    alg = ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AD)))
    integ = init(prob, alg; dt = 0.1, adaptive = false)
    nl = integ.cache.nlsolver
    OrdinaryDiffEqNonlinearSolve.initialize!(nl, integ)
    mock_inner = MockNegligibleNLCache([0.0], [0.0], nothing, nothing)
    @test !newton_step_negligible(mock_stall_solver(nl, integ, mock_inner), integ)
end

@testset "Stale-W restoration does not allocate" begin
    prob = ODEProblem((du, u, p, t) -> (du .= -50 .* u .+ sin(t); nothing), ones(1000), (0.0, 1.0))
    integ = init(
        prob,
        ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AD)));
        dt = 0.1, adaptive = true
    )
    nl = integ.cache.nlsolver
    OrdinaryDiffEqNonlinearSolve.initialize!(nl, integ)
    nl.iter = 1
    OrdinaryDiffEqNonlinearSolve.compute_step!(nl, integ)
    nl.iter = 2
    nl.cache.W_γdt = 1.1 * nl.γ * integ.dt
    OrdinaryDiffEqNonlinearSolve.compute_step!(nl, integ)
    alloc_stale = @allocated OrdinaryDiffEqNonlinearSolve.compute_step!(nl, integ)
    @test alloc_stale < 256
end

@testset "newton_step_negligible handles COEFFICIENT_MULTISTEP W_γdt" begin
    prob = ODEProblem((du, u, p, t) -> (du .= -50 .* u .+ sin(t); nothing), [1.0], (1.0, 1.1))
    integ = init(
        prob,
        QNDF1(nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AD)));
        dt = 1.0e-3, adaptive = false
    )
    step!(integ)
    step!(integ)
    nl = integ.cache.nlsolver
    nl.cache.J_t = integ.t
    NonlinearSolveBase.get_fu(nl.cache.cache) .= 0.0
    @test nl.α != 1
    @test newton_step_negligible(nl, integ)
end

@testset "Stale-W restoration preserves exact residual on BackTracking, QNDF1, and TrustRegion" begin
    f_r!(du, u, p, t) = (du[1] = -50.0 * u[1] + sin(t); nothing)

    # 1A: BackTracking at solved stage with stale W (W_γdt = 1e6 * γdt) must not inflate fu.
    prob = ODEProblem(f_r!, [1.0], (1.0, 2.0))
    integ = init(
        prob,
        ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AD, linesearch = BackTracking());
                new_W_dt_cutoff = 1.0e6
            )
        );
        dt = 0.1, adaptive = true
    )
    nl = integ.cache.nlsolver
    nlc = nl.cache.cache
    nl.tmp .= [1.0]
    nl.z .= [0.0]
    OrdinaryDiffEqNonlinearSolve.initialize!(nl, integ)
    nl.iter = 1
    OrdinaryDiffEqNonlinearSolve.compute_step!(nl, integ)
    OrdinaryDiffEqNonlinearSolve.apply_step!(nl, integ)
    nl.cache.W_γdt = 1.0e6 * nl.γ * integ.dt
    nl.cache.new_W = false
    nl.iter = 2
    OrdinaryDiffEqNonlinearSolve.compute_step!(nl, integ)
    fu_true = similar(NonlinearSolveBase.get_fu(nlc))
    nlc.prob.f(fu_true, NonlinearSolveBase.get_u(nlc), nlc.p)
    @test NonlinearSolveBase.get_fu(nlc) == fu_true
    @test !nl.cache.stalled
    @test !OrdinaryDiffEqNonlinearSolve.stage_unsolved(
        nlc, OrdinaryDiffEqNonlinearSolve.residual_to_z_scale(nl, false)
    )

    # 1B: BackTracking on unsolved stage with stale W (W_γdt = 0.85 * γdt) must keep stalled=true.
    integB = init(
        prob,
        ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AD, linesearch = BackTracking(maxiters = 1))
            )
        );
        dt = 0.1, adaptive = true
    )
    nlB = integB.cache.nlsolver
    nlcB = nlB.cache.cache
    nlB.tmp .= [1.0]
    nlB.z .= [0.0]
    OrdinaryDiffEqNonlinearSolve.initialize!(nlB, integB)
    nlcB.jac_cache.J .= [1.0e20;;]
    nlB.cache.W_γdt = 0.85 * nlB.γ * integB.dt
    nlB.cache.new_W = false
    nlB.iter = 2
    OrdinaryDiffEqNonlinearSolve.compute_step!(nlB, integB)
    fu_trueB = similar(NonlinearSolveBase.get_fu(nlcB))
    nlcB.prob.f(fu_trueB, NonlinearSolveBase.get_u(nlcB), nlcB.p)
    @test NonlinearSolveBase.get_fu(nlcB) == fu_trueB
    @test nlB.cache.stalled

    # 1C: Pure public QNDF1 + BackTracking with fresh W must not rescale fu by (1 + α) / 2.
    f_c!(du, u, p, t) = (du[1] = -50.0 * (u[1] - 1.0) + 1.0e-14; nothing)
    integC = init(
        ODEProblem(f_c!, [nextfloat(1.0)], (0.0, 1.0)),
        QNDF1(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AD, linesearch = BackTracking())));
        dt = 0.1, adaptive = false
    )
    step!(integC)
    step!(integC)
    nlC = integC.cache.nlsolver
    nlcC = nlC.cache.cache
    fu_trueC = similar(NonlinearSolveBase.get_fu(nlcC))
    nlcC.prob.f(fu_trueC, NonlinearSolveBase.get_u(nlcC), nlcC.p)
    @test NonlinearSolveBase.get_fu(nlcC) == fu_trueC

    # 1D: Rejected TrustRegion stale-W step restores fu bit-for-bit without 1-ulp drift.
    integD = init(
        prob,
        ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                TrustRegion(autodiff = AD, initial_trust_radius = 1.0e-14)
            )
        );
        dt = 0.1, adaptive = false
    )
    nlD = integD.cache.nlsolver
    nlcD = nlD.cache.cache
    OrdinaryDiffEqNonlinearSolve.initialize!(nlD, integD)
    nlD.iter = 1
    OrdinaryDiffEqNonlinearSolve.compute_step!(nlD, integD)
    fu0D = copy(NonlinearSolveBase.get_fu(nlcD))
    nlD.cache.W_γdt = 1.19 * nlD.γ * integD.dt
    nlD.cache.new_W = false
    nlD.iter = 2
    OrdinaryDiffEqNonlinearSolve.compute_step!(nlD, integD)
    @test NonlinearSolveBase.get_fu(nlcD) == fu0D
end

@testset "Coupled rejected stage without a common root is not accepted" begin
    function no_common_root!(du, u, p, t)
        x = u[1] - 1
        y = u[2] - 1
        a = 1 + 2 * tanh(1.0e20 * x)
        du[1] = t * (x + a)
        du[2] = t * (y + a + 0.1 + 0.01 * tanh(1.0e20 * y))
        return nothing
    end
    prob = ODEProblem(no_common_root!, [1.0, 1.0], (0.0, 1.0))
    alg = ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(); max_iter = 1))
    sol = solve(prob, alg; dt = 1.0, adaptive = false)
    @test sol.retcode == ReturnCode.ConvergenceFailure
end

@testset "Consecutive stalled TrustRegion retries do not refactor J repeatedly" begin
    n = 64
    J = diagm(fill(-50.0, n))
    for i in 1:(n - 1)
        J[i, i + 1] = 1.0
        J[i + 1, i] = 1.0
    end
    f!(du, u, p, t) = (mul!(du, p, u); du .+= sin(t); nothing)
    j!(jac, u, p, t) = (copyto!(jac, p); nothing)
    prob = ODEProblem(ODEFunction(f!; jac = j!, jac_prototype = copy(J)), ones(n), (0.0, 0.1), J)
    alg1 = ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(initial_trust_radius = 1.0e-30); max_iter = 2))
    alg8 = ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion(initial_trust_radius = 1.0e-30); max_iter = 8))
    solve(prob, alg1; dt = 0.1, adaptive = false)
    solve(prob, alg8; dt = 0.1, adaptive = false)
    b1 = @allocated solve(prob, alg1; dt = 0.1, adaptive = false)
    b8 = @allocated solve(prob, alg8; dt = 0.1, adaptive = false)
    # Only the first uninformative iteration runs `lu(J; check = false)`.
    @test b8 < b1 + 256_000
end

@testset "newton_step_negligible rejects wrapped GPU and sparse Jacobians" begin
    integ = init(
        ODEProblem((du, u, p, t) -> (du .= -50 .* u; nothing), [1.0, 2.0], (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion()));
        dt = 0.1, adaptive = false
    )
    nl = integ.cache.nlsolver
    OrdinaryDiffEqNonlinearSolve.initialize!(nl, integ)
    JLArrays.allowscalar(false)
    try
        for (label, J_val, u_val, fu_val) in (
                ("Diagonal(JLVector)", Diagonal(jl([-50.0, -50.0])), jl([0.0, 0.0]), jl([0.0, 0.0])),
                (
                    "UpperTriangular(JLMatrix)", UpperTriangular(jl([-50.0 0.0; 0.0 -50.0])),
                    jl([0.0, 0.0]), jl([0.0, 0.0]),
                ),
                (
                    "SymTridiagonal(JLVector)", SymTridiagonal(jl([-50.0, -50.0]), jl([0.0])),
                    jl([0.0, 0.0]), jl([0.0, 0.0]),
                ),
                (
                    "Transpose(Sparse{BigFloat})",
                    transpose(sparse(BigFloat[-50.0 0.0; 0.0 -50.0])),
                    BigFloat[0.0, 0.0], BigFloat[0.0, 0.0],
                ),
                (
                    "Adjoint(Sparse{BigFloat})",
                    adjoint(sparse(BigFloat[-50.0 0.0; 0.0 -50.0])),
                    BigFloat[0.0, 0.0], BigFloat[0.0, 0.0],
                ),
                (
                    "Transpose(Sparse{Dual})",
                    transpose(sparse(ForwardDiff.Dual.([-50.0 0.0; 0.0 -50.0], 1.0))),
                    ForwardDiff.Dual.([0.0, 0.0], 0.0), ForwardDiff.Dual.([0.0, 0.0], 0.0),
                ),
                (
                    "UpperTriangular(Transpose(Sparse{BigFloat}))",
                    UpperTriangular(transpose(sparse(BigFloat[-50.0 0.0; 0.0 -50.0]))),
                    BigFloat[0.0, 0.0], BigFloat[0.0, 0.0],
                ),
                (
                    "view(Transpose(Sparse{BigFloat}))",
                    view(transpose(sparse(BigFloat[-50.0 0.0; 0.0 -50.0])), :, :),
                    BigFloat[0.0, 0.0], BigFloat[0.0, 0.0],
                ),
                (
                    "UpperTriangular(Adjoint(Sparse{Dual}))",
                    UpperTriangular(adjoint(sparse(ForwardDiff.Dual.([-50.0 0.0; 0.0 -50.0], 1.0)))),
                    ForwardDiff.Dual.([0.0, 0.0], 0.0), ForwardDiff.Dual.([0.0, 0.0], 0.0),
                ),
                (
                    "SymTridiagonal(JLVector) CPU fu",
                    SymTridiagonal(jl([-50.0, -50.0]), jl([0.0])),
                    [0.0, 0.0], [0.0, 0.0],
                ),
                (
                    "UpperTriangular(Transpose(JLMatrix)) CPU fu",
                    UpperTriangular(transpose(jl([-50.0 0.0; 0.0 -50.0]))),
                    [0.0, 0.0], [0.0, 0.0],
                ),
            )
            mock_inner = MockNegligibleNLCache(u_val, fu_val, MockNegligibleJacCache(J_val), nothing)
            @test !newton_step_negligible(mock_stall_solver(nl, integ, mock_inner), integ)
        end
    finally
        JLArrays.allowscalar(true)
    end
end

@testset "Singular dense and sparse diagnostic LU fall back" begin
    integ = init(
        ODEProblem(linear!, [1.0, 1.0], (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion())); dt = 0.1, adaptive = false,
    )
    nl = integ.cache.nlsolver
    OrdinaryDiffEqNonlinearSolve.initialize!(nl, integ)
    for J in ([1.0 1.0; 1.0 1.0], sparse([1.0 1.0; 1.0 1.0]))
        inner = MockNegligibleNLCache([0.0, 0.0], [1.0, 1.0], MockNegligibleJacCache(J), nothing)
        @test !newton_step_negligible(mock_stall_solver(nl, integ, inner), integ)
    end
end

@testset "Coupled no-root stage and bounded-domain probe" begin
    function no_root(u, p, t)
        x, y = (u .- 1) .* 2.0^50
        a = 1 + x
        return [a + (u[1] - 1), a + 0.01 * (1 + y + y * y) + (u[2] - 1)]
    end
    no_root!(du, u, p, t) = (du .= no_root(u, p, t); nothing)
    for iip in (false, true)
        prob = ODEProblem{iip}(iip ? no_root! : no_root, [1.0, 1.0], (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                TrustRegion(autodiff = AutoForwardDiff(), initial_trust_radius = 1.0e-30);
                max_iter = 1,
            )
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false)
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end

    function bounded_rhs(u, p, t)
        u < 1 && throw(DomainError(u, "u must be >= 1"))
        q = 2.0^57 * (u - 1)
        return t > 0.9 ? 1 + q / (1 + q * q) : 1.0
    end
    sol_b = solve(
        ODEProblem(bounded_rhs, 1.0, (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion()));
        dt = 1.0, adaptive = true,
    )
    @test sol_b.retcode == ReturnCode.Success
    @test sol_b.t[end] == 1.0
    @test sol_b.u[end] ≈ 2.0
end

@testset "Coupled no-root along diagonal direction and Krylov/Diagonal diagnostics" begin
    using LinearSolve: KrylovJL_GMRES, DiagonalFactorization
    using NonlinearSolve: TrustRegionDogleg
    function no_common_root(u, p, t)
        x, y = (u .- 1) .* 2.0^50
        a = 1 + x
        gap = 0.1 + 0.05 * tanh(4 * (y - x))
        return t .* ((u .- 1) .+ [a, a + gap])
    end
    no_common_root!(du, u, p, t) = (du .= no_common_root(u, p, t); nothing)
    for iip in (false, true)
        prob = ODEProblem{iip}(iip ? no_common_root! : no_common_root, [1.0, 1.0], (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                TrustRegion(autodiff = AutoForwardDiff(), initial_trust_radius = 1.0e-30);
                max_iter = 1,
            )
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false)
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end

    n = 64
    J_tri = diagm(-1 => ones(n - 1), 0 => fill(-50.0, n), 1 => ones(n - 1))
    f_k!(du, u, p, t) = (mul!(du, p, u); du .+= sin(t); nothing)
    j_k!(jac, u, p, t) = (copyto!(jac, p); nothing)
    prob_k = ODEProblem(
        ODEFunction(f_k!; jac = j_k!, jac_prototype = copy(J_tri)), ones(n), (0.0, 0.1), J_tri
    )
    inner_k = TrustRegion(;
        concrete_jac = true, linsolve = KrylovJL_GMRES(), initial_trust_radius = 1.0e-30
    )
    integ_k = init(
        prob_k, ImplicitEuler(; nlsolve = NonlinearSolveAlg(inner_k; max_iter = 2));
        dt = 0.1, adaptive = false,
    )
    nl_k = integ_k.cache.nlsolver
    nl_k.tmp .= integ_k.uprev
    @test !newton_step_negligible(nl_k, integ_k)

    prob_d = ODEProblem(
        ODEFunction(f_k!; jac = j_k!, jac_prototype = Diagonal(fill(-50.0, n))),
        ones(n), (0.0, 0.1), Diagonal(fill(-50.0, n)),
    )
    inner_d = TrustRegionDogleg(;
        concrete_jac = true, linsolve = DiagonalFactorization(), initial_trust_radius = 1.0e-30
    )
    integ_d = init(
        prob_d, ImplicitEuler(; nlsolve = NonlinearSolveAlg(inner_d; max_iter = 2));
        dt = 0.1, adaptive = false,
    )
    nl_d = integ_d.cache.nlsolver
    nl_d.tmp .= integ_d.uprev
    OrdinaryDiffEqNonlinearSolve.nlsolve!(nl_d, integ_d, integ_d.cache)
    nl_d.z .= 0
    b_d = @allocated OrdinaryDiffEqNonlinearSolve.nlsolve!(nl_d, integ_d, integ_d.cache)
    @test b_d < 10_000
end

@testset "Uncoupled sub-ULP non-root is rejected across probe rounds" begin
    function subulp_nonroot(u, p, t)
        x = (u[1] - 1.0) * 2.0^50
        y = (u[2] - 1.0) * 2.0^50
        return t .* ((u .- 1.0) .+ [0.5 + x, 0.01 + 0.005 * tanh(400 * y)])
    end
    subulp_nonroot!(du, u, p, t) = (du .= subulp_nonroot(u, p, t); nothing)
    for iip in (false, true)
        prob = ODEProblem{iip}(
            iip ? subulp_nonroot! : subulp_nonroot, [1.0, 1.0], (0.0, 1.0)
        )
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                TrustRegion(autodiff = AutoForwardDiff(), initial_trust_radius = 1.0e-30);
                max_iter = 2,
            )
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false)
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end
end

@testset "Steep coupled non-root, ArgumentError probe, Diagonal O(n), and COEFFICIENT_MULTISTEP stale W" begin
    function steep_coupled(u, p, t)
        x, y = (u .- 1) .* 2.0^50
        a = 1 + x
        gap = 0.1 + 0.05 * tanh(100 * (y - x))
        return t .* ((u .- 1) .+ [a, a + gap])
    end
    steep_coupled!(du, u, p, t) = (du .= steep_coupled(u, p, t); nothing)
    function steep_coupled_subulp(u, p, t)
        x, y = (u .- 1) .* 2.0^50
        a = 0.1 + x
        gap = 0.01 + 0.005 * tanh(100 * (y - x))
        return t .* ((u .- 1) .+ [a, a + gap])
    end
    steep_coupled_subulp!(du, u, p, t) = (du .= steep_coupled_subulp(u, p, t); nothing)
    for fn in ((steep_coupled, steep_coupled!), (steep_coupled_subulp, steep_coupled_subulp!)),
            iip in (false, true)
        prob = ODEProblem{iip}(iip ? fn[2] : fn[1], [1.0, 1.0], (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                TrustRegion(autodiff = AutoForwardDiff(), initial_trust_radius = 1.0e-30);
                max_iter = 1,
            )
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false)
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end

    function argerror_rhs(u, p, t)
        u < 1 && throw(ArgumentError("u must be >= 1"))
        q = 2.0^57 * (u - 1)
        return t > 0.9 ? 1 + q / (1 + q * q) : 1.0
    end
    sol_ae = solve(
        ODEProblem(argerror_rhs, 1.0, (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion()));
        dt = 1.0, adaptive = true,
    )
    @test sol_ae.retcode == ReturnCode.Success
    @test sol_ae.t[end] == 1.0
    @test sol_ae.u[end] ≈ 2.0

    n_diag = 4096
    fd!(du, u, p, t) = (du .= -50 .* u .+ t; nothing)
    jd!(J, u, p, t) = (fill!(J.diag, -50.0); nothing)
    prob_d = ODEProblem(
        ODEFunction(fd!; jac = jd!, jac_prototype = Diagonal(fill(-50.0, n_diag))),
        ones(n_diag), (0.0, 0.1),
    )
    alg_d = ImplicitEuler(
        nlsolve = NonlinearSolveAlg(
            TrustRegionDogleg(
                concrete_jac = true, linsolve = DiagonalFactorization(),
                initial_trust_radius = 1.0e-30,
            ); max_iter = 1,
        )
    )
    @test solve(prob_d, alg_d; dt = 0.1, adaptive = false).retcode == ReturnCode.ConvergenceFailure

    zero_rhs!(du, u, p, t) = (du .= 0; nothing)
    integ_ms = init(
        ODEProblem(zero_rhs!, [1.0], (0.0, 2.0)),
        QNDF1(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())));
        dt = 0.85, adaptive = true,
    )
    nl_ms = integ_ms.cache.nlsolver
    nl_ms.method = OrdinaryDiffEqNonlinearSolve.COEFFICIENT_MULTISTEP
    nl_ms.γ = 1.0
    for α in (1.0, 0.85)
        nl_ms.α = α
        nl_ms.tmp .= α / integ_ms.dt
        nl_ms.z .= 0
        OrdinaryDiffEqNonlinearSolve.initialize!(nl_ms, integ_ms)
        nl_ms.iter = 1
        OrdinaryDiffEqNonlinearSolve.compute_step!(nl_ms, integ_ms)
        nl_ms.status = OrdinaryDiffEqNonlinearSolve.Convergence
        nl_ms.refactorize_W = false
        OrdinaryDiffEqNonlinearSolve.OrdinaryDiffEqCore.set_EEst!(integ_ms, 0.0)
    end
    @test nl_ms.ztmp[1] ≈ 2 / (1 + 0.85) * 0.85
end
@testset "Rejected TrustRegion rejects discontinuous RHS sign change" begin
    K_disc = 1.0e12
    offset_disc = 1000.0
    function disc_rhs(u, p, t)
        y = u[1] - offset_disc
        g = y < 0 ? 2.0 : -2.0 + exp(-K_disc * y)
        return [y + g + t - 1]
    end
    disc_rhs!(du, u, p, t) = (du .= disc_rhs(u, p, t); nothing)
    for iip in (true, false), max_iter in (1, 2)
        prob = ODEProblem{iip}(iip ? disc_rhs! : disc_rhs, [offset_disc], (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AutoForwardDiff()); max_iter)
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-3, reltol = 1.0e-3)
        z = sol.u[end][1] - offset_disc
        G = z < 0 ? 2.0 : -2.0 + exp(-K_disc * z)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 0.0
        @test abs(G) > 0.5
    end
end
