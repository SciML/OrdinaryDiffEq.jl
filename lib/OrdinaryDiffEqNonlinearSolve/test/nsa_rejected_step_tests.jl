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
