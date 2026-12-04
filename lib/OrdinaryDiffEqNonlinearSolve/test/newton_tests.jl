using OrdinaryDiffEqNonlinearSolve: NLNewton
using OrdinaryDiffEqCore
using OrdinaryDiffEqSDIRK
using OrdinaryDiffEqBDF: DImplicitEuler, QNDF
using DiffEqDevTools
using DiffEqBase
using LineSearches
using LinearAlgebra
using LinearSolve: LUFactorization
using SciMLOperators: MatrixOperator
using Test

using ODEProblemLibrary: prob_ode_lorenz, prob_ode_orego

for prob in (prob_ode_lorenz, prob_ode_orego)
    sol1 = solve(prob, Trapezoid(), reltol = 1.0e-12, abstol = 1.0e-12)
    @test sol1.retcode == SciMLBase.ReturnCode.Success
    sol2 = solve(
        prob, Trapezoid(nlsolve = NLNewton(relax = BackTracking())),
        reltol = 1.0e-12, abstol = 1.0e-12
    )
    @test sol2.retcode == SciMLBase.ReturnCode.Success
    # Orego uses 967/992192 = 0.0975% extra RHS calls (966 nonlinear iterations
    # and one accepted step); a 0.1% work budget covers this measured overhead.
    nf_budget = prob === prob_ode_orego ? 0.001 * sol1.stats.nf : 20
    @test sol2.stats.nf <= sol1.stats.nf + nf_budget
    # The Jacobian-evaluation count depends on the resolved dependency versions
    # (62 and 442 here, about 1e5 with downgraded bounds), so the budget scales.
    @test sol2.stats.nw <= sol1.stats.nw + max(100, 0.005 * sol1.stats.nw)
end

# The full Newton step solves this linear stage despite the overshooting predictor.
let
    decay!(du, u, p, t) = (du .= -100 .* u)
    decay(u, p, t) = -100 .* u
    overshoot_predictor!(u, uprev, p, t, dt) = (u .= -2 .* uprev)
    overshoot_predictor(uprev, p, t, dt) = -2 .* uprev
    exact = 1 / 11
    for iip in (true, false), adaptive in (false, true)
        prob = ODEProblem{iip}(iip ? decay! : decay, [1.0], (0.0, 0.1))
        predictor = iip ? overshoot_predictor! : overshoot_predictor
        alg = ImplicitEuler(nlsolve = NLNewton(relax = BackTracking(), predictor = predictor))
        sol = solve(
            prob, alg;
            dt = 0.1, adaptive, abstol = 1.0e-9, reltol = 1.0e-6
        )
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end][1] ≈ exact rtol = 1.0e-6
    end
end

# A predictor far enough from the stage's unique root that the full Newton step
# overshoots badly (merit function increases), but a damped step reaches it. Checked
# against both a line search with a descent precondition (BackTracking) and one
# without (Static), which must not be overridden by non-descent handling.
let
    F(u) = u * ((u + 2.5)^2 + 71 / 36)
    f!(du, u, p, t) = (du[1] = u[1] - 1 - F(u[1]))
    overshoot_predictor!(u, uprev, p, t, dt) = (u[1] = -2)
    for relax in (BackTracking(), LineSearches.Static())
        alg = ImplicitEuler(
            nlsolve = NLNewton(; relax, always_new = true, max_iter = 50, predictor = overshoot_predictor!)
        )
        sol = solve(
            ODEProblem(f!, [1.0], (0.0, 1.0)), alg;
            dt = 1.0, adaptive = false, abstol = 1.0e-9, reltol = 1.0e-6
        )
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end][1] ≈ 0 atol = 1.0e-6
    end
end

@testset "Line-search slope with a stale Newton matrix" begin
    function stage_solve(F, predicted)
        f!(du, u, p, t) = (du[1] = u[1] - 1 - F(u[1]))
        predictor!(u, uprev, p, t, dt) = fill!(u, predicted)
        alg = ImplicitEuler(
            nlsolve = NLNewton(; relax = BackTracking(), predictor = predictor!, max_iter = 50)
        )
        return solve(
            ODEProblem(f!, [1.0], (0.0, 1.0)), alg;
            dt = 1.0, adaptive = false, abstol = 1.0e-9, reltol = 0.0
        )
    end

    # The direction descends 1e5 times more slowly than the Newton model predicts.
    δ = 1.0e-5
    weak_descent(x) = 1 + δ * x - max(-x - 1, 0)^2 + (1 - δ) / 2 * max(x, 0)^2
    sol = stage_solve(weak_descent, 0.0)
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.t[end] == 1.0
    @test sol.u[end][1] ≈ -2 + δ atol = 1.0e-9
    @test abs(weak_descent(sol.u[end][1])) <= 1.0e-9

    # The merit increases along the direction, so no step length makes progress.
    ascent(x) = x^3 + 2x^2 - x + 1
    sol = stage_solve(ascent, 0.0)
    @test sol.retcode == SciMLBase.ReturnCode.ConvergenceFailure
    @test sol.u[end] == [1.0]

    # An exactly singular Newton matrix gives a nonfinite correction.
    sol = solve(
        ODEProblem((u, p, t) -> u, [1.0], (0.0, 1.0)),
        ImplicitEuler(nlsolve = NLNewton(relax = BackTracking())); dt = 1.0, adaptive = false
    )
    @test sol.retcode == SciMLBase.ReturnCode.ConvergenceFailure
end

# Per-solve line-search overhead stays constant as the state size grows.
let
    function alloc_for(n, relax)
        A = Diagonal(fill(-1000.0, n))
        f!(du, u, p, t) = mul!(du, A, u)
        jac!(J, u, p, t) = (J .= A)
        fn = ODEFunction(f!, jac = jac!, jac_prototype = Matrix(A))
        prob = ODEProblem(fn, ones(n), (0.0, 0.1))
        alg = ImplicitEuler(nlsolve = NLNewton(; relax))
        solve(prob, alg, dt = 0.001, adaptive = false, save_everystep = false)
        return @allocated solve(prob, alg, dt = 0.001, adaptive = false, save_everystep = false)
    end
    extra(n) = alloc_for(n, BackTracking()) - alloc_for(n, nothing)
    small, large = extra(16), extra(4096)
    @test large < 10small
end

# Unrelated exceptions, invalid configurations and exhausted searches propagate.
module ForeignLineSearch
    struct LineSearchException <: Exception
        message::String
    end
end
struct AlwaysThrows end
(::AlwaysThrows)(ϕ, dϕ, ϕdϕ, α0, ϕ0, dϕ0) = throw(ForeignLineSearch.LineSearchException("unrelated"))

let
    decay!(du, u, p, t) = (du .= -100 .* u)
    alg(relax) = ImplicitEuler(nlsolve = NLNewton(; relax))
    prob = ODEProblem(decay!, [1.0], (0.0, 0.1))

    @test_throws ForeignLineSearch.LineSearchException solve(prob, alg(AlwaysThrows()); dt = 0.1, adaptive = false)

    @test_throws LineSearches.LineSearchException solve(
        prob, alg(MoreThuente(maxfev = 0)); dt = 0.1, adaptive = false
    )

    f!(du, u, p, t) = (du[1] = u[1] + 1 - exp(u[1]))
    overshoot_predictor!(u, uprev, p, t, dt) = (u[1] = -10)
    exhausted_alg = ImplicitEuler(
        nlsolve = NLNewton(
            relax = BackTracking(iterations = 1), always_new = true,
            max_iter = 50, predictor = overshoot_predictor!
        )
    )
    @test_throws LineSearches.LineSearchException solve(
        ODEProblem(f!, [1.0], (0.0, 1.0)), exhausted_alg; dt = 1.0, adaptive = false
    )
    # Control: the same stage with no iteration budget limit converges.
    full_alg = ImplicitEuler(
        nlsolve = NLNewton(
            relax = BackTracking(), always_new = true,
            max_iter = 50, predictor = overshoot_predictor!
        )
    )
    sol = solve(ODEProblem(f!, [1.0], (0.0, 1.0)), full_alg; dt = 1.0, adaptive = false)
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.u[end][1] ≈ log(2) rtol = 1.0e-6
end

@testset "Nonfinite Newton line search" begin
    rhs!(du, u, p, t) = (du[1] = -2.0e-9 * u[1])
    failed_search(args...) = (NaN, Inf)
    prob = ODEProblem(rhs!, [1.0], (0.0, 1.0))
    for (relax, retcode, time, state) in (
            (failed_search, SciMLBase.ReturnCode.ConvergenceFailure, 0.0, [1.0]),
            (BackTracking(), SciMLBase.ReturnCode.Success, 1.0, [1 / (1 + 2.0e-9)]),
        )
        alg = ImplicitEuler(nlsolve = NLNewton(; relax, always_new = true))
        sol = solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-3, reltol = 0.0)
        @test sol.retcode == retcode
        @test sol.t[end] == time
        @test sol.u[end] ≈ state rtol = 1.0e-15
    end
end
@testset "Stiff Newton stage with supplied W or operator mass matrix" begin
    rate = 1.0e8
    equilibrium = 0.1
    rhs!(du, u, p, t) = (du[1] = -rate * (u[1] - equilibrium))
    jac!(J, u, p, t) = (J[1, 1] = -rate)
    wfact!(W, u, p, γdt, t) = (W[1, 1] = -rate - inv(γdt))
    exact = (1 + rate * equilibrium) / (1 + rate)
    for (label, f) in (
                ("Wfact_t", ODEFunction(rhs!; jac = jac!, Wfact_t = wfact!, jac_prototype = zeros(1, 1))),
                ("MatrixOperator", ODEFunction(rhs!; jac = jac!, mass_matrix = MatrixOperator(ones(1, 1)))),
            ), relax in (BackTracking(), LineSearches.Static())
        alg = ImplicitEuler(
            nlsolve = NLNewton(; relax, always_new = true, max_iter = 50),
            linsolve = LUFactorization()
        )
        sol = solve(ODEProblem(f, [1.0], (0.0, 1.0)), alg; dt = 1.0, adaptive = false, abstol = 1.0e-9, reltol = 0.0)
        stage_error = abs(only(sol.u[end]) - exact)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.t[end] == 1.0
        @test stage_error <= 3eps(exact)
    end
end

@testset "Out-of-place line-search residuals" begin
    prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 0.1))
    for alg in (ImplicitEuler, QNDF)
        reference = solve(prob, alg(); dt = 0.1, adaptive = false)
        sol = solve(
            prob, alg(nlsolve = NLNewton(relax = BackTracking()));
            dt = 0.1, adaptive = false
        )
        @test reference.retcode == sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-12
    end
    dae = DAEProblem{false}((du, u, p, t) -> du .+ u, [-1.0], [1.0], (0.0, 0.1))
    sol = solve(
        dae, DImplicitEuler(nlsolve = NLNewton(relax = BackTracking()));
        dt = 0.1, adaptive = false
    )
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.u[end][1] ≈ 1 / 1.1 rtol = 1.0e-12
end

@testset "Multidimensional in-place line search" begin
    rhs!(du, u, p, t) = (du .= -u; du)
    rhs(u, p, t) = -u
    for dims in ((2, 2), (2, 1, 2)), iip in (true, false)
        u0 = reshape(collect(1.0:prod(dims)), dims)
        prob = ODEProblem{iip}(iip ? rhs! : rhs, u0, (0.0, 0.1))
        sol = solve(
            prob, ImplicitEuler(nlsolve = NLNewton(relax = BackTracking()));
            dt = 0.1, adaptive = false
        )
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end] ≈ u0 ./ 1.1 rtol = 1.0e-12
    end
end

# Exact linear corrections include zero steps and steps below the predictor's ULP.
let
    f!(du, u, p, t) = (du[1] = 2 * (u[1] - 1) + p)
    jac!(J, u, p, t) = (J[1, 1] = 2.0)
    unchanged!(u, uprev, p, t, dt) = (u .= uprev)
    prevfloat_pred!(u, uprev, p, t, dt) = (u .= prevfloat.(uprev))
    for c in (1.0e-8, 1.0e-9, 1.0e-10), predictor in (unchanged!, prevfloat_pred!),
            relax in (BackTracking(), LineSearches.Static(), nothing)

        alg = ImplicitEuler(nlsolve = NLNewton(; relax, predictor, always_new = true))
        sol = solve(
            ODEProblem(ODEFunction(f!; jac = jac!), [1.0], (0.0, 1.0), c), alg;
            dt = 1.0, adaptive = false, abstol = 1.0e-12, reltol = 0.0
        )
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end][1] ≈ 1 - c atol = 1.0e-12 rtol = 0.0
    end
end


@testset "fixed-step ImplicitEuler respects solve-level adaptivity (#4905)" begin
    rhs(u, p, t) = -8u
    prob = ODEProblem(rhs, 1.0, (0.0, 1.5))
    dt = 1 / 8
    integ = init(
        prob, ImplicitEuler(); adaptive = false, dt = dt,
        abstol = 1.0e-3, reltol = 1.0e-3
    )

    # Backward Euler gives u[n+1] = u[n] / (1 + 8dt) = u[n] / 2.
    expected = 1.0
    for n in 1:12
        previous_t = integ.t
        previous_iterations = integ.stats.nnonliniter
        step!(integ)

        # Stop after the first rejected step so a failed solve cannot leave the
        # test repeating at the same time.
        if !integ.accept_step
            @test integ.accept_step
            break
        end

        @test integ.t > previous_t
        @test integ.t ≈ n * dt

        iterations = integ.stats.nnonliniter - previous_iterations
        @test iterations >= 2

        expected /= 2
        @test integ.u ≈ expected atol = 1.0e-12
    end
    @test integ.stats.nreject == 0
end
