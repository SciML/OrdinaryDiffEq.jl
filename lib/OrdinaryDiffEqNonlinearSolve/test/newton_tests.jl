using OrdinaryDiffEqNonlinearSolve: NLNewton
using OrdinaryDiffEqCore
using OrdinaryDiffEqSDIRK
using DiffEqDevTools
using DiffEqBase
using LinearAlgebra: Symmetric, cholesky
using LineSearches
using Test

using ODEProblemLibrary: prob_ode_lorenz, prob_ode_orego, prob_ode_vanderpol_stiff

for prob in (prob_ode_lorenz, prob_ode_orego)
    sol1 = solve(prob, Trapezoid(), reltol = 1.0e-12, abstol = 1.0e-12)
    @test sol1.retcode == SciMLBase.ReturnCode.Success
    sol2 = solve(
        prob, Trapezoid(nlsolve = NLNewton(relax = BackTracking())),
        reltol = 1.0e-12, abstol = 1.0e-12
    )
    @test sol2.retcode == SciMLBase.ReturnCode.Success
    @test sol2.t[end] == last(prob.tspan)
    @test sol2.stats.nf <= sol1.stats.nf + 20
end

@testset "line search on stiff problems" begin
    for prob in (prob_ode_orego, prob_ode_vanderpol_stiff), alg in (Trapezoid, TRBDF2, KenCarp4)
        tols = (; reltol = 1.0e-8, abstol = 1.0e-10)
        reference = solve(prob, alg(); tols...)
        sol = solve(prob, alg(nlsolve = NLNewton(relax = BackTracking())); tols...)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-2
        @test sol.stats.naccept <= 1.05 * reference.stats.naccept
    end
end

@testset "line search slope and search direction" begin
    rhs!(du, u, p, t) = (du[1] = -50 * (u[1] - cos(t)); nothing)
    slopes = Tuple{Float64, Float64}[]
    function recording_search(ϕ, dϕ, ϕdϕ, α0, ϕ0, dϕ0)
        push!(slopes, (ϕ0, dϕ0))
        return BackTracking()(ϕ, dϕ, ϕdϕ, α0, ϕ0, dϕ0)
    end
    function solve_with(linesearch, jacobian)
        jac!(J, u, p, t) = (J[1, 1] = jacobian; nothing)
        prob = ODEProblem(ODEFunction(rhs!; jac = jac!), [1.5], (0.0, 1.0))
        return solve(
            prob, ImplicitEuler(nlsolve = NLNewton(relax = linesearch));
            dt = 0.1, adaptive = false, reltol = 1.0e-5, abstol = 1.0e-5
        )
    end

    reference = solve_with(nothing, -50.0)
    for linesearch in (recording_search, HagerZhang())
        sol = solve_with(linesearch, -50.0)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.u[end] ≈ reference.u[end] rtol = 1.0e-5
    end
    @test !isempty(slopes)
    @test all(((ϕ0, dϕ0),) -> dϕ0 == -ϕ0 < 0, slopes)

    # The residual grows along this direction, so the search shrinks the step to nothing.
    @test solve_with(BackTracking(), 50.0).retcode == SciMLBase.ReturnCode.ConvergenceFailure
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

@testset "Feasible Newton line search" begin
    f!(du, u, p, t) = (du[1] = 1 + u[1] * sqrt(u[1]))
    jac!(J, u, p, t) = (J[1, 1] = 1.5sqrt(u[1]))
    prob = ODEProblem(ODEFunction(f!; jac = jac!), [0.0], (0.0, 0.01))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NLNewton(relax = BackTracking()));
        dt = 0.01, adaptive = false, save_everystep = false
    )
    @test SciMLBase.successful_retcode(sol)
    u = only(sol.u[end])
    @test u > 0
    @test u ≈ 0.01 * (1 + u * sqrt(u)) atol = 1.0e-10 rtol = 0
end
@testset "Newton line search accuracy at a clock stop" begin
    f!(du, u, p, t) = (du[1] = u[1]^2)
    tstop = 0.0103
    prob = ODEProblem(f!, [1.0], (0.0, 0.1))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NLNewton(relax = BackTracking()));
        dt = 0.1, tstops = [tstop], adaptive = false, abstol = 1.0e-12, reltol = 1.0e-12
    )
    reference = setprecision(256) do
        2 / (1 + sqrt(1 - 4big(tstop)))
    end
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[2] == tstop
    @test only(sol.u[2]) ≈ reference atol = 1.0e-12 rtol = 0
end

@testset "Local Newton line-search slope" begin
    @testset "forcing $forcing" for forcing in (100.0, 1000.0)
        f!(du, u, p, t) = (du[1] = p - u[1]^3)
        jac!(J, u, p, t) = (J[1, 1] = -3u[1]^2)
        prob = ODEProblem(ODEFunction(f!; jac = jac!), [0.0], (0.0, 1.0), forcing)
        sol = solve(
            prob, ImplicitEuler(
                nlsolve = NLNewton(
                    relax = BackTracking(), max_iter = 100, check_div = false
                )
            );
            dt = 1.0, adaptive = false, abstol = 1.0e-10, reltol = 1.0e-10
        )
        reference = setprecision(256) do
            u = cbrt(big(forcing))
            for _ in 1:20
                u -= (u + u^3 - forcing) / (1 + 3u^2)
            end
            u
        end
        @test SciMLBase.successful_retcode(sol)
        @test only(sol.u[end]) ≈ reference atol = 1.0e-8 rtol = 0
    end
end

@testset "Large finite Newton line search" begin
    f!(du, u, p, t) = (du[1] = -u[1])
    jac!(J, u, p, t) = (J[1, 1] = -1)
    prob = ODEProblem(ODEFunction(f!; jac = jac!), [1.0e200], (0.0, 0.1))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NLNewton(relax = BackTracking()));
        dt = 0.1, adaptive = false, abstol = 1.0e194, reltol = 1.0e-6
    )
    reference = big(1.0e200) / (1 + big(0.1))
    @test SciMLBase.successful_retcode(sol)
    @test only(sol.u[end]) ≈ reference rtol = 1.0e-12
end

@testset "Newton line search with a nonfinite derivative probe" begin
    function f!(du, u, p, t)
        x = u[1]
        du[1] = x < 2 ? 1 + 4.0e5 * (1 - x^2 / sqrt(2 - x)) : NaN
        return nothing
    end
    function jac!(J, u, p, t)
        x = u[1]
        J[1, 1] = x < 2 ? -4.0e5 * x * (8 - 3x) / (2 * sqrt(2 - x)^3) : NaN
        return nothing
    end
    prob = ODEProblem(ODEFunction(f!; jac = jac!), [0.0], (0.0, 1.0))
    sol = solve(
        prob, ImplicitEuler(
            nlsolve = NLNewton(
                relax = BackTracking(), always_new = true,
                max_iter = 100, check_div = false
            )
        );
        dt = 1.0, adaptive = false, abstol = 1.0e-10, reltol = 1.0e-10
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test only(sol.u[end]) ≈ 1 atol = 1.0e-10 rtol = 0
end

@testset "Newton line search near a domain boundary" begin
    function radical!(du, u, p, t)
        y = u[1] / 10000
        du[1] = 10000 + y^2 * (1 - y) * sqrt((u[1] - 0.05) * (u[1] - 0.1))
        return nothing
    end
    function bounded!(du, u, p, t)
        x = u[1]
        du[1] = 1 + 500x^2 * (x - 1) * sqrt(1.000001 - x)
        return nothing
    end
    # Both right-hand sides are stationary at the initial state.
    jac!(J, u, p, t) = (J[1, 1] = 0)
    @testset "$(nameof(typeof(linesearch)))" for (f!, linesearch, root) in (
            (radical!, BackTracking(), 10000), (bounded!, StrongWolfe(), 1),
        )
        prob = ODEProblem(ODEFunction(f!; jac = jac!), [0.0], (0.0, 1.0))
        sol = solve(
            prob, ImplicitEuler(nlsolve = NLNewton(relax = linesearch));
            dt = 1.0, adaptive = false, abstol = 1.0e-10, reltol = 1.0e-10
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test only(sol.u[end]) ≈ root atol = 1.0e-10 rtol = 0
    end
end

@testset "Newton line search across a gap in the RHS domain" begin
    function f!(du, u, p, t)
        x = u[1]
        du[1] = 10000 + 2.0e5 * x^2 * (1 - x / 10000) * sqrt((x - 0.05) * (x - 0.1))
        return nothing
    end
    prob = ODEProblem(f!, [0.0], (0.0, 1.0))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NLNewton(relax = LineSearches.Static()));
        dt = 1.0, adaptive = false, abstol = 1.0e-10, reltol = 0.0
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test only(sol.u[end]) ≈ 10000 atol = 1.0e-10 rtol = 0
end

@testset "Newton line search with a positive-definite RHS factorization" begin
    function f!(du, u, p, t)
        x = u[1]
        L = cholesky(Symmetric(fill((x - 0.05) * (x - 0.1), 1, 1))).U[1, 1]
        du[1] = 10000 + 2.0e5 * x^2 * (1 - x / 10000) * L
        return nothing
    end
    jac!(J, u, p, t) = (J[1, 1] = 0)
    prob = ODEProblem(ODEFunction(f!; jac = jac!), [0.0], (0.0, 1.0))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NLNewton(relax = LineSearches.Static(), check_div = false));
        dt = 1.0, adaptive = false, abstol = 1.0e-10, reltol = 0.0
    )
    @test sol.retcode == SciMLBase.ReturnCode.Success
    @test sol.t[end] == 1.0
    @test abs(only(sol.u[end]) - 10000) <= 1.0e-10
end

@testset "Newton line search with mixed-scale state components" begin
    function f!(du, u, p, t)
        x = u[1]
        s = 1.0e8 * x
        du[1] = 1 + 2.0e-9 * s^2 * (1 - x) * sqrt((s - 10) * (s - 20))
        du[2] = 0
        return nothing
    end
    prob = ODEProblem(f!, [0.0, 1.0e8], (0.0, 1.0))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NLNewton(relax = LineSearches.Static()));
        dt = 1.0, adaptive = false, abstol = 1.0e-10, reltol = 0.0
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test sol.u[end][1] ≈ 1.0 atol = 1.0e-10 rtol = 0
    @test sol.u[end][2] == 1.0e8
end

@testset "Newton line search recovers a descent slope" begin
    f!(du, u, p, t) = (du[1] = 1.0e-9 + 0.9 * (u[1] - 1))
    prob = ODEProblem(f!, [1.0], (0.0, 1.0))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NLNewton(relax = BackTracking()));
        dt = 1.0, adaptive = false, abstol = 1.0e-13, reltol = 0.0
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test only(sol.u[end]) ≈ 1.00000001 atol = 1.0e-13 rtol = 0
end

@testset "capped Newton keeps first-iterate rate for later iterates" begin
    # Backward Euler on u' = -u with a predictor that is off by a fixed multiple of the
    # tolerance: two Newton iterations reach κ only if the second iterate's own rate is
    # trusted rather than a rate floor from the first iterate.
    prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    guess(u, p, t, dt) = u / (1 + dt) + (t < 0.5 ? 0.08 : 0.6) * (1.0e-9 + 1.0e-6 * abs(u)) / 0.9
    dt = 0.001
    exact = (1 + dt)^(-1000)
    for always_new in (false, true)
        alg = ImplicitEuler(
            nlsolve = NLNewton(
                max_iter = 2, relax = 0.1, predictor = guess, always_new = always_new
            )
        )
        sol = solve(
            prob, alg; adaptive = false, dt, dtmax = dt, abstol = 1.0e-9,
            reltol = 1.0e-6, maxiters = 4000, save_everystep = false
        )
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end] ≈ exact atol = 7.0e-6
    end
end
