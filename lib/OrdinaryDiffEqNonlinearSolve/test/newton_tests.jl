using OrdinaryDiffEqNonlinearSolve: NLNewton
using OrdinaryDiffEqCore
using OrdinaryDiffEqSDIRK
using DiffEqDevTools
using DiffEqBase
using LinearAlgebra: PosDefException, Symmetric, cholesky
using LineSearches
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
    @test sol2.t[end] == last(prob.tspan)
    @test sol2.stats.nf <= sol1.stats.nf + 20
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

@testset "Newton line search probe exceptions" begin
    function f!(du, u, p, t)
        fail_probe, err, attempted = p
        offset = u[1] - 1
        if fail_probe(offset)
            attempted[] = true
            throw(err)
        end
        du[1] = 0 < offset <= 2eps() ? 2.0e-8 : 1.0e-8
        return nothing
    end
    jac!(J, u, p, t) = (J[1, 1] = 0)
    alg = ImplicitEuler(nlsolve = NLNewton(relax = LineSearches.Static()))
    function solve_probe(fail_probe, err, attempted)
        prob = ODEProblem(ODEFunction(f!; jac = jac!), [1.0], (0.0, 1.0), (fail_probe, err, attempted))
        return solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-13, reltol = 0.0)
    end
    for err in (DomainError(1.0), PosDefException(1))
        attempted = Ref(false)
        sol = solve_probe(offset -> 2eps() < offset <= 100eps(), err, attempted)
        @test attempted[]
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test only(sol.u[end]) ≈ 1.00000001 atol = 1.0e-13 rtol = 0
    end
    @test_throws DomainError solve_probe(offset -> 0 < offset <= 2eps(), DomainError(1.0), Ref(false))
    @test_throws PosDefException solve_probe(offset -> offset > 100eps(), PosDefException(1), Ref(false))
end
