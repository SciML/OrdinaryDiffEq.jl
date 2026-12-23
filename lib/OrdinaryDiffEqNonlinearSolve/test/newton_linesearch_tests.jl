using Test
using LineSearches: BackTracking
using OrdinaryDiffEqBDF: DImplicitEuler
using OrdinaryDiffEqNonlinearSolve: NLNewton
using OrdinaryDiffEqSDIRK: ImplicitEuler, TRBDF2, ODEFunction, ODEProblem, DAEProblem, solve
using SciMLBase: ReturnCode, successful_retcode

@testset "Newton line search" begin
    @testset "Rejected full trial does not cause false convergence" begin
        scale = 2.0^30
        f!(du, u, p, t) = (du[1] = scale * (1 - u[1]^2 / 2))
        prob = ODEProblem(f!, [0.0], (0.0, 1.0))
        calls = Ref(0)
        function search(ϕ, dϕ, ϕdϕ, initial_step, ϕ0, dϕ0)
            calls[] += 1
            step = calls[] == 1 ? inv(scale) : initial_step
            merit = ϕ(step)
            if step != initial_step
                ϕ(initial_step)
            end
            return step, merit
        end

        alg = ImplicitEuler(; nlsolve = NLNewton(; relax = search, always_new = true))
        sol = solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-6, reltol = 1.0e-3)
        u = only(sol.u[end])
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test calls[] > 1
        @test abs(1 - u^2 / 2 - u / scale) <= 1.0e-3
    end

    @testset "Armijo search keeps its accepted step" begin
        R(x) = 1 - x + x^2 * (2 - 5.8x + 3.6x^2)
        f!(du, u, p, t) = (du[1] = only(u) + R(only(u)); nothing)
        jac!(J, u, p, t) = (
            J[1, 1] = 1 + (only(u) - 1) *
                (14.4only(u)^2 - 3only(u) + 1); nothing
        )
        prob = ODEProblem(ODEFunction(f!; jac = jac!), [0.0], (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NLNewton(relax = BackTracking(c_1 = 0.9), always_new = true)
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-10, reltol = 0.0)
        @test successful_retcode(sol)
        @test abs(R(only(sol.u[end]))) < 1.0e-9
    end

    @testset "Custom step with tied trial merits (return_merit = $return_merit)" for return_merit in (true, false)
        f!(du, u, p, t) = (du[1] = 1 + 4u[1]^3 - 4u[1]^2)
        prob = ODEProblem(f!, [0.0], (0.0, 1.0))
        function search(ϕ, dϕ, ϕdϕ, initial_step, ϕ0, dϕ0)
            step = initial_step / 2
            merit = ϕ(step)
            ϕ(initial_step)
            return step, return_merit ? merit : nothing
        end

        sol = solve(
            prob, ImplicitEuler(; nlsolve = NLNewton(; relax = search));
            dt = 1.0, adaptive = false
        )
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test only(sol.u[end]) ≈ 0.5
    end

    @testset "Omitted merit with a stalled search (step = $stalled_step)" for stalled_step in (0.0, 1.0e-16)
        f!(du, u, p, t) = (du[1] = u[1] > 0.4 ? NaN : 1 - 12u[1]^2; nothing)
        prob = ODEProblem(f!, [0.0], (0.0, 1.0))
        function search(ϕ, dϕ, ϕdϕ, initial_step, ϕ0, dϕ0)
            step = initial_step / 2
            return isfinite(ϕ(step)) ? (step, nothing) : (stalled_step, nothing)
        end
        sol = solve(
            prob, ImplicitEuler(; nlsolve = NLNewton(; relax = search, always_new = true));
            dt = 1.0, adaptive = false, abstol = 1.0e-8, reltol = 1.0e-8
        )
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end

    @testset "Vanishing step without a decrease does not cause false convergence" begin
        f!(du, u, p, t) = (du[1] = u[1]^2)
        prob = ODEProblem(f!, [1.0], (0.0, 1.0))
        function search(ϕ, dϕ, ϕdϕ, initial_step, ϕ0, dϕ0)
            return 1.0e-16, ϕ0
        end

        sol = solve(
            prob, ImplicitEuler(; nlsolve = NLNewton(; relax = search));
            dt = 1.0, adaptive = false
        )
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end

    @testset "Domain barrier does not cause false convergence" begin
        function rhs!(du, u, p, t)
            if u[1] < 0.0
                du[1] = NaN
                return nothing
            end
            du[1] = t < 0.05 ? 54.1421356 * (u[1] - 0.5) : -50.0 * (u[1] - 0.8)
            return nothing
        end
        prob = ODEProblem(rhs!, [0.5], (0.0, 0.1))
        reference = solve(prob, TRBDF2(); dt = 1.0e-4, adaptive = false)
        sol = solve(
            prob, TRBDF2(nlsolve = NLNewton(relax = BackTracking()));
            dt = 0.1, adaptive = true, reltol = 1.0e-4, abstol = 1.0e-6
        )
        @test successful_retcode(sol)
        @test only(sol.u[end]) ≈ only(reference.u[end]) atol = 1.0e-2

        fixed = solve(
            prob, ImplicitEuler(nlsolve = NLNewton(relax = BackTracking()));
            dt = 0.1, adaptive = false, reltol = 1.0e-4, abstol = 1.0e-6
        )
        @test fixed.retcode == ReturnCode.ConvergenceFailure
    end

    @testset "Nonfinite full trial permits damping" begin
        f!(du, u, p, t) = (du[1] = u[1] > 0.75 ? NaN : 1 - 2u[1]^2)
        prob = ODEProblem(f!, [0.0], (0.0, 1.0))
        sol = solve(
            prob, ImplicitEuler(; nlsolve = NLNewton(; relax = BackTracking()));
            dt = 1.0, adaptive = false
        )
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test only(sol.u[end]) ≈ 0.5
    end

    @testset "Custom search controls the trial domain" begin
        outside_domain = Ref(0)
        function f!(du, u, p, t)
            if u[1] > 0.75
                outside_domain[] += 1
                throw(DomainError(u[1]))
            end
            du[1] = 1 - 2u[1]^2
            return nothing
        end
        prob = ODEProblem(f!, [0.0], (0.0, 1.0))
        calls = Ref(0)
        function search(ϕ, dϕ, ϕdϕ, initial_step, ϕ0, dϕ0)
            calls[] += 1
            step = calls[] == 1 ? initial_step / 2 : initial_step
            return step, ϕ(step)
        end

        sol = solve(
            prob, ImplicitEuler(; nlsolve = NLNewton(; relax = search));
            dt = 1.0, adaptive = false
        )
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test only(sol.u[end]) ≈ 0.5
        @test outside_domain[] == 0
    end

    @testset "DAE trials keep the method coefficient" begin
        trials = Tuple{Float64, Float64}[]
        iterates = Float64[]
        function f!(res, du, u, p, t)
            if t == 1 && u[1] isa Float64 && du[1] isa Float64
                push!(trials, (u[1], du[1]))
            end
            res[1] = du[1] - t * (1 - u[1]^2 / 2)
            return nothing
        end
        prob = DAEProblem(f!, [0.0], [0.0], (0.0, 1.0))
        function search(ϕ, dϕ, ϕdϕ, initial_step, ϕ0, dϕ0)
            ϕ(zero(initial_step))
            push!(iterates, last(trials)[1])
            step = length(iterates) == 1 ? initial_step / 2 : initial_step
            merit = ϕ(step)
            if step != initial_step
                ϕ(initial_step)
            end
            return step, merit
        end

        alg = DImplicitEuler(; nlsolve = NLNewton(; relax = search, max_iter = 80))
        sol = solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-6, reltol = 1.0e-9)
        @test successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test only(sol.u[end]) ≈ sqrt(3.0) - 1 atol = 1.0e-3
        @test iterates[2] ≈ 0.5
        @test all(trial -> trial[1] ≈ trial[2], trials)
    end
end
