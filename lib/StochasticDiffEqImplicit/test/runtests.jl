using SciMLTesting
using SafeTestsets

const TEST_GROUP = get(ENV, "GROUP", "ALL")

function activate_qa_env()
    return activate_group_env(joinpath(@__DIR__, "qa"); parent = [dirname(@__DIR__), joinpath(@__DIR__, "..", "..", "..")])
end

if TEST_GROUP == "ALL" || TEST_GROUP == "Core"
    @time @safetestset "Module loads and constructors" begin
        using StochasticDiffEqImplicit
        using SciMLBase: SDEProblem, solve, successful_retcode
        using Test

        @test ImplicitEM() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test ImplicitEulerHeun() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test ImplicitRKMil() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test STrapezoid() isa ImplicitEM
        @test SImplicitMidpoint() isa ImplicitEM
        @test ISSEM() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test ISSEulerHeun() isa StochasticDiffEqNewtonAdaptiveAlgorithm
        @test SKenCarp() isa StochasticDiffEqNewtonAdaptiveAlgorithm

        f = (du, u, p, t) -> (du .= -u; nothing)
        g = (du, u, p, t) -> (du .= zero(eltype(u)); nothing)
        prob = SDEProblem(f, g, ones(2), (0.0, 1.0))
        sol = solve(prob, ISSEM(); dt = 0.1, adaptive = false)
        @test successful_retcode(sol)
    end

    @time @safetestset "Adaptive split-step with matrix-free linsolve (OrdinaryDiffEq.jl#5464)" begin
        using StochasticDiffEqImplicit
        using SciMLBase: SDEProblem, solve, successful_retcode
        using LinearSolve: KrylovJL_GMRES
        using ADTypes: AutoForwardDiff, AutoFiniteDiff
        using Test

        f(du, u, p, t) = (du .= -u; nothing)
        g(du, u, p, t) = (du .= 0; nothing)
        prob = SDEProblem(f, g, ones(2), (0.0, 1.0))

        for Alg in (ISSEM, ISSEulerHeun), autodiff in (AutoForwardDiff(), AutoFiniteDiff())
            dense = solve(prob, Alg(; autodiff))
            krylov = solve(prob, Alg(; autodiff, linsolve = KrylovJL_GMRES()))
            @test successful_retcode(dense)
            @test successful_retcode(krylov)
            @test krylov.u[end] ≈ dense.u[end] rtol = 1.0e-2
        end
    end

    @time @safetestset "Non-diagonal noise, out-of-place, fixed step (OrdinaryDiffEq.jl#3172)" begin
        using StochasticDiffEqImplicit
        using SciMLBase: SDEProblem, solve, successful_retcode
        using LinearAlgebra: norm
        using Test

        f_oop(u, p, t) = [-u[1] + 0.1 * u[2], -u[2] - 0.1 * u[1]]
        g_oop(u, p, t) = [0.3 0.1; 0.0 0.2]
        f_iip(du, u, p, t) = (du .= f_oop(u, p, t); nothing)
        g_iip(du, u, p, t) = (du .= g_oop(u, p, t); nothing)
        u0 = [1.0, 0.0]
        tspan = (0.0, 1.0)
        prob_oop = SDEProblem(f_oop, g_oop, u0, tspan; noise_rate_prototype = zeros(2, 2))
        prob_iip = SDEProblem(f_iip, g_iip, u0, tspan; noise_rate_prototype = zeros(2, 2))

        # Same seed and fixed step: out-of-place and in-place must agree
        for alg in (ImplicitEM(), ImplicitEulerHeun())
            sol_oop = solve(prob_oop, alg; dt = 0.01, adaptive = false, seed = 7)
            sol_iip = solve(prob_iip, alg; dt = 0.01, adaptive = false, seed = 7)
            @test successful_retcode(sol_oop)
            @test sol_oop.u[end] ≈ sol_iip.u[end] rtol = 1.0e-10
        end

        # With zero noise, ImplicitEM() reduces to backward Euler.
        g_zero(u, p, t) = zeros(2, 2)
        prob_zero = SDEProblem(f_oop, g_zero, u0, tspan; noise_rate_prototype = zeros(2, 2))
        A = [-1.0 0.1; -0.1 -1.0]
        sol_zero = solve(prob_zero, ImplicitEM(); dt = 0.001, adaptive = false)
        @test norm(sol_zero.u[end] - exp(A) * u0) < 1.0e-3
    end

    @time @safetestset "ImplicitEulerHeun with state-dependent one-column diffusion" begin
        using DiffEqNoiseProcess: NoiseGrid
        using LinearAlgebra: I
        using SciMLBase: SDEProblem, solve, successful_retcode
        using StochasticDiffEqImplicit
        using Test

        A = [-1.0 0.25; 0.0 -2.0]
        f(u, p, t) = A * u
        g(u::AbstractVector, p, t) = reshape([1 + u[1], 2 - u[2]], 2, 1)
        u0 = [0.25, -0.5]
        dt = 0.125
        dW = [0.25]
        noise = NoiseGrid([0.0, dt], [zero(dW), dW])
        prob = SDEProblem(f, g, u0, (0.0, dt); noise, noise_rate_prototype = zeros(2, 1))
        G0 = g(u0, nothing, 0.0)
        G1 = g(u0 + G0 * dW, nothing, 0.0)
        expected = (I - dt * A) \ (u0 + ((G0 + G1) / 2) * dW)

        sol = solve(prob, ImplicitEulerHeun(); dt, adaptive = false)
        @test successful_retcode(sol)
        @test sol.t[end] == dt
        @test sol.u[end] ≈ expected rtol = 1.0e-14
    end

    @time @safetestset "SKenCarp on split SDEs (OrdinaryDiffEq.jl#5455)" begin
        using ADTypes: AutoFiniteDiff
        using SciMLBase: SplitSDEProblem, SplitSDEFunction, solve, successful_retcode
        using StochasticDiffEqImplicit
        using Test

        # Zero noise, so the split drift u' = -u - 2u is the ODE u' = -3u and the exact
        # solution at t = 1 is exp(-3). SKenCarp takes f1 implicitly and adds f2 through
        # its explicit stages; before `issplit(::SKenCarp)` the nonlinear solver was
        # handed the whole SplitSDEFunction, so f2 was counted twice and the step was
        # inconsistent -- the answer was wrong by a factor of five and refining dt did
        # not move it toward the exact value.
        f1_oop(u, p, t) = -u
        f2_oop(u, p, t) = -2 .* u
        g_oop(u, p, t) = zero(u)
        f1_iip(du, u, p, t) = (du .= -u; nothing)
        f2_iip(du, u, p, t) = (du .= -2 .* u; nothing)
        g_iip(du, u, p, t) = (du .= zero(eltype(u)); nothing)

        u0 = [1.0]
        tspan = (0.0, 1.0)
        exact = exp(-3)

        prob_oop = SplitSDEProblem(
            SplitSDEFunction{false}(f1_oop, f2_oop, g_oop), u0, tspan
        )
        prob_iip = SplitSDEProblem(
            SplitSDEFunction{true}(f1_iip, f2_iip, g_iip), u0, tspan
        )

        errs = map((0.01, 0.001)) do dt
            sol = solve(prob_oop, SKenCarp(); dt, adaptive = false)
            @test successful_retcode(sol)
            @test sol.u[end][1] ≈ exact rtol = 1.0e-4
            return abs(sol.u[end][1] - exact)
        end
        # The deterministic part is third order, so refining dt has to pay off.
        @test errs[2] < errs[1] / 100

        # In place, with the default autodiff and with finite differences. The default
        # used to fail outright: ForwardDiff duals cannot be written into the
        # SplitSDEFunction cache, so the Jacobian of f1 + f2 could not be built.
        for alg in (SKenCarp(), SKenCarp(autodiff = AutoFiniteDiff()))
            sol = solve(prob_iip, alg; dt = 0.001, adaptive = false)
            @test successful_retcode(sol)
            @test sol.u[end][1] ≈ exact rtol = 1.0e-6
        end
    end

    @time @safetestset "Vector diffusion with a single Wiener driver" begin
        using DiffEqNoiseProcess: NoiseGrid
        using SciMLBase: SDEProblem, solve, successful_retcode
        using StochasticDiffEqImplicit
        using Test

        f(u, p, t) = -u
        g(u, p, t) = [1.0, 0.5, 2.0]
        u0 = [0.25, -0.5, 0.75]
        dt = 0.125
        for alg in (ImplicitEM(), ImplicitEulerHeun())
            noise = NoiseGrid([0.0, dt], [[0.0], [0.25]])
            prob = SDEProblem(f, g, u0, (0.0, dt); noise, noise_rate_prototype = zeros(3))
            sol = solve(prob, alg; dt, adaptive = false)
            @test successful_retcode(sol)
            @test sol.t[end] == dt
            @test sol.u[end] ≈ [4 / 9, -1 / 3, 10 / 9] rtol = 1.0e-14
        end
    end

    @time @safetestset "Split SDE error estimate includes f2 (#5465)" begin
        using ADTypes: AutoFiniteDiff
        using LinearSolve: KrylovJL_GMRES
        using OrdinaryDiffEqCore: get_EEst
        using SciMLBase: SDEFunction, SplitSDEFunction, SplitSDEProblem, init, solve, step!,
            successful_retcode
        using StochasticDiffEqImplicit
        using Test

        f1(u, p, t) = [100 * (1 - u[1]), 0.0]
        f2(u, p, t) = [0.0, -5 * u[2]]
        g(u, p, t) = zero(u)
        jac(u, p, t) = [-100.0 0.0; 0.0 0.0]
        f1!(du, u, p, t) = (du .= f1(u, p, t); nothing)
        f2!(du, u, p, t) = (du .= f2(u, p, t); nothing)
        g!(du, u, p, t) = (du .= 0; nothing)
        jac!(J, u, p, t) = (J .= jac(u, p, t); nothing)
        jvp!(Jv, v, u, p, t) = (Jv[1] = -100 * v[1]; Jv[2] = 0; nothing)

        function check(f, alg)
            prob = SplitSDEProblem(f, ones(2), (0.0, 0.1))
            sol = solve(prob, alg; dt = 0.1, abstol = 1.0e-6, reltol = 1.0e-3)
            @test successful_retcode(sol)
            @test sol.u[end][2] ≈ exp(-0.5) rtol = 0.02
        end

        oop = SplitSDEFunction{false}(f1, f2, g; jac)
        f1_with_jac = SDEFunction{true}(f1!, g!; jac = jac!)
        iip = SplitSDEFunction{true}(f1_with_jac, f2!, g!)
        for Alg in (ISSEM, ISSEulerHeun, ImplicitEM, ImplicitRKMil)
            check(oop, Alg())
            check(iip, Alg(autodiff = AutoFiniteDiff()))
        end

        matfree = SplitSDEFunction{true}(SDEFunction{true}(f1!, g!; jvp = jvp!), f2!, g!)
        check(matfree, ImplicitEM(linsolve = KrylovJL_GMRES(), autodiff = AutoFiniteDiff()))

        function check_estimate(f, alg)
            u0 = ones(2)
            dt = 0.01
            integrator = init(
                SplitSDEProblem(f, u0, (0.0, 0.1)), alg;
                dt, abstol = 1.0e-6, reltol = 1.0e-3
            )
            step!(integrator)
            @test integrator.t == dt
            (; delta, abstol, reltol) = integrator.opts
            drift_error = (delta * dt^2 / 2) .* [0.0, 25.0]
            scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
            @test get_EEst(integrator) ≈ sqrt(sum(abs2, drift_error ./ scale) / 2) rtol = 1.0e-2
        end

        @testset "Supplied jac with a Krylov solver" begin
            for Alg in (ImplicitEM, ImplicitEulerHeun, ImplicitRKMil), concrete_jac in (false, true)
                alg = Alg(; linsolve = KrylovJL_GMRES(), autodiff = AutoFiniteDiff(), concrete_jac)
                check_estimate(iip, alg)
            end
        end

        @testset "In-place f2 with a zeroed destination" begin
            f2_add!(du, u, p, t) = (du[2] -= 5 * u[2]; nothing)
            partial = SplitSDEFunction{true}(f1_with_jac, f2_add!, g!)
            for Alg in (ISSEM, ImplicitEM)
                check_estimate(partial, Alg(autodiff = AutoFiniteDiff()))
            end
        end
    end
end

# Run QA tests (Aqua, JET) - skip on pre-release Julia
if (TEST_GROUP == "QA" || TEST_GROUP == "ALL") && isempty(VERSION.prerelease)
    activate_qa_env()
    @time @safetestset "QA (Aqua and JET)" include("qa/qa.jl")
end
