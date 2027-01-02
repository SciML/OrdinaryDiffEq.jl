using OrdinaryDiffEq, OrdinaryDiffEqCore, RecursiveArrayTools, Unitful
using LinearAlgebra, Test, ADTypes
using OrdinaryDiffEqExplicitRK, OrdinaryDiffEqFeagin, OrdinaryDiffEqHighOrderRK,
    OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqSDIRK,
    OrdinaryDiffEqSSPRK

@testset "Algorithms" begin
    algs = [
        Euler(), Midpoint(), Heun(), Ralston(), RK4(), SSPRK104(), SSPRK22(), SSPRK33(),
        SSPRK43(), SSPRK432(), BS3(), BS5(), DP5(), DP8(), Feagin10(), Feagin12(),
        Feagin14(), TanYam7(), Tsit5(), TsitPap8(), Vern6(), Vern7(), Vern8(), Vern9(),
    ]

    @testset "Scalar units" begin
        f(y, p, t) = 0.5 * y / 3.0u"s"
        u0 = 1.0u"N"
        prob = ODEProblem(f, u0, (0.0u"s", 1.0u"s"))

        @testset "$(typeof(alg))" for alg in algs
            sol = solve(prob, alg, dt = 1u"s" / 10)
            @test successful_retcode(sol)
        end

        sol = solve(prob, ExplicitRK(), dt = 1u"s" / 10)
    end

    @testset "2D units" begin
        f(dy, y, p, t) = (dy .= 0.5 .* y ./ 3.0u"s")
        u0 = [
            1.0u"N" 2.0u"N"
            3.0u"N" 1.0u"N"
        ]
        prob = ODEProblem(f, u0, (0.0u"s", 1.0u"s"))

        @testset "$(typeof(alg))" for alg in algs
            sol = solve(prob, alg, dt = 1u"s" / 10)
            @test successful_retcode(sol)
        end

        sol = solve(prob, ExplicitRK(), dt = 1u"s" / 10)
    end
end

@testset "Mixed units" begin
    @testset "With ArrayPartition" begin
        r0 = [1131.34, -2282.343, 6672.423]u"km"
        v0 = [-5.64305, 4.30333, 2.42879]u"km/s"
        Δt = 86400.0 * 365u"s"
        μ = 398600.4418u"km^3/s^2"
        rv0 = ArrayPartition(r0, v0)

        function f(dy, y, μ, t)
            r = norm(y.x[1])
            dy.x[1] .= y.x[2]
            dy.x[2] .= -μ .* y.x[1] / r^3
        end

        prob = ODEProblem(f, rv0, (0.0u"s", 1.0u"s"), μ)
        @testset "$(typeof(alg))" for alg in [Tsit5()]
            sol = solve(prob, alg)
        end

        @testset "$(typeof(alg))" for alg in [
                AutoVern6(Rodas5P(autodiff = AutoFiniteDiff())),
                AutoVern7(Rodas5P(autodiff = AutoFiniteDiff())),
                AutoVern8(Rodas5P(autodiff = AutoFiniteDiff())),
                AutoVern9(Rodas5P(autodiff = AutoFiniteDiff())),
            ]
            @test_broken sol = solve(prob, alg)
        end
    end

    @testset "Without ArrayPartition" begin
        # coordinate: u = [position, momentum]
        # parameters: p = [mass, force constant]
        function f_harmonic!(du, u, p, t)
            du[1] = u[2] / p[1]
            du[2] = -p[2] * u[1]
        end

        mass = 1.0u"kg"
        k = 1.0u"N/m"
        p = [mass, k]

        u0 = [1.0u"m", 0.0u"kg*m/s"] # initial values (position, momentum)
        tspan = (0.0u"s", 10.0u"s")
        prob = ODEProblem(f_harmonic!, u0, tspan, p)
        @test successful_retcode(solve(prob, Tsit5()))
    end

    @testset "Unitful time with unitless state" begin
        using OrdinaryDiffEq, Unitful
        u0 = 30.0
        tspan = (0.0u"s", 10.0u"s")
        prob1 = ODEProblem((du, u, t, p) -> (du[1] = -0.2u"1/s" * u[1]), [u0], tspan)
        prob2 = ODEProblem((u, t, p) -> (-0.2u"1/s" * u[1]), u0, tspan)
        prob3 = ODEProblem((u, t, p) -> [-0.2u"1/s" * u[1]], [u0], tspan)
        for prob in [prob1, prob2, prob3]
            @test successful_retcode(solve(prob, Tsit5()))
        end
    end

    @testset "PIDController retry_cap with unitful Float32 time" begin
        using OrdinaryDiffEqCore: PIDController
        cap = prevfloat(1.0)
        dt = 0.125f0u"s"
        for tdir in (1, -1)
            prob = ODEProblem(
                (u, p, t) -> zero(u) / oneunit(t), 0.0,
                (0.0f0u"s", tdir * 0.5f0u"s"),
            )
            integ = Ref{Any}()
            limiter = x -> abs(integ[].dt) < dt ? 1.0 : cap
            controller = PIDController(
                0.7, -0.4; limiter, accept_safety = 1.0, retry_cap = cap, qmin = 0.1,
            )
            integ[] = init(prob, Tsit5(); dt, controller, maxiters = 10)
            sol = solve!(integ[])
            @test sol.retcode == ReturnCode.Success
            @test sol.stats.nreject == 1
            @test sol.t[2] === tdir * prevfloat(dt)
        end
    end
end

@testset "Continuous callbacks ($specialize)" for specialize in (SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize)
    f(u, p, t) = -u / (2.0u"s")
    prob = ODEProblem{false, specialize}(f, [1.0u"m", 2.0u"m"], (0.0u"s", 1.0u"s"))
    cb = ContinuousCallback((u, t, integrator) -> u[1] - 0.5u"m", integrator -> nothing)
    @test successful_retcode(solve(prob, Tsit5(); callback = cb))

    g(u, p, t) = u[1] < 1 ? [5u[1]] : [-3u[1] + 5]
    gu(u, p, t) = u[1] < 1u"m" ? [5u[1] / u"s"] : [(-3u[1] + 5u"m") / u"s"]
    controller() = OrdinaryDiffEqCore.PIController(Tsit5(); discontinuity_detection = true)
    sol = solve(
        ODEProblem{false, specialize}(g, [0.1], (0.0, 1.5)), Tsit5();
        callback = ContinuousCallback((u, t, integrator) -> u[1] - 1, integrator -> nothing),
        controller = controller()
    )
    solu = solve(
        ODEProblem{false, specialize}(gu, [0.1u"m"], (0.0u"s", 1.5u"s")), Tsit5();
        callback = ContinuousCallback((u, t, integrator) -> ustrip(u"m", u[1]) - 1, integrator -> nothing),
        controller = controller()
    )
    @test successful_retcode(solu)
    @test solu.stats.nreject == sol.stats.nreject
end

@testset "Out-of-place NLNewton singular return with Unitful state" begin
    # Scalar unitful state and unitful time: W = J - 1/dt = 2/s - 1/0.5s = 0.
    f_scalar(u, p, t) = 2.0u"1/s" * u
    j_scalar(u, p, t) = 2.0u"1/s"
    prob_scalar = ODEProblem(
        ODEFunction{false}(f_scalar; jac = j_scalar), 1.0u"m", (0.0u"s", 1.0u"s")
    )
    sol_scalar = solve(
        prob_scalar, ImplicitEuler();
        dt = 0.5u"s", adaptive = false, initializealg = SciMLBase.NoInit()
    )
    @test sol_scalar.retcode === ReturnCode.Singular

    # Vector unitful state with unitless time: W = J - I/dt is singular.
    f_vec(u, p, t) = [2.0 * u[1], 1.0 * u[2]]
    j_vec(u, p, t) = [2.0 0.0; 0.0 1.0]
    prob_vec = ODEProblem(
        ODEFunction{false}(f_vec; jac = j_vec), [1.0u"m", 1.0u"m"], (0.0, 1.0)
    )
    sol_vec = solve(
        prob_vec, ImplicitEuler();
        dt = 0.5, adaptive = false, initializealg = SciMLBase.NoInit()
    )
    @test sol_vec.retcode === ReturnCode.Singular
end
