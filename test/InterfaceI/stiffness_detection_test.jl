using OrdinaryDiffEq, Test, ADTypes
using OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqExplicitRK
import OrdinaryDiffEqCore, OrdinaryDiffEqExplicitTableaus
import ODEProblemLibrary: prob_ode_vanderpol
using ForwardDiff: Dual

# Create Van der Pol problem with same structure as the new ODEProblemLibrary implementation
# New implementation uses: u[1] = x, u[2] = y, p[1] = μ
# Van der Pol equations: dx/dt = y, dy/dt = μ * ((1 - x^2) * y - x)
# Initial conditions: [x, y] = [2.0, 0] (matching the original [sys.x => 2.0, sys.y => 0])
function __van(du, u, p, t)
    x, y = u[1], u[2]
    μ = p[1]
    du[1] = y                           # dx/dt = y
    du[2] = μ * ((1 - x^2) * y - x)     # dy/dt = μ * ((1 - x^2) * y - x)
    return
end
prob1 = ODEProblem(__van, [2.0, 0.0], (0.0, 6), [inv(0.003)])
prob2 = ODEProblem(__van, [2.0, 0.0], (0.0, 6), [inv(0.003)])
# out-of-place test
function _van(u, p, t)
    x, y = u[1], u[2]
    μ = p[1]
    return [
        y,                          # dx/dt = y
        μ * ((1 - x^2) * y - x),    # dy/dt = μ * ((1 - x^2) * y - x)
    ]
end
prob3 = ODEProblem(_van, [2.0, 0.0], (0.0, 6), [inv(0.003)])
probArr = [prob1, prob2, prob3]

for prob in [prob2, prob3], u0 in [prob.u0, Dual.(prob.u0, prob.u0)]
    prob′ = remake(prob3; u0)
    @test_nowarn solve(prob′, AutoTsit5(Rosenbrock23(autodiff = AutoFiniteDiff())))
end

# Test if switching back and forth
is_switching_fb(sol) = all(i -> count(isequal(i), sol.alg_choice[2:end]) > 5, (1, 2))
for (i, prob) in enumerate(probArr)
    println(i)
    sol = solve(
        prob, AutoTsit5(Rosenbrock23(autodiff = AutoFiniteDiff())),
        maxiters = 1000
    )
    @test is_switching_fb(sol)
    alg = AutoTsit5(Rodas5(); maxstiffstep = 5, maxnonstiffstep = 5, stiffalgfirst = true)
    sol = solve(prob, alg, maxiters = 1000)
    sol2 = solve(prob, alg, maxiters = 1000)
    @test sol.t == sol2.t # test reinitialization
    @test length(sol.t) < 280
    @test SciMLBase.successful_retcode(sol)
    @test alg.algs[sol.alg_choice[1]] isa Rodas5
    i == 1 || @test is_switching_fb(sol) # fails due to eigenvalue estimate of J
    sol = solve(
        prob,
        AutoDP5(
            Rodas5(); maxstiffstep = 2, maxnonstiffstep = 2,
            stifftol = 11 // 10, nonstifftol = 9 / 10
        ),
        reltol = 1.0e-5, abstol = 1.0e-5, maxiters = 1000
    )
    @test length(sol.t) < 625
    @test SciMLBase.successful_retcode(sol)
    @test is_switching_fb(sol)

    sol = solve(
        prob, AutoVern6(Kvaerno3(); maxstiffstep = 4, maxnonstiffstep = 2),
        maxiters = 1000
    )
    @test length(sol.t) < 700
    @test SciMLBase.successful_retcode(sol)
    @test is_switching_fb(sol)
    sol = solve(
        prob, AutoVern7(Hairer42(); maxstiffstep = 4, maxnonstiffstep = 2),
        maxiters = 1000
    )
    @test length(sol.t) < 610
    @test_skip SciMLBase.successful_retcode(sol)
    @test is_switching_fb(sol)
    sol = solve(
        prob, AutoVern8(Rosenbrock23(); maxstiffstep = 4, maxnonstiffstep = 4),
        maxiters = 1000
    )
    @test length(sol.t) < 910
    @test SciMLBase.successful_retcode(sol)
    @test is_switching_fb(sol)
    sol = solve(
        prob, AutoVern9(KenCarp3(); maxstiffstep = 4, maxnonstiffstep = 1),
        maxiters = 1000
    )
    @test length(sol.t) < 570
    @test SciMLBase.successful_retcode(sol)
    @test is_switching_fb(sol)
    sol = solve(
        prob,
        AutoVern9(
            KenCarp3(autodiff = AutoFiniteDiff()); maxstiffstep = 4,
            maxnonstiffstep = 1
        ), maxiters = 1000
    )
    @test length(sol.t) < 570
    @test SciMLBase.successful_retcode(sol)
    @test is_switching_fb(sol)
end

@testset "Lorenz is not detected as stiff" begin
    function lorenz!(du, u, p, t)
        du[1] = p[1] * (u[2] - u[1])
        du[2] = u[1] * (p[2] - u[3]) - u[2]
        du[3] = u[1] * u[2] - p[3] * u[3]
        return nothing
    end
    function lorenz(u, p, t)
        return [
            p[1] * (u[2] - u[1]),
            u[1] * (p[2] - u[3]) - u[2],
            u[1] * u[2] - p[3] * u[3],
        ]
    end
    p = [10.0, 28.0, 8 / 3]
    u0 = [1.0, 0.0, 0.0]
    tspan = (0.0, 30.0)
    for prob in (
                ODEProblem(lorenz!, u0, tspan, p),
                ODEProblem(lorenz, u0, tspan, p),
            ), alg in (
                AutoTsit5(Rodas5P()), AutoDP5(Rodas5P()),
                AutoVern6(Rodas5P()), AutoVern7(Rodas5P()),
                AutoVern8(Rodas5P()), AutoVern9(Rodas5P()),
                OrdinaryDiffEqCore.AutoAlgSwitch(
                    ExplicitRK(OrdinaryDiffEqExplicitTableaus.Verner7()), Rodas5P()
                ),
            )
        sol = solve(prob, alg)
        @test SciMLBase.successful_retcode(sol)
        @test all(==(1), sol.alg_choice)
    end

    function lorenz_with_passive_states!(du, u, p, t)
        lorenz!(du, u, p, t)
        @views du[4:end] .= t
        return nothing
    end
    prob = ODEProblem(lorenz_with_passive_states!, vcat(u0, ones(600)), tspan, p)
    sol = solve(prob, AutoTsit5(Rodas5P()))
    @test SciMLBase.successful_retcode(sol)
    @test all(==(1), sol.alg_choice)
end

@testset "Matrix state with broadcastable tolerances" begin
    u0 = [1.0 2.0; 3.0 4.0]
    expected = exp(-2) .* u0
    inplace! = (du, u, p, t) -> (du .= -2 .* u; nothing)
    outplace = (u, p, t) -> -2 .* u
    for f in (outplace, inplace!), alg in (DefaultODEAlgorithm(), AutoTsit5(Rodas5P()))
        prob = ODEProblem(f, u0, (0.0, 1.0))
        sol = solve(prob, alg; abstol = [1.0e-8, 2.0e-8], reltol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        @test maximum(abs, Array(sol.u[end]) .- expected) < 1.0e-6
    end
end

@testset "Tuple tolerances" begin
    u0 = [1.0, 2.0]
    expected = exp(-2) .* u0
    inplace! = (du, u, p, t) -> (du .= -2 .* u; nothing)
    outplace = (u, p, t) -> -2 .* u
    alg = AutoTsit5(Rodas5P(autodiff = AutoFiniteDiff()))
    for f in (outplace, inplace!), abstol in ((1.0e-8, 2.0e-8), [1.0e-8, 2.0e-8])
        prob = ODEProblem(f, u0, (0.0, 1.0))
        sol = solve(prob, alg; abstol, reltol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        @test maximum(abs, sol.u[end] .- expected) < 1.0e-6
    end
end

@testset "Stiffness estimate for components at different scales" begin
    function forced_decay!(du, u, p, t)
        du[1] = -u[1]
        du[2] = -p * (u[2] - sin(t))
        return nothing
    end
    rate = 1.0e4
    tfinal = 1.0
    expected_fast = rate * (rate * sin(tfinal) - cos(tfinal) + exp(-rate * tfinal)) / (1 + rate^2)
    stiff = Rodas5P(autodiff = AutoFiniteDiff())
    alg = AutoTsit5(stiff; maxstiffstep = 2)
    for magnitude in (1.0, 1.0e8), (abstol, reltol) in ((1.0e-6, 1.0e-3), (1.0e-6, 1.0e-12))
        prob = ODEProblem(forced_decay!, [magnitude, 0.0], (0.0, tfinal), rate)
        sol = solve(prob, alg; dt = 1.0e-5, maxiters = 1000, abstol, reltol)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == tfinal
        @test 2 in sol.alg_choice
        @test sol.u[end][1] ≈ magnitude * exp(-tfinal) rtol = 2reltol atol = 8abstol
        @test sol.u[end][2] ≈ expected_fast rtol = 2reltol atol = 8abstol
    end

    forced_decay(u, p, t) = [-u[1], -p * (u[2] - sin(t))]
    heun = OrdinaryDiffEqCore.AutoAlgSwitch(
        ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Heun()), stiff; maxstiffstep = 2
    )
    for f in (forced_decay!, forced_decay), magnitude in (1.0, 1.0e8)
        prob = ODEProblem(f, [magnitude, 0.0], (0.0, tfinal), rate)
        sol = solve(prob, heun; dt = 1.0e-5, maxiters = 1000, abstol = 1.0e-4, reltol = 1.0e-4)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == tfinal
        @test 2 in sol.alg_choice
        @test sol.u[end][1] ≈ magnitude * exp(-tfinal) rtol = 2.0e-4
        @test sol.u[end][2] ≈ expected_fast atol = 8.0e-4
    end
end

@testset "Float16 stiffness estimate" begin
    k = Float16[1, 1]
    g = Float16[0.002, 0.002]
    z = zeros(Float16, 2)
    u = ones(Float16, 2)
    est = OrdinaryDiffEqCore.eigen_est_from_stages(
        k, z, g, z, u, u, Float16(0.001), Float16(0.001),
        OrdinaryDiffEqCore.ODE_DEFAULT_NORM, 0.0f0
    )
    @test isfinite(est)
    @test est ≈ 500 atol = 1

    function oscillator!(du, u, p, t)
        for i in 1:2:length(u)
            du[i] = -p * u[i + 1]
            du[i + 1] = p * u[i]
        end
        return nothing
    end
    function oscillator(u, p, t)
        du = similar(u)
        oscillator!(du, u, p, t)
        return du
    end
    p = Float16(500)
    tfinal = 0.04f0
    θ = Float32(p) * Float32(tfinal)
    for (f, n) in ((oscillator!, 1), (oscillator, 64))
        u0 = repeat(Float16[1, 0.2], n)
        prob = ODEProblem(f, u0, (0.0f0, tfinal), p)
        sol = solve(
            prob, AutoTsit5(Rodas5P(autodiff = AutoFiniteDiff()));
            dt = 0.002f0, abstol = Float16(0.001), reltol = Float16(0.001)
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.njacs == 0
        expected = repeat(Float16[cos(θ) - 0.2sin(θ), sin(θ) + 0.2cos(θ)], n)
        @test maximum(abs, Float32.(sol.u[end]) .- Float32.(expected)) < 0.1
    end
end

@testset "Float16 stiffness estimate for large states" begin
    u0 = fill(Float16(100), 128)
    k = ones(Float16, 128)
    g = fill(Float16(0.1), 128)
    z = zeros(Float16, 128)
    tol = Float16(0.001)
    est = OrdinaryDiffEqCore.eigen_est_from_stages(
        k, z, g, z, u0, u0, tol, tol, OrdinaryDiffEqCore.ODE_DEFAULT_NORM, 0.0f0
    )
    @test est ≈ 10 rtol = 0.001

    tfinal = 0.5f0
    prob = ODEProblem((u, p, t) -> -u, u0, (0.0f0, tfinal))
    sol = solve(
        prob, AutoTsit5(Rodas5P(autodiff = AutoFiniteDiff()));
        dt = 0.01f0, abstol = tol, reltol = tol
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.njacs == 0
    @test maximum(abs, Float32.(sol.u[end]) .- 100exp(-tfinal)) < 0.5
end

# The stiffness estimate pairs each stage derivative with the stage value at which it is
# evaluated (in-place Vern7: #4778, ExplicitRK: #4995)
@testset "Stiffness estimate pairs stage derivatives and values" begin
    stiffalg = Rosenbrock23(autodiff = AutoFiniteDiff())
    algs = (
        AutoVern7(stiffalg),
        # FSAL (`DormandPrince`) and non-FSAL tableau
        OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(), stiffalg),
        OrdinaryDiffEqCore.AutoAlgSwitch(
            ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Verner7()), stiffalg
        ),
    )
    # Decoupled components, so every component gives exactly its eigenvalue
    λ = [-0.25, -0.1]
    prob_iip = ODEProblem((du, u, λ, t) -> (du .= λ .* u), ones(2), (0.0, 40.0), λ)
    prob_oop = ODEProblem((u, λ, t) -> λ .* u, ones(2), (0.0, 40.0), λ)
    for prob in (prob_iip, prob_oop), alg in algs
        sol = solve(prob, alg; abstol = 1.0e-12, reltol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.maxeig ≈ 0.25 rtol = 1.0e-2
        @test all(==(1), sol.alg_choice)
    end
    # Two-stage tableau: the penultimate stage value is `uprev`
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(
        ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Heun()), stiffalg
    )
    # At the first Heun step the weights are equal, and the stage differences
    # are proportional to λ for the state and to λ² for its derivative.
    expected = sqrt(sum(abs2, λ .^ 2) / sum(abs2, λ))
    for prob in (prob_iip, prob_oop)
        sol = solve(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.maxeig ≈ expected rtol = 1.0e-6
        @test all(==(1), sol.alg_choice)
    end
end
