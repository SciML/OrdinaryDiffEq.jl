using OrdinaryDiffEqTsit5, ODEProblemLibrary, DiffEqDevTools, Test
using OrdinaryDiffEqRosenbrock, ADTypes
using SciMLBase: successful_retcode

testTol = 0.2
dts = (1 // 2) .^ (7:-1:3)

@testset "Tsit5 Convergence ($(["out-of-place", "in-place"][i]))" for i in 1:2
    prob = (ODEProblemLibrary.prob_ode_linear, ODEProblemLibrary.prob_ode_2Dlinear)[i]
    sim = test_convergence(dts, prob, Tsit5())
    @test abs(sim.𝒪est[:l2] - 5) < testTol + 0.2
end

@testset "Tsit5 out-of-place vector step" begin
    decay(u, p, t) = -u
    function step_allocations(integrator)
        step!(integrator)
        return @allocations step!(integrator)
    end
    u0 = [1.0, 2.0]
    prob = ODEProblem(decay, u0, (0.0, 1.0))
    integrator = init(
        prob, Tsit5(); dt = 0.05, abstol = 1.0e-9, reltol = 1.0e-6,
        save_everystep = false, save_start = false, save_end = false, dense = false
    )
    @test fetch(@async step_allocations(integrator)) <= 30
    @test integrator.u ≈ exp(-integrator.t) .* u0

    @test isempty(OrdinaryDiffEqTsit5._tsit5_stage(Float64[], 0.05, (), (Float64[],)))
    @test_throws DimensionMismatch OrdinaryDiffEqTsit5._tsit5_stage(u0, 0.05, (), ([1.0],))
end

# The Float64 tableau must be the correct rounding of the high-precision tableau.
@testset "Tsit5 Float64 tableau matches the high-precision tableau" begin
    tab64 = OrdinaryDiffEqTsit5.Tsit5ConstantCacheActual(Float64, Float64)
    tabbig = OrdinaryDiffEqTsit5.Tsit5ConstantCacheActual(BigFloat, BigFloat)
    mismatched = filter(n -> getfield(tab64, n) != Float64(getfield(tabbig, n)), fieldnames(typeof(tab64)))
    @test isempty(mismatched)
end

# The generic dense output bᵢ(Θ) = Σⱼ rᵢⱼ Θʲ must satisfy the conditions that define it:
# order 4 at every Θ, bᵢ(1) = bᵢ, and continuous derivatives at both ends of the step.
@testset "Tsit5 generic interpolant conditions" begin
    setprecision(BigFloat, 256) do
        tab = OrdinaryDiffEqTsit5.Tsit5ConstantCacheActual(BigFloat, BigFloat)
        r = OrdinaryDiffEqTsit5.Tsit5Interp(BigFloat)
        A = zeros(BigFloat, 7, 7)
        for i in 2:7, j in 1:(i - 1)
            A[i, j] = getfield(tab, Symbol("a", i, j))
        end
        b = A[7, :]
        c = A * ones(BigFloat, 7)
        R = zeros(BigFloat, 7, 4)  # R[i, j] = rᵢⱼ
        R[1, :] .= r[1:4]
        for i in 2:7
            R[i, 2:4] .= r[(3i - 1):(3i + 1)]
        end
        e(k, n) = [i == k ? one(BigFloat) : zero(BigFloat) for i in 1:n]
        trees = [
            (ones(BigFloat, 7), 1, 1), (c, 2, 2), (c .^ 2, 3, 3), (A * c, 3, 6),
            (c .^ 3, 4, 4), (c .* (A * c), 4, 8), (A * c .^ 2, 4, 12), (A * A * c, 4, 24),
        ]
        residuals = vcat(
            [R' * Φ - e(ρ, 4) / γ for (Φ, ρ, γ) in trees]...,
            R * ones(BigFloat, 4) - b,
            R * BigFloat[1, 2, 3, 4] - e(7, 7),
            R[:, 1] - e(1, 7),
        )
        @test maximum(abs, residuals) < 1.0e-70
    end
end

@testset "Tsit5 dense output at high precision" begin
    setprecision(BigFloat, 128) do
        prob = ODEProblem((u, p, t) -> u, big(1.0), (big(0.0), big(1.0)))
        tol = big"1e-24"
        sol = solve(prob, Tsit5(); abstol = tol, reltol = tol, saveat = big(1) / 7)
        @test maximum(abs(u - exp(t)) for (u, t) in zip(sol.u, sol.t)) < 1.0e-23
    end
end

@testset "AutoTsit5 stiffness switch" begin
    # Robertson (chemical kinetics): stiff, non-oscillatory — endpoint comparison is well-posed
    # (van der Pol limit-cycle phase makes endpoint checks brittle).
    function rober(u, p, t)
        y₁, y₂, y₃ = u
        k₁, k₂, k₃ = p
        return [
            -k₁ * y₁ + k₃ * y₂ * y₃,
            k₁ * y₁ - k₂ * y₂^2 - k₃ * y₂ * y₃,
            k₂ * y₂^2,
        ]
    end
    prob = ODEProblem(rober, [1.0, 0.0, 0.0], (0.0, 1.0e5), [0.04, 3.0e7, 1.0e4])

    stiffalg = Rosenbrock23(autodiff = AutoFiniteDiff())
    sol = solve(prob, AutoTsit5(stiffalg); maxiters = 10000)
    @test successful_retcode(sol)
    @test length(unique(sol.alg_choice)) > 1  # switched between nonstiff and stiff

    ref = solve(
        prob, Rodas5P(autodiff = AutoFiniteDiff());
        abstol = 1.0e-8, reltol = 1.0e-8,
    )
    @test successful_retcode(ref)
    @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-3 atol = 1.0e-3
end
