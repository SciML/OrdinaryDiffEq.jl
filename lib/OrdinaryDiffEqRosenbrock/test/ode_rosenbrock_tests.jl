using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqCore, DiffEqDevTools, Test, LinearAlgebra, LinearSolve, ADTypes
using ForwardDiff: Dual
using RecursiveArrayTools: ArrayPartition
import ODEProblemLibrary: prob_ode_linear,
    prob_ode_2Dlinear,
    prob_ode_bigfloatlinear, prob_ode_bigfloat2Dlinear
import LinearSolve

if isempty(VERSION.prerelease)
    using Enzyme
end

@testset "Rosenbrock Tests" begin
    ## Breakout these since no other test of their adaptivity

    dts = (1 / 2) .^ (6:-1:3)
    testTol = 0.2

    ### Rosenbrock23()

    prob = prob_ode_linear

    sim = test_convergence(dts, prob, Rosenbrock23())
    @test sim.𝒪est[:final] ≈ 2 atol = testTol

    sol = solve(prob, Rosenbrock23())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    prob = prob_ode_2Dlinear

    sim = test_convergence(dts, prob, Rosenbrock23())
    @test sim.𝒪est[:final] ≈ 2 atol = testTol

    sol = solve(prob, Rosenbrock23())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    if isempty(VERSION.prerelease)
        sim = test_convergence(
            dts, prob, Rosenbrock23(
                autodiff = AutoEnzyme(
                    mode = set_runtime_activity(Enzyme.Forward), function_annotation = Enzyme.Const
                )
            )
        )
        @test sim.𝒪est[:final] ≈ 2 atol = testTol

        sol = solve(
            prob, Rosenbrock23(
                autodiff = AutoEnzyme(
                    mode = set_runtime_activity(Enzyme.Forward), function_annotation = Enzyme.Const
                )
            )
        )
        @test length(sol.t) < 20
        @test SciMLBase.successful_retcode(sol)
    end

    prob = prob_ode_bigfloat2Dlinear

    sim = test_convergence(dts, prob, Rosenbrock23(linsolve = QRFactorization()))
    @test sim.𝒪est[:final] ≈ 2 atol = testTol

    sol = solve(prob, Rosenbrock23(linsolve = QRFactorization()))
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)


    ### ROS34PW3
    prob = prob_ode_linear

    sim = test_convergence(dts, prob, ROS34PW3(), dense_errors = true)
    @test sim.𝒪est[:final] ≈ 4 atol = testTol
    @test sim.𝒪est[:L2] ≈ 4 atol = testTol

    sol = solve(prob, ROS34PW3())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    prob = prob_ode_2Dlinear

    sim = test_convergence(dts, prob, ROS34PW3(), dense_errors = true)
    @test sim.𝒪est[:final] ≈ 4 atol = testTol
    @test sim.𝒪est[:L2] ≈ 4 atol = testTol

    sol = solve(prob, ROS34PW3())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)


    ### ROK4a
    prob = prob_ode_linear

    sim = test_convergence(dts, prob, ROK4a())
    @test sim.𝒪est[:final] ≈ 4 atol = testTol

    sol = solve(prob, ROK4a())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    prob = prob_ode_2Dlinear

    sim = test_convergence(dts, prob, ROK4a())
    @test sim.𝒪est[:final] ≈ 4 atol = testTol

    sol = solve(prob, ROK4a())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)


    ### Rodas23W, Rodas3P

    println("Rodas23W")

    prob = prob_ode_linear

    dts = (1 / 2) .^ (6:-1:3)
    sim = test_convergence(dts, prob, Rodas23W(), dense_errors = true)
    @test sim.𝒪est[:final] ≈ 2 atol = testTol
    @test sim.𝒪est[:L2] ≈ 2 atol = testTol

    sol = solve(prob, Rodas23W())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    prob = prob_ode_2Dlinear

    sim = test_convergence(dts, prob, Rodas23W(), dense_errors = true)
    @test sim.𝒪est[:final] ≈ 2 atol = testTol
    @test sim.𝒪est[:L2] ≈ 2 atol = testTol

    sol = solve(prob, Rodas23W())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    if isempty(VERSION.prerelease)
        sim = test_convergence(
            dts,
            prob,
            Rodas23W(
                autodiff = AutoEnzyme(
                    mode = set_runtime_activity(Enzyme.Forward), function_annotation = Enzyme.Const
                ),
                linsolve = LinearSolve.KrylovJL()
            )
        )
        @test sim.𝒪est[:final] ≈ 2 atol = testTol

        sol = solve(
            prob,
            Rodas23W(
                autodiff = AutoEnzyme(
                    mode = set_runtime_activity(Enzyme.Forward), function_annotation = Enzyme.Const
                ),
                linsolve = LinearSolve.KrylovJL()
            )
        )
        @test length(sol.t) < 20
        @test SciMLBase.successful_retcode(sol)
    end


    println("Rodas3d")

    # Rodas3d's damping parameter γ = 0.57281606 is a root of the 4th-order
    # linear order condition (an endpoint of the L-stability interval in
    # Hairer & Wanner Table 6.4), so the method superconverges at order 4 on
    # linear problems; the design order 3 is checked on a nonlinear problem below.
    prob = prob_ode_linear

    sim = test_convergence(dts, prob, Rodas3d())
    @test sim.𝒪est[:final] ≈ 4 atol = testTol

    sol = solve(prob, Rodas3d())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    prob = prob_ode_2Dlinear

    sim = test_convergence(dts, prob, Rodas3d())
    @test sim.𝒪est[:final] ≈ 4 atol = testTol

    sol = solve(prob, Rodas3d())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    prob = ODEProblem(
        (u, p, t) -> [-2u[1] + u[2]^2, -u[2] + sin(u[1]) + 0.1t],
        [1.0, 0.5], (0.0, 1.0)
    )
    test_setup = Dict(:alg => Rodas4(), :reltol => 1.0e-13, :abstol => 1.0e-13)
    sim = analyticless_test_convergence((1 / 2) .^ (7:-1:4), prob, Rodas3d(), test_setup)
    @test sim.𝒪est[:final] ≈ 3 atol = testTol

    println("Rodas5P")

    prob = prob_ode_linear

    sim = test_convergence(dts, prob, Rodas5P(), dense_errors = true)
    #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
    @test sim.𝒪est[:L2] ≈ 5 atol = testTol

    sol = solve(prob, Rodas5P())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    prob = prob_ode_2Dlinear

    sim = test_convergence(dts, prob, Rodas5P(), dense_errors = true)
    #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
    @test sim.𝒪est[:L2] ≈ 5 atol = testTol

    sol = solve(prob, Rodas5P())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    println("Rodas5Pe")

    prob = prob_ode_linear

    sim = test_convergence(dts, prob, Rodas5Pe(), dense_errors = true)
    #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
    @test sim.𝒪est[:L2] ≈ 5 atol = testTol

    sol = solve(prob, Rodas5Pe())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    prob = prob_ode_2Dlinear

    sim = test_convergence(dts, prob, Rodas5Pe(), dense_errors = true)
    #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
    @test sim.𝒪est[:L2] ≈ 5 atol = testTol

    sol = solve(prob, Rodas5Pe())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    println("Rodas6P")

    prob = prob_ode_linear

    rodas6p_dts = (1 / 2) .^ (5:-1:2)
    sim = test_convergence(rodas6p_dts, prob, Rodas6P(), dense_errors = true)
    #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
    @test sim.𝒪est[:L2] ≈ 6 atol = testTol

    sol = solve(prob, Rodas6P())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)

    prob = prob_ode_2Dlinear

    sim = test_convergence(rodas6p_dts, prob, Rodas6P(), dense_errors = true)
    #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
    @test sim.𝒪est[:L2] ≈ 6 atol = testTol

    sol = solve(prob, Rodas6P())
    @test length(sol.t) < 20
    @test SciMLBase.successful_retcode(sol)


    println("Rodas5P Enzyme Forward")

    prob = prob_ode_linear

    if isempty(VERSION.prerelease)
        sim = test_convergence(
            dts, prob,
            Rodas5P(autodiff = AutoEnzyme(mode = set_runtime_activity(Enzyme.Forward), function_annotation = Enzyme.Const)),
            dense_errors = true
        )
        #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
        @test sim.𝒪est[:L2] ≈ 5 atol = testTol

        sol = solve(
            prob,
            Rodas5P(autodiff = AutoEnzyme(mode = set_runtime_activity(Enzyme.Forward), function_annotation = Enzyme.Const))
        )
        @test length(sol.t) < 20
        @test SciMLBase.successful_retcode(sol)

        prob = prob_ode_2Dlinear

        sim = test_convergence(
            dts, prob,
            Rodas5P(autodiff = AutoEnzyme(mode = set_runtime_activity(Enzyme.Forward), function_annotation = Enzyme.Const)),
            dense_errors = true
        )
        #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
        @test sim.𝒪est[:L2] ≈ 5 atol = testTol

        # Krylov linear solvers need tight tolerance for the outer-method
        # convergence order to surface; LinearSolve now respects reltol/abstol.
        sim = test_convergence(
            dts, prob,
            Rodas5P(
                autodiff = AutoEnzyme(
                    mode = set_runtime_activity(Enzyme.Forward), function_annotation = Enzyme.Const
                ),
                linsolve = LinearSolve.KrylovJL()
            ),
            dense_errors = true,
            reltol = 1.0e-14, abstol = 1.0e-14
        )
        #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
        @test sim.𝒪est[:L2] ≈ 5 atol = testTol

        sim = test_convergence(
            dts, prob,
            Rodas5P(
                autodiff = AutoEnzyme(
                    mode = set_runtime_activity(Enzyme.Forward), function_annotation = Enzyme.Const
                ),
                linsolve = LinearSolve.KrylovJL_GMRES()
            ),
            dense_errors = true,
            reltol = 1.0e-14, abstol = 1.0e-14
        )
        #@test sim.𝒪est[:final]≈5 atol=testTol #-- observed order > 6
        @test sim.𝒪est[:L2] ≈ 5 atol = testTol

        sol = solve(
            prob,
            Rodas5P(
                autodiff = AutoEnzyme(
                    mode = set_runtime_activity(Enzyme.Forward),
                    function_annotation = Enzyme.Const
                )
            )
        )
        @test length(sol.t) < 20
        @test SciMLBase.successful_retcode(sol)


        prob = ODEProblem((u, p, t) -> 0.9u, 0.1, (0.0, 1.0))
        @test_nowarn solve(prob, Rosenbrock23(autodiff = AutoFiniteDiff()))
        @test_nowarn solve(
            prob,
            Rosenbrock23(
                autodiff = AutoEnzyme(
                    mode = set_runtime_activity(Enzyme.Forward),
                    function_annotation = Enzyme.Const
                )
            )
        )
    end
end

@testset "Convergence with time-dependent matrix-free Jacobian" begin
    time_derivative(du, u, p, t) = (du[1] = t * u[1])
    time_derivative_analytic(u0, p, t) = u0 * exp(t^2 / 2)
    ff_time_derivative = ODEFunction(time_derivative, analytic = time_derivative_analytic)
    prob = ODEProblem(ff_time_derivative, [1.0], (0.0, 1.0))

    dts = (1 / 2) .^ (6:-1:3)
    testTol = 0.2
    # Check convergence of Rodas3 with time-dependent matrix-free Jacobian.
    # Primarily to check that the Jacobian is being updated correctly as t changes.
    sim = test_convergence(
        dts, prob, Rodas3(linsolve = LinearSolve.KrylovJL()),
        reltol = 1.0e-14, abstol = 1.0e-14
    )
    @test sim.𝒪est[:final] ≈ 3 atol = testTol
end

@testset "Rosenbrock23 and Rosenbrock32 with a time-dependent right-hand side" begin
    analytic = (u0, p, t) -> u0 * exp(t^2 / 2)
    prob_oop = ODEProblem(ODEFunction((u, p, t) -> t * u; analytic), 1.0, (0.0, 1.0))
    prob_iip = ODEProblem(
        ODEFunction((du, u, p, t) -> (du[1] = t * u[1]); analytic), [1.0], (0.0, 1.0)
    )
    for prob in (prob_oop, prob_iip)
        sim = test_convergence((1 / 2) .^ (8:-1:5), prob, Rosenbrock32())
        @test sim.𝒪est[:final] ≈ 3 atol = 0.2
        sol = solve(prob, Rosenbrock23(); abstol = 1.0e-6, reltol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == prob.tspan[end]
        @test length(sol.t) < 60
    end
end

@testset "ADTypes" begin
    for T in [
            Rosenbrock23,
            Rodas23W,
            Rodas5P,
            Rodas5Pe,
            Rodas5Pr,
            Rodas6P,
            ROS34PW3,
            ROK4a,
        ]
        RosenbrockAlgorithm = if T <:
            OrdinaryDiffEqRosenbrock.OrdinaryDiffEqRosenbrockAlgorithm
            OrdinaryDiffEqRosenbrock.OrdinaryDiffEqRosenbrockAlgorithm
        else
            OrdinaryDiffEqRosenbrock.OrdinaryDiffEqRosenbrockAdaptiveAlgorithm
        end

        # Test with AutoForwardDiff
        ad = AutoForwardDiff(; chunksize = 3)
        alg = T(; autodiff = ad)
        @test alg isa RosenbrockAlgorithm
        @test alg.autodiff === ad
        @test OrdinaryDiffEqRosenbrock.OrdinaryDiffEqCore.alg_autodiff(alg) === ad
        @test OrdinaryDiffEqRosenbrock.OrdinaryDiffEqCore.get_chunksize(alg) === Val{3}()

        # chunk_size keyword was removed in v7, test that it errors
        @test_throws MethodError T(; autodiff = ad, chunk_size = Val{4}())

        # Test with AutoFiniteDiff
        ad = AutoFiniteDiff(; fdtype = Val{:central}())
        alg = T(; autodiff = ad)
        @test alg isa RosenbrockAlgorithm
        @test alg.autodiff isa AutoFiniteDiff{Val{:central}}
        @test OrdinaryDiffEqRosenbrock.OrdinaryDiffEqCore.alg_autodiff(alg) isa AutoFiniteDiff{Val{:central}}
        @test OrdinaryDiffEqRosenbrock.OrdinaryDiffEqCore.get_chunksize(alg) === Val{0}()

        # diff_type keyword was removed in v7, test that it errors
        @test_throws MethodError T(; autodiff = ad, diff_type = Val{:complex}())

        # issue #2613
        f(u, _, _) = -u
        prob = ODEProblem(f, [1.0, 0.0], (0.0, 1.0))
        alg = T(; autodiff = AutoForwardDiff(; chunksize = 1))
        sol = if alg isa OrdinaryDiffEqRosenbrock.OrdinaryDiffEqRosenbrockAdaptiveAlgorithm
            @inferred(solve(prob, alg))
        else
            @inferred(solve(prob, alg; dt = 0.1))
        end
        alg = T(; autodiff = AutoFiniteDiff(; fdtype = Val(:central)))
        sol = if alg isa OrdinaryDiffEqRosenbrock.OrdinaryDiffEqRosenbrockAdaptiveAlgorithm
            @inferred(solve(prob, alg))
        else
            @inferred(solve(prob, alg; dt = 0.1))
        end
    end
end

@testset "Issue #3631: DAE dense output for Rosenbrock methods with empty H" begin
    # Methods without a stiff-aware dense output (empty H matrix, e.g. ROS34PW2,
    # ROS34PW3, Rodas3) stored f(uprev) and f(u) and reused the standard Hermite
    # cubic. For DAE problems those values are residuals on algebraic variables,
    # not derivatives, so Hermite was producing wildly wrong off-knot values.
    # See https://github.com/SciML/OrdinaryDiffEq.jl/issues/3631.
    function f!(du, u, p, t)
        du[1] = 20 * ((t - 1)^(p - 1) + t * (p - 1) * (t - 1)^(p - 2))
        du[2] = u[1] - u[2]
        return nothing
    end
    anasol(t, p) = 10 .* t .* (t .- 1) .^ (p - 1)

    p = 3
    u0 = [0.0, 0.0]
    tspan = (0.0, 1.5)
    M = zeros(2, 2)
    M[1, 1] = 1
    M[1, 2] = 1
    prob = ODEProblem(ODEFunction(f!, mass_matrix = M), u0, tspan, p)

    tt = collect(0:0.01:tspan[2])

    # Methods with their own dense output should match the analytical solution
    # almost exactly; methods that fall back to the generic Hermite path must
    # at least be bounded by O(dt) — Hermite-on-residuals previously produced
    # interpolation errors orders of magnitude larger than the knot errors.
    for (method, expected_interp) in (
            (Rodas4P, 1.0e-10), (ROS34PW2, 5.0e-2),
            (ROS34PW3, 5.0e-2), (Rodas3, 5.0e-2), (Rodas3d, 5.0e-2),
        )
        sol = solve(prob, method(); dense = true, reltol = 1.0e-4, abstol = 1.0e-4)
        err_knot = maximum(abs.(sol[1, :] .- anasol(sol.t, p)))
        err_interp = maximum(abs.(sol(tt; idxs = 1) .- anasol(tt, p)))
        @test err_knot < 1.0e-6
        @test err_interp < expected_interp
        # interp error should not be wildly larger than knot error
        @test err_interp < 100 * max(err_knot, 1.0e-4)
    end
end

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/3721
# OOP static-array mass-matrix solves were failing in two ways:
# 1. With a Float32 state and a Float64 time type (e.g. `dt = 0.1` promoting
#    tspan), calc_W produces a Float64-eltype StaticWOperator that cannot be
#    assigned into JacReuseState's Float32-seeded `cached_W` slot.
# 2. On rejected-step retries the OOP reuse branch rebuilt W via
#    `default_factorize`, producing a `StaticArrays.LU` instead of the
#    `StaticWOperator` type of the `cached_W` slot.
using StaticArrays
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit

@testset "Static-array mass-matrix OOP JacReuseState (#3721)" begin
    function rober_static(u, p, t)
        y₁, y₂, y₃ = u
        k₁, k₂, k₃ = p
        return @SVector [
            -k₁ * y₁ + k₃ * y₂ * y₃,
            k₁ * y₁ - k₂ * y₂^2 - k₃ * y₂ * y₃,
            y₁ + y₂ + y₃ - 1,
        ]
    end

    # Float64 reference
    M64 = @SMatrix [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 0.0]
    prob64 = ODEProblem(
        ODEFunction(rober_static, mass_matrix = M64),
        @SVector([1.0, 0.0, 0.0]), (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4)
    )
    ref = solve(
        prob64, Rosenbrock23(), abstol = 1.0e-10, reltol = 1.0e-10,
        initializealg = BrownFullBasicInit()
    )

    # Failure mode 1: Float32 state with Float64 dt (promotes the time type).
    M32 = @SMatrix [1.0f0 0.0f0 0.0f0; 0.0f0 1.0f0 0.0f0; 0.0f0 0.0f0 0.0f0]
    prob32 = ODEProblem(
        ODEFunction(rober_static, mass_matrix = M32),
        @SVector([1.0f0, 0.0f0, 0.0f0]), (0.0f0, 1.0f5), (0.04f0, 3.0f7, 1.0f4)
    )
    sol32 = solve(
        prob32, Rosenbrock23(), dt = 0.1, abstol = 1.0f-5, reltol = 1.0f-5,
        initializealg = BrownFullBasicInit()
    )
    @test SciMLBase.successful_retcode(sol32)
    @test norm(sol32.u[end] - ref.u[end]) < 1.0e-4

    # Failure mode 2: homogeneous Float64 at a tolerance that produces step
    # rejections, whose retries take the cached-J reuse branch. nreject > 0 is
    # asserted so this keeps covering that branch if step control changes.
    sol64 = solve(
        prob64, Rosenbrock23(), abstol = 1.0e-5, reltol = 1.0e-5,
        initializealg = BrownFullBasicInit()
    )
    @test SciMLBase.successful_retcode(sol64)
    @test sol64.stats.nreject > 0
    @test norm(sol64.u[end] - ref.u[end]) < 1.0e-4

    # The Rodas-family OOP constant cache goes through the same cached_W
    # seeding path; Rodas23W and ROS34PW2 are W-methods so they additionally
    # exercise the Jacobian-reuse decision logic on the static path.
    for alg in (Rodas4(), Rodas23W(), ROS34PW2())
        sol_rodas = solve(
            prob32, alg, dt = 0.1, abstol = 1.0f-5, reltol = 1.0f-5,
            initializealg = BrownFullBasicInit()
        )
        @test SciMLBase.successful_retcode(sol_rodas)
        @test norm(sol_rodas.u[end] - ref.u[end]) < 1.0e-4
    end
end

# Regression test for issue #3962 (and #1263): out-of-place Rosenbrock/Rodas steps
# previously used `_reshape(W \ _vec(...), axes(uprev))`, which collapses the
# ArrayPartition state behind SecondOrderODEProblem/DynamicalODEFunction down to a
# bare Vector. The next `f(u,p,t)` then failed with `type Array has no field x`.
# Stages now use `ArrayInterface.restructure(uprev, ...)` so the wrapper is kept.
@testset "OOP SecondOrderODEProblem preserves ArrayPartition (#3962)" begin
    # u'' = -u  ⇒  position = [cos t, sin t], velocity = [-sin t, cos t]
    ho_iip(ddu, du, u, p, t) = (@. ddu = -u)
    ho_oop(du, u, p, t) = -u
    u0 = [1.0, 0.0]
    du0 = [0.0, 1.0]
    tspan = (0.0, 1.0)
    prob_iip = SecondOrderODEProblem(ho_iip, du0, u0, tspan)
    prob_oop = SecondOrderODEProblem(ho_oop, du0, u0, tspan)

    for alg in (Rosenbrock23(), Rodas5P(), Rodas4(), Rodas5())
        ref = solve(prob_iip, alg, abstol = 1.0e-10, reltol = 1.0e-10)
        sol = solve(prob_oop, alg, abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        # Wrapper must survive the out-of-place stages.
        @test sol.u[end] isa ArrayPartition
        # And the answer must match the in-place reference, not merely not-error.
        @test norm(sol.u[end] - ref.u[end]) < 1.0e-6
    end
end

# Regression for #3974: Rodas5P's btilde is the unit vector e_8 (zero for
# stages 1-7, one for stage 8), and Rodas5P's b weights likewise have exact
# zeros. The fused stage-loop kernels (#3935) multiplied every stage through
# unconditionally, including zero-weighted ones. `0 * finite = 0` is harmless,
# but `0 * NaN`/`0 * Inf` is NaN, so a transient non-finite value in an
# earlier, zero-weighted stage (e.g. an ill-conditioned Newton solve right
# after a callback-driven parameter jump on a singular mass-matrix DAE) would
# silently poison the entire weighted sum -- corrupting the error estimate
# (or the solution update) even though the mathematically correct result
# never depends on that term. The old per-coefficient broadcast fallback
# explicitly skipped zero-weighted terms and never had this failure mode.
@testset "fused weighted-sum skips zero-weighted stages (#3974)" begin
    _weighted_sum! = OrdinaryDiffEqRosenbrock._weighted_sum!
    _weighted_sum_fallback! = OrdinaryDiffEqRosenbrock._weighted_sum_fallback!

    # Rodas5P's actual btilde: zero everywhere except the last stage.
    btilde = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]
    dim = 10

    # A zero-weighted early stage is transiently non-finite; the only stage
    # that should matter (weight 1) is perfectly finite.
    ks = [fill(0.0, dim) for _ in 1:8]
    ks[3] .= NaN
    ks[8] .= 0.001

    out_fused = zeros(dim)
    _weighted_sum!(out_fused, nothing, btilde, ks)
    @test out_fused == ks[8]
    @test !any(isnan, out_fused)

    out_fallback = zeros(dim)
    _weighted_sum_fallback!(out_fallback, nothing, btilde, ks)
    @test out_fused == out_fallback

    # Sanity: an end-to-end solve stays well-behaved when Rodas5P's error
    # estimate is computed via the fused path on an ordinary stiff
    # mass-matrix DAE (ROBER with a singular diagonal mass matrix).
    function rober!(du, u, p, t)
        y1, y2, y3 = u
        k1, k2, k3 = p
        du[1] = -k1 * y1 + k3 * y2 * y3
        du[2] = k1 * y1 - k3 * y2 * y3 - k2 * y2^2
        du[3] = y1 + y2 + y3 - 1
        return nothing
    end
    M = Diagonal([1.0, 1.0, 0.0])
    prob = ODEProblem(
        ODEFunction(rober!; mass_matrix = M),
        [1.0, 0.0, 0.0],
        (0.0, 1.0e5),
        (0.04, 3.0e7, 1.0e4),
    )
    sol = solve(
        prob, Rodas5P();
        abstol = 1.0e-8, reltol = 1.0e-8,
        initializealg = BrownFullBasicInit(),
    )
    @test SciMLBase.successful_retcode(sol)
end

# Regression test for issue #4598: the mass-matrix DAE error estimate scales the
# algebraic-constraint residual by 1/abstol, which must work elementwise when
# abstol is a vector. A vector abstol with equal entries must reproduce the
# scalar-abstol trajectory bitwise. A non-uniform vector must not collapse to
# inv(first(abstol)) (equal-entry tests alone cannot catch that).
@testset "Vector abstol on mass-matrix DAEs (#4598)" begin
    function rober_dae(du, u, p, t)
        y₁, y₂, y₃ = u
        k₁, k₂, k₃ = p
        du[1] = -k₁ * y₁ + k₃ * y₂ * y₃
        du[2] = k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2
        du[3] = y₁ + y₂ + y₃ - 1
        return nothing
    end
    function rober_dae(u, p, t)
        y₁, y₂, y₃ = u
        k₁, k₂, k₃ = p
        return [
            -k₁ * y₁ + k₃ * y₂ * y₃,
            k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2,
            y₁ + y₂ + y₃ - 1,
        ]
    end
    M = Diagonal([1.0, 1.0, 0.0])
    u0 = [1.0, 0.0, 0.2]
    p = (0.04, 3.0e7, 1.0e4)
    abstol_vec = [1.0e-8, 1.0e-8, 1.0e-8]
    # Tighter algebraic absolute tolerance: elementwise scaling changes the
    # adaptive path vs equal-entry / scalar abstol (reviewer: Rosenbrock23
    # ~213/1 vs ~211/0; Rodas5P ~181 vs ~112).
    abstol_nu = [1.0e-8, 1.0e-8, 1.0e-12]

    for prob in (
            ODEProblem(ODEFunction{true}(rober_dae; mass_matrix = M), u0, (0.0, 1.0e3), p),
            ODEProblem(ODEFunction{false}(rober_dae; mass_matrix = M), u0, (0.0, 1.0e3), p),
        )
        for Alg in (Rosenbrock23, Rodas5P)
            sol_vec = solve(
                prob, Alg(); abstol = abstol_vec, reltol = 1.0e-8,
                initializealg = BrownFullBasicInit()
            )
            sol_scalar = solve(
                prob, Alg(); abstol = 1.0e-8, reltol = 1.0e-8,
                initializealg = BrownFullBasicInit()
            )
            @test SciMLBase.successful_retcode(sol_vec)
            @test sol_vec.stats.naccept == sol_scalar.stats.naccept
            @test sol_vec.stats.nreject == sol_scalar.stats.nreject
            @test sol_vec.u[end] == sol_scalar.u[end]

            sol_nu = solve(
                prob, Alg(); abstol = abstol_nu, reltol = 1.0e-8,
                initializealg = BrownFullBasicInit()
            )
            @test SciMLBase.successful_retcode(sol_nu)
            @test (sol_nu.stats.naccept != sol_vec.stats.naccept) ||
                (sol_nu.stats.nreject != sol_vec.stats.nreject)
        end
    end

    # Hand-derived algebraic contribution after one Rosenbrock23 IIP step.
    # perform_step! (adaptive path) overwrites cache.atmp with
    # ifelse(algvar, fsallast, 0) ./ abstol, so atmp[3] must equal
    # fsallast[3] / abstol_nu[3] — not fsallast[3] / abstol_nu[1]
    # (the inv(first(abstol)) mistake). Use NoInit so the first residual is
    # nonzero; the adaptive=false path skips this branch entirely.
    prob_iip = ODEProblem(
        ODEFunction{true}(rober_dae; mass_matrix = M), [1.0, 0.0, 0.5], (0.0, 1.0), p
    )
    integ = init(
        prob_iip, Rosenbrock23();
        abstol = abstol_nu, reltol = 1.0e-8,
        adaptive = true, dt = 1.0e-4,
        initializealg = SciMLBase.NoInit()
    )
    OrdinaryDiffEqRosenbrock.OrdinaryDiffEqCore.perform_step!(integ, integ.cache)
    r_alg = integ.fsallast[3]
    @test integ.cache.atmp[1] == 0
    @test integ.cache.atmp[2] == 0
    @test integ.cache.atmp[3] ≈ r_alg / abstol_nu[3]
    @test integ.cache.atmp[3] != r_alg / abstol_nu[1]

    # Rosenbrock32 must reject singular mass matrices (#4650), IIP and OOP.
    dae_oop(u, p, t) = [-u[1], u[1] - u[2]]
    function dae_iip(du, u, p, t)
        du[1] = -u[1]
        du[2] = u[1] - u[2]
        return nothing
    end
    M2 = Diagonal([1.0, 0.0])
    for prob in (
            ODEProblem(ODEFunction{true}(dae_iip; mass_matrix = M2), [1.0, 1.0], (0.0, 1.0)),
            ODEProblem(ODEFunction{false}(dae_oop; mass_matrix = M2), [1.0, 1.0], (0.0, 1.0)),
        )
        @test_throws ArgumentError solve(prob, Rosenbrock32())
    end
    Mns = Diagonal([2.0, 1.0])
    for prob in (
            ODEProblem(ODEFunction{true}(dae_iip; mass_matrix = Mns), [1.0, 1.0], (0.0, 1.0)),
            ODEProblem(ODEFunction{false}(dae_oop; mass_matrix = Mns), [1.0, 1.0], (0.0, 1.0)),
        )
        @test SciMLBase.successful_retcode(solve(prob, Rosenbrock32()))
    end
end

@testset "Vector reltol in mutable Rosenbrock caches" begin
    trajectory(t) = 1 + sin(8t) / 128
    function f!(du, u, p, t)
        g = trajectory(t)
        dg = cos(8t) / 16
        du[1] = dg + 4 * (g - u[1])
        du[2] = -dg + 4 * (-g - u[2])
        return nothing
    end

    prob = ODEProblem(f!, [1.0, -1.0], (0.0, 1.0))
    a = 1 / 1024
    ode_reltol = [a, a / 2]
    for alg in (Rosenbrock23(), Rodas5P(linsolve = KrylovJL_GMRES()))
        integ = init(prob, alg; abstol = a, reltol = ode_reltol, dt = 1 / 8)
        solve!(integ)
        @test SciMLBase.successful_retcode(integ.sol)
        @test integ.opts.reltol == ode_reltol
        @test integ.cache.linsolve.reltol == minimum(ode_reltol)
        @test norm(integ.sol.u[end] - [trajectory(1.0), -trajectory(1.0)], Inf) < 2a
    end
end

@testset "Vector reltol with scaled left-preconditioned GMRES" begin
    function f!(du, u, p, t)
        du[1] = 1 - u[1]
        du[2] = 2 - 2 * u[2]
        return nothing
    end

    prob = ODEProblem(f!, zeros(2), (0.0, 1.0))
    precs = Returns((LinearSolve.InvPreconditioner(1.0e-6 * I), I))
    alg = Rodas5P(linsolve = KrylovJL_GMRES(; precs))
    sol = solve(prob, alg; reltol = [1.0e-4, 2.0e-4], abstol = 1.0e-7, dt = 0.01)
    expected = -expm1.(-[1.0, 2.0])
    @test SciMLBase.successful_retcode(sol)
    @test norm(sol.u[end] - expected, Inf) < 1.0e-4
end

# Every stage of a Rosenbrock step performs one linear solve, so `nsolve` must
# agree between the out-of-place and in-place implementations.
@testset "nsolve matches between OOP and IIP" begin
    f_oop(u, p, t) = [-u[1] + u[2], -2 * u[2]]
    function f_iip(du, u, p, t)
        du[1] = -u[1] + u[2]
        du[2] = -2 * u[2]
        return nothing
    end
    u0 = [1.0, 1.0]
    tspan = (0.0, 1.0)
    prob_oop = ODEProblem(f_oop, u0, tspan)
    prob_iip = ODEProblem(f_iip, u0, tspan)
    for alg in (
            Rosenbrock23(), Rosenbrock32(), ROS2(), ROS3(), ROS3P(), Rodas3(),
            Rodas4(), Rodas4P(), Rodas5P(), GRK4A(), ROS34PW1a(), Rodas23W(),
        )
        stats_oop = solve(prob_oop, alg; adaptive = false, dt = 0.1).stats
        stats_iip = solve(prob_iip, alg; adaptive = false, dt = 0.1).stats
        @test stats_oop.naccept == stats_iip.naccept == 10
        @test stats_oop.nsolve == stats_iip.nsolve
    end
    @test solve(prob_oop, Rodas4(); adaptive = false, dt = 0.1).stats.nsolve == 60
end

# Regression test for #4988: the Rosenbrock23 stage-3 right-hand side must use
# dt*d*dT (as in Shampine & Reichelt's ode23s), not dt*dT. This only affects the
# adaptive error estimate, and only for non-autonomous problems.
@testset "Rosenbrock23 error estimate with explicit time dependence (#4988)" begin
    # u' = t^2 from t0 = 0.5. With h = 1/128 the exact step gives
    # EEst = h^3 / 12 when abstol = 1 and reltol = 0 (so EEst is the raw error estimate).
    t0 = 0.5
    h = 1 / 128
    expected = h^3 / 12

    f_oop(u, p, t) = t^2
    f_iip(du, u, p, t) = (du[1] = t^2; nothing)
    f_oop_vec(u, p, t) = [t^2]

    function first_step_EEst(prob)
        integ = init(
            prob, Rosenbrock23(); dt = h, abstol = 1.0, reltol = 0.0, save_everystep = false
        )
        step!(integ)
        return OrdinaryDiffEqCore.get_EEst(integ)
    end

    # Out-of-place scalar and vector states use Rosenbrock23ConstantCache.
    @test first_step_EEst(ODEProblem(f_oop, 0.0, (t0, 1.0))) ≈ expected rtol = 1.0e-6
    # An identity-mass vector ODE has no differential_vars mask.
    @test first_step_EEst(ODEProblem(f_oop_vec, [0.0], (t0, 1.0))) ≈ expected rtol = 1.0e-6
    # In-place: Rosenbrock23Cache
    @test first_step_EEst(ODEProblem(f_iip, [0.0], (t0, 1.0))) ≈ expected rtol = 1.0e-6

    # A non-identity mass matrix must not change the cache-dependent
    # normalization of the state-space error estimate.
    M = Diagonal([2.0])
    prob_iip_M = ODEProblem(ODEFunction{true}(f_iip; mass_matrix = M), [0.0], (t0, 1.0))
    prob_oop_M = ODEProblem(ODEFunction{false}(f_oop_vec; mass_matrix = M), [0.0], (t0, 1.0))
    @test first_step_EEst(prob_iip_M) ≈ expected / 2 rtol = 1.0e-6
    @test first_step_EEst(prob_oop_M) ≈ expected / 2 rtol = 1.0e-6
    @test first_step_EEst(prob_iip_M) ≈ first_step_EEst(prob_oop_M) rtol = 1.0e-6

    # Nonzero UniformScaling matrices also have no algebraic mask. The
    # in-place cache must treat them like other ODEs, not pass nothing to
    # ifelse while masking algebraic components.
    M_uniform = 2.0I
    prob_iip_uniform_M = ODEProblem(
        ODEFunction{true}(f_iip; mass_matrix = M_uniform), [0.0], (t0, 1.0)
    )
    prob_oop_uniform_M = ODEProblem(
        ODEFunction{false}(f_oop_vec; mass_matrix = M_uniform), [0.0], (t0, 1.0)
    )
    @test first_step_EEst(prob_iip_uniform_M) ≈ expected / 2 rtol = 1.0e-6
    @test first_step_EEst(prob_oop_uniform_M) ≈ expected / 2 rtol = 1.0e-6
    @test first_step_EEst(prob_iip_uniform_M) ≈ first_step_EEst(prob_oop_uniform_M) rtol = 1.0e-6
end


@testset "Rosenbrock23 with zero UniformScaling mass matrix" begin
    # A zero UniformScaling has no differential variables, just like a zero
    # diagonal mass matrix. Core represents UniformScaling without a mask, so
    # the error estimator must still include the algebraic residual.
    rhs(z, p, t) = [z[1] - (5t^2 - 6t^3)]
    prob_uniform = ODEProblem(
        ODEFunction{false}(rhs; mass_matrix = 0.0I), [0.0], (0.0, 1.0)
    )
    prob_diagonal = ODEProblem(
        ODEFunction{false}(rhs; mass_matrix = Diagonal([0.0])), [0.0], (0.0, 1.0)
    )

    function solve_zero_mass(prob)
        return solve(
            prob, Rosenbrock23(); initializealg = SciMLBase.NoInit(),
            dt = 1.0, abstol = 1.0e-6, reltol = 0.0
        )
    end

    function rhs_iip(du, z, p, t)
        du[1] = z[1] - (5t^2 - 6t^3)
        return nothing
    end
    prob_uniform_iip = ODEProblem(
        ODEFunction{true}(rhs_iip; mass_matrix = 0.0I), [0.0], (0.0, 1.0)
    )

    sol_uniform = solve_zero_mass(prob_uniform)
    sol_diagonal = solve_zero_mass(prob_diagonal)
    sol_uniform_iip = solve_zero_mass(prob_uniform_iip)
    @test SciMLBase.successful_retcode(sol_uniform)
    @test SciMLBase.successful_retcode(sol_diagonal)
    @test SciMLBase.successful_retcode(sol_uniform_iip)
    @test sol_uniform.u[end][1] ≈ -1.0 atol = 1.0e-6
    @test sol_uniform.u[end][1] ≈ sol_diagonal.u[end][1] atol = 1.0e-6
    @test sol_uniform_iip.u[end][1] ≈ sol_uniform.u[end][1] atol = 1.0e-6
end

struct FailRosenbrockLinearSolve <: LinearSolve.SciMLLinearSolveAlgorithm
    calls::Base.RefValue{Int}
    fail_at::Base.RefValue{Int}
end

LinearSolve.needs_concrete_A(::FailRosenbrockLinearSolve) = true

function SciMLBase.solve!(cache::LinearSolve.LinearCache, alg::FailRosenbrockLinearSolve; kwargs...)
    alg.calls[] += 1
    cache.u .= cache.A \ cache.b
    retcode = alg.calls[] == alg.fail_at[] ? ReturnCode.Failure : ReturnCode.Success
    return SciMLBase.build_linear_solution(alg, cache.u, nothing, cache; retcode)
end

@testset "Failed Rosenbrock linear solves preserve the accepted step" begin
    decay!(du, u, p, t) = (du .= .-u; nothing)
    u0 = [1.0, 2.0]
    prob = ODEProblem(decay!, u0, (0.0, 1.0))

    for (solver, fixed_stages) in ((Rosenbrock23, (2,)), (Rosenbrock32, (2, 3)), (Rodas5P, (2, 3)))
        for stage in fixed_stages
            linsolve = FailRosenbrockLinearSolve(Ref(0), Ref(stage))
            integ = init(
                prob, solver(; linsolve); adaptive = false, dt = 0.2,
                save_start = false, save_end = true, save_everystep = false
            )
            sol = solve!(integ)
            @test sol.retcode === ReturnCode.ConvergenceFailure
            @test integ.t == 0.0
            @test integ.u == u0
            @test sol.t == [0.0]
            @test sol.u == [u0]
            @test sol.stats.nsolve == linsolve.calls[] == stage
        end

        linsolve = FailRosenbrockLinearSolve(Ref(0), Ref(typemax(Int)))
        integ = init(
            prob, solver(; linsolve); adaptive = false, dt = 0.2, dense = true,
            save_start = false, save_end = true, save_everystep = false
        )
        step!(integ)
        accepted_t, accepted_u = integ.t, copy(integ.u)
        accepted_k = deepcopy(integ.k)
        accepted_fsal = copy(integ.fsallast)
        linsolve.fail_at[] = linsolve.calls[] + last(fixed_stages)
        sol = solve!(integ)
        @test sol.retcode === ReturnCode.ConvergenceFailure
        @test integ.t == accepted_t
        @test integ.u == accepted_u
        @test integ.k == accepted_k
        @test integ.fsallast == accepted_fsal
        @test sol.t == [accepted_t]
        @test sol.u == [accepted_u]
        @test sol.k == [accepted_k]
        @test sol.stats.nsolve == linsolve.calls[] == linsolve.fail_at[]

        linsolve = FailRosenbrockLinearSolve(Ref(0), Ref(3))
        sol = solve(prob, solver(; linsolve); dt = 0.2, reltol = 1.0e-10, abstol = 1.0e-12)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ exp(-1.0) .* u0 rtol = 3.0e-7
        @test sol(0.5) ≈ exp(-0.5) .* u0 rtol = 3.0e-7
        @test sol.stats.nsolve == linsolve.calls[]
    end
end

@testset "Recoverable singular Rosenbrock step with Float16 time" begin
    dt = Float16(0.0625)
    tspan = (zero(dt), 2dt)
    f = ODEFunction((u, p, t) -> p * (u - 1); jac = (u, p, t) -> p)
    alg = Rosenbrock23()
    probe = init(ODEProblem(f, 1.0, tspan, 1.0), alg; dt, dtmin = zero(dt))
    # Make the first step's W exactly singular. A smaller step has a nonsingular W.
    p = inv(dt * probe.cache.d)
    sol = solve(ODEProblem(f, 1.0, tspan, p), alg; dt, dtmin = zero(dt))
    @test SciMLBase.successful_retcode(sol)
    @test length(sol.t) > 1 && sol.t[2] < dt
    @test sol.t[end] == last(tspan)
    @test all(==(1.0), sol.u)
end

@testset "A singular ROS2 retry needs a finite unscaled reciprocal" begin
    prob = ODEProblem((u, p, t) -> -u, [1.0], (0.0, 1.0))
    integrator = init(prob, ROS2(); dt = 0.1, dtmin = 0.0)
    integrator.dt = ldexp(1.0, -1024)
    integrator.accept_step = false
    OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
    @test isfinite(inv(integrator.dt * integrator.cache.tab.gamma))
    @test SciMLBase.check_error(integrator) === ReturnCode.Singular
end

@testset "Singular Rodas5P step checks the stored stage scales" begin
    f!(du, u, p, t) = (du[1] = -u[1]; nothing)
    prob = ODEProblem(f!, [1.0], (0.0, 1.0))
    integrator = init(prob, Rodas5P(); dt = 0.125, dtmin = 0.0)
    integrator.dt = 8.0e-307
    integrator.accept_step = false
    OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
    @test isfinite(inv(integrator.dt))
    @test isfinite(inv(integrator.dt * integrator.cache.tab.gamma))
    @test SciMLBase.check_error(integrator) === ReturnCode.Singular
end

@testset "Rosenbrock retry scale checks use the nominal timestep" begin
    f!(du, u, p, t) = (du[1] = -u[1]; nothing)
    prob = ODEProblem(f!, [1.0], (0.0, 1.0))
    cache = init(prob, Rodas5P(); dt = 0.125).cache
    @test !OrdinaryDiffEqCore._singular_retry_overflows(Dual(0.0625, 1.0), cache)
end

@testset "Singular mass-matrix DAE surfaces ReturnCode.Singular" begin
    M_sing = Diagonal([1.0, 0.0])
    sing_iip!(du, u, p, t) = (du[1] = u[1]; du[2] = u[1] - 1.0; nothing)
    sing_oop(u, p, t) = [u[1], u[1] - 1.0]

    prob_iip = ODEProblem(ODEFunction{true}(sing_iip!; mass_matrix = M_sing), [0.0, 0.0], (0.0, 1.0))
    prob_oop = ODEProblem(ODEFunction{false}(sing_oop; mass_matrix = M_sing), [0.0, 0.0], (0.0, 1.0))

    for prob in (prob_iip, prob_oop),
            alg in (
                Rosenbrock23(; linsolve = LinearSolve.LUFactorization()),
                Rodas4(; linsolve = LinearSolve.LUFactorization()),
                Rodas5P(; linsolve = LinearSolve.LUFactorization()),
                Tsit5DA(),
            ),
            kw in ((;), (; adaptive = false, dt = 0.1))
        sol = solve(prob, alg; initializealg = SciMLBase.NoInit(), kw...)
        @test sol.retcode === ReturnCode.Singular
    end

    # Verify in-place Tsit5DA restores u, sets singular/stepfail flags, and handles repeat_step
    integ_sing = init(prob_iip, Tsit5DA(); initializealg = SciMLBase.NoInit(), dt = 0.1)
    integ_sing.u .= [99.0, -99.0]
    OrdinaryDiffEqCore.perform_step!(integ_sing, integ_sing.cache, false)
    @test integ_sing.singular_stepfail
    @test integ_sing.force_stepfail
    @test integ_sing.u == integ_sing.uprev

    OrdinaryDiffEqCore.clear_singular_stepfail!(integ_sing)
    integ_sing.force_stepfail = false
    integ_sing.u .= [42.0, -42.0]
    OrdinaryDiffEqCore.perform_step!(integ_sing, integ_sing.cache, true)
    @test integ_sing.singular_stepfail
    @test integ_sing.force_stepfail
    @test integ_sing.u == integ_sing.uprev

    # Nonsingular index-1 DAE: y' = -y, 0 = z - 2y => y(t) = exp(-t), z(t) = 2exp(-t)
    dae_iip!(du, u, p, t) = (du[1] = -u[1]; du[2] = u[2] - 2u[1]; nothing)
    prob_dae = ODEProblem(ODEFunction{true}(dae_iip!; mass_matrix = M_sing), [1.0, 2.0], (0.0, 1.0))
    sol_dae = solve(prob_dae, Tsit5DA(); abstol = 1.0e-8, reltol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol_dae)
    @test sol_dae.u[end] ≈ [exp(-1.0), 2 * exp(-1.0)] rtol = 1.0e-6

    integ_dae = init(prob_dae, Tsit5DA(); dt = 0.1, adaptive = false)
    OrdinaryDiffEqCore.perform_step!(integ_dae, integ_dae.cache, false)
    u_first = copy(integ_dae.u)
    OrdinaryDiffEqCore.perform_step!(integ_dae, integ_dae.cache, true)
    @test !integ_dae.force_stepfail
    @test integ_dae.u ≈ u_first
end

@testset "Tsit5DA structured algebraic blocks" begin
    function triangular_dae!(du, u, scale, t)
        du[1] = -u[1]
        du[2] = scale * u[2]
        for i in 3:(lastindex(u) - 1)
            du[i] = u[i - 1] + scale * u[i]
        end
        du[end] = u[end - 1] + scale * (u[end] - u[1])
        return nothing
    end
    tgrad!(du, u, p, t) = (fill!(du, 0); nothing)
    n = 80
    u0 = zeros(Float32, n + 1)
    u0[1] = u0[end] = 1
    mass_matrix = Diagonal([1; zeros(Int, n)])
    f = ODEFunction{true, SciMLBase.FullSpecialize}(
        triangular_dae!; mass_matrix, tgrad = tgrad!
    )
    prob = ODEProblem(f, u0, (0.0, 1.0), 0.25f0)
    sol = solve(prob, Tsit5DA(); adaptive = false, dt = 0.125)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test norm(sol.u[end] - exp(-1.0f0) .* u0, Inf) < 2.0f-6

    singular_dae!(du, u, p, t) = (du[1] = -u[1]; du[2] = u[2] + u[3]; du[3] = u[2] + u[3]; nothing)
    singular_f = ODEFunction{true}(singular_dae!; mass_matrix = Diagonal([1, 0, 0]))
    singular_prob = ODEProblem(singular_f, [1.0, 0.0, 0.0], (0.0, 1.0))
    singular_sol = solve(singular_prob, Tsit5DA(); initializealg = SciMLBase.NoInit(), adaptive = false, dt = 0.1)
    @test singular_sol.retcode === ReturnCode.Singular
end
