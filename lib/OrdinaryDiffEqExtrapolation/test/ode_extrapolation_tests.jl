# Import packages
using OrdinaryDiffEqExtrapolation, DiffEqDevTools, Test, Random
using CommonSolve: init, solve, solve!
using SciMLBase: SciMLBase, ODEFunction, ODEProblem

# Define test problems
# Note that the time span in ODEProblemLibrary is given by
# Float64 numbers

linear = (u, p, t) -> (p * u)
linear_analytic = (u0, p, t) -> u0 * exp(p * t)
prob_ode_bigfloatlinear = ODEProblem(
    ODEFunction(linear, analytic = linear_analytic),
    big"0.5", (big"0.0", big"1.0"), big"1.01"
)

f_2dlinear = (du, u, p, t) -> (@. du = p * u)
f_2dlinear_analytic = (u0, p, t) -> @. u0 * exp(p * t)
prob_ode_bigfloat2Dlinear = ODEProblem(
    ODEFunction(
        f_2dlinear,
        analytic = f_2dlinear_analytic
    ),
    rand(BigFloat, (4, 2)), (big"0.0", big"1.0"),
    big"1.01"
)

# Prepare tests
Random.seed!(100)
problem_array = [prob_ode_bigfloatlinear, prob_ode_bigfloat2Dlinear]
dts = 1 .// 2 .^ (8:-1:1)

testTol = 0.2

@testset "Testing extrapolation methods" begin

    # Test AitkenNeville
    println("Testing AitkenNeville")
    @testset "Testing AitkenNeville" begin
        @testset "Testing sequential AitkenNeville" begin
            for prob in problem_array
                global dts

                #  Convergence test
                for j in 1:4
                    sim = test_convergence(
                        dts, prob,
                        AitkenNeville(
                            max_order = j,
                            min_order = j, init_order = j,
                            threading = false
                        )
                    )
                    @test sim.𝒪est[:final] ≈ j atol = testTol
                end

                # Regression test
                sol = solve(
                    prob,
                    AitkenNeville(
                        max_order = 9, min_order = 1,
                        init_order = 9, threading = false
                    ), reltol = 1.0e-3
                )
                @test length(sol.u) < 15
                @test SciMLBase.successful_retcode(sol)
                @test SciMLBase.successful_retcode(sol)
                sol = solve(
                    prob,
                    AitkenNeville(
                        max_order = 9, min_order = 1,
                        init_order = 9, threading = false
                    ), reltol = 1.0e-6
                )
                @test length(sol.u) < 18
                @test SciMLBase.successful_retcode(sol)
            end
        end
    end # AitkenNeville

    # Define the subdividing sequences
    sequence_array = [:harmonic, :romberg, :bulirsch]

    println("Testing ImplicitEulerExtrapolation")
    @testset "Testing ImplicitEulerExtrapolation" begin
        for prob in problem_array,
                seq in sequence_array

            global dts

            newTol = 0.35
            #  Convergence test
            for j in 1:4
                alg = ImplicitEulerExtrapolation(
                    min_order = j,
                    init_order = j, max_order = j,
                    sequence = seq, threading = false
                )
                sim = test_convergence(dts, prob, alg)
                @test sim.𝒪est[:final] ≈ alg.init_order + 1.1 atol = newTol #Superconvergence
            end
            # Regression test
            sol = solve(
                prob,
                ImplicitEulerExtrapolation(
                    max_order = 9, min_order = 1,
                    init_order = 9, sequence = seq,
                    threading = false
                ), reltol = 1.0e-3
            )
            @test length(sol.u) < 15
            @test SciMLBase.successful_retcode(sol)
        end
    end

    println("Testing ImplicitEulerBarycentricExtrapolation")
    @testset "Testing ImplicitEulerBarycentricExtrapolation" begin
        for prob in problem_array,
                seq in sequence_array

            global dts

            newTol = 0.35
            #  Convergence test
            for j in 1:4
                alg = ImplicitEulerBarycentricExtrapolation(
                    min_order = j,
                    init_order = j, max_order = j,
                    sequence = seq,
                    threading = false
                )
                sim = test_convergence(dts, prob, alg)
                @test sim.𝒪est[:final] ≈ alg.init_order + 0.5 atol = newTol #Superconvergence
            end
            # Regression test
            sol = solve(
                prob,
                ImplicitEulerBarycentricExtrapolation(
                    max_order = 9, min_order = 1,
                    init_order = 9,
                    sequence = seq,
                    threading = false
                ),
                reltol = 1.0e-3
            )
            @test length(sol.u) < 15
            @test SciMLBase.successful_retcode(sol)
        end
    end

    println("Testing ImplicitDeuflhardExtrapolation")
    @testset "Testing ImplicitDeuflhardExtrapolation" begin
        for prob in problem_array,
                seq in sequence_array

            global dts

            # Convergence test
            for j in 1:6
                alg = ImplicitDeuflhardExtrapolation(
                    min_order = j,
                    init_order = j, max_order = j,
                    sequence = seq, threading = false
                )
                sim = test_convergence(dts, prob, alg)
                @test sim.𝒪est[:final] ≈ 2 * (alg.init_order + 1) atol = testTol
            end

            # Regression test
            alg = ImplicitDeuflhardExtrapolation(
                max_order = 9, min_order = 1,
                init_order = 9, sequence = seq,
                threading = false
            )
            sol = solve(prob, alg, reltol = 1.0e-3)
            @test length(sol.u) < 10
            @test SciMLBase.successful_retcode(sol)
        end
    end

    println("Testing ImplicitHairerWannerExtrapolation")
    @testset "Testing ImplicitHairerWannerExtrapolation" begin
        for prob in problem_array,
                seq in sequence_array

            global dts

            # Convergence test
            for j in 1:6
                alg = ImplicitHairerWannerExtrapolation(
                    min_order = j,
                    init_order = j, max_order = j,
                    sequence = seq, threading = false
                )
                sim = test_convergence(dts, prob, alg)
                @test sim.𝒪est[:final] ≈ 2 * (alg.init_order + 1) - 1 atol = testTol
            end

            alg = ImplicitHairerWannerExtrapolation(
                max_order = 9, min_order = 1,
                init_order = 9, sequence = seq,
                threading = false
            )
            sol = solve(prob, alg, reltol = 1.0e-3)
            @test length(sol.u) < 10
            @test SciMLBase.successful_retcode(sol)
        end
    end

    # Test ExtrapolationMidpointDeuflhard

    println("Testing ExtrapolationMidpointDeuflhard")
    @testset "Testing ExtrapolationMidpointDeuflhard" begin
        @testset "Testing sequential ExtrapolationMidpointDeuflhard" begin
            for prob in problem_array,
                    seq in sequence_array

                global dts

                # Convergence test
                for j in 1:6
                    alg = ExtrapolationMidpointDeuflhard(
                        min_order = j,
                        init_order = j, max_order = j,
                        sequence = seq, threading = false
                    )
                    sim = test_convergence(dts, prob, alg)
                    @test sim.𝒪est[:final] ≈ 2 * (alg.init_order + 1) atol = testTol
                end

                # Regression test
                alg = ExtrapolationMidpointDeuflhard(
                    max_order = 9, min_order = 1,
                    init_order = 9, sequence = seq,
                    threading = false
                )
                sol = solve(prob, alg, reltol = 1.0e-3)
                @test length(sol.u) < 10
                @test SciMLBase.successful_retcode(sol)
            end
        end
    end # ExtrapolationMidpointDeuflhard

    # Test ExtrapolationMidpointHairerWanner
    println("Testing ExtrapolationMidpointHairerWanner")
    @testset "Testing ExtrapolationMidpointHairerWanner" begin
        @testset "Testing sequential ExtrapolationMidpointHairerWanner" begin
            for prob in problem_array,
                    seq in sequence_array

                global dts

                # Convergence test
                for j in 1:6
                    alg = ExtrapolationMidpointHairerWanner(
                        min_order = j,
                        init_order = j, max_order = j,
                        sequence = seq,
                        threading = false
                    )
                    sim = test_convergence(dts, prob, alg)
                    @test sim.𝒪est[:final] ≈ 2 * (alg.init_order + 1) atol = testTol
                end

                # Regression test
                alg = ExtrapolationMidpointHairerWanner(
                    max_order = 9, min_order = 2,
                    init_order = 9, sequence = seq,
                    threading = false
                )
                sol = solve(prob, alg, reltol = 1.0e-3)
                @test length(sol.u) < 10
                @test SciMLBase.successful_retcode(sol)
            end
        end
    end # ExtrapolationMidpointHairerWanner

    println("Regression Test Float32 and Float64 Fallbacks")
    @testset "Regression Test Float32 and Float64 Fallbacks" begin
        prob_ode_2Dlinear = ODEProblem(
            ODEFunction(
                f_2dlinear,
                analytic = f_2dlinear_analytic
            ),
            Float64.(prob_ode_bigfloat2Dlinear.u0), (0.0, 1.0),
            1.01
        )
        s1 = solve(prob_ode_bigfloat2Dlinear, ExtrapolationMidpointDeuflhard())
        s2 = solve(prob_ode_2Dlinear, ExtrapolationMidpointDeuflhard())
        # Adaptive stepping may differ across precisions, so compare the
        # BigFloat reference with the Float64 solution at the latter's times.
        @test all(t -> all(abs.(s1(t) .- s2(t)) .< 5.0e-14), s2.t)

        prob_ode_2Dlinear = ODEProblem(
            ODEFunction(
                f_2dlinear,
                analytic = f_2dlinear_analytic
            ),
            Float32.(prob_ode_bigfloat2Dlinear.u0),
            (0.0f0, 1.0f0), 1.01f0
        )
        s1 = solve(prob_ode_bigfloat2Dlinear, ExtrapolationMidpointDeuflhard())
        s2 = solve(prob_ode_2Dlinear, ExtrapolationMidpointDeuflhard())
        @test all(t -> all(abs.(s1(t) .- s2(t)) .< 5.0e-2), s2.t)
    end
end # Extrapolation methods

@testset "AitkenNeville function evaluation count is independent of threading" begin
    prob_iip = ODEProblem((du, u, p, t) -> (du .= -u), [1.0, 2.0], (0.0, 1.0))
    prob_oop = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    for prob in (prob_iip, prob_oop), max_order in (3, 5)
        serial = solve(
            prob, AitkenNeville(; max_order, init_order = max_order, threading = false);
            dt = 0.1, adaptive = false
        )
        threaded = solve(
            prob, AitkenNeville(; max_order, init_order = max_order, threading = true);
            dt = 0.1, adaptive = false
        )
        @test threaded.stats.nf == serial.stats.nf
        @test serial.stats.nf == 10 * 2^max_order + 1
    end
end

@testset "AitkenNeville out-of-place with an array state" begin
    prob = ODEProblem((u, p, t) -> -u, [1.0, 2.0], (0.0, 1.0))
    for threading in (false, true)
        sol = solve(prob, AitkenNeville(; threading); abstol = 1.0e-8, reltol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ [1.0, 2.0] .* exp(-1) rtol = 1.0e-6
    end
end

@testset "Threaded extrapolation inside another threaded loop" begin
    prob_iip = ODEProblem((du, u, p, t) -> (du .= -u), [1.0, 2.0], (0.0, 1.0))
    prob_oop = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    for prob in (prob_iip, prob_oop),
            Alg in (
                AitkenNeville, ImplicitEulerExtrapolation,
                ExtrapolationMidpointDeuflhard, ImplicitDeuflhardExtrapolation,
                ExtrapolationMidpointHairerWanner, ImplicitHairerWannerExtrapolation,
                ImplicitEulerBarycentricExtrapolation,
            )
        serial = solve(prob, Alg(threading = false))
        sols = Vector{Any}(undef, 2)
        Threads.@threads :dynamic for i in 1:2
            sols[i] = solve(prob, Alg(threading = true))
        end
        @test all(sol -> sol.u == serial.u, sols)
        @test all(SciMLBase.successful_retcode, sols)
        @test all(sol -> sol.t[end] == 1.0, sols)
        rtol = Alg === ImplicitEulerExtrapolation ? 1.0e-3 : 1.0e-4
        @test serial.u[end] ≈ prob.u0 .* exp(-1) rtol = rtol
    end
end

@testset "Threaded extrapolation keeps a pin set by the RHS" begin
    # Once armed, the first RHS call on the caller task schedules a sticky child.
    function f!(du, u, p, t)
        if p.armed[] && current_task() === p.caller &&
                !Threads.atomic_cas!(p.fired, false, true)
            wait(@async nothing)
        end
        du .= -u
        return
    end
    fired = fill(false, 2)
    pinned = fill(false, 2)
    Threads.@threads :dynamic for i in 1:2
        p = (;
            armed = Threads.Atomic{Bool}(false), fired = Threads.Atomic{Bool}(false),
            caller = current_task(),
        )
        prob = ODEProblem(f!, [1.0, 2.0], (0.0, 1.0), p)
        integrator = init(prob, ExtrapolationMidpointDeuflhard(threading = true))
        p.armed[] = true
        solve!(integrator)
        fired[i] = p.fired[]
        pinned[i] = current_task().sticky
    end
    @test all(fired)
    @test all(pinned)
end
