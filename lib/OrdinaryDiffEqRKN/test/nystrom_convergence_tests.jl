using OrdinaryDiffEqRKN, Test, RecursiveArrayTools, DiffEqDevTools, Statistics, StaticArrays

@testset "SharpFineRKN6 mixed precision acceleration" begin
    function constant_acceleration!(ddu, du, u, p, t)
        ddu .= 1.0e-50
    end
    prob = SecondOrderODEProblem(constant_acceleration!, [0.0], Float32[0], (0.0, 1.0))
    sol = solve(prob, SharpFineRKN6(); adaptive = false, dt = 0.125)
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test sol.u[end].x[1][1] ≈ 1.0e-50 rtol = 1.0e-14 atol = 0
end

u0 = fill(0.0, 2)
v0 = ones(2)
function f1_harmonic(dv, v, u, p, t)
    dv .= -u
    return
end
function f2_harmonic(du, v, u, p, t)
    du .= v
    return
end
function harmonic_analytic(y0, p, x)
    v0, u0 = y0.x
    return ArrayPartition(-u0 * sin(x) + v0 * cos(x), u0 * cos(x) + v0 * sin(x))
end
ff_harmonic = DynamicalODEFunction(f1_harmonic, f2_harmonic; analytic = harmonic_analytic)
prob = DynamicalODEProblem(ff_harmonic, v0, u0, (0.0, 5.0))

# Methods need BigFloat to test convergence rate
dts = big"1.0" ./ big"2.0" .^ (5:-1:1)
prob_big = DynamicalODEProblem(
    ff_harmonic, [big"1.0", big"1.0"],
    [big"0.0", big"0.0"], (big"0.", big"70.")
)
sim = test_convergence(dts, prob_big, DPRKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN5(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN6(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 6 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN6FM(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN8(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 8 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN12(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 12 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, ERKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, ERKN5(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, ERKN7(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 7 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, SharpFineRKN6(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1

# Float64 convergence tests for DPRKN methods
# These tests ensure the CompiledFloats coefficients match the rational coefficients
# (Regression test for https://github.com/SciML/OrdinaryDiffEq.jl/issues/1938)
@testset "Float64 DPRKN convergence" begin
    # Use longer integration time to keep errors above machine precision
    prob_f64 = DynamicalODEProblem(ff_harmonic, ones(2), fill(0.0, 2), (0.0, 20.0))
    dts_f64 = 1.0 ./ 2.0 .^ (2:5)

    sim = test_convergence(dts_f64, prob_f64, DPRKN4())
    @test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1

    sim = test_convergence(dts_f64, prob_f64, DPRKN5())
    @test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1

    sim = test_convergence(dts_f64, prob_f64, DPRKN6())
    @test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1

    sim = test_convergence(dts_f64, prob_f64, DPRKN6FM())
    @test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1

    # DPRKN8 needs larger timesteps and longer integration to avoid hitting machine precision
    prob_f64_long = DynamicalODEProblem(ff_harmonic, ones(2), fill(0.0, 2), (0.0, 50.0))
    dts_f64_large = [1.0, 0.5, 0.25, 0.125]
    sim = test_convergence(dts_f64_large, prob_f64_long, DPRKN8())
    @test sim.𝒪est[:l2] ≈ 8 rtol = 1.0e-1

    # DPRKN12 is too accurate for Float64 convergence testing (hits machine precision
    # even at dt=1.0), so we only test it with BigFloat (see tests above)
end

sol = solve(prob, Nystrom4(), dt = 1 / 1000)

# Nyström method
dts = 1 .// 2 .^ (9:-1:6)
sim = test_convergence(dts, prob, RKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, Nystrom4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, Nystrom4VelocityIndependent(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, IRKN3(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 3 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 3 rtol = 1.0e-1
sim = test_convergence(dts, prob, IRKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
dts = 1.0 ./ 2.0 .^ (5:-1:0)
sim = test_convergence(dts, prob, Nystrom5VelocityIndependent(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, FineRKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, FineRKN5(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1

# Adaptive methods regression test
sol = solve(prob, FineRKN4())
@test length(sol.u) < 16
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, FineRKN5())
@test length(sol.u) < 14
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, SharpFineRKN6())
@test length(sol.u) < 16
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN4())
@test length(sol.u) < 25
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN5())
@test length(sol.u) < 38
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN6())
@test length(sol.u) < 20
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN6FM())
@test length(sol.u) < 25
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN8())
@test length(sol.u) < 13
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN12())
@test length(sol.u) < 10
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, ERKN4(), reltol = 1.0e-8)
@test length(sol.u) < 38
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, ERKN5(), reltol = 1.0e-8)
@test length(sol.u) < 34
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, ERKN7(), reltol = 1.0e-8)
@test length(sol.u) < 38
@test SciMLBase.successful_retcode(sol)

u0 = 0.0
v0 = 1.0
function f1_harmonic_nip(v, u, p, t)
    return -u
end
function f2_harmonic_nip(v, u, p, t)
    return v
end

ff_harmonic_nip = DynamicalODEFunction(
    f1_harmonic_nip, f2_harmonic_nip;
    analytic = harmonic_analytic
)
prob = DynamicalODEProblem(ff_harmonic_nip, v0, u0, (0.0, 5.0))

dts = 1 .// 2 .^ (9:-1:6)
sim = test_convergence(dts, prob, RKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, Nystrom4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, Nystrom4VelocityIndependent(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
@test_broken sim = test_convergence(dts, prob, IRKN3(), dense_errors = true)
@test_broken sim.𝒪est[:l2] ≈ 3 rtol = 1.0e-1
@test_broken sim.𝒪est[:L2] ≈ 3 rtol = 1.0e-1
let sim = test_convergence(dts, prob, IRKN4(), dense_errors = true)
    @test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
    @test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
end
dts = 1.0 ./ 2.0 .^ (5:-1:0)
sim = test_convergence(dts, prob, Nystrom5VelocityIndependent(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, FineRKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, FineRKN5(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, SharpFineRKN6(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1

# Methods need BigFloat to test convergence rate
dts = big"1.0" ./ big"2.0" .^ (5:-1:1)
prob_big = DynamicalODEProblem(
    ff_harmonic_nip, big"1.0", big"0.0",
    (big"0.", big"70.")
)
sim = test_convergence(dts, prob_big, DPRKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN5(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN6(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 6 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN6FM(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN8(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 8 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, DPRKN12(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 12 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, ERKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, ERKN5(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob_big, ERKN7(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 7 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1

# Adaptive methods regression test
sol = solve(prob, FineRKN4())
@test length(sol.u) < 16
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, FineRKN5())
@test length(sol.u) < 14
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, SharpFineRKN6())
@test length(sol.u) < 16
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN4())
@test length(sol.u) < 25
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN5())
@test length(sol.u) < 38
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN6())
@test length(sol.u) < 20
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN6FM())
@test length(sol.u) < 25
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN8())
@test length(sol.u) < 13
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, DPRKN12())
@test length(sol.u) < 10
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, ERKN4(), reltol = 1.0e-8)
@test length(sol.u) < 38
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, ERKN5(), reltol = 1.0e-8)
@test length(sol.u) < 34
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, ERKN7(), reltol = 1.0e-8)
@test length(sol.u) < 38
@test SciMLBase.successful_retcode(sol)

# Testing generalized Runge-Kutte-Nyström methods on velocity dependent ODEs with the damped oscillator
println("Out of Place")

# Damped oscillator
prob = ODEProblem(
    DynamicalODEFunction{false}(
        (du, u, p, t) -> -u - 0.5 * du,
        (du, u, p, t) -> du,
        analytic = (du0_u0, p, t) -> ArrayPartition(
            [
                exp(-t / 4) / 15 * (
                    15 * du0_u0[1] * cos(sqrt(15) * t / 4) -
                        sqrt(15) * (du0_u0[1] + 4 * du0_u0[2]) * sin(sqrt(15) * t / 4)
                ),
            ], # du
            [
                exp(-t / 4) / 15 * (
                    15 * du0_u0[2] * cos(sqrt(15) * t / 4) +
                        sqrt(15) * (4 * du0_u0[1] + du0_u0[2]) * sin(sqrt(15) * t / 4)
                ),
            ]
        )
    ),
    ArrayPartition([0.0], [1.0]), # du0, u0
    (0.0, 10.0), # tspan
    SciMLBase.NullParameters(), # p
    SecondOrderODEProblem{false}()
)

dts = 1.0 ./ 2.0 .^ (5:-1:0)
sim = test_convergence(dts, prob, Nystrom4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, FineRKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, FineRKN5(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, SharpFineRKN6(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1

# Adaptive methods regression test

sol = solve(prob, FineRKN4())
@test length(sol.u) < 28
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, FineRKN5())
@test length(sol.u) < 20
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, SharpFineRKN6())
@test length(sol.u) < 25
@test SciMLBase.successful_retcode(sol)

println("In Place")
# Damped oscillator
prob = ODEProblem(
    DynamicalODEFunction{true}(
        (d_du, du, u, p, t) -> @.(d_du = -u - 0.5 * du),
        (d_u, du, u, p, t) -> d_u .= du,
        analytic = (du0_u0, p, t) -> ArrayPartition(
            [
                exp(-t / 4) / 15 * (
                    15 * du0_u0[1] * cos(sqrt(15) * t / 4) -
                        sqrt(15) * (du0_u0[1] + 4 * du0_u0[2]) * sin(sqrt(15) * t / 4)
                ),
            ], # du
            [
                exp(-t / 4) / 15 * (
                    15 * du0_u0[2] * cos(sqrt(15) * t / 4) +
                        sqrt(15) * (4 * du0_u0[1] + du0_u0[2]) * sin(sqrt(15) * t / 4)
                ),
            ]
        )
    ),
    ArrayPartition([0.0], [1.0]), # du0, u0
    (0.0, 10.0), # tspan
    SciMLBase.NullParameters(), # p
    SecondOrderODEProblem{false}()
)

dts = 1.0 ./ 2.0 .^ (5:-1:0)
sim = test_convergence(dts, prob, Nystrom4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, FineRKN4(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, FineRKN5(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 5 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1
sim = test_convergence(dts, prob, SharpFineRKN6(), dense_errors = true)
@test sim.𝒪est[:l2] ≈ 6 rtol = 1.0e-1
@test sim.𝒪est[:L2] ≈ 4 rtol = 1.0e-1

# Adaptive methods regression test
sol = solve(prob, FineRKN4())
@test length(sol.u) < 28
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, FineRKN5())
@test length(sol.u) < 20
@test SciMLBase.successful_retcode(sol)
sol = solve(prob, SharpFineRKN6())
@test length(sol.u) < 25
@test SciMLBase.successful_retcode(sol)

# Compare in-place and out-of-place versions
function damped_oscillator(du, u, p, t)
    return -u - 0.5 * du
end
function damped_oscillator!(ddu, du, u, p, t)
    @. ddu = -u - 0.5 * du
    return nothing
end
@testset "in-place vs. out-of-place" begin
    ode_i = SecondOrderODEProblem(
        damped_oscillator!,
        [0.0], [1.0],
        (0.0, 10.0)
    )
    ode_o = SecondOrderODEProblem(
        damped_oscillator,
        [0.0], [1.0],
        (0.0, 10.0)
    )

    @testset "Nystrom4" begin
        alg = Nystrom4()
        dt = 0.5
        # fixed time step
        sol_i = solve(ode_i, alg; dt)
        sol_o = solve(ode_o, alg; dt)
        @test sol_i.t ≈ sol_o.t
        @test sol_i.u ≈ sol_o.u
        @test sol_i.stats.nf == sol_o.stats.nf
        @test sol_i.stats.nf2 == sol_o.stats.nf2
        @test sol_i.stats.naccept == sol_o.stats.naccept
        @test 19 <= sol_i.stats.naccept <= 21
        @test abs(sol_i.stats.nf - 4 * sol_i.stats.naccept) < 4
    end

    @testset "RKN4" begin
        alg = RKN4()
        dt = 0.5
        # fixed time step
        sol_i = solve(ode_i, alg; dt)
        sol_o = solve(ode_o, alg; dt)
        @test sol_i.t ≈ sol_o.t
        @test sol_i.u ≈ sol_o.u
        @test sol_i.stats.nf == sol_o.stats.nf
        @test sol_i.stats.nf2 == sol_o.stats.nf2
        @test sol_i.stats.naccept == sol_o.stats.naccept
        @test 19 <= sol_i.stats.naccept <= 21
        @test abs(sol_i.stats.nf - 2 * sol_i.stats.naccept) < 4
    end
    @testset "FineRKN4" begin
        alg = FineRKN4()
        dt = 0.5
        # fixed time step
        sol_i = solve(ode_i, alg; adaptive = false, dt)
        sol_o = solve(ode_o, alg; adaptive = false, dt)
        @test sol_i.t ≈ sol_o.t
        @test sol_i.u ≈ sol_o.u
        @test sol_i.stats.nf == sol_o.stats.nf
        @test sol_i.stats.nf2 == sol_o.stats.nf2
        @test sol_i.stats.naccept == sol_o.stats.naccept
        @test 19 <= sol_i.stats.naccept <= 21
        @test abs(sol_i.stats.nf - 5 * sol_i.stats.naccept) < 4
        # adaptive time step — after unifying the per-method perform_step!s into
        # the generic Nyström loop, IIP (`@..` broadcast) and OOP (scalar) paths
        # diverge by per-step FP roundoff that compounds through the step
        # controller on every Julia version. Same family-wide behaviour as the
        # other DPRKN/ERKN methods.
        sol_i = solve(ode_i, alg)
        sol_o = solve(ode_o, alg)
        @test_broken sol_i.t ≈ sol_o.t
        @test_broken sol_i.u ≈ sol_o.u
    end

    @testset "FineRKN5" begin
        alg = FineRKN5()
        dt = 0.5
        # fixed time step
        sol_i = solve(ode_i, alg; adaptive = false, dt)
        sol_o = solve(ode_o, alg; adaptive = false, dt)
        @test sol_i.t ≈ sol_o.t
        @test sol_i.u ≈ sol_o.u
        @test sol_i.stats.nf == sol_o.stats.nf
        @test sol_i.stats.nf2 == sol_o.stats.nf2
        @test sol_i.stats.naccept == sol_o.stats.naccept
        @test 19 <= sol_i.stats.naccept <= 21
        @test abs(sol_i.stats.nf - 7 * sol_i.stats.naccept) < 4
        # adaptive time step - IIP vs OOP may diverge version-dependently
        sol_i = solve(ode_i, alg)
        sol_o = solve(ode_o, alg)
        @test_skip sol_i.t ≈ sol_o.t
        @test_skip sol_i.u ≈ sol_o.u
    end

    @testset "SharpFineRKN6" begin
        alg = SharpFineRKN6()
        dt = 0.5
        # fixed time step
        sol_i = solve(ode_i, alg; adaptive = false, dt)
        sol_o = solve(ode_o, alg; adaptive = false, dt)
        @test sol_i.t ≈ sol_o.t
        @test sol_i.u ≈ sol_o.u
        @test sol_i.stats.nf == sol_o.stats.nf
        @test sol_i.stats.nf2 == sol_o.stats.nf2
        @test sol_i.stats.naccept == sol_o.stats.naccept
        @test 19 <= sol_i.stats.naccept <= 21
        @test abs(sol_i.stats.nf - 8 * sol_i.stats.naccept) < 4
        for prob in (ode_i, ode_o)
            errors = Float64[]
            for tol in (1.0e-4, 1.0e-8)
                sol = solve(prob, alg; dt = 1.0, abstol = tol, reltol = tol)
                @test SciMLBase.successful_retcode(sol)
                @test sol.t[end] == 10.0
                if tol == 1.0e-8
                    @test sol.stats.nreject > 0
                end
                ts = range(0.0, 10.0; length = 65)
                err = maximum(ts) do t
                    theta = sqrt(15) * t / 4
                    position = exp(-t / 4) * (cos(theta) + sin(theta) / sqrt(15))
                    velocity = -4 * exp(-t / 4) * sin(theta) / sqrt(15)
                    state = sol(t)
                    max(abs(state.x[1][1] - velocity), abs(state.x[2][1] - position))
                end
                push!(errors, err)
            end
            @test errors[2] < errors[1]
            @test errors[1] < 1.0e-3
            @test errors[2] < 1.0e-6
        end
    end

    # The velocity-independent DPRKN methods no longer silently integrate this
    # velocity-dependent (`-0.5*du`) problem at order 1; they reject it at init.
    # See "velocity dependence is rejected" testset below and issue #3961.
    @testset "$(nameof(typeof(alg))) rejects velocity dependence" for alg in
        (DPRKN4(), DPRKN5(), DPRKN6(), DPRKN6FM(), DPRKN8(), DPRKN12())
        @test_throws OrdinaryDiffEqRKN.RKNVelocityDependenceError solve(
            ode_i, alg, adaptive = false, dt = 0.5
        )
        @test_throws OrdinaryDiffEqRKN.RKNVelocityDependenceError solve(
            ode_o, alg, adaptive = false, dt = 0.5
        )
    end
end

# Regression test for https://github.com/SciML/OrdinaryDiffEq.jl/issues/3961:
# velocity-independent RKN/Nyström methods used to silently integrate a velocity-dependent
# (u''=f(u,u',t)) right-hand side at order 1. They now reject it at initialization with a
# descriptive RKNVelocityDependenceError, while velocity-dependent methods keep working.
const VDErr = OrdinaryDiffEqRKN.RKNVelocityDependenceError

@testset "velocity dependence is rejected (#3961)" begin
    velocity_independent_algs = (
        DPRKN4(), DPRKN5(), DPRKN6(), DPRKN6FM(), DPRKN8(), DPRKN12(),
        ERKN4(), ERKN5(), ERKN7(),
        Nystrom4VelocityIndependent(), Nystrom5VelocityIndependent(),
        IRKN3(), IRKN4(),
    )
    velocity_dependent_algs = (Nystrom4(), FineRKN4(), FineRKN5(), SharpFineRKN6(), RKN4())

    # The probe must be a no-op for a valid (velocity-independent) u'' = -u problem:
    # every velocity-independent method still integrates the in-place vector form to Success.
    @testset "velocity-independent problem still solves (in-place): $(nameof(typeof(alg)))" for alg in
        velocity_independent_algs
        prob_iip = SecondOrderODEProblem(
            (ddu, du, u, p, t) -> (@. ddu = -u),
            [0.0, 0.0], [1.0, 0.5], (0.0, 5.0)
        )
        @test SciMLBase.successful_retcode(solve(prob_iip, alg, dt = 0.05, adaptive = false))
    end

    # Out-of-place scalar form. IRKN3 still has a pre-existing out-of-place perform_step!
    # bug (it is @test_broken out-of-place above), unrelated to the velocity probe.
    @testset "velocity-independent problem still solves (out-of-place): $(nameof(typeof(alg)))" for alg in
        filter(a -> !(a isa IRKN3), collect(velocity_independent_algs))
        prob_oop = DynamicalODEProblem(
            (v, u, p, t) -> -u, (v, u, p, t) -> v,
            1.0, 0.0, (0.0, 5.0)
        )
        @test SciMLBase.successful_retcode(solve(prob_oop, alg, dt = 0.05, adaptive = false))
    end

    # Accuracy sanity check on u(0)=0, u'(0)=1 (exact u = sin t): high-order methods must
    # stay accurate — an order-1 collapse (the #3961 symptom) would blow past this atol.
    @testset "velocity-independent accuracy: $(nameof(typeof(alg)))" for alg in
        (DPRKN6(), DPRKN8(), DPRKN12())
        prob = DynamicalODEProblem(
            (v, u, p, t) -> -u, (v, u, p, t) -> v,
            1.0, 0.0, (0.0, 5.0)
        )
        sol = solve(prob, alg, dt = 0.05, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end].x[2] ≈ sin(5.0) atol = 1.0e-6
    end

    @testset "velocity-dependent problem errors: $(nameof(typeof(alg)))" for alg in
        velocity_independent_algs
        # out-of-place, scalar: u'' = -u - 0.2u'
        prob_oop_scalar = DynamicalODEProblem(
            (v, u, p, t) -> -u - 0.2v,
            (v, u, p, t) -> v, 1.0, 0.0, (0.0, 5.0)
        )
        @test_throws VDErr solve(prob_oop_scalar, alg, dt = 0.1, adaptive = false)

        # out-of-place, vector broadcast
        prob_oop_vec = DynamicalODEProblem(
            (v, u, p, t) -> -u .- 0.2 .* v,
            (v, u, p, t) -> v, [1.0, 0.0], [0.0, 1.0], (0.0, 5.0)
        )
        @test_throws VDErr solve(prob_oop_vec, alg, dt = 0.1, adaptive = false)

        # in-place, vector broadcast
        prob_iip_vec = SecondOrderODEProblem(
            (ddu, du, u, p, t) -> (@. ddu = -u - 0.2 * du),
            [0.0, 0.0], [1.0, 1.0], (0.0, 5.0)
        )
        @test_throws VDErr solve(prob_iip_vec, alg, dt = 0.1, adaptive = false)

        # in-place, indexed access (Coriolis terms, cf. Arenstorf #1030 / Hill #1372)
        function coriolis!(ddu, du, u, p, t)
            ddu[1] = 2 * du[2] + u[1]
            ddu[2] = -2 * du[1] + u[2]
            return nothing
        end
        prob_iip_idx = SecondOrderODEProblem(coriolis!, [0.0, 0.0], [1.0, 0.5], (0.0, 3.0))
        @test_throws VDErr solve(prob_iip_idx, alg, dt = 0.05, adaptive = false)
    end

    @testset "velocity-dependent methods still accept u': $(nameof(typeof(alg)))" for alg in
        velocity_dependent_algs
        prob_iip = SecondOrderODEProblem(
            (ddu, du, u, p, t) -> (@. ddu = -u - 0.5 * du),
            [0.0], [1.0], (0.0, 5.0)
        )
        prob_oop = SecondOrderODEProblem(
            (du, u, p, t) -> -u - 0.5 * du, [0.0], [1.0], (0.0, 5.0)
        )
        sol_iip = solve(prob_iip, alg, dt = 0.05, adaptive = false)
        sol_oop = solve(prob_oop, alg, dt = 0.05, adaptive = false)
        @test SciMLBase.successful_retcode(sol_iip)
        @test SciMLBase.successful_retcode(sol_oop)
        # exact solution of u'' + 0.5u' + u = 0, u(0)=1, u'(0)=0
        w = sqrt(15) / 4
        u_exact = exp(-5.0 / 4) * (cos(w * 5.0) + (0.25 / w) * sin(w * 5.0))
        @test sol_iip.u[end].x[2][1] ≈ u_exact atol = 1.0e-2
    end
end

@testset "IRKN4 out-of-place SVector Kepler" begin
    function kepler_acc!(ddu, du, u, p, t)
        r2 = sum(u .* u)
        r3 = r2 * sqrt(r2)
        @. ddu = -u / r3
        return nothing
    end
    function kepler_acc(du, u, p, t)
        r2 = sum(u .* u)
        r3 = r2 * sqrt(r2)
        return @. -u / r3
    end
    function kepler_analytic(y0, p, t)
        return ArrayPartition(SVector(-sin(t), cos(t)), SVector(cos(t), sin(t)))
    end
    ff_kepler = DynamicalODEFunction(
        kepler_acc, (v, u, p, t) -> v; analytic = kepler_analytic
    )
    du0 = SVector(0.0, 1.0)
    u0 = SVector(1.0, 0.0)
    tspan = (0.0, 5.0)
    dt = 0.01
    prob_oop = SecondOrderODEProblem(ff_kepler, du0, u0, tspan)
    prob_iip = SecondOrderODEProblem(kepler_acc!, Vector(du0), Vector(u0), tspan)

    sol_oop = solve(prob_oop, IRKN4(), dt = dt, adaptive = false)
    sol_iip = solve(prob_iip, IRKN4(), dt = dt, adaptive = false)
    @test SciMLBase.successful_retcode(sol_oop)
    @test SciMLBase.successful_retcode(sol_iip)
    @test sol_oop.u[end].x[1] ≈ SVector(sol_iip.u[end].x[1]...) atol = 1.0e-12
    @test sol_oop.u[end].x[2] ≈ SVector(sol_iip.u[end].x[2]...) atol = 1.0e-12

    dts = 1 .// 2 .^ (9:-1:6)
    sim = test_convergence(dts, prob_oop, IRKN4())
    @test sim.𝒪est[:l2] ≈ 4 rtol = 1.0e-1
end

# After a DiscreteCallback changes p, IRKN4 must rebuild its multistep stage
# history via the one-step bootstrap; otherwise the next step is only first-order.
@testset "IRKN4 restart after derivative discontinuity" begin
    oscillator_acc!(ddu, du, u, p, t) = (ddu .= -p[1] .* u; nothing)
    oscillator_acc(du, u, p, t) = -p[1] * u

    function jump_local_error(oop, dt)
        cb = DiscreteCallback(
            (u, t, integrator) -> integrator.iter == 10,
            integrator -> (integrator.p[1] = 4.0);
            save_positions = (false, false)
        )
        if oop
            prob = SecondOrderODEProblem(
                oscillator_acc, SVector(0.0), SVector(1.0), (0.0, 5.0), [1.0]
            )
        else
            prob = SecondOrderODEProblem(
                oscillator_acc!, [0.0], [1.0], (0.0, 5.0), [1.0]
            )
        end
        integrator = init(
            prob, IRKN4();
            dt, adaptive = false, save_everystep = false, dense = false, callback = cb
        )
        for _ in 1:10
            step!(integrator)
        end
        v = integrator.u.x[1][1]
        u = integrator.u.x[2][1]
        step!(integrator)
        exact_v = v * cos(2dt) - 2u * sin(2dt)
        exact_u = u * cos(2dt) + v * sin(2dt) / 2
        return max(abs(integrator.u.x[1][1] - exact_v), abs(integrator.u.x[2][1] - exact_u))
    end

    dts = (0.01, 0.005, 0.0025)
    for oop in (true, false)
        local_errors = [jump_local_error(oop, dt) for dt in dts]
        # Order-4 local truncation is O(dt^5); the stale-history bug is O(dt).
        @test local_errors[1] / dts[1]^5 < 50
        @test local_errors[2] / dts[2]^5 < 50
        @test local_errors[3] / dts[3]^5 < 50
        ratios = local_errors[1:(end - 1)] ./ local_errors[2:end]
        @test all(r -> r > 20, ratios)  # ~2^5 when dt halves, not ~2
    end

    function global_error(dt)
        cb = DiscreteCallback(
            (u, t, integrator) -> integrator.iter == 10,
            integrator -> (integrator.p[1] = 4.0);
            save_positions = (false, false)
        )
        # Exact: u=cos(t) on [0, 10dt], then u=A cos(2(t-t*))+B sin(2(t-t*))
        # with continuity of u,u' at t*=10dt.
        tstar = 10dt
        A = cos(tstar)
        B = -sin(tstar) / 2
        tf = 30dt
        exact_u = A * cos(2(tf - tstar)) + B * sin(2(tf - tstar))
        exact_v = -2A * sin(2(tf - tstar)) + 2B * cos(2(tf - tstar))
        sol = solve(
            SecondOrderODEProblem(
                oscillator_acc!, [0.0], [1.0], (0.0, tf), [1.0]
            ),
            IRKN4();
            dt, adaptive = false, save_everystep = false, dense = false, callback = cb
        )
        return max(abs(sol.u[end].x[1][1] - exact_v), abs(sol.u[end].x[2][1] - exact_u))
    end
    global_errors = [global_error(dt) for dt in dts]
    orders = log2.(global_errors[1:(end - 1)] ./ global_errors[2:end])
    @test all(o -> o > 3.5, orders)
end
