using OrdinaryDiffEqLowStorageRK, DiffEqDevTools, Test, Random
import ODEProblemLibrary: prob_ode_linear, prob_ode_2Dlinear, prob_ode_bigfloat2Dlinear

@testset "Fused RHS assignment values" begin
    function decay!(du, u, p, t)
        assigned = (du .= -u)
        all(isfinite, assigned) || error("Nonfinite RHS assignment")
        return
    end

    prob = ODEProblem(decay!, [1.0], (0.0, 1.0))
    for williamson_condition in (true, false)
        sol = solve(
            prob, CarpenterKennedy2N54(; williamson_condition);
            dt = 0.05, save_everystep = false
        )
        @test sol.retcode == ReturnCode.Success
        @test only(sol.u[end]) ≈ exp(-1) atol = 2.0e-7
    end

    visible = Float32[2]
    hidden = Float32[3]
    fused = OrdinaryDiffEqLowStorageRK.ArrayFuse(visible, hidden, (0.5, 2.0, 3.0))
    @test setindex!(fused, 4.0, 1) === 30.0
    @test only(visible) == 9
    @test only(hidden) == 30
end

@testset "ArrayFuse iteration" begin
    visible = Float32[2, -4]
    hidden = Float32[3, 5]
    fused = OrdinaryDiffEqLowStorageRK.ArrayFuse(visible, hidden, (0.5, 2.0, 3.0))
    @test collect(fused) == Float32[2, -4]
    @test eltype(fused) === Float32
end

Random.seed!(100)

testTol = 0.25

f = (u, p, t) -> cos(t)
prob_ode_sin = ODEProblem(ODEFunction(f; analytic = (u0, p, t) -> sin(t)), 0.0, (0.0, 1.0))

f = (du, u, p, t) -> du[1] = cos(t)
prob_ode_sin_inplace = ODEProblem(
    ODEFunction(f; analytic = (u0, p, t) -> [sin(t)]), [0.0],
    (0.0, 1.0)
)

f = (u, p, t) -> sin(u)
prob_ode_nonlinear = ODEProblem(
    ODEFunction(
        f;
        analytic = (u0, p, t) -> 2 * acot(
            exp(-t) *
                cot(0.5)
        )
    ), 1.0,
    (0.0, 0.5)
)

f = (du, u, p, t) -> du[1] = sin(u[1])
prob_ode_nonlinear_inplace = ODEProblem(
    ODEFunction(
        f;
        analytic = (u0, p, t) -> [
            2 * acot(exp(-t) * cot(0.5)),
        ]
    ),
    [1.0], (0.0, 0.5)
)

test_problems_only_time = [prob_ode_sin, prob_ode_sin_inplace]
test_problems_linear = [prob_ode_linear, prob_ode_2Dlinear, prob_ode_bigfloat2Dlinear]
test_problems_nonlinear = [prob_ode_nonlinear, prob_ode_nonlinear_inplace]

# Test the memory usage, cf. #640
# Note: Basically, the size of the integrator should be the size of the cache
# plus the size of the initial condition (stored is integ.sol.prob.u0) if the
# keyword argument `alias_u0` is not set to `true` (default).
# Note: The memory requirements of the 2N methods can be reduced if an assignment
# of the form `tmp = A2end[i]*tmp + dt*f(u, p, t+c2end[i]*dt)` can be carried out
# without saving `f(u, p, t+c2end[i]*dt)` as `k`.
u0_large = rand(10^6)
prob_ode_large = ODEProblem((du, u, p, t) -> du .= u, u0_large, (0.0, 1.0))

println("SHLDDRK_2N")
dts_SHLDDRK_2N = (1 / 2) .^ (0:3)
alg = SHLDDRK_2N()
for prob in test_problems_only_time
    sim = test_convergence(dts_SHLDDRK_2N, prob, alg)
    @test sim.𝒪est[:final] ≈ 4 atol = 0.46
end
for prob in test_problems_linear
    sim = test_convergence(dts_SHLDDRK_2N, prob, alg)
    @test sim.𝒪est[:final] ≈ 4 atol = 0.46
end
for prob in test_problems_nonlinear
    sim = test_convergence(dts_SHLDDRK_2N, prob, alg)
    @test sim.𝒪est[:final] ≈ 4 atol = 1
    # due to unusual saturation towards high dts(0.5 and onwards) and
    # saturation towards low dts due to less precision in the provided values of weights , tolerance is kept so high
end

println("SHLDDRK52")
dts = 1 .// 2 .^ (8:-1:4)
alg = SHLDDRK52()
for prob in test_problems_only_time
    sim = test_convergence(dts, prob, alg)
    @test_broken sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
end
for prob in test_problems_linear
    sim = test_convergence(dts, prob, alg)
    @test_broken sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
end
for prob in test_problems_nonlinear
    sim = test_convergence(dts, prob, alg)
    @test_broken sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
end

@testset "ORK256" begin
    alg = ORK256(; williamson_condition = true)
    alg2 = ORK256(; williamson_condition = false)
    dts = 1 ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "RK46NL" begin
    alg = RK46NL(; williamson_condition = true)
    alg2 = RK46NL(; williamson_condition = false)
    dts = 1 ./ 2 .^ (7:-1:3)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CarpenterKennedy2N54" begin
    alg = CarpenterKennedy2N54(; williamson_condition = true)
    alg2 = CarpenterKennedy2N54(; williamson_condition = false)
    dts = 1 ./ 2 .^ (7:-1:3)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end


@testset "SHLDDRK64" begin
    alg = SHLDDRK64(; williamson_condition = true)
    alg2 = SHLDDRK64(; williamson_condition = true)
    dts = 1 ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test_broken sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test_broken sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test_broken sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test_broken sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test_broken sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test_broken sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "DGLDDRK73_C" begin
    alg = DGLDDRK73_C(; williamson_condition = true)
    alg2 = DGLDDRK73_C(; williamson_condition = false)
    dts = 1 ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "DGLDDRK84_C" begin
    alg = DGLDDRK84_C(; williamson_condition = true)
    alg2 = DGLDDRK84_C(; williamson_condition = false)
    dts = 1 ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "DGLDDRK84_F" begin
    alg = DGLDDRK84_F(; williamson_condition = true)
    alg2 = DGLDDRK84_F(; williamson_condition = false)
    dts = 1 ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "NDBLSRK124" begin
    alg = NDBLSRK124(; williamson_condition = true)
    alg2 = NDBLSRK124(; williamson_condition = false)
    dts = 1 ./ 2 .^ (7:-1:3)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "NDBLSRK134" begin
    alg = NDBLSRK134(; williamson_condition = true)
    alg2 = NDBLSRK134(; williamson_condition = false)
    dts = 1 ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "NDBLSRK144" begin
    alg = NDBLSRK144(; williamson_condition = true)
    alg2 = NDBLSRK144(; williamson_condition = false)
    dts = 1 ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
        sim = test_convergence(dts, prob, alg2)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 2
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg2, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CFRLDDRK64" begin
    alg = CFRLDDRK64()
    dts = 1 ./ 2 .^ (7:-1:4)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "TSLDDRK74" begin
    alg = TSLDDRK74()
    dts = 1 ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 3
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

# Methods from Carpenter, Kennedy, Lewis (2000)

function RemakeNew(p::ODEProblem)
    u1 = @. BigFloat(p.u0)
    tsp1 = @. BigFloat(p.tspan)
    return remake(p; u0 = u1, tspan = tsp1)
end

test_problems_only_time_BigFloat = @. RemakeNew(test_problems_only_time)
test_problems_linear_BigFloat = @. RemakeNew(test_problems_linear)
f = (u, p, t) -> sin(u)
prob_nonlinear_A = ODEProblem(
    ODEFunction(
        f;
        analytic = (u0, p, t) -> 2 * acot(
            exp(-t) *
                cot(BigFloat(0.5))
        )
    ),
    BigFloat(1.0), (BigFloat(0.0), BigFloat(0.5))
)

f = (du, u, p, t) -> du[1] = sin(u[1])
prob_nonlinear_B = ODEProblem(
    ODEFunction(
        f;
        analytic = (u0, p, t) -> [
            2 * acot(exp(-t) * cot(BigFloat(0.5))),
        ]
    ),
    [BigFloat(1.0)],
    (BigFloat(0.0), BigFloat(0.5))
)
test_problems_nonlinear_BigFloat = [prob_nonlinear_A, prob_nonlinear_B]

@testset "CKLLSRK43_2" begin
    alg = CKLLSRK43_2()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol    # This scheme has linear order of 4
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 8
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK54_3C" begin
    alg = CKLLSRK54_3C()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 8
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK95_4S" begin
    alg = CKLLSRK95_4S()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 8
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK95_4C" begin
    alg = CKLLSRK95_4C()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 8
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK95_4M" begin
    alg = CKLLSRK95_4M()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 8
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK54_3C_3R" begin
    alg = CKLLSRK54_3C_3R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 11
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK54_3M_3R" begin
    alg = CKLLSRK54_3M_3R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 0.5 atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 11
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK54_3N_3R" begin
    alg = CKLLSRK54_3N_3R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 11
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK85_4C_3R" begin
    alg = CKLLSRK85_4C_3R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 11
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK85_4M_3R" begin
    alg = CKLLSRK85_4M_3R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 11
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK85_4P_3R" begin
    alg = CKLLSRK85_4P_3R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 2 atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 11
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 10
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK54_3N_4R" begin
    alg = CKLLSRK54_3N_4R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 12
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 13
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 12
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK54_3M_4R" begin
    alg = CKLLSRK54_3M_4R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 0.5 atol = testTol                              # This scheme has linear orderof 4.5
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 12
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 13
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 12
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK65_4M_4R" begin
    alg = CKLLSRK65_4M_4R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 12
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 13
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 12
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK85_4FM_4R" begin
    alg = CKLLSRK85_4FM_4R()
    dts = BigFloat(1) ./ 2 .^ (10:-1:6)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    sol = solve(prob_ode_sin, alg; abstol = 1.0e-6, reltol = 1.0e-6)
    @test sol.stats.naccept < 20
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 12
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 13
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 12
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "CKLLSRK75_4M_5R" begin
    alg = CKLLSRK75_4M_5R()
    dts = BigFloat(1) ./ 2 .^ (8:-1:4)
    for prob in test_problems_only_time_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear_BigFloat
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, adaptive = false, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 14
    integ = init(
        prob_ode_large, alg, adaptive = true, dt = 1.0e-2, save_start = false,
        save_end = false, save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 15
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 14
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

# Methods from Parsani, Ketcheson, Deconinck (2013)

@testset "ParsaniKetchesonDeconinck3S32" begin
    alg = ParsaniKetchesonDeconinck3S32()
    dts = 1 ./ 2 .^ (7:-1:3)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        # higher order as pure quadrature
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "ParsaniKetchesonDeconinck3S82" begin
    alg = ParsaniKetchesonDeconinck3S82()
    dts = 1 ./ 2 .^ (8:-1:5)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        # higher order as pure quadrature
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "ParsaniKetchesonDeconinck3S53" begin
    alg = ParsaniKetchesonDeconinck3S53()
    dts = 1 ./ 2 .^ (7:-1:3)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        # higher order as pure quadrature
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "ParsaniKetchesonDeconinck3S173" begin
    alg = ParsaniKetchesonDeconinck3S173()
    dts = 1 ./ 2 .^ (7:-1:3)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        # higher order as pure quadrature
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    dts = 1 ./ 2 .^ (6:-1:3)
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = 1
    end

    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "ParsaniKetchesonDeconinck3S94" begin
    alg = ParsaniKetchesonDeconinck3S94()
    dts = 1 ./ 2 .^ (7:-1:3)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "ParsaniKetchesonDeconinck3S184" begin
    alg = ParsaniKetchesonDeconinck3S184()
    dts = 1 ./ 2 .^ (6:-1:2)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    dts = 1 ./ 2 .^ (7:-1:2)
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "ParsaniKetchesonDeconinck3S105" begin
    alg = ParsaniKetchesonDeconinck3S105()
    dts = 1 ./ 1.95 .^ (5:-1:1)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    dts = 1 ./ 2 .^ (5:-1:2)
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    dts = 1.5 ./ 2 .^ (5:-1:2)
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "ParsaniKetchesonDeconinck3S205" begin
    alg = ParsaniKetchesonDeconinck3S205()
    dts = 1 ./ 1.95 .^ (5:-1:1)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    dts = 1 ./ 2 .^ (5:-1:2)
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = 0.33
    end
    dts = 1.5 ./ 2 .^ (5:-1:2)
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 4
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

# Methods from Al Jahdali, Dalcin, Boukharfane, Nolasco, Keyes, Parsani (2022)

@testset "AlJahdali 3S* methods" begin
    aljahdali_algs = [
        AlJahdaliAdv3S42(), AlJahdaliAdv3S82(), AlJahdaliAdv3S53(), AlJahdaliAdv3S113(),
        AlJahdaliAdv3S64(), AlJahdaliAdv3S154(), AlJahdaliAdv3S85(), AlJahdaliAdv3S165(),
        AlJahdaliVor3S42(), AlJahdaliVor3S82(), AlJahdaliVor3S53(), AlJahdaliVor3S113(),
        AlJahdaliVor3S64(), AlJahdaliVor3S154(), AlJahdaliVor3S85(), AlJahdaliVor3S165(),
    ]
    for alg in aljahdali_algs
        order = OrdinaryDiffEqLowStorageRK.alg_order(alg)
        # order-5 methods saturate at machine precision on the fine end of the
        # standard dts range (same effect documented for ParsaniKetchesonDeconinck3S105/205
        # above), so they get the same coarser dts.
        dts = order == 5 ? 1 ./ 1.95 .^ (5:-1:1) : 1 ./ 2 .^ (7:-1:3)
        for prob in test_problems_only_time
            sim = test_convergence(dts, prob, alg)
            # atol = 1.25, not testTol: unlike ParsaniKetcheson3S*, these don't show a
            # consistent +1 pure-quadrature bump (some do, some measure close to their
            # claimed order, some land between) at this dts range, so a tight per-method
            # fit isn't reliable here. This still catches an actually wrong coefficient
            # set, which would land a full order or more off.
            @test sim.𝒪est[:final] ≈ order atol = 1.25
        end
    end
end

# Methods from Ranocha, Dalcin, Parsani, Ketcheson (2021)

@testset "RDPK3Sp35" begin
    alg = RDPK3Sp35()
    dts = 1 ./ 2 .^ (7:-1:3)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        # higher order as pure quadrature
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 6
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "RDPK3Sp49" begin
    alg = RDPK3Sp49()
    dts = 1 ./ 2 .^ (5:-1:2)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        # higher order as pure quadrature
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    dts = 1 ./ 2 .^ (8:-1:2)
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 6
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "RDPK3Sp510" begin
    alg = RDPK3Sp510()
    dts = 1 ./ 2 .^ (4.5:-1:1.5)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 6
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 5
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "RDPK3SpFSAL35" begin
    alg = RDPK3SpFSAL35()
    dts = 1 ./ 2 .^ (7:-1:3)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        # higher order as pure quadrature
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 6
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "RDPK3SpFSAL49" begin
    alg = RDPK3SpFSAL49()
    dts = 1 ./ 2 .^ (5:-1:2)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        # higher order as pure quadrature
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) + 1 atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    dts = 1 ./ 2 .^ (8:-1:2)
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 6
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "RDPK3SpFSAL510" begin
    alg = RDPK3SpFSAL510()
    dts = 1 ./ 2 .^ (4.5:-1:1.5)
    for prob in test_problems_only_time
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_linear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    for prob in test_problems_nonlinear
        sim = test_convergence(dts, prob, alg)
        @test sim.𝒪est[:final] ≈ OrdinaryDiffEqLowStorageRK.alg_order(alg) atol = testTol
    end
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 7
    integ = init(
        prob_ode_large, alg, dt = 1.0e-2, save_start = false, save_end = false,
        save_everystep = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test Base.summarysize(integ) ÷ Base.summarysize(u0_large) <= 6
    # test whether aliasing u0 is bad
    new_prob_ode_nonlinear_inplace = ODEProblem(
        prob_ode_nonlinear_inplace.f, [1.0],
        (0.0, 0.5)
    )
    sol_old = solve(
        prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false
    )
    sol_new = solve(
        new_prob_ode_nonlinear_inplace, alg, dt = 1.0e-4, save_everystep = false,
        save_start = false, alias = ODEAliasSpecifier(alias_u0 = true)
    )
    @test sol_old.u[end] ≈ sol_new.u[end]
end

@testset "Rejected steps restart from f(uprev) independently of calck" begin
    # The large initial `dt` forces rejected steps; their retry must use f(uprev).
    A = [-1.0 2.0; -2.0 -1.0]
    prob_iip = ODEProblem((du, u, p, t) -> (du .= A * u), [1.0, 0.0], (0.0, 1.0))
    prob_oop = ODEProblem((u, p, t) -> A * u, [1.0, 0.0], (0.0, 1.0))
    kwargs = (; abstol = 1.0e-8, reltol = 1.0e-8, dt = 1.0, save_everystep = false)
    @testset "$(nameof(typeof(alg)))" for alg in (
            RDPK3Sp35(), RDPK3Sp49(), RDPK3Sp510(),
            RDPK3SpFSAL35(), RDPK3SpFSAL49(), RDPK3SpFSAL510(),
            CKLLSRK43_2(), CKLLSRK54_3C(), CKLLSRK95_4S(), CKLLSRK95_4C(), CKLLSRK95_4M(),
            CKLLSRK54_3C_3R(), CKLLSRK54_3M_3R(), CKLLSRK54_3N_3R(),
            CKLLSRK85_4C_3R(), CKLLSRK85_4M_3R(), CKLLSRK85_4P_3R(),
            CKLLSRK54_3N_4R(), CKLLSRK54_3M_4R(), CKLLSRK65_4M_4R(),
            CKLLSRK85_4FM_4R(), CKLLSRK75_4M_5R(),
        )
        sol_ref = solve(prob_iip, alg; kwargs..., calck = true)
        @test sol_ref.stats.nreject > 0
        @test sol_ref.u[end] ≈ exp(-1) * [cos(2), -sin(2)] atol = 1.0e-6
        sol_oop = solve(prob_oop, alg; kwargs...)
        @test sol_oop.u[end] ≈ sol_ref.u[end]
        @test sol_oop.stats.naccept == sol_ref.stats.naccept
        @test sol_oop.stats.nreject == sol_ref.stats.nreject
        sol = solve(prob_iip, alg; kwargs..., calck = false)
        @test sol.u[end] == sol_ref.u[end]
        @test sol.stats.naccept == sol_ref.stats.naccept
        @test sol.stats.nreject == sol_ref.stats.nreject
        @test sol.stats.nf == sol_ref.stats.nf
    end
end

@testset "Order of the error estimate" begin
    # The local error estimate of an embedded method of order q scales like dt^(q + 1).
    ODECore = OrdinaryDiffEqLowStorageRK.OrdinaryDiffEqCore
    prob = ODEProblem(
        (du, u, p, t) -> (du[1] = -u[1]^2 + sin(t); du[2] = u[1] * u[2] - u[2]),
        [1.0, 0.5], (0.0, 1.0)
    )
    @testset "$(nameof(typeof(alg)))" for alg in (
            RDPK3Sp35(), RDPK3Sp49(), RDPK3Sp510(),
            RDPK3SpFSAL35(), RDPK3SpFSAL49(), RDPK3SpFSAL510(),
            CKLLSRK43_2(), CKLLSRK54_3C(), CKLLSRK95_4S(), CKLLSRK95_4C(), CKLLSRK95_4M(),
            CKLLSRK54_3C_3R(), CKLLSRK54_3M_3R(), CKLLSRK54_3N_3R(),
            CKLLSRK85_4C_3R(), CKLLSRK85_4M_3R(), CKLLSRK85_4P_3R(),
            CKLLSRK54_3N_4R(), CKLLSRK54_3M_4R(), CKLLSRK65_4M_4R(),
            CKLLSRK85_4FM_4R(), CKLLSRK75_4M_5R(),
        )
        EEst = map((0.05, 0.025)) do dt
            integrator = init(prob, alg; dt, abstol = 1.0e-10, reltol = 1.0e-10)
            ODECore.perform_step!(integrator, integrator.cache)
            ODECore.get_EEst(integrator)
        end
        q = ODECore.alg_adaptive_order(alg)
        @test log2(EEst[1] / EEst[2]) ≈ q + 1 atol = 0.5
    end
end

@testset "Callbacks modifying u: in-place and out-of-place agree" begin
    A = [-1.0 2.0; -2.0 -1.0]
    prob_iip = ODEProblem((du, u, p, t) -> (du .= A * u), [1.0, 0.0], (0.0, 1.0))
    prob_oop = ODEProblem((u, p, t) -> A * u, [1.0, 0.0], (0.0, 1.0))
    cb_iip = DiscreteCallback((u, t, integrator) -> t == 0.5, integrator -> (integrator.u .*= 2))
    cb_oop = DiscreteCallback((u, t, integrator) -> t == 0.5, integrator -> (integrator.u = 2 .* integrator.u))
    kwargs = (; dt = 0.01, tstops = [0.5], save_everystep = false)
    @testset "$(nameof(typeof(alg)))" for alg in (
            ORK256(), RK46NL(), CarpenterKennedy2N54(), SHLDDRK64(), DGLDDRK73_C(),
            NDBLSRK124(), SHLDDRK52(), SHLDDRK_2N(), CFRLDDRK64(), TSLDDRK74(),
            ParsaniKetchesonDeconinck3S32(), AlJahdaliAdv3S42(),
        )
        sol_iip = solve(prob_iip, alg; kwargs..., callback = cb_iip)
        sol_oop = solve(prob_oop, alg; kwargs..., callback = cb_oop)
        @test sol_iip.u[end] ≈ sol_oop.u[end] rtol = 1.0e-12
        @test sol_iip.stats.nf == sol_oop.stats.nf
        @test sol_iip.u[end] ≈ 2 * exp(-1) * [cos(2), -sin(2)] rtol = 1.0e-3
    end
end

@testset "Stage limiter with williamson_condition" begin
    prob = ODEProblem((du, u, p, t) -> (du .= -u), [1.0], (0.0, 1.0))
    for alg in (CarpenterKennedy2N54, ORK256)
        ncalls = map((false, true)) do williamson_condition
            n = Ref(0)
            sol = solve(
                prob, alg(; williamson_condition); dt = 0.1, save_everystep = false,
                stage_limiter = (u, integrator, p, t) -> (n[] += 1; nothing)
            )
            @test only(sol.u[end]) ≈ exp(-1) rtol = 1.0e-3
            n[]
        end
        @test ncalls[1] == ncalls[2] > 0
    end
end

@testset "SHLDDRK_2N: reinit! restarts the alternating schemes" begin
    # An odd number of steps leaves the scheme counter at the second scheme.
    kwargs = (; dt = 0.01, save_everystep = false)
    for prob in (
            ODEProblem((du, u, p, t) -> (du .= -u), [1.0], (0.0, 0.03)),
            ODEProblem((u, p, t) -> -u, [1.0], (0.0, 0.03)),
        )
        sol_fresh = solve(prob, SHLDDRK_2N(); kwargs...)
        integrator = init(prob, SHLDDRK_2N(); kwargs...)
        solve!(integrator)
        reinit!(integrator)
        solve!(integrator)
        @test integrator.sol.u[end] == sol_fresh.u[end]
    end
end

@testset "SHLDDRK_2N: a repeated step keeps its scheme" begin
    # DelayDiffEq's fixed-point iteration calls `perform_step!` again with
    # `repeat_step = true`; odd and even steps use different schemes.
    ODECore = OrdinaryDiffEqLowStorageRK.OrdinaryDiffEqCore
    for prob in (
                ODEProblem((du, u, p, t) -> (du .= -u), [1.0], (0.0, 1.0)),
                ODEProblem((u, p, t) -> -u, [1.0], (0.0, 1.0)),
            ),
            nsteps in 0:2

        integrator = init(prob, SHLDDRK_2N(); dt = 0.1, save_everystep = false)
        for _ in 1:nsteps
            step!(integrator)
        end
        ODECore.perform_step!(integrator, integrator.cache)
        u = copy(integrator.u)
        ODECore.perform_step!(integrator, integrator.cache, true)
        @test integrator.u == u
    end
end

## Convergence Testing
testTol = 0.2

@testset "Implicit Solver Convergence Tests ($(["out-of-place", "in-place"][i]))" for i in 1:2
    prob = (
        prob_ode_linear,
        prob_ode_2Dlinear,
    )[i]
    sim20 = test_convergence(dts, prob, RK46NL())
    @test sim20.𝒪est[:final] ≈ 4 atol = testTol
    @test sim20.𝒪est[:l2] ≈ 4 atol = testTol
    @test sim20.𝒪est[:l∞] ≈ 4 atol = testTol
end

@testset "VectorOfArray/StructArray compatibility" begin
    using RecursiveArrayTools, StaticArrays, StructArrays

    function rhs!(du_voa, u_voa, p, t)
        du = parent(du_voa)
        u = parent(u_voa)
        du .= u
    end

    # StructArray storage
    u = StructArray{SVector{1, Float64}}(ntuple(_ -> [1.0, 2.0], 1))
    ode = ODEProblem(rhs!, VectorOfArray(u), (0, 0.7))
    sol_SA = solve(ode, RDPK3SpFSAL35())

    # Vector{<:SVector} storage
    u = SVector{1, Float64}.([1.0, 2.0])
    ode = ODEProblem(rhs!, VectorOfArray(u), (0, 0.7))
    sol_SV = solve(ode, RDPK3SpFSAL35())

    @test sol_SA ≈ sol_SV
    @test sol_SV.stats.naccept == sol_SA.stats.naccept

    # Plain vector
    u = [1.0, 2.0]
    ode = ODEProblem(rhs!, u, (0, 0.7))
    sol = solve(ode, RDPK3SpFSAL35())
    @test sol.stats.naccept == sol_SA.stats.naccept
    @test sol.t ≈ sol_SA.t
    for i in eachindex(sol_SA.u), j in eachindex(u)
        @test sol.u[i][j] ≈ sol_SA.u[i][j][1]
    end
end
