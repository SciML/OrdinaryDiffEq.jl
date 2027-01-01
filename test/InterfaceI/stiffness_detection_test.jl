using OrdinaryDiffEq, Test, ADTypes
using OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqSDIRK, OrdinaryDiffEqStabilizedRK
using OrdinaryDiffEqExplicitRK
import OrdinaryDiffEqExplicitTableaus
import ODEProblemLibrary: prob_ode_vanderpol
import ForwardDiff
using ForwardDiff: Dual, Tag
using LinearAlgebra: mul!
import OrdinaryDiffEqCore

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

# Large dual seeds do not cause switches to the stiff solver (#4776)
@testset "Stiffness detection with large dual seeds" begin
    stiffalg = Rosenbrock23(autodiff = AutoFiniteDiff())
    algs = (
        AutoTsit5(stiffalg), AutoDP5(stiffalg), AutoVern6(stiffalg),
        AutoVern7(stiffalg), AutoVern8(stiffalg), AutoVern9(stiffalg),
        # FSAL (`DormandPrince`) and non-FSAL tableau (#4995)
        OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(), stiffalg),
        OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Verner7()), stiffalg),
    )
    seed = 1.0e3
    k1 = Dual{typeof(Tag(identity, Float64))}(0.25, seed)
    k2 = Dual{typeof(Tag(abs, typeof(k1)))}(k1, Dual{typeof(Tag(identity, Float64))}(seed, seed))
    # `|p| = 0.25` for real and complex `p`; `[one(p), zero(p)]` also covers #4878
    for k in (k1, k2), p in (k, complex(0.6, 0.8) * k), u0 in ([one(p)], [one(p), zero(p)])
        prob_iip = ODEProblem((du, u, p, t) -> (du .= -p .* u), u0, (0.0, 40.0), p)
        prob_oop = ODEProblem((u, p, t) -> -p .* u, u0, (0.0, 40.0), p)
        for prob in (prob_iip, prob_oop)
            for alg in algs
                sol = solve(prob, alg; abstol = 1.0e-12, reltol = 1.0e-8)
                @test SciMLBase.successful_retcode(sol)
                @test all(==(1), sol.alg_choice)
            end

            # The default solver switches via its own logic and does not record `maxeig`
            sol = solve(prob; abstol = 1.0e-12, reltol = 1.0e-8)
            @test SciMLBase.successful_retcode(sol)
            @test allequal(sol.alg_choice)
        end
    end
end

# The value and each partial of a dual number are separate components of the sensitivity system
@testset "Stiffness estimate of dual numbers" begin
    D1(v, p...) = Dual{typeof(Tag(identity, Float64))}(v, p...)
    D2(v, p...) = Dual{typeof(Tag(abs, typeof(D1(0.0, 0.0))))}(v, p...)
    z1 = [D1(0.0, 0.0)]
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D1(1.0, 1.0e3)], z1, [D1(4.0, 1.0)], z1) == 1.0e3
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D1(1.0, 1.0)], z1, [D1(4.0, 1.0e3)], z1) == 0.25
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D1(0.0, 1.0e3)], z1, [D1(0.0, 4.0)], z1) == 250
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D1(1.0, 1.0e3)], z1, [D1(0.0, 4.0)], z1) == Inf
    @test OrdinaryDiffEqCore.eigen_est_from_stages(z1, z1, z1, z1) === 0.0
    # Only `g` is dual
    @test OrdinaryDiffEqCore.eigen_est_from_stages([0.0], [0.0], [D1(0.0, 4.0)], z1) == 0
    # Identical values, moving partials
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D1(1.0, 1.0)], [D1(1.0, 2.0)], [D1(1.0, 1.0)], [D1(1.0, 2.0)]) == 1
    # All differences are resolved
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D1(0.0, 1.0)], [D1(0.0, 1.0 + 16eps())], [D1(0.0, 1.0)], [D1(0.0, 2.0)]) == 16eps()
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D1(1.0, 1.0)], [D1(nextfloat(1.0), 1.0)], [D1(1.0, 1.0)], [D1(2.0, 1.0)]) == eps(1.0)
    # Partials of exact numbers
    R1(v, p...) = Dual{typeof(Tag(identity, Rational{Int}))}(v, p...)
    @test OrdinaryDiffEqCore.eigen_est_from_stages([R1(0 // 1, 1 // 1)], [R1(0 // 1, 0 // 1)], [R1(0 // 1, 4 // 1)], [R1(0 // 1, 0 // 1)]) == 1 // 4
    z = zero(D1(0.0, 0.0))
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D1(1.0, 0.0), D1(0.0, 1.0e3)], [z, z], [D1(4.0, 0.0), D1(0.0, 1.0)], [z, z]) == 1.0e3
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D1(1.0, 2.0), D1(0.0, 0.0)], [z, z], [D1(4.0, 1.0), D1(0.0, 0.0)], [z, z]) == 2
    c1 = complex.(z1)
    @test OrdinaryDiffEqCore.eigen_est_from_stages([complex(D1(0.0, 600.0), D1(0.0, 800.0))], c1, [complex(D1(0.0, 4.0))], c1) == 250
    # Nested dual numbers: all layers
    z2 = [D2(D1(0.0, 0.0), D1(0.0, 0.0))]
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D2(D1(0.0, 3.0), D1(5.0, 1.0e3))], z2, [D2(D1(0.0, 1.0), D1(1.0, 1.0))], z2) == 1.0e3
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D2(D1(2.0, 0.0), D1(0.0, 0.0))], z2, [D2(D1(1.0, 0.0), D1(0.0, 0.0))], z2) == 2
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D2(D1(0.0, 3.0), D1(0.0, 0.0))], z2, [D2(D1(0.0, 1.0), D1(0.0, 0.0))], z2) == 3
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D2(D1(0.0, 0.0), D1(5.0, 0.0))], z2, [D2(D1(0.0, 0.0), D1(1.0, 0.0))], z2) == 5
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D2(D1(0.0, 0.0), D1(0.0, 7.0))], z2, [D2(D1(0.0, 0.0), D1(0.0, 1.0))], z2) == 7
    # Layers are matched by their tags
    @test OrdinaryDiffEqCore.eigen_est_from_stages([D2(D1(0.0, 0.0), D1(0.0, 7.0))], z1, [D2(D1(0.0, 0.0), D1(0.0, 1.0))], z1) == 7
end

# With dual numbers, the stiffness estimate equals that of the forward sensitivity system written
# out by hand
@testset "Stiffness estimate of the hand-written sensitivity system" begin
    algs = (
        Tsit5(), DP5(), Vern6(), Vern7(), Vern8(), Vern9(),
        # FSAL (`DormandPrince`) and non-FSAL tableau
        ExplicitRK(), ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Verner7()),
    )
    function eigen_ests(prob, alg; dt)
        ests = Float64[]
        cb = DiscreteCallback(
            (u, t, integrator) -> true,
            integrator -> (push!(ests, integrator.eigen_est); u_modified!(integrator, false));
            save_positions = (false, false)
        )
        solve(prob, OrdinaryDiffEqCore.AutoAlgSwitch(alg, alg); dt, adaptive = false, callback = cb)
        return ests
    end
    # The last two stages of the methods are close, so the differences of their values include
    # rounding errors. With these step sizes and time spans, a different rounding of `f`
    # changes the estimates by less than 1e-6.
    agree(a, b) = length(a) == length(b) && all(isapprox.(a, b; rtol = 1.0e-4))
    T = typeof(Tag(identity, Float64))

    # `u' = -p u` with seed `c`: `S' = -p S - c u`
    for c in (1.0, 1.0e3)
        p = Dual{T}(0.25, c)
        dual_iip = ODEProblem((du, u, p, t) -> (du .= -p .* u), [one(p)], (0.0, 8.0), p)
        dual_oop = ODEProblem((u, p, t) -> -p .* u, [one(p)], (0.0, 8.0), p)
        function f!(dz, z, p, t)
            dz[1] = -p * z[1]
            dz[2] = -p * z[2] - c * z[1]
            return nothing
        end
        f(z, p, t) = [-p * z[1], -p * z[2] - c * z[1]]
        prob_iip = ODEProblem(f!, [1.0, 0.0], (0.0, 8.0), 0.25)
        prob_oop = ODEProblem(f, [1.0, 0.0], (0.0, 8.0), 0.25)
        for alg in algs, (dual, prob) in ((dual_iip, prob_iip), (dual_oop, prob_oop))
            @test agree(eigen_ests(dual, alg; dt = 0.5), eigen_ests(prob, alg; dt = 0.5))
        end
    end

    # `u' = a (u - reverse(u))` at a primal equilibrium, perturbed by the seeds of `u0`
    δ = Dual{T}(0.0, 1.0)
    dual_iip = ODEProblem((du, u, a, t) -> (du .= a .* (u .- reverse(u))), [1 + δ, 1 - δ], (0.0, 0.01), -500.0)
    dual_oop = ODEProblem((u, a, t) -> a .* (u .- reverse(u)), [1 + δ, 1 - δ], (0.0, 0.01), -500.0)
    function g!(dz, z, a, t)
        dz[1] = a * (z[1] - z[2])
        dz[2] = a * (z[2] - z[1])
        dz[3] = a * (z[3] - z[4])
        dz[4] = a * (z[4] - z[3])
        return nothing
    end
    g(z, a, t) = [a * (z[1] - z[2]), a * (z[2] - z[1]), a * (z[3] - z[4]), a * (z[4] - z[3])]
    prob_iip = ODEProblem(g!, [1.0, 1.0, 1.0, -1.0], (0.0, 0.01), -500.0)
    prob_oop = ODEProblem(g, [1.0, 1.0, 1.0, -1.0], (0.0, 0.01), -500.0)
    for alg in algs, (dual, prob) in ((dual_iip, prob_iip), (dual_oop, prob_oop))
        ests = eigen_ests(dual, alg; dt = 1.0e-3)
        @test all(≈(1000), ests)
        @test agree(ests, eigen_ests(prob, alg; dt = 1.0e-3))
    end
end

# All differences of primal values are resolved, also for exact numbers
@testset "Stiffness estimate of primal values" begin
    @test OrdinaryDiffEqCore.eigen_est_from_stages([1.0], [nextfloat(1.0)], [1.0], [2.0]) == eps(1.0)
    ϵ = eps(1.0f0)
    @test OrdinaryDiffEqCore.eigen_est_from_stages([1.0f0 + 64ϵ], [1.0f0], [ϵ], [0.0f0]) === 64.0f0
    @test OrdinaryDiffEqCore.eigen_est_from_stages([1], [0], [4], [0]) == 0.25
    @test OrdinaryDiffEqCore.eigen_est_from_stages([1 // 1], [0 // 1], [4 // 1], [0 // 1]) == 1 // 4
    @test OrdinaryDiffEqCore.eigen_est_from_stages(Any[1.0], Any[0.0], Any[4.0], Any[0.0]) == 0.25
    @test OrdinaryDiffEqCore.eigen_est_from_stages(Any[], Any[], Any[], Any[]) === false

    # The stages are not modified, and a changed stage changes the estimate
    stages = ([1.0, 2.0], [0.0, 0.0], [4.0, 4.0], [0.0, 0.0])
    stages_copy = deepcopy(stages)
    @test OrdinaryDiffEqCore.eigen_est_from_stages(stages...) == 0.5
    @test OrdinaryDiffEqCore.eigen_est_from_stages(stages...) == 0.5
    @test stages == stages_copy
    stages[1][1] = 8.0
    @test OrdinaryDiffEqCore.eigen_est_from_stages(stages...) == 2.0

    # Implicit methods do not support rational numbers
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(DP5(), DP5())
    u0, tspan = [big(1) // 1], (big(0) // 1, big(1) // 1)
    prob_iip = ODEProblem((du, u, p, t) -> (du .= -2 .* u), u0, tspan)
    prob_oop = ODEProblem((u, p, t) -> -2 .* u, u0, tspan)
    for prob in (prob_iip, prob_oop)
        sol = solve(prob, alg; dt = big(1) // 8, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end][1] ≈ exp(-2) atol = 1.0e-6
        @test sol.stats.maxeig == 2
    end
end

# At a primal equilibrium, only the partials carry stage differences. The fast mode of
# `x' = a (x - y)`, `y' = a (y - x)` (eigenvalue `2a`) is excited by the partials only.
@testset "Stiffness detection at a primal equilibrium" begin
    # The second-order `Rosenbrock23` needs too many steps for the tolerances below
    stiffalg = Rodas5P(autodiff = AutoFiniteDiff())
    algs = (
        AutoTsit5(stiffalg), AutoDP5(stiffalg), AutoVern6(stiffalg),
        AutoVern7(stiffalg), AutoVern8(stiffalg), AutoVern9(stiffalg),
        OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(), stiffalg),
        OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Verner7()), stiffalg),
    )
    δ = Dual{typeof(Tag(identity, Float64))}(0.0, 1.0)
    u0 = [1 + δ, 1 - δ]
    # With a decoupled component `z' = -z`, whose primal stage values differ
    u0_z = [u0; one(δ)]
    function f_z!(du, u, a, t)
        du[1] = a * (u[1] - u[2])
        du[2] = a * (u[2] - u[1])
        du[3] = -u[3]
        return nothing
    end
    f_z(u, a, t) = [a * (u[1] - u[2]), a * (u[2] - u[1]), -u[3]]
    for a in (-500.0, -0.5)
        prob_iip = ODEProblem((du, u, a, t) -> (du .= a .* (u .- reverse(u))), u0, (0.0, 10.0), a)
        prob_oop = ODEProblem((u, a, t) -> a .* (u .- reverse(u)), u0, (0.0, 10.0), a)
        prob_z_iip = ODEProblem(f_z!, u0_z, (0.0, 10.0), a)
        prob_z_oop = ODEProblem(f_z, u0_z, (0.0, 10.0), a)
        for prob in (prob_iip, prob_oop, prob_z_iip, prob_z_oop), alg in algs
            sol = solve(prob, alg; abstol = 1.0e-10, reltol = 1.0e-8, maxiters = 1000)
            @test SciMLBase.successful_retcode(sol)
            @test sol.stats.maxeig ≈ 2 * abs(a) rtol = 1.0e-2
            @test any(==(2), sol.alg_choice) == (a == -500)
        end
    end

    # Two modes with eigenvalues `-1` and `-1000`, each excited by the seeds of one of two
    # nested tags. The system `u' = [-500.5 499.5; 499.5 -500.5] u` is written in terms of its
    # modes: rounding errors of the matrix product can change the derivative of the slow mode
    # between stages with identical values, which gives an infinite estimate.
    function f_modes!(du, u, p, t)
        slow = -(u[1] + u[2]) / 2
        fast = -500 * (u[1] - u[2])
        du[1] = slow + fast
        du[2] = slow - fast
        return nothing
    end
    f_modes(u, p, t) = (du = similar(u); f_modes!(du, u, p, t); du)
    TI = typeof(Tag(identity, Float64))
    TO = typeof(Tag(abs, Dual{TI, Float64, 1}))
    for (inner, outer) in (([1.0, 1.0], [1.0, -1.0]), ([1.0, -1.0], [1.0, 1.0]))
        u0_modes = [Dual{TO}(Dual{TI}(0.0, inner[i]), Dual{TI}(outer[i], 0.0)) for i in 1:2]
        prob_iip = ODEProblem(f_modes!, u0_modes, (0.0, 10.0))
        prob_oop = ODEProblem(f_modes, u0_modes, (0.0, 10.0))
        for prob in (prob_iip, prob_oop), alg in algs
            sol = solve(prob, alg; abstol = 1.0e-10, reltol = 1.0e-8, maxiters = 1000)
            @test SciMLBase.successful_retcode(sol)
            @test sol.stats.maxeig ≈ 1000 rtol = 1.0e-2
            @test any(==(2), sol.alg_choice)
        end
    end

    # `x' = -x`, `y' = p x^16 - y` with `p = 0`: the partials of the primal equilibrium `y = 0`
    # are forced by `x`
    p = Dual{typeof(Tag(identity, Float64))}(0.0, 1.0e-5)
    function f_x16!(du, u, p, t)
        du[1] = -u[1]
        du[2] = p * u[1]^16 - u[2]
        return nothing
    end
    f_x16(u, p, t) = [-u[1], p * u[1]^16 - u[2]]
    u0_x16 = [one(p), zero(p)]
    prob_iip = ODEProblem(f_x16!, u0_x16, (0.0, 40.0), p)
    prob_oop = ODEProblem(f_x16, u0_x16, (0.0, 40.0), p)
    for prob in (prob_iip, prob_oop), alg in algs
        sol = solve(prob, alg; abstol = 1.0e-9, reltol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        @test all(==(1), sol.alg_choice)
    end

    # Primal value at rest, slowly varying partials: `x' = -(x - θ) / 4` with `x(0) = 1 = θ`
    θ = Dual{typeof(Tag(identity, Float64))}(1.0, 1.0)
    u0_θ = [one(θ)]
    prob_iip = ODEProblem((du, u, θ, t) -> (du .= -(u .- θ) ./ 4), u0_θ, (0.0, 40.0), θ)
    prob_oop = ODEProblem((u, θ, t) -> -(u .- θ) ./ 4, u0_θ, (0.0, 40.0), θ)
    for prob in (prob_iip, prob_oop), alg in algs
        sol = solve(prob, alg; abstol = 1.0e-12, reltol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.maxeig ≈ 0.25 rtol = 1.0e-2
        @test all(==(1), sol.alg_choice)
    end
end

# `internalnorm` measures errors, so it does not affect the estimate of the eigenvalue
@testset "Custom internalnorm does not scale the stiffness estimate" begin
    stiffalg = Rosenbrock23(autodiff = AutoFiniteDiff())
    algs = (
        AutoTsit5(stiffalg), AutoDP5(stiffalg), AutoVern6(stiffalg),
        AutoVern7(stiffalg), AutoVern8(stiffalg), AutoVern9(stiffalg),
        OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(), stiffalg),
        OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Verner7()), stiffalg),
    )
    internalnorm(u, t) = 1.0e4 * OrdinaryDiffEqCore.ODE_DEFAULT_NORM(u, t)
    x = Dual{typeof(Tag(identity, Float64))}(1.0, 1.0e3)
    for u0 in ([1.0], [x]), alg in algs
        prob_iip = ODEProblem((du, u, p, t) -> (du .= -u ./ 4), u0, (0.0, 20.0))
        prob_oop = ODEProblem((u, p, t) -> -u ./ 4, u0, (0.0, 20.0))
        for prob in (prob_iip, prob_oop)
            # The eigenvalue is `-1/4`
            integrator = init(prob, alg; dt = 0.5, adaptive = false, internalnorm)
            step!(integrator)
            @test integrator.eigen_est ≈ 0.25
            sol = solve!(integrator)
            @test sol.stats.maxeig ≈ 0.25
            @test all(==(1), sol.alg_choice)
        end
    end
end

# Components with identical stage values must not give `0/0 = NaN`, which is treated as stiff (#4878)
@testset "Stiffness detection skips components with identical stage values" begin
    @test OrdinaryDiffEqCore.eigen_est_from_stages([1.0, 0.0], zeros(2), [4.0, 0.0], zeros(2)) == 0.25
    @test OrdinaryDiffEqCore.eigen_est_from_stages([1.0, 1.0], zeros(2), [4.0, 0.0], zeros(2)) == Inf
    x = Dual{typeof(Tag(identity, Float64))}(1.0, 1.0)
    z = [zero(complex(x))]
    est = OrdinaryDiffEqCore.eigen_est_from_stages([complex(0.6x, 0.8x)], z, [complex(4x)], z)
    @test est isa Float64
    @test est ≈ 0.25

    # ForwardDiff does not support complex in-place problems
    stiffalg = Rosenbrock23(autodiff = AutoFiniteDiff())
    algs = (
        AutoTsit5(stiffalg), AutoDP5(stiffalg), AutoVern6(stiffalg),
        AutoVern7(stiffalg), AutoVern8(stiffalg), AutoVern9(stiffalg),
        # FSAL (`DormandPrince`) and non-FSAL tableau (#4995)
        OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(), stiffalg),
        OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Verner7()), stiffalg),
    )
    # `u' = A u` with dominant eigenvalue `λ`
    linear_problems(λ) = (
        ([λ 0; 0 λ], [1, 0]), # identically zero component
        ([λ 0; 0 0], [1, 5]), # component in steady state
        ([-0.1 0; 0.1 λ], [0, 1]), # empty depot compartment
    )
    for λ in (-0.25, complex(-0.15, 0.2)), (A, u0) in linear_problems(λ)
        u0 = convert(Vector{eltype(A)}, u0)
        prob_iip = ODEProblem((du, u, A, t) -> mul!(du, A, u), u0, (0.0, 40.0), A)
        prob_oop = ODEProblem((u, A, t) -> A * u, u0, (0.0, 40.0), A)
        for prob in (prob_iip, prob_oop)
            for alg in algs
                sol = solve(prob, alg; abstol = 1.0e-12, reltol = 1.0e-8)
                @test SciMLBase.successful_retcode(sol)
                @test sol.stats.maxeig ≈ 0.25 rtol = 1.0e-2
                @test all(==(1), sol.alg_choice)
            end

            sol = solve(prob; abstol = 1.0e-12, reltol = 1.0e-8)
            @test SciMLBase.successful_retcode(sol)
            @test allequal(sol.alg_choice)
        end
    end
end

# A user-supplied estimate can be assigned to `integrator.eigen_est` if `t` is a dual number
@testset "Callback for eigen_est with dual time" begin
    alg = ROCK2(eigen_est = integrator -> integrator.eigen_est = inv(integrator.dt))
    f_iip(du, u, p, t) = (du .= -u)
    f_oop(u, p, t) = -u
    for f in (f_iip, f_oop)
        function endpoint(T)
            prob = ODEProblem(f, [one(T)], (zero(T), T))
            return solve(prob, alg; dt = T / 100, adaptive = false).u[end][1]
        end
        @test ForwardDiff.derivative(endpoint, 1.0) ≈ -exp(-1) rtol = 1.0e-3
    end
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
    for prob in (prob_iip, prob_oop)
        sol = solve(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.maxeig ≈ 0.25 rtol = 1.0e-2
        @test all(==(1), sol.alg_choice)
    end
end
