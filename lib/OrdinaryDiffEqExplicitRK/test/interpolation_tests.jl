using OrdinaryDiffEqExplicitRK
using OrdinaryDiffEqExplicitRK: constructTsit5ExplicitRK, constructDormandPrince,
    ExplicitRKConstantCache
using OrdinaryDiffEqCore
using DiffEqBase
using ForwardDiff
using Test
import SciMLBase
import JLArrays

# ============================================================================
# Test Problems
# ============================================================================

f_linear(u, p, t) = 1.01 * u
prob_ode_linear = ODEProblem(
    ODEFunction(f_linear; analytic = (u0, p, t) -> u0 * exp(1.01t)),
    1 / 2, (0.0, 1.0)
)

function f_2Dlinear!(du, u, p, t)
    du[1] = 1.01 * u[1]
    du[2] = 1.01 * u[2]
    return
end
prob_ode_2Dlinear = ODEProblem(
    ODEFunction(f_2Dlinear!; analytic = (u0, p, t) -> u0 .* exp(1.01t)),
    [1 / 2, 1 / 2], (0.0, 1.0)
)

# ============================================================================
# Basic Solve Tests
# ============================================================================

@testset "Basic Solve" begin
    for tableau_fn in [constructTsit5ExplicitRK, constructDormandPrince]
        sol = solve(prob_ode_linear, ExplicitRK(tableau = tableau_fn()))
        @test length(sol.t) < 20
        @test SciMLBase.successful_retcode(sol)

        sol = solve(prob_ode_2Dlinear, ExplicitRK(tableau = tableau_fn()))
        @test length(sol.t) < 20
        @test SciMLBase.successful_retcode(sol)
    end
end

@testset "Tsit5 tableau weights and convergence order (#5132)" begin
    # u(t) = 1 / (1 + 9exp(-t))
    f_logistic(u, p, t) = u * (1 - u)
    for T in (Float64, BigFloat)
        tab = constructTsit5ExplicitRK(T)
        tol = T === Float64 ? 1.0e-14 : 1.0e-70
        # FSAL: the solution is advanced with the last row of A
        @test tab.α == tab.A[end, :]
        @test maximum(abs, vec(sum(tab.A; dims = 2)) .- tab.c) < tol
        @test abs(sum(tab.α) - 1) < tol
        @test abs(sum(tab.αEEst) - 1) < tol
        # the interpolant at θ = 1 is the step that was taken
        @test maximum(abs, vec(sum(tab.B_interp; dims = 2)) .- tab.α) < 1.0e-14

        prob = ODEProblem(f_logistic, T(1) / 10, (T(0), T(1)))
        exact = 1 / (1 + 9exp(-big(1)))
        errs = [
            abs(
                solve(
                    prob, ExplicitRK(tableau = tab); dt = T(1) / n, adaptive = false
                ).u[end] - exact
            ) for n in (8, 16, 32, 64)
        ]
        orders = Float64.(log2.(errs[1:(end - 1)] ./ errs[2:end]))
        @test all(>(4.7), orders)
    end
end

@testset "Tsit5 tableau from exact coefficients (#5134)" begin
    # The generic method rounds the exact coefficients to the same values as the
    # compiled Float32/Float64 literals.
    for T in (Float32, Float64)
        tab = constructTsit5ExplicitRK(T)
        generic = constructTsit5ExplicitRK(T, T)
        @test generic.A == tab.A
        @test generic.c == tab.c
        @test generic.α == tab.α
        @test generic.αEEst == tab.αEEst
        # αEEst = b + btilde, and b₇ = 0, so αEEst₇ = btilde₇ = 1/66
        @test tab.αEEst[end] == T(1 // 66)
    end
    # Above 256 bits the coefficients keep the accuracy of their decimal literals.
    setprecision(BigFloat, 512) do
        tab = constructTsit5ExplicitRK(BigFloat)
        @test maximum(abs, vec(sum(tab.A; dims = 2)) .- tab.c) < 1.0e-80
        @test abs(sum(tab.α) - 1) < 1.0e-80
    end
end

@testset "Tsit5 tableau stiffness estimate, out-of-place (#5134)" begin
    # With the FSAL weights the step result equals the last stage state, so the
    # estimate must use the states of the last two stages (as in-place does).
    tsit5 = ExplicitRK(tableau = constructTsit5ExplicitRK())
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(tsit5, ExplicitRK())
    f_time(u, p, t) = t^4
    f_decay(u, p, t) = -u
    function f_time!(du, u, p, t)
        du[1] = t^4
        return nothing
    end
    function f_decay!(du, u, p, t)
        du[1] = -u[1]
        return nothing
    end
    for (f, u0, expected) in (
            (f_time, 0.0, 0.0), (f_time!, [0.0], 0.0),
            (f_decay, 1.0, 1.0), (f_decay!, [1.0], 1.0),
        )
        integ = init(
            ODEProblem(f, u0, (0.0, 1.0)), alg; dt = 1 / 16, adaptive = false
        )
        step!(integ)
        @test integ.eigen_est ≈ expected atol = 1.0e-8
    end
    sol = solve(ODEProblem(f_time, 0.0, (0.0, 1.0)), alg; dt = 1 / 16, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    @test all(==(1), sol.alg_choice)
    @test sol.u[end] ≈ 1 / 5

    # Vector state: the quotient is componentwise, so two equal components give
    # the decay rate (not half of it) and the solver switches branch.
    for λ in (48, 64)
        prob = ODEProblem((u, p, t) -> -λ .* u, [1.0, 1.0], (0.0, 1.0))
        integ = init(prob, alg; dt = 1 / 16, adaptive = false)
        step!(integ)
        @test integ.eigen_est ≈ λ
        sol = solve(prob, alg; dt = 1 / 16, adaptive = false)
        @test 2 in sol.alg_choice
    end
    # A stationary component contributes zero instead of 0/0.
    prob = ODEProblem(f_decay, [1.0, 0.0], (0.0, 1.0))
    integ = init(prob, alg; dt = 1 / 16, adaptive = false)
    step!(integ)
    @test integ.eigen_est ≈ 1
    sol = solve(prob, alg; dt = 1 / 16, adaptive = false)
    @test all(==(1), sol.alg_choice)
end

@testset "A small independent fast mode still triggers switching (#5134)" begin
    # The slow component dominates both differences in the infinity norm.
    # The fast component has the same slope across the step and between stages.
    function diagonal(u, λ, t)
        return [-u[1], -λ * u[2], -u[3]]
    end
    for λ in (57, 64), third in (0.0, 0.5)
        tab = constructTsit5ExplicitRK()
        alg = OrdinaryDiffEqCore.AutoAlgSwitch(
            ExplicitRK(tableau = tab), ExplicitRK(); maxstiffstep = 0, dtfac = 1
        )
        prob = ODEProblem(diagonal, [1.0, 1.0e-6, third], (0.0, 1 / 8), λ)
        integ = init(prob, alg; dt = 1 / 16, adaptive = false)
        step!(integ)
        @test abs(integ.u[2]) > 1.0e-6
        @test integ.eigen_est ≈ λ
        step!(integ)
        @test integ.sol.alg_choice[3] == 2
    end
end

@testset "FSAL stiffness estimate with an exact rational state (#5134)" begin
    # The stationary second component gives 0//1 for both differences, which must
    # contribute zero instead of throwing. The trapezoid rule as a three-stage FSAL
    # tableau has its last two stages at the same time, like Tsit5.
    Q = Rational{BigInt}
    trapezoid = DiffEqBase.ExplicitRKTableau(
        Q[0 0 0; 1 0 0; 1 // 2 1 // 2 0], Q[0, 1, 1], Q[1 // 2, 1 // 2, 0], 2;
        fsal = true, stability_size = 2
    )
    prob = ODEProblem((u, p, t) -> -u, Q[1, 0], (Q(0), Q(1)))
    @testset "$name" for (name, tab) in (
            ("trapezoid", trapezoid), ("Tsit5", constructTsit5ExplicitRK(Q)),
        )
        alg = OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(tableau = tab), ExplicitRK())
        integ = init(prob, alg; dt = Q(1, 16), adaptive = false)
        step!(integ)
        @test integ.eigen_est == 1
        @test integ.u[2] == 0
        if tab === trapezoid
            @test integ.u == Q[481 // 512, 0]
        end
    end
end

@testset "FSAL stiffness estimate with a rounded-zero state difference (#5134)" begin
    # On u' = [u₂, -u₂] from Float32[1024, 1] the last two stage states round to the
    # same u₁ while both derivatives change with u₂. The Jacobian has eigenvalues 0
    # and -1, so the estimate must stay near 1 and the solver must not switch.
    f_coupled(u, p, t) = [u[2], -u[2]]
    prob = ODEProblem(f_coupled, Float32[1024, 1], (0.0f0, 1.0f0))
    for tab in (constructTsit5ExplicitRK(Float32), constructDormandPrince(Float32))
        alg = OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(tableau = tab), ExplicitRK())
        integ = init(prob, alg; dt = 1.0f0 / 32, adaptive = false)
        step!(integ)
        @test isfinite(integ.eigen_est)
        @test integ.eigen_est ≈ 1
        sol = solve(prob, alg; dt = 1.0f0 / 32, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test all(==(1), sol.alg_choice)
    end
end

@testset "FSAL stiffness estimate with a rounded coupled component (#5134)" begin
    # u' = [200u₂, -u₂] from Float32[1e6, 1]: the Jacobian has eigenvalues 0 and -1.
    # The first state difference rounds to zero; unrounded it would be -200Δu₂.
    prob = ODEProblem((u, p, t) -> [200.0f0 * u[2], -u[2]], Float32[1.0f6, 1], (0.0f0, 1.0f0))
    for tab in (constructTsit5ExplicitRK(Float32), constructDormandPrince(Float32))
        alg = OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(tableau = tab), ExplicitRK())
        integ = init(prob, alg; dt = 1.0f0 / 32, adaptive = false)
        step!(integ)
        @test integ.eigen_est ≈ 1
        sol = solve(prob, alg; dt = 1.0f0 / 32, adaptive = false)
        @test all(==(1), sol.alg_choice)
    end
end

@testset "FSAL stiffness estimate with a rounded stiff component (#5134)" begin
    # u' = J (u - [1024, 0]) with J = [-96 256; -32 -1], eigenvalues -48.5 ± 77.0im:
    # Tsit5 at dt = 1/16 is outside its stability region. From Float32[1024, 5/131072]
    # the first state difference of the last two stages rounds to zero while its
    # derivative difference is about -0.84, so the displacement recovered from the
    # stage increments has to carry the estimate and the second step has to switch.
    function f_stiff(u, p, t)
        x = u[1] - 1024.0f0
        y = u[2]
        return [-96.0f0 * x + 256.0f0 * y, -32.0f0 * x - y]
    end
    prob = ODEProblem(f_stiff, Float32[1024, 5.0f0 / 131072], (0.0f0, 0.5f0))
    tab = constructTsit5ExplicitRK(Float32)
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(
        ExplicitRK(tableau = tab), ExplicitRK(); maxstiffstep = 0, dtfac = 1
    )
    dt = 1.0f0 / 16
    integ = init(prob, alg; dt, adaptive = false)
    step!(integ)
    @test isfinite(integ.eigen_est)
    @test integ.eigen_est * dt / tab.stability_size > 9 // 10
    sol = solve(prob, alg; dt, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    # The first entry belongs to the initial state, so this is the second step.
    @test sol.alg_choice[3] == 2
end

@testset "FSAL stiffness estimate with a rounded forced component (#5134)" begin
    # u' = [u₂ - 1 + t²/256, t²] from Float32[1024, 1]: the Jacobian [0 1; 0 0] has
    # both eigenvalues zero. The first state difference of the last two stages
    # rounds to zero, and its derivative difference is the observed difference of
    # u₂, about 2.9e-5. The displacement recovered for u₁ is only about 5.9e-7, so
    # the denominator is bounded below by the observed one and the estimate stays 1.
    f_forced(u, p, t) = Float32[u[2] - 1.0f0 + t * t / 256, t * t]
    dt = 1.0f0 / 16
    prob = ODEProblem(f_forced, Float32[1024, 1], (0.0f0, 2dt))
    tab = constructTsit5ExplicitRK(Float32)
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(
        ExplicitRK(tableau = tab), ExplicitRK(); maxstiffstep = 0, dtfac = 1
    )
    integ = init(prob, alg; dt, adaptive = false)
    step!(integ)
    @test isfinite(integ.eigen_est)
    @test integ.eigen_est * dt / tab.stability_size < 9 // 10
    step!(integ)
    # The first entry belongs to the initial state, so this is the second step.
    @test integ.sol.alg_choice[3] == 1
end

@testset "Equal-time FSAL stiffness is invariant to translation (#5134)" begin
    # J = [0 1; 0 0]. Only the displacement of u₂ drives the change in f₁.
    # The displacement of u₁ is resolved at zero, one ulp at four and lost at 1024.
    forced(u, p, t) = Float32[u[2] - 1.0f0 + t * t / 256, t * t]
    stationary(u, p, t) = [forced(u, p, t); 0.0f0]
    dp(u, p, t) = [u[2] - 1024.0f0, 1.0f0 / 64 - (u[2] - 1024.0f0)]
    dt = 1.0f0 / 16
    tab = constructTsit5ExplicitRK(Float32)
    for (tableau, f, u0) in (
            (tab, forced, Float32[0, 1]),
            (tab, forced, Float32[4, 1]),
            (tab, stationary, Float32[4, 1, 0]),
            (constructDormandPrince(Float32), dp, Float32[4096, 1024.0f0 - 41eps(1024.0f0)]),
        )
        alg = OrdinaryDiffEqCore.AutoAlgSwitch(
            ExplicitRK(tableau = tableau), ExplicitRK(); maxstiffstep = 0, dtfac = 1
        )
        integ = init(ODEProblem(f, u0, (0.0f0, 2dt)), alg; dt, adaptive = false)
        step!(integ)
        @test integ.eigen_est == 1
        step!(integ)
        @test integ.sol.alg_choice[3] == 1
    end
end

@testset "FSAL stiffness estimate with a dual state (#5134)" begin
    # Forward-mode derivative of u₁(1) with respect to K at K = 1 for u' = [K u₂, -u₂]
    # from Float32[1024, 1], the rounded-zero control above. A state difference of the
    # last two stages rounds to zero in value but not in its partials. It must count
    # as zero, or the estimate divides by a zero value and the solver switches.
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(
        ExplicitRK(tableau = constructTsit5ExplicitRK(Float32)), ExplicitRK()
    )
    choices = Int[]
    function u1(K)
        u0 = Float32[1024, 1] .* one(K)
        prob = ODEProblem((u, p, t) -> [p * u[2], -u[2]], u0, (0.0f0, 1.0f0), K)
        sol = solve(prob, alg; dt = 1.0f0 / 32, adaptive = false)
        append!(choices, sol.alg_choice)
        return sol.u[end][1]
    end
    @test ForwardDiff.derivative(u1, 1.0f0) ≈ 1 - exp(-1) rtol = 1.0e-4
    @test all(==(1), choices)
end

@testset "Explicit midpoint stiffness estimate, out-of-place (#5134)" begin
    # Non-FSAL tableau: the estimate keeps the step result in the denominator.
    # On u' = t the two midpoint stage states coincide on the first step.
    tab = DiffEqBase.ExplicitRKTableau(
        [0.0 0.0; 0.5 0.0], [0.0, 0.5], [0.0, 1.0], 2; stability_size = 2.0
    )
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(tableau = tab), ExplicitRK())
    dt = 1 / 16
    integ = init(ODEProblem((u, p, t) -> t, 0.0, (0.0, 1.0)), alg; dt, adaptive = false)
    step!(integ)
    @test integ.eigen_est ≈ 16
    @test integ.eigen_est * dt / tab.stability_size < 9 // 10
    sol = solve(
        ODEProblem((u, p, t) -> sinpi(16t), 0.0, (0.0, 1.0)), alg; dt, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol)
    @test all(==(1), sol.alg_choice)
end

@testset "Float32 in-place ExplicitRK" begin
    function f32!(du, u, p, t)
        du[1] = 1.01f0 * u[1]
        return nothing
    end
    prob = ODEProblem(f32!, Float32[0.5], (0.0f0, 1.0f0))
    sol = solve(prob, ExplicitRK())
    @test SciMLBase.successful_retcode(sol)
    @test eltype(sol.u[end]) === Float32
    @test eltype(sol.t) === Float32
end

@testset "ExplicitRKConstantCache c eltype inference" begin
    tab = constructDormandPrince(BigFloat)
    cache = @inferred ExplicitRKConstantCache(tab, [1.0], Float64)
    @test eltype(cache.c) === BigFloat
end

# ============================================================================
# Interpolation Tests
# ============================================================================

@testset "Interpolation" begin
    f_decay(u, p, t) = -u
    prob_interp = ODEProblem(
        ODEFunction(f_decay; analytic = (u0, p, t) -> exp(-t)), 1.0, (0.0, 1.0)
    )

    sol = solve(prob_interp, ExplicitRK(tableau = constructTsit5ExplicitRK()), dense = true)
    @test SciMLBase.successful_retcode(sol)
    @test sol(0.0) ≈ 1.0 atol = 1.0e-8
    @test sol(0.5) ≈ exp(-0.5) atol = 0.1
    @test sol(1.0) ≈ exp(-1.0) atol = 0.1

    # Vector problem (in-place)
    function f_vec!(du, u, p, t)
        du[1] = -u[1]
        du[2] = -2 * u[2]
    end
    exact_vec(t) = [exp(-t), exp(-2t)]
    prob_vec = ODEProblem(
        ODEFunction(f_vec!; analytic = (u0, p, t) -> exact_vec(t)),
        [1.0, 1.0], (0.0, 1.0)
    )

    sol = solve(prob_vec, ExplicitRK(tableau = constructTsit5ExplicitRK()), dense = true)
    @test SciMLBase.successful_retcode(sol)
    @test sol(0.5) ≈ exact_vec(0.5) atol = 0.1

    # Interpolation with idxs
    @test sol(0.5, idxs = 1) ≈ exp(-0.5) atol = 0.1
    @test sol(0.5, idxs = 2) ≈ exp(-1.0) atol = 0.1
    @test sol(0.5, idxs = [1, 2]) ≈ exact_vec(0.5) atol = 0.1
end

# ============================================================================
# L2 Convergence Order Tests
# ============================================================================

function compute_midstep_error(sol, exact_fn)
    max_err = 0.0
    for i in 1:(length(sol.t) - 1)
        t_mid = (sol.t[i] + sol.t[i + 1]) / 2
        interp_val = sol(t_mid)
        exact_val = exact_fn(t_mid)
        if interp_val isa Number
            err = abs(interp_val - exact_val)
        else
            err = maximum(abs.(interp_val .- exact_val))
        end
        max_err = max(max_err, err)
    end
    return max_err
end

function estimate_order(errors, dts)
    orders = Float64[]
    for i in 2:length(errors)
        order = log(errors[i - 1] / errors[i]) / log(dts[i - 1] / dts[i])
        push!(orders, order)
    end
    return orders
end

@testset "L2 Convergence - Scalar" begin
    f_conv(u, p, t) = -u
    exact_scalar(t) = exp(-t)
    prob_conv = ODEProblem(
        ODEFunction(f_conv; analytic = (u0, p, t) -> exact_scalar(t)), 1.0, (0.0, 1.0)
    )

    tableau = constructTsit5ExplicitRK()
    dts = [1 / 2^k for k in 2:6]
    errors = Float64[]

    for dt in dts
        sol = solve(
            prob_conv, ExplicitRK(; tableau); dt, adaptive = false, dense = true
        )
        push!(errors, compute_midstep_error(sol, exact_scalar))
    end

    orders = estimate_order(errors, dts)
    avg_order = sum(orders) / length(orders)
    @test avg_order > 3.5
end

@testset "L2 Convergence - Vector" begin
    function f_conv_vec!(du, u, p, t)
        du[1] = -u[1]
        du[2] = -2 * u[2]
    end
    exact_vector(t) = [exp(-t), exp(-2t)]
    prob_conv_vec = ODEProblem(
        ODEFunction(f_conv_vec!; analytic = (u0, p, t) -> exact_vector(t)),
        [1.0, 1.0], (0.0, 1.0)
    )

    tableau = constructTsit5ExplicitRK()
    dts = [1 / 2^k for k in 2:6]
    errors = Float64[]

    for dt in dts
        sol = solve(
            prob_conv_vec, ExplicitRK(; tableau); dt, adaptive = false, dense = true
        )
        err = compute_midstep_error(sol, exact_vector)
        push!(errors, err)
    end

    orders = estimate_order(errors, dts)
    avg_order = sum(orders) / length(orders)
    @test avg_order > 3.5
end

@testset "interpolating before the first step" begin
    f!(du, u, p, t) = (du .= -u; nothing)
    prob = ODEProblem(f!, [1.0, 2.0], (0.0, 1.0))

    integ = init(prob, ExplicitRK(); dt = 0.1)
    @test integ.sol(0.0) ≈ [1.0, 2.0]

    integ.sol(0.0, Val{1})
    @test integ.sol.k[1][1] ≈ [-1.0, -2.0]
    @test integ.sol.k[1][2] ≈ [-1.0, -2.0]

    integ2 = init(prob, ExplicitRK(); dt = 0.1)
    out = zeros(2)
    integ2.sol(out, 0.0, Val{1})
    @test integ2.sol.k[1][1] ≈ [-1.0, -2.0]
    @test integ2.sol.k[1][2] ≈ [-1.0, -2.0]
end

@testset "fallback compute_stages! (>17 stages) on JLArray" begin
    n = 19
    A = zeros(n, n)
    for i in 2:n, j in 1:(i - 1)
        A[i, j] = 1 / (i - 1)
    end
    c = [0; fill(0.5, n - 1)]
    α = zeros(n)
    α[end] = 1.0
    αEEst = zeros(n)
    αEEst[end] = 0.5
    αEEst[1] = -0.5
    tab = DiffEqBase.ExplicitRKTableau(A, c, α, 2; αEEst, adaptiveorder = 1)
    alg = ExplicitRK(tableau = tab)
    f_jl!(du, u, p, t) = (du .= -0.5 .* u; nothing)

    sol_cpu = solve(
        ODEProblem(f_jl!, ones(10), (0.0, 1.0)), alg;
        adaptive = false, dt = 0.1, dense = false,
    )
    @test SciMLBase.successful_retcode(sol_cpu)

    JLArrays.allowscalar(false)
    try
        sol_jl = solve(
            ODEProblem(f_jl!, JLArrays.JLVector(ones(10)), (0.0, 1.0)), alg;
            adaptive = false, dt = 0.1, dense = false,
        )
        @test SciMLBase.successful_retcode(sol_jl)
        @test Array(sol_jl.u[end]) == sol_cpu.u[end]
    finally
        JLArrays.allowscalar(true)
    end
end

@testset "idxs interpolation under ForwardDiff Dual times" begin
    function f_vec!(du, u, p, t)
        du[1] = -u[1]
        du[2] = -2 * u[2]
        return nothing
    end
    prob = ODEProblem(f_vec!, [1.0, 1.0], (0.0, 1.0))
    sol = solve(prob, ExplicitRK(tableau = constructTsit5ExplicitRK()); dense = true)
    @test SciMLBase.successful_retcode(sol)

    t0 = sol.t[3]
    expected_d1 = [-exp(-t0), -2 * exp(-2t0)]
    # Reference for the derivative-of-derivative check: idxs must select the
    # same components as the full-state interpolant derivative.
    expected_d2 = ForwardDiff.derivative(t -> sol(t, Val{1}), t0)

    # sol(t; idxs) with an index vector routes through the in-place kernel
    # internally, so it exercises the same code path as sol(out, t; idxs).
    @test ForwardDiff.derivative(t -> sol(t; idxs = 1), t0) ≈ expected_d1[1] atol = 1.0e-6
    @test ForwardDiff.derivative(t -> sol(t; idxs = [1, 2]), t0) ≈ expected_d1 atol = 1.0e-6
    @test ForwardDiff.derivative(t -> sol(t, Val{1}; idxs = [1, 2]), t0) ≈ expected_d2

    @test ForwardDiff.derivative(t0) do t
        out = zeros(typeof(t), 2)
        sol(out, t; idxs = [1, 2])
        out
    end ≈ expected_d1 atol = 1.0e-6

    @test ForwardDiff.derivative(t0) do t
        out = zeros(typeof(t), 1)
        sol(out, t; idxs = 1)
        out[1]
    end ≈ expected_d1[1] atol = 1.0e-6

    @test ForwardDiff.derivative(t0) do t
        out = zeros(typeof(t), 2)
        sol(out, t, Val{1}; idxs = [1, 2])
        out
    end ≈ expected_d2
end

@testset "generic_rk_interpolant! validates idxs" begin
    # Direct callers reach the scalar-indexed kernel without an upstream
    # idxs bounds check, so the kernel must validate idxs itself before its
    # @inbounds loops.
    B_interp = constructTsit5ExplicitRK().B_interp
    y0 = [1.0, 2.0, 3.0]
    k = [fill(Float64(i), 3) for i in 1:size(B_interp, 1)]
    out = zeros(2)

    ref = OrdinaryDiffEqExplicitRK.generic_rk_interpolant(
        0.5, 0.1, y0, k, B_interp; idxs = [3, 1]
    )
    @test OrdinaryDiffEqExplicitRK.generic_rk_interpolant!(
        out, 0.5, 0.1, y0, k, B_interp; idxs = [3, 1]
    ) ≈ ref

    child_script = """
        using OrdinaryDiffEqExplicitRK
        B_interp = OrdinaryDiffEqExplicitRK.constructTsit5ExplicitRK().B_interp
        y0 = [1.0, 2.0, 3.0]
        k = [fill(Float64(i), 3) for i in 1:size(B_interp, 1)]
        try
            OrdinaryDiffEqExplicitRK.generic_rk_interpolant!(
                zeros(2), 0.5, 0.1, y0, k, B_interp; idxs = [1, 4]
            )
        catch err
            err isa BoundsError || rethrow()
            exit(0)
        end
        exit(1)
    """
    child = `$(Base.julia_cmd()) --check-bounds=auto --project=$(Base.active_project()) -e $child_script`
    @test success(run(pipeline(ignorestatus(child), stdout = devnull, stderr = devnull)))

    @test_throws BoundsError OrdinaryDiffEqExplicitRK.generic_rk_interpolant!(
        out, 0.5, 0.1, y0, k, B_interp; idxs = [1, 4]
    )
    @test_throws BoundsError OrdinaryDiffEqExplicitRK.generic_rk_interpolant!(
        out, 0.5, 0.1, y0, k, B_interp; idxs = [1, 4], order = 1
    )
    @test_throws DimensionMismatch OrdinaryDiffEqExplicitRK.generic_rk_interpolant!(
        zeros(3), 0.5, 0.1, y0, k, B_interp; idxs = [1, 2]
    )
end
