using OrdinaryDiffEqDefault, OrdinaryDiffEqTsit5, OrdinaryDiffEqVerner,
    OrdinaryDiffEqRosenbrock, OrdinaryDiffEqBDF, ADTypes
using Test, LinearSolve, LinearAlgebra, SparseArrays, StaticArrays
import SciMLBase, ForwardDiff

f_2dlinear = (du, u, p, t) -> (@. du = p * u)

prob_ode_2Dlinear = ODEProblem(f_2dlinear, rand(4, 2), (0.0, 1.0), 1.01)
sol = @inferred solve(prob_ode_2Dlinear)

tsitsol = solve(prob_ode_2Dlinear, Tsit5())
# test that default is the same as Tsit5 (we expect it to use Tsit5 for this).
@test sol.stats.naccept == tsitsol.stats.naccept
@test sol.stats.nf == tsitsol.stats.nf
@test all(isequal(1), sol.alg_choice)
@test sol(0.5) == only(sol([0.5]).u) == tsitsol(0.5)
x = [zeros(4, 2) for _ in 1:5]
@test sol(x, 0:0.1:0.4) == tsitsol(x, 0:0.1:0.4)

sol_implicit = @inferred solve(prob_ode_2Dlinear, DefaultImplicitODEAlgorithm())
@test all(isequal(3), sol_implicit.alg_choice)
@test sol(0.5) ≈ sol_implicit(0.5) rtol = 1.0e-3 atol = 1.0e-6

sol = solve(prob_ode_2Dlinear, reltol = 1.0e-10)
vernsol = solve(prob_ode_2Dlinear, Vern7(), reltol = 1.0e-10)
# test that default is the same as Vern7 (we expect it to use Vern7 for this).
@test sol.stats.naccept == vernsol.stats.naccept
@test sol.stats.nf == vernsol.stats.nf
@test all(isequal(2), sol.alg_choice)
@test sol(0.5) == only(sol([0.5]).u) == vernsol(0.5)

sol_implicit = @inferred solve(prob_ode_2Dlinear, DefaultImplicitODEAlgorithm(), reltol = 1.0e-10)
@test all(isequal(4), sol_implicit.alg_choice)
@test sol(0.5) ≈ sol_implicit(0.5) rtol = 1.0e-10 atol = 1.0e-6

prob_ode_linear_fast = ODEProblem(
    ODEFunction(f_2dlinear, mass_matrix = 2 * I(2)), rand(2), (0.0, 1.0), 1.01
)
sol = solve(prob_ode_linear_fast)
@test all(isequal(4), sol.alg_choice)
# for some reason the timestepping here is different from regular Rosenbrock23 (including the initial timestep)

sol_implicit = @inferred solve(prob_ode_linear_fast, DefaultImplicitODEAlgorithm(), reltol = 1.0e-10)
@test all(isequal(4), sol_implicit.alg_choice)

function rober(u, p, t)
    y₁, y₂, y₃ = u
    k₁, k₂, k₃ = p
    return [
        -k₁ * y₁ + k₃ * y₂ * y₃,
        k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2,
        k₂ * y₂^2,
    ]
end
prob_rober = ODEProblem(rober, [1.0, 0.0, 0.0], (0.0, 1.0e3), (0.04, 3.0e7, 1.0e4))
sol = solve(prob_rober)
rosensol = solve(prob_rober, AutoTsit5(Rosenbrock23(autodiff = AutoFiniteDiff())))
#test that cache is type stable
@test typeof(sol.interp.cache.cache3) == typeof(rosensol.interp.cache.caches[2])
# test that default has the same performance as AutoTsit5(Rosenbrock23()) (which we expect it to use for this).
@test sol.stats.naccept == rosensol.stats.naccept
@test sol.stats.nf == rosensol.stats.nf
@test unique(sol.alg_choice) == [1, 3]
@test sol.alg_choice[1] == 1
@test sol.alg_choice[end] == 3

sol = solve(prob_rober, reltol = 1.0e-7, abstol = 1.0e-7)
rosensol = solve(
    prob_rober, AutoVern7(Rodas5P(autodiff = AutoFiniteDiff())), reltol = 1.0e-7, abstol = 1.0e-7
)
#test that cache is type stable
@test typeof(sol.interp.cache.cache4) == typeof(rosensol.interp.cache.caches[2])
# test that default has the same performance as AutoTsit5(Rosenbrock23()) (which we expect it to use for this).
@test sol.stats.naccept == rosensol.stats.naccept
@test sol.stats.nf == rosensol.stats.nf
@test unique(sol.alg_choice) == [2, 4]
@test sol.alg_choice[1] == 2
@test sol.alg_choice[end] == 4

function exrober(du, u, p, t)
    y₁, y₂, y₃ = u
    k₁, k₂, k₃ = p
    du .= vcat(
        [
            -k₁ * y₁ + k₃ * y₂ * y₃,
            k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2,
            k₂ * y₂^2,
        ],
        fill(t, length(u) - 3)
    )
    return
end

for n in (100, 600)
    stiffalg = n < 50 ? 4 : n < 500 ? 5 : 6
    linsolve = n < 500 ? nothing : KrylovJL_GMRES()
    jac_prototype = sparse(I(n + 3))
    jac_prototype[1:3, 1:3] .= 1.0

    prob_ex_rober = ODEProblem(
        ODEFunction(exrober; jac_prototype),
        vcat([1.0, 0.0, 0.0], ones(n)), (0.0, 100.0), (0.04, 3.0e7, 1.0e4)
    )
    global sol = solve(prob_ex_rober)
    fsol = solve(prob_ex_rober, AutoTsit5(FBDF(; autodiff = AutoFiniteDiff(), linsolve)))
    # test that default has the same performance as AutoTsit5(Rosenbrock23()) (which we expect it to use for this).
    @test sol.stats.naccept == fsol.stats.naccept
    @test sol.stats.nf == fsol.stats.nf
    @test unique(sol.alg_choice) == [1, stiffalg]
end

function swaplinear(u, p, t)
    return [u[2], u[1]] .* p
end
swaplinearf = ODEFunction(swaplinear, mass_matrix = ones(2, 2) - I(2))
prob_swaplinear = ODEProblem(swaplinearf, rand(2), (0.0, 1.0), 1.01)
sol = solve(prob_swaplinear)
@test all(isequal(4), sol.alg_choice)
@test sol(0.5) isa Vector{Float64} # test dense output
# for some reason the timestepping here is different from regular Rodas5P (including the initial timestep)

# test mass matrix DAE with consistent initial conditions
# v7 default init is CheckInit, so u0 must satisfy the algebraic constraint y₁+y₂+y₃=1
function rober_mm(du, u, p, t)
    y₁, y₂, y₃ = u
    k₁, k₂, k₃ = p
    du[1] = -k₁ * y₁ + k₃ * y₂ * y₃
    du[2] = k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2
    du[3] = y₁ + y₂ + y₃ - 1
    return nothing
end
f = ODEFunction(rober_mm, mass_matrix = [1 0 0; 0 1 0; 0 0 0])
prob_rober_mm = ODEProblem(f, [1.0, 0.0, 0.0], (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4))
sol = solve(prob_rober_mm)
@test all(isequal(4), sol.alg_choice)
@test sol(0.5) isa Vector{Float64} # test dense output

# test callback on ConstantCache (https://github.com/SciML/OrdinaryDiffEq.jl/issues/2287)
using StaticArrays
cb = ContinuousCallback((u, t, integrator) -> t - 1, (integrator) -> nothing)
SA_ode_problem = ODEProblem((u, p, t) -> zero(u), SA[0], 2)
@test solve(SA_ode_problem; callback = cb).retcode == ReturnCode.Success

# Regression test callback doubling, https://github.com/SciML/ModelingToolkit.jl/issues/3327
@test length(init(SA_ode_problem; callback = cb).opts.callback.continuous_callbacks) == 1

# test Complex numbers
H(s) = (1 - s) * complex([0 1; 1 0]) + s * complex([1 0; 0 -1])
schrod_eq(state, time, s) = -im * time * H(s) * state

prob_complex = ODEProblem(schrod_eq, complex([1, -1] / sqrt(2)), (0, 1), 100)
complex_sol = solve(prob_complex)
@test complex_sol.retcode == ReturnCode.Success

# the autoswitch detector inside DefaultODEAlgorithm must treat a NaN
# spectral-radius estimate as "stiff" so it can fall back to an implicit
# method, instead of as "not stiff" (which gets it stuck on the explicit
# branch). NaN arises here because the `max(u, 1e-50)` clamp collapses every
# stage value of the inactive components to the same floor, giving
# (k_last - k_prev)[i] / (g_last - g_prev)[i] = 0/0 in
# eigen_est = max(abs((k_last - k_prev) ./ (g_last - g_prev))).
function clamped_kink_rhs!(du, u, p, t)
    u = max.(u, 1.0e-50)
    du[1] = -1000.0 * u[1] + 1.0
    @views du[2:end] .= 0.0
    return nothing
end
prob_kink = ODEProblem(clamped_kink_rhs!, zeros(20), (0.0, 0.1))
sol_kink = solve(prob_kink; abstol = 1.0e-12, reltol = 1.0e-9, maxiters = 1_000)
@test sol_kink.retcode == ReturnCode.Success
# Without the NaN-safe is_stiff form the run stays on Vern7 the entire time
# (alg_choice == [2]); with it, autoswitch sees a degenerate eigen estimate
# and switches to a stiff method (>=3).
@test any(c -> c >= 3, sol_kink.alg_choice)

# Make sure callback doesn't recurse init, which would cause initialize to be hit twice
counter = Ref{Int}(0)
cb = DiscreteCallback(
    (u, t, integ) -> false, (integ) -> nothing;
    initialize = (c, u, t, integ) -> counter[] += 1
)

prob = ODEProblem((u, p, t) -> [0.0], [0.0], (0.0, 1.0))
sol = solve(prob, callback = cb)
@test counter[] == 1

# DAEProblem default solver should be DFBDF (residual-form fully implicit DAE)
function dae_rober!(out, du, u, p, t)
    out[1] = -0.04u[1] + 1.0e4 * u[2] * u[3] - du[1]
    out[2] = 0.04u[1] - 3.0e7 * u[2]^2 - 1.0e4 * u[2] * u[3] - du[2]
    out[3] = u[1] + u[2] + u[3] - 1.0
    return nothing
end
u0_dae = [1.0, 0.0, 0.0]
du0_dae = [-0.04, 0.04, 0.0]
dae_rober_despecialized = DAEFunction{true, SciMLBase.AutoDespecialize}(dae_rober!)
prob_dae = DAEProblem(
    dae_rober_despecialized, du0_dae, u0_dae, (0.0, 1.0e3), (unused = 1,);
    differential_vars = [true, true, false]
)
sol_dae_default = solve(prob_dae)
sol_dae_dfbdf = solve(prob_dae, DFBDF(autodiff = AutoFiniteDiff()))
init_dae_default = init(prob_dae)
init_dae_dfbdf = init(prob_dae, DFBDF(autodiff = AutoFiniteDiff()))
@test sol_dae_default.retcode == ReturnCode.Success
@test sol_dae_default.t == sol_dae_dfbdf.t
@test sol_dae_default.u == sol_dae_dfbdf.u
@test typeof(init_dae_default.sol.prob) === typeof(init_dae_dfbdf.sol.prob)
@test typeof(init_dae_default.cache) === typeof(init_dae_dfbdf.cache)

# The in-place interpolation of a DefaultCache solution must agree with the out-of-place one
# on every interval, whichever algorithm stepped it.
function rober_interp!(du, u, p, t)
    y₁, y₂, y₃ = u
    k₁, k₂, k₃ = p
    du[1] = -k₁ * y₁ + k₃ * y₂ * y₃
    du[2] = k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2
    du[3] = k₂ * y₂^2
    return nothing
end
prob_rober_interp = ODEProblem(rober_interp!, [1.0, 0.0, 0.0], (0.0, 1.0e3), (0.04, 3.0e7, 1.0e4))

function inplace_matches_oop(sol)
    tmid = [(sol.t[i] + sol.t[i + 1]) / 2 for i in 1:(length(sol.t) - 1)]
    out = similar(sol.u[1])
    return all(tmid) do t
        sol(out, t)
        out == sol(t) || return false
        sol(out, t, Val{1})
        out == sol(t, Val{1})
    end
end

@testset "DefaultCache in-place interpolation, alg_choice $(choices)" for (prob, kw, choices) in (
        (prob_ode_2Dlinear, (;), [1]),
        (prob_ode_2Dlinear, (; reltol = 1.0e-10), [2]),
        (prob_rober_interp, (;), [1, 3]),
        (prob_rober_interp, (; reltol = 1.0e-7, abstol = 1.0e-7), [2, 4]),
    )
    sol = solve(prob; kw...)
    @test unique(sol.alg_choice) == choices
    @test inplace_matches_oop(sol)
end

# Regression: DefaultODEAlgorithm step! must be allocation-free after warm-up.
@testset "DefaultODEAlgorithm step! allocation-free" begin
    function lorenz_step_alloc!(du, u, p, t)
        du[1] = 10 * (u[2] - u[1])
        du[2] = u[1] * (28 - u[3]) - u[2]
        du[3] = u[1] * u[2] - (8 / 3) * u[3]
        return nothing
    end
    prob = ODEProblem(lorenz_step_alloc!, [1.0, 0.0, 0.0], (0.0, 100.0))
    function default_step_bytes()
        integ = init(prob, DefaultODEAlgorithm(); save_everystep = false)
        for _ in 1:50
            step!(integ)
        end
        @allocated step!(integ)
        return @allocated step!(integ)
    end
    @test default_step_bytes() == 0
end

@testset "DefaultODEAlgorithm stiff step! allocations" begin
    function vdp_step_alloc!(du, u, p, t)
        du[1] = u[2]
        du[2] = p * (1 - u[1]^2) * u[2] - u[1]
        return nothing
    end
    function rober_step_alloc!(du, u, p, t)
        du[1] = -0.04u[1] + 1.0e4u[2] * u[3]
        du[2] = 0.04u[1] - 1.0e4u[2] * u[3] - 3.0e7u[2]^2
        du[3] = 3.0e7u[2]^2
        return nothing
    end
    probs = (
        ODEProblem(vdp_step_alloc!, [2.0, 0.0], (0.0, 1.0e8), 1.0e6),
        ODEProblem(rober_step_alloc!, [1.0, 0.0, 0.0], (0.0, 1.0e8)),
    )
    function stiff_step_bytes(prob)
        integ = init(prob, DefaultODEAlgorithm(autodiff = AutoFiniteDiff()); save_everystep = false)
        for _ in 1:100
            step!(integ)
        end
        @allocated step!(integ)
        return @allocated step!(integ)
    end
    for prob in probs
        bytes = stiff_step_bytes(prob)
        @test bytes < 1000
    end
end

@testset "Default solver initializes a logarithmic algebraic constraint" begin
    log_init_residual(u, p) = [log(u[1])]
    log_init_jacobian(u, p) = reshape([inv(u[1])], 1, 1)
    log_dae_rhs(u, p, t) = [-u[1], log(u[2])]
    for analytic_jacobian in (false, true)
        nlf = analytic_jacobian ?
            SciMLBase.NonlinearFunction(log_init_residual; jac = log_init_jacobian) :
            log_init_residual
        initprob = SciMLBase.NonlinearProblem(nlf, [3.0])
        initialization_data = SciMLBase.OverrideInitData(
            initprob, nothing, nlsol -> [1.0, nlsol.u[1]], nothing
        )
        f = ODEFunction(
            log_dae_rhs; mass_matrix = Diagonal([1.0, 0.0]), initialization_data
        )
        prob = ODEProblem(f, [1.0, 3.0], (0.0, 0.1))
        sol = solve(prob; abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[1] ≈ [1.0, 1.0] atol = 1.0e-8
        @test abs(log(sol.u[1][2])) < 1.0e-8
    end
end

@testset "Default solver keeps a Float64 root under a Float32 parameter seed" begin
    slope = 2.0^-30
    root = 1.0 + 2slope
    seed = ForwardDiff.Dual{typeof(ForwardDiff.Tag(identity, Float32))}(2.0f0, 1.0f0)
    abstol = 1.0e-12
    for guess in (0.5, root)
        initprob = SciMLBase.NonlinearProblem(
            (u, p) -> [u[1] - 1.0 - slope * p.c], [guess], (; c = seed)
        )
        initialization_data = SciMLBase.OverrideInitData(
            initprob, nothing, nlsol -> [1.0, nlsol.u[1]], nothing
        )
        f = ODEFunction(
            (u, p, t) -> [-u[1], u[2] - 1.0 - slope * p.c];
            mass_matrix = Diagonal([1.0, 0.0]), initialization_data
        )
        sol = solve(ODEProblem(f, [1.0, guess], (0.0, 0.1), (; c = seed)); abstol, reltol = abstol)
        @test SciMLBase.successful_retcode(sol)
        z = sol.u[1][2]
        @test ForwardDiff.value(z) isa Float64
        @test ForwardDiff.value(z) ≈ root atol = abstol rtol = 0
        # The default algorithm differentiates with `AutoFiniteDiff()`, so the implicit
        # tangent uses a forward-difference ∂F/∂u with relative error up to eps / √eps ≈ 1.5e-8.
        @test ForwardDiff.partials(z, 1) ≈ slope rtol = 2.0e-8
    end
end

# (z - c)^3 = 0 has a singular Jacobian at its root z = c, so a consistent dual warm start
# z = c keeps its tangent 1 under the default finite-difference initialization.
@testset "Default solver keeps the tangent of a repeated root" begin
    c = ForwardDiff.Dual{typeof(ForwardDiff.Tag(vcat, Float64))}(2.0, 1.0)
    initprob = SciMLBase.NonlinearProblem((z, p) -> [(z[1] - p.c)^3], [c], (; c))
    initialization_data = SciMLBase.OverrideInitData(
        initprob, nothing, nlsol -> [1.0, nlsol.u[1]], nothing
    )
    f = ODEFunction(
        (u, p, t) -> [-u[1], u[2] - p.c];
        mass_matrix = Diagonal([1.0, 0.0]), initialization_data
    )
    sol = solve(
        ODEProblem(f, [one(c), c], (0.0, 0.1), (; c));
        saveat = [0.0], abstol = 1.0e-12, reltol = 1.0e-12
    )
    @test SciMLBase.successful_retcode(sol)
    @test ForwardDiff.value(sol.u[1][2]) ≈ 2.0 atol = 1.0e-8
    @test ForwardDiff.partials(sol.u[1][2], 1) ≈ 1.0 atol = 1.0e-8
end

# 2^-30 (z₁ - c) = 0, (z₂ - 2) + (z₂ - 2)^2 = 0 has the regular root (c, 2) and tangent (1, 0).
@testset "Default solver keeps the tangent of a regular root with a small scaled row" begin
    c = ForwardDiff.Dual{typeof(ForwardDiff.Tag(vcat, Float64))}(2.0, 1.0)
    residual(z, p) = [2.0^-30 * (z[1] - p.c), (z[2] - 2) + (z[2] - 2)^2]
    initprob = SciMLBase.NonlinearProblem(residual, [2.0, 2.0], (; c))
    initialization_data = SciMLBase.OverrideInitData(
        initprob, nothing, nlsol -> vcat(1.0, nlsol.u), nothing
    )
    f = ODEFunction(
        (u, p, t) -> vcat(-u[1], residual(u[2:3], p));
        mass_matrix = Diagonal([1.0, 0.0, 0.0]), initialization_data
    )
    sol = solve(
        ODEProblem(f, [one(c), 2.0, 2.0], (0.0, 0.1), (; c));
        saveat = [0.0], abstol = 1.0e-12, reltol = 1.0e-12
    )
    @test SciMLBase.successful_retcode(sol)
    @test ForwardDiff.value.(sol.u[1][2:3]) ≈ [2.0, 2.0] atol = 1.0e-8
    @test ForwardDiff.partials.(sol.u[1][2:3], 1) ≈ [1.0, 0.0] atol = 1.0e-8
end

# z₁ - c + a ((z₂ - 2)^2 + (z₃ - 2)^2) = 0, z₂ = 2, z₃ = 2 has the regular root (c, 2, 2)
# and tangent (1, 0, 0); the curvature a perturbs the finite-difference Jacobian of row 1.
@testset "Default solver keeps the tangent of a regular coupled root, a = $a" for a in (0.0, 17 * 2.0^20)
    c = ForwardDiff.Dual{typeof(ForwardDiff.Tag(vcat, Float64))}(2.0, 1.0)
    residual(z, p) = [z[1] - p.c + a * ((z[2] - 2)^2 + (z[3] - 2)^2), z[2] - 2, z[3] - 2]
    initprob = SciMLBase.NonlinearProblem(residual, [2.0, 2.0, 2.0], (; c))
    initialization_data = SciMLBase.OverrideInitData(
        initprob, nothing, nlsol -> vcat(1.0, nlsol.u), nothing
    )
    f = ODEFunction(
        (u, p, t) -> vcat(-u[1], residual(u[2:4], p));
        mass_matrix = Diagonal([1.0, 0.0, 0.0, 0.0]), initialization_data
    )
    sol = solve(
        ODEProblem(f, [one(c), 2.0, 2.0, 2.0], (0.0, 0.1), (; c));
        saveat = [0.0], abstol = 1.0e-12, reltol = 1.0e-12
    )
    @test SciMLBase.successful_retcode(sol)
    @test ForwardDiff.value.(sol.u[1][2:4]) ≈ [2.0, 2.0, 2.0] atol = 1.0e-8
    @test ForwardDiff.partials.(sol.u[1][2:4], 1) ≈ [1.0, 0.0, 0.0] atol = 1.0e-8
end

@testset "Default solver initializes a regular BigFloat root" begin
    c = ForwardDiff.Dual{typeof(ForwardDiff.Tag(vcat, BigFloat))}(big"2.0", big"1.0")
    initprob = SciMLBase.NonlinearProblem((z, p) -> [z[1] - p.c], [big"2.0"], (; c))
    initialization_data = SciMLBase.OverrideInitData(
        initprob, nothing, nlsol -> vcat(one(BigFloat), nlsol.u), nothing
    )
    f = ODEFunction(
        (u, p, t) -> [-u[1], u[2] - p.c];
        mass_matrix = Diagonal(BigFloat[1, 0]), initialization_data
    )
    sol = solve(
        ODEProblem(f, [one(c), c], (big"0.0", big"1e-6"), (; c));
        saveat = [big"0.0"], abstol = big"1e-12", reltol = big"1e-12"
    )
    @test SciMLBase.successful_retcode(sol)
    z = sol.u[1][2]
    @test ForwardDiff.value(z) isa BigFloat
    @test ForwardDiff.partials(z, 1) isa BigFloat
    @test ForwardDiff.value(z) ≈ 2 atol = big"1e-30"
    @test ForwardDiff.partials(z, 1) ≈ 1 atol = big"1e-30"
end
