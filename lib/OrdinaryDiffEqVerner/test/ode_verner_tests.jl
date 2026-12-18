using OrdinaryDiffEqVerner, OrdinaryDiffEqCore, OrdinaryDiffEqExplicitRK
import OrdinaryDiffEqExplicitTableaus
using DiffEqDevTools, Test
import ODEProblemLibrary: prob_ode_linear, prob_ode_2Dlinear, prob_ode_bigfloatlinear, prob_ode_bigfloat2Dlinear

# Problem mappings
const probbig = prob_ode_bigfloat2Dlinear
const probnumbig = prob_ode_bigfloatlinear
const probnum = prob_ode_linear
const prob = prob_ode_2Dlinear

testTol = 2.0

# Custom ODE functions for testing
function f!(du, u, p, t)
    du[1] = -u[1]
    return
end

function f(u, p, t)
    return -u
end

t_end = 64.0
setprecision(256)
prob_oop = ODEProblem(ODEFunction(f; analytic = (u0, p, t) -> exp(-t)), 1.0, (0.0, t_end))
prob_iip = ODEProblem(ODEFunction(f!; analytic = (u0, p, t) -> [exp(-t)]), [1.0], (0.0, t_end))

# -------------------------------------------------------------
# Helper for convergence test consistency
function check_convergence(dts, prob, alg, order_expected)
    # Use DiffEqDevTools for overall convergence estimate
    sim = test_convergence(dts, prob, alg)
    return @test (sim.𝒪est[:final] > order_expected) || (abs(sim.𝒪est[:final] - order_expected) < testTol)

end
# -------------------------------------------------------------

### Vern6
println("Vern6")
dts = (1 / 2) .^ (8:-1:5)
check_convergence(dts, probnumbig, Vern6(), 6)
check_convergence(dts, probbig, Vern6(), 6)

tabalg = ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.VernerEfficient6(BigFloat))
sol1 = solve(probnumbig, Vern6(); dt = 1 / 2^6, adaptive = false, save_everystep = false)
sol2 = solve(probnumbig, tabalg; dt = 1 / 2^6, adaptive = false, save_everystep = false)
@test sol1.u[end] - sol2.u[end] < 1.0e-10

sol1 = solve(probbig, Vern6(); dt = 1 / 2^3, adaptive = false, save_everystep = false)
sol2 = solve(probbig, tabalg; dt = 1 / 2^3, adaptive = false, save_everystep = false)
@test minimum(sol1.u[end] - sol2.u[end] .< 1.0e-10)

sol1 = solve(probbig, tabalg; dt = 1 / 2^6)
sol2 = solve(probbig, Vern6(); dt = 1 / 2^6)
@test length(sol1.t) == length(sol2.t)
@test SciMLBase.successful_retcode(sol1)
@test SciMLBase.successful_retcode(sol2)

# -------------------------------------------------------------
### Vern7
println("Vern7")
dts = (1 / 2) .^ (6:-1:3)
check_convergence(dts, probnumbig, Vern7(), 7)
check_convergence(dts, probbig, Vern7(), 7)

tabalg = ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Verner7(BigFloat))
sol1 = solve(probnumbig, Vern7(); dt = 1 / 2^6, adaptive = false, save_everystep = false)
sol2 = solve(probnumbig, tabalg; dt = 1 / 2^6, adaptive = false, save_everystep = false)
@test sol1.u[end] - sol2.u[end] < 1.0e-10

sol1 = solve(probbig, Vern7(); dt = 1 / 2^3, adaptive = false, save_everystep = false)
sol2 = solve(probbig, tabalg; dt = 1 / 2^3, adaptive = false, save_everystep = false)
@test minimum(sol1.u[end] - sol2.u[end] .< 1.0e-10)

sol1 = solve(probbig, tabalg; dt = 1 / 2^6)
sol2 = solve(probbig, Vern7(); dt = 1 / 2^6)
@test length(sol1.t) == length(sol2.t)
@test SciMLBase.successful_retcode(sol1)
@test SciMLBase.successful_retcode(sol2)

# -------------------------------------------------------------
### Vern8
println("Vern8")
dts = (1 / 2) .^ (6:-1:3)
check_convergence(dts, probnumbig, Vern8(), 8)
check_convergence(dts, probbig, Vern8(), 8)

tabalg = ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.Verner8(BigFloat))
sol1 = solve(probnumbig, Vern8(); dt = 1 / 2^6, adaptive = false, save_everystep = false)
sol2 = solve(probnumbig, tabalg; dt = 1 / 2^6, adaptive = false, save_everystep = false)
@test sol1.u[end] - sol2.u[end] < 1.0e-10

sol1 = solve(probbig, Vern8(); dt = 1 / 2^3, adaptive = false, save_everystep = false)
sol2 = solve(probbig, tabalg; dt = 1 / 2^3, adaptive = false, save_everystep = false)
@test minimum(sol1.u[end] - sol2.u[end] .< 1.0e-10)

sol1 = solve(prob, tabalg; dt = 1 / 2^6)
sol2 = solve(prob, Vern8(); dt = 1 / 2^6)
@test length(sol1.t) == length(sol2.t)
@test SciMLBase.successful_retcode(sol1)
@test SciMLBase.successful_retcode(sol2)

# -------------------------------------------------------------
### Vern9
println("Vern9")
dts = (1 / 2) .^ (6:-1:3)
check_convergence(dts, probnumbig, Vern9(), 9)
check_convergence(dts, probbig, Vern9(), 9)

tabalg = ExplicitRK(tableau = OrdinaryDiffEqExplicitTableaus.VernerEfficient9(BigFloat))
sol1 = solve(probnumbig, Vern9(); dt = 1 / 2^6, adaptive = false, save_everystep = false)
sol2 = solve(probnumbig, tabalg; dt = 1 / 2^6, adaptive = false, save_everystep = false)
@test abs(sol1.u[end] - sol2.u[end]) < 1.0e-15

sol1 = solve(probbig, Vern9(); dt = 1 / 2^3, adaptive = false, save_everystep = false)
sol2 = solve(probbig, tabalg; dt = 1 / 2^3, adaptive = false, save_everystep = false)
@test minimum(abs.(sol1.u[end] - sol2.u[end]) .< 1.0e-15)

sol1 = solve(probbig, tabalg; dt = 1 / 2^6)
sol2 = solve(probbig, Vern9(); dt = 1 / 2^6)
@test length(sol1.t) == length(sol2.t)
@test SciMLBase.successful_retcode(sol1)
@test SciMLBase.successful_retcode(sol2)

# -------------------------------------------------------------
### RKV76IIa
println("RKV76IIa")
# dts = [1, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125, 0.00390625, 0.001953125, 0.0009765625, 0.00048828125, 0.000244140625, 0.0001220703125, 0.00006103515625]
dts = [2, 1, 0.5, 0.25]

check_convergence(dts, prob_oop, RKV76IIa(), 7)
check_convergence(dts, prob_iip, RKV76IIa(), 7)

let dt = 0.25
    oop = solve(prob_oop, RKV76IIa(); dt = dt, adaptive = false)
    iip = solve(prob_iip, RKV76IIa(); dt = dt, adaptive = false)
    @test iip.u[end][1] ≈ oop.u[end] rtol = 1.0e-10
end

let ts = range(0.0, 4.0, length = 81)
    for prob in (prob_oop, prob_iip), alg in (RKV76IIa(), RKV76IIa(lazy = Val{false}()))
        sol = solve(prob, alg; dt = 0.25, adaptive = false)
        @test maximum(abs(first(sol(t)) - exp(-t)) for t in ts) < 1.0e-10
        @test maximum(abs(first(sol(t, Val{1})) + exp(-t)) for t in ts) < 1.0e-9
        @test maximum(abs(first(sol(t, Val{2})) - exp(-t)) for t in ts) < 1.0e-8
        @test maximum(abs(first(sol(t, Val{3})) + exp(-t)) for t in ts) < 1.0e-6
        sol = solve(prob, alg; abstol = 1.0e-10, reltol = 1.0e-10, saveat = 0.3)
        @test maximum(abs(first(sol.u[i]) - exp(-sol.t[i])) for i in eachindex(sol.t)) < 1.0e-9
    end
end

@testset "RKV76IIa dense interpolation at narrow precision" begin
    for T in (Float16, Float32), lazy in (Val(true), Val(false))
        dt = T(0.25)
        tspan = (zero(T), dt)
        scalar_prob = ODEProblem((u, p, t) -> one(u), zero(T), tspan)
        vector_prob = ODEProblem((du, u, p, t) -> fill!(du, one(T)), T[0], tspan)
        alg = RKV76IIa(; lazy)
        scalar_sol = solve(scalar_prob, alg; dt, adaptive = false)
        vector_sol = solve(vector_prob, alg; dt, adaptive = false)
        @test SciMLBase.successful_retcode(scalar_sol) && SciMLBase.successful_retcode(vector_sol)
        @test scalar_sol.t == vector_sol.t == [zero(T), dt]
        @test scalar_sol.u[end] ≈ dt rtol = 4eps(T)
        @test only(vector_sol.u[end]) ≈ dt rtol = 4eps(T)
        for t in range(zero(T), dt; length = 9)[2:8]
            @test scalar_sol(t) ≈ t rtol = 4eps(T)
            @test only(vector_sol(t)) ≈ t rtol = 4eps(T)
            @test vector_sol(t; idxs = 1) ≈ t rtol = 4eps(T)
            @test scalar_sol(t, Val{1}) ≈ one(T) rtol = 4eps(T)
            @test only(vector_sol(t, Val{1})) ≈ one(T) rtol = 4eps(T)
            @test iszero(scalar_sol(t, Val{2}))
            @test iszero(scalar_sol(t, Val{3}))
            out = similar(vector_sol.u[1])
            vector_sol(out, t; idxs = [1])
            @test only(out) ≈ t rtol = 4eps(T)
            vector_sol(out, t, Val{1})
            @test only(out) ≈ one(T) rtol = 4eps(T)
        end
    end
end

@testset "RKV76IIa dense interpolation at extreme scales" begin
    for lazy in (Val(true), Val(false))
        alg = RKV76IIa(; lazy)
        rate = Float16(0x1p-14)
        dt = Float16(2048)
        t = one(dt)
        scalar = ODEProblem((u, p, t) -> rate, zero(dt), (zero(dt), dt))
        inplace = ODEProblem((du, u, p, t) -> fill!(du, rate), Float16[0], (zero(dt), dt))
        @test solve(scalar, alg; dt, adaptive = false)(t) === rate
        @test only(solve(inplace, alg; dt, adaptive = false)(t)) === rate

        rate64(t) = 2.0e305 * (1 - t)
        scalar = ODEProblem((u, p, t) -> rate64(t), 0.0, (0.0, 1.0))
        vector = ODEProblem((u, p, t) -> [rate64(t), 1.0], [0.0, 0.0], (0.0, 1.0))
        inplace = ODEProblem((du, u, p, t) -> copyto!(du, (rate64(t), 1.0)), [0.0, 0.0], (0.0, 1.0))
        sol = solve(scalar, alg; dt = 1.0, adaptive = false)
        @test sol(0.875, Val{2}) ≈ -2.0e305 rtol = 1.0e-9
        for prob in (vector, inplace)
            derivative = solve(prob, alg; dt = 1.0, adaptive = false)(0.875, Val{2})
            @test derivative[1] ≈ -2.0e305 rtol = 1.0e-9
            @test iszero(derivative[2])
        end
    end
end

@testset "RKV76IIa dense interpolation of complex rates" begin
    for lazy in (Val(true), Val(false))
        alg = RKV76IIa(; lazy)
        rate(t) = complex(2.0e305, 1.0e-200) * (1 - t)
        scalar = ODEProblem((u, p, t) -> rate(t), 0.0 + 0.0im, (0.0, 1.0))
        inplace = ODEProblem((du, u, p, t) -> fill!(du, rate(t)), ComplexF64[0], (0.0, 1.0))
        for prob in (scalar, inplace)
            derivative = first(solve(prob, alg; dt = 1.0, adaptive = false)(0.875, Val{2}))
            @test real(derivative) ≈ -2.0e305 rtol = 1.0e-9
            @test imag(derivative) ≈ -1.0e-200 rtol = 1.0e-9
        end
    end
end

let prob = ODEProblem((du, u, p, t) -> (du .= -u), [1.0], (0.0, 2.0))
    eager = RKV76IIa(lazy = Val{false}())
    for alg in (
            RKV76IIa(), eager, OrdinaryDiffEqCore.CompositeAlgorithm((Vern6(), eager), _ -> 1),
            OrdinaryDiffEqCore.CompositeAlgorithm((Vern6(), eager), _ -> 2),
        )
        integrator = init(prob, alg; abstol = 1.0e-10, reltol = 1.0e-10)
        step!(integrator, 1.0, true)
        resize!(integrator, 2)
        integrator.u[2] = integrator.u[1]
        derivative_discontinuity!(integrator, true)
        sol = solve!(integrator)
        @test SciMLBase.successful_retcode(sol)
        @test maximum(abs.(sol.u[end] .- exp(-2.0))) < 1.0e-10
        @test abs(sol(1.5)[2] - exp(-1.5)) < 1.0e-10
    end
end

# -------------------------------------------------------------
### Backward solve lazy interpolation dt sign regression test
# Tests that lazy interpolation during a backward solve produces correct results.
# Previously, modify_dt_for_tstops! stored dtpropose without the sign, causing
# addsteps! to evaluate at times outside the step interval on the last step.
println("Backward solve lazy interpolation")

function backward_ode!(du, u, p, t)
    du[1] = -u[1]
    du[2] = -2 * u[2]
    return
end

prob_back = ODEProblem(backward_ode!, [1.0, 1.0], (1.0, 0.0))

interp_lazy = Float64[]
interp_nolazy = Float64[]

cb_lazy = DiscreteCallback(
    (u, t, int) -> true,
    integrator -> begin
        t_mid = (integrator.tprev + integrator.t) / 2
        curu = similar(integrator.u)
        integrator(curu, t_mid)
        push!(interp_lazy, curu[1])
        derivative_discontinuity!(integrator, false)
    end,
    save_positions = (false, false)
)

cb_nolazy = DiscreteCallback(
    (u, t, int) -> true,
    integrator -> begin
        t_mid = (integrator.tprev + integrator.t) / 2
        curu = similar(integrator.u)
        integrator(curu, t_mid)
        push!(interp_nolazy, curu[1])
        derivative_discontinuity!(integrator, false)
    end,
    save_positions = (false, false)
)

solve(
    prob_back, Vern9(lazy = Val{true}()), abstol = 1.0e-12, reltol = 1.0e-12,
    callback = cb_lazy, save_everystep = false
)
solve(
    prob_back, Vern9(lazy = Val{false}()), abstol = 1.0e-12, reltol = 1.0e-12,
    callback = cb_nolazy, save_everystep = false
)

@test length(interp_lazy) == length(interp_nolazy)
@test maximum(abs.(interp_lazy .- interp_nolazy)) < 1.0e-10

### Interpolation inside a step truncated by a ContinuousCallback
# The extra interpolation stages of the non-lazy interpolants live inside
# kshortsize, so a shortened step must explicitly force them to be recomputed
# rather than reuse the ones built for the original dt.
println("Interpolation in a callback-truncated step")

exp_prob = ODEProblem((du, u, p, t) -> (du[1] = u[1]; nothing), [1.0], (0.0, 5.0))
root_cb = ContinuousCallback((u, t, integ) -> u[1] - 50.0, integ -> nothing)

function worst_interior_error(sol, lo, hi)
    return maximum(
        abs(sol(t)[1] - exp(t)) / exp(t)
            for t in range(lo, hi, length = 21)[2:(end - 1)]
    )
end

for alg in (
        Vern6(lazy = false), Vern7(lazy = false),
        Vern8(lazy = false), Vern9(lazy = false),
        Vern6(), Vern7(), Vern8(), Vern9(),
    )
    sol = solve(
        exp_prob, alg; abstol = 1.0e-10, reltol = 1.0e-10, callback = root_cb
    )
    i = findfirst(≈(log(50.0)), sol.t)
    @test worst_interior_error(sol, sol.t[i - 1], sol.t[i]) < 1.0e-8
end
