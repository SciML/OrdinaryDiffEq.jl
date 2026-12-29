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

let ts = range(0.0, 4.0, length = 81)
    for prob in (prob_oop, prob_iip)
        sol = solve(prob, RKV76IIa(lazy = Val{false}()); dt = 0.25, adaptive = false)
        stripped = SciMLBase.strip_solution(sol)
        @test all(stripped(t) == sol(t) for t in ts)
        @test all(stripped(t, Val{1}) == sol(t, Val{1}) for t in ts)
        @test all(stripped(t, Val{3}; idxs = 1) == sol(t, Val{3}; idxs = 1) for t in ts)
    end
end

let f = (u, p, t) -> 1.0e305 * (8t - 0.069) * (8t - 1)
    oop = ODEProblem(f, 0.0, (0.0, 0.125))
    iip = ODEProblem((du, u, p, t) -> (du[1] = f(u, p, t)), [0.0], (0.0, 0.125))
    for prob in (oop, iip), alg in (RKV76IIa(), RKV76IIa(lazy = Val{false}()))
        sol = solve(prob, alg; dt = 0.125, adaptive = false)
        @test first(sol(0.0625, Val{3})) ≈ 1.28e307 rtol = 1.0e-8
        @test first(sol(0.0625, Val{3}; idxs = 1)) ≈ 1.28e307 rtol = 1.0e-8
        sol = solve(remake(prob; tspan = (0.0, 1.0e-3)), alg; dt = 1.0e-3, adaptive = false)
        @test first(sol(5.0e-4, Val{2})) ≈ -8.488e305 rtol = 1.0e-8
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

struct RKVScalar <: Number
    value::Float64
end

Base.zero(::Type{RKVScalar}) = RKVScalar(0.0)
Base.one(::Type{RKVScalar}) = 1.0
Base.oneunit(::Type{RKVScalar}) = RKVScalar(1.0)
Base.abs(x::RKVScalar) = abs(x.value)
Base.:+(x::RKVScalar, y::RKVScalar) = RKVScalar(x.value + y.value)
Base.:-(x::RKVScalar, y::RKVScalar) = RKVScalar(x.value - y.value)
Base.:*(x::RKVScalar, a::Union{Int, Float64}) = RKVScalar(x.value * a)
Base.:*(a::Union{Int, Float64}, x::RKVScalar) = x * a
Base.:/(x::RKVScalar, a::Float64) = RKVScalar(x.value / a)
Base.muladd(a::Union{Int, Float64}, x::RKVScalar, y::RKVScalar) =
    RKVScalar(muladd(a, x.value, y.value))
Base.muladd(x::RKVScalar, a::Union{Int, Float64}, y::RKVScalar) = muladd(a, x, y)

@testset "RKV76IIa dense interpolation" begin
    @testset "Constant slopes in the state precision" begin
        unit_rate(u, p, t) = one.(u)
        unit_rate!(du, u, p, t) = (fill!(du, one(eltype(u))); nothing)
        for (F, step) in ((Float16, 0.25), (Float32, 0.25), (Float64, 0.001)),
                f in (unit_rate, unit_rate!), lazy in (true, false)
            dt = F(step)
            t = dt * F(0.375)
            prob = ODEProblem(f, F[0], (zero(F), dt))
            sol = solve(prob, RKV76IIa(; lazy); dt, adaptive = false)
            @test SciMLBase.interp_summary(sol.interp) == "specialized 7th order interpolation"
            out = similar(prob.u0)
            for (order, expected) in ((Val{0}, t), (Val{1}, one(F)), (Val{2}, zero(F)), (Val{3}, zero(F)))
                @test sol(t, order) isa Vector{F}
                @test only(sol(t, order)) == expected
                @test sol(t, order; idxs = 1) === expected
                sol(out, t, order)
                @test only(out) == expected
                sol(out, t, order; idxs = [1])
                @test only(out) == expected
            end
        end
    end

    @testset "Float16 third derivatives" begin
        unit_rate(u, p, t) = one.(u)
        unit_rate!(du, u, p, t) = (fill!(du, one(eltype(u))); nothing)
        for (dt, θ) in ((Float16(0.25), Float16(0.9375)), (Float16(0.0038), Float16(0.5))),
                f in (unit_rate, unit_rate!), lazy in (true, false)
            t = θ * dt
            prob = ODEProblem(f, Float16[0], (Float16(0), dt))
            sol = solve(prob, RKV76IIa(; lazy); dt, adaptive = false)
            @test only(sol(t, Val{3})) === Float16(0)
            @test sol(t, Val{3}; idxs = 1) === Float16(0)
            out = similar(prob.u0)
            sol(out, t, Val{3})
            @test only(out) === Float16(0)
            sol(out, t, Val{3}; idxs = [1])
            @test only(out) === Float16(0)
            @test sol(Float32(t), Val{3}; idxs = 1) === 0.0f0
        end
    end

    @testset "Custom scalar first derivative" begin
        unit_rate(u, p, t) = RKVScalar(1.0)
        unit_rate!(du, u, p, t) = (du[1] = RKVScalar(1.0); nothing)
        for (f, u0) in ((unit_rate, RKVScalar(0.0)), (unit_rate!, [RKVScalar(0.0)])),
                lazy in (true, false)
            prob = ODEProblem(f, u0, (0.0, 0.25))
            sol = solve(
                prob, RKV76IIa(; lazy); dt = 0.25, adaptive = false,
                abstol = 1.0e-6, reltol = 1.0e-6, internalnorm = (u, t) -> maximum(abs, u)
            )
            slope = first(sol(0.17, Val{1}))
            @test slope isa RKVScalar
            @test slope.value ≈ 1.0 atol = 1.0e-9 rtol = 0
            slope = sol(0.17, Val{1}; idxs = 1)
            @test slope isa RKVScalar
            @test slope.value ≈ 1.0 atol = 1.0e-9 rtol = 0
        end
    end

    @testset "Limited endpoint" begin
        unit_rate(u, p, t) = one.(u)
        unit_rate!(du, u, p, t) = (du .= 1; nothing)
        limit!(u, integrator, p, t) = (u .= min.(u, 0.15); nothing)
        for f in (unit_rate, unit_rate!), lazy in (true, false)
            prob = ODEProblem(f, [0.0], (0.0, 0.25))
            sol = solve(
                prob, RKV76IIa(; lazy); dt = 0.25, adaptive = false,
                step_limiter = limit!
            )
            @test sol.u[end] == [0.15]
            @test sol(sol.t[end]) == sol.u[end]
            @test sol(prevfloat(sol.t[end])) ≈ sol.u[end] atol = eps(0.15) rtol = 0
            t = 0.125
            @test only(sol(t)) ≈ 0.075 atol = 1.0e-13
            @test only(sol(t, Val{1})) ≈ 0.4 atol = 1.0e-13
            @test only(sol(t, Val{2})) ≈ 0.0 atol = 1.0e-13
            @test only(sol(t, Val{3})) ≈ 76.8 atol = 1.0e-11
        end
    end
end

@testset "RKV76IIa interpolation stages" begin
    @testset "Accepted stages" begin
        decay(u, p, t) = -u
        decay!(du, u, p, t) = (du .= -u; nothing)
        alg = RKV76IIa(lazy = false)
        for (f, u0) in ((decay, 1.0), (decay!, [1.0]))
            prob = ODEProblem(f, u0, (0.0, 2.0))
            sol = solve(
                prob, alg; dt = 2.0, abstol = 1.0e-10, reltol = 1.0e-10,
                controller = OrdinaryDiffEqCore.PIDController(0.7, -0.4, 0.0)
            )
            @test SciMLBase.successful_retcode(sol)
            @test sol.stats.nreject > 0
            @test sol.stats.naccept > 0
            for (lo, hi) in zip(sol.t, @view sol.t[2:end])
                t = (lo + hi) / 2
                @test first(sol(t)) ≈ exp(-t) atol = 1.0e-9 rtol = 0
            end

            sol = solve(
                remake(prob; tspan = (0.0, 0.5)), alg;
                dt = 0.5, dtmin = 0.5, force_dtmin = true, abstol = 1.0e-16, reltol = 1.0e-16
            )
            @test SciMLBase.successful_retcode(sol)
            @test sol.stats.naccept == 1
            @test first(sol(0.25)) ≈ exp(-0.25) atol = 1.0e-9 rtol = 0
        end
    end

    @testset "Selected components" begin
        coupled(u, p, t) = [u[2], 0.0]
        coupled!(du, u, p, t) = (du[1] = u[2]; du[2] = 0.0; nothing)
        cb = ContinuousCallback((u, t, integrator) -> t - 0.15, _ -> nothing)
        for f in (coupled, coupled!), idxs in (1, [1]),
                alg in (RKV76IIa(), OrdinaryDiffEqCore.CompositeAlgorithm((Vern6(), RKV76IIa()), _ -> 2)),
                callback in (nothing, cb)
            prob = ODEProblem(f, [1.0, 2.0], (0.0, 0.5))
            sol = solve(
                prob, alg; dt = 0.25, adaptive = false, dense = true,
                save_idxs = idxs, callback
            )
            @test sol(0.125) ≈ (idxs isa Int ? 1.25 : [1.25]) atol = 1.0e-13
            @test sol(0.125, Val{1}) ≈ (idxs isa Int ? 2.0 : [2.0]) atol = 1.0e-13
        end
    end

    @testset "History across resize" begin
        unit_rate!(du, u, p, t) = (du .= 1; nothing)
        function grow!(integrator)
            resize!(integrator, 2)
            integrator.u[2] = integrator.u[1] + 1
            return nothing
        end
        cb = DiscreteCallback((u, t, integrator) -> t == 0.5, grow!)
        prob = ODEProblem(unit_rate!, [0.0], (0.0, 1.0))
        for alg in (
                RKV76IIa(), RKV76IIa(lazy = false),
                OrdinaryDiffEqCore.CompositeAlgorithm((Vern6(), RKV76IIa()), _ -> 2),
            )
            sol = solve(prob, alg; dt = 0.25, adaptive = false, callback = cb)
            @test SciMLBase.successful_retcode(sol)
            @test sol(0.125) ≈ [0.125] atol = 1.0e-13
            @test sol(0.625) ≈ [0.625, 1.625] atol = 1.0e-13
        end
    end

    @testset "Interleaved lazy intervals" begin
        interleave = Ref(false)
        function decay!(du, u, p, t)
            du .= -u
            interleave[] && yield()
            return nothing
        end
        prob = ODEProblem(decay!, [1.0], (0.0, 0.5))
        serial = solve(prob, RKV76IIa(); dt = 0.25, adaptive = false)
        ts = (0.125, 0.375)
        expected = map(serial, ts)
        sol = solve(prob, RKV76IIa(); dt = 0.25, adaptive = false)
        interleave[] = true
        first_query, second_query = @sync begin
            first_query = @async sol(ts[1])
            second_query = @async sol(ts[2])
            (first_query, second_query)
        end
        interleave[] = false
        @test fetch(first_query) == expected[1]
        @test fetch(second_query) == expected[2]
        @test map(sol, ts) == expected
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

# Stage limiters may use `integrator.u` as a reference state. Until the final update, the
# lazy and non-lazy methods must not overwrite it with intermediate stages when limiting
# other stages (#5160). Vern6, Vern8 and Vern9 compute their last intermediate stage in
# `integrator.u` itself, so limiter calls on `integrator.u` are not checked.
@testset "Stage limiters see the unmodified state" begin
    for Alg in (Vern6, Vern7, Vern8, Vern9), lazy in (true, false)
        unmodified = Ref(true)
        function limiter!(v, integrator, p, t)
            if v !== integrator.u
                unmodified[] &= integrator.u == integrator.uprev
            end
            # Bound each stage to within 0.02 of the reference state.
            @. v = clamp(v, integrator.u - 0.02, integrator.u + 0.02)
            return nothing
        end
        prob_limiter = ODEProblem(f!, [1.0], (0.0, 0.3))
        sol = solve(
            prob_limiter, Alg(; lazy); dt = 0.1, adaptive = false,
            stage_limiter = limiter!
        )
        @test unmodified[]
        @test OrdinaryDiffEqCore.SciMLBase.successful_retcode(sol)
    end
end
