using DelayDiffEq, DDEProblemLibrary
using OrdinaryDiffEqLowOrderRK
using OrdinaryDiffEqTsit5
using SciMLBase: ReturnCode
using Test

const alg = MethodOfSteps(BS3())
const prob = prob_dde_constant_1delay_ip

const dde_int = init(prob, alg)
const sol = solve!(dde_int)

@testset "reference" begin
    @test sol.errors[:l∞] < 3.0e-5
    @test sol.errors[:final] < 2.1e-5
    @test sol.errors[:l2] < 1.3e-5
end

@testset "constant lag function" begin
    # constant delay specified as lag function
    prob2 = remake(prob; constant_lags = nothing, dependent_lags = ((u, p, t) -> 1,))
    dde_int2 = init(prob2, alg)
    sol2 = solve!(dde_int2)

    @test getfield.(dde_int.tracked_discontinuities, :t) ≈
        getfield.(dde_int2.tracked_discontinuities, :t)
    @test getfield.(dde_int.tracked_discontinuities, :order) ==
        getfield.(dde_int2.tracked_discontinuities, :order)

    # worse than results above with constant delays specified as scalars
    @test sol2.errors[:l∞] < 3.2e-3
    @test sol2.errors[:final] < 1.2e-4
    @test sol2.errors[:l2] < 1.3e-3

    # simple convergence tests
    @testset "convergence" begin
        sol3 = solve(prob2, alg; abstol = 1.0e-9, reltol = 1.0e-6)

        @test sol3.errors[:l∞] < 3.0e-6
        @test sol3.errors[:final] < 1.4e-7
        @test sol3.errors[:l2] < 9.6e-7

        sol4 = solve(prob2, alg; abstol = 1.0e-13, reltol = 1.0e-13)

        @test sol4.errors[:l∞] < 6.0e-11
        @test sol4.errors[:final] < 4.7e-11
        @test sol4.errors[:l2] < 8.0e-12
    end
end

# without any delays specified is worse
@testset "without delays" begin
    prob2 = remake(prob; constant_lags = nothing)
    sol2 = solve(prob2, alg)

    @test sol2.errors[:l∞] > 5.0e-4
    @test sol2.errors[:final] > 1.0e-6
    @test sol2.errors[:l2] > 2.0e-4
end

# y'(t) = y(y(t)) (RADAR5 manual): y = t/2 up to the breaking point at t = 4
@testset "breaking points from rejected steps" begin
    f_ip(du, u, h, p, t) = (du[1] = h(p, u[1])[1]; nothing)
    f_oop(u, h, p, t) = h(p, u)
    # `p[]` holds the integrator; at the start of a rejected step the lag must see its uprev
    starts = Tuple{Float64, Float64}[]
    function lag(u, p, t)
        t == p[].t && push!(starts, (first(u), first(p[].uprev)))
        return t - first(u)
    end
    p = Ref{Any}()
    prob_ip = DDEProblem(f_ip, [1.0], (p, t) -> [0.5], (2.0, 5.0), p; dependent_lags = (lag,))
    prob_oop = DDEProblem(f_oop, 1.0, (p, t) -> 0.5, (2.0, 5.0), p; dependent_lags = (lag,))

    for prob in (prob_ip, prob_oop)
        empty!(starts)
        integrator = init(prob, MethodOfSteps(Tsit5()); reltol = 1.0e-8, abstol = 1.0e-8)
        p[] = integrator
        sol = solve!(integrator)
        @test minimum(abs.(sol.t .- 4)) < 1.0e-8
        @test length(starts) > 1
        @test all(u ≈ uprev for (u, uprev) in starts)
    end
end

# y' = y(t - τ), τ' = -10: the jump of y at t0 arrives where t - τ(t) crosses t0, and the
# breaking point found there must not come back as a tstop at the start of the next step
@testset "no breaking point at the start of a step" begin
    for τ0 in 1.0:20.0, alg in (Tsit5(), BS3())
        f(du, u, h, p, t) = (du[1] = h(p, t - u[2]; idxs = 1); du[2] = -10; nothing)
        h(p, t; idxs = nothing) = idxs === nothing ? [0.0, τ0] : (idxs == 1 ? 0.0 : τ0)
        prob = DDEProblem(
            f, [1.0, τ0], h, (1000.0, 1000.0 + τ0 / 10.5); dependent_lags = ((u, p, t) -> u[2],)
        )
        sol = solve(prob, MethodOfSteps(alg); reltol = 1.0e-6, abstol = 1.0e-6)
        @test sol.retcode == ReturnCode.Success
    end
end
