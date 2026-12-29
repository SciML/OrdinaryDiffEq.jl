using OrdinaryDiffEq, Test
import ODEProblemLibrary: prob_ode_linear, prob_ode_2Dlinear
using OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqSDIRK

prob_forward = prob_ode_linear
prob_reverse = remake(prob_forward, tspan = (1.0, 0.0))

for prob in [prob_forward, prob_reverse]
    tdir = sign(prob.tspan[2] - prob.tspan[1])

    sol = solve(prob, DP5(), dt = 1 // 2^(2), save_everystep = false)
    sol2 = solve(prob, DP5(), dt = 1 // 2^(2), save_everystep = false, saveat = [1 / 2])

    @test sort!(symdiff(sol.t, sol2.t)) == [0.0, 1 / 2, 1.0]

    sol2 = solve(
        prob, DP5(), dt = 1 // 2^(2), save_everystep = false,
        saveat = [0.0, 1 / 2, 1.0]
    )

    @test symdiff(sol.t, sol2.t) == [1 / 2]

    sol2 = solve(prob, DP5(), dt = 1 // 2^(2), save_everystep = false, saveat = 1 / 2)

    @test sort!(symdiff(sol.t, sol2.t)) == [1 / 2]

    sol3 = solve(
        prob, DP5(), dt = 1 // 2^(2), save_everystep = false, saveat = [1 / 2],
        tstops = [1 / 2]
    )

    @test sol3.t == [1 / 2]

    sol3 = solve(prob, DP5(), dt = 1 // 2^(2), saveat = [0.0, 1 / 2, 1.0], tstops = [1 / 2])

    @test tdir > 0 ? sol3.t == [0.0, 1 / 2, 1.0] : sol3.t == [1.0, 1 / 2, 0.0]

    sol3 = solve(prob, DP5(), dt = 1 // 2^(2), saveat = 1 / 10, tstops = [1 / 2])

    @show tdir > 0
    @test tdir > 0 ? sol3.t == collect(0.0:0.1:1.0) : sol3.t == collect(1.0:-0.1:0.0)
end

sol = solve(prob_forward, RK4(), dt = 1 / 2^(2), save_everystep = true, adaptive = false)
sol2 = solve(
    prob_forward, RK4(), dt = 1 / 2^(2), save_everystep = true, adaptive = false,
    saveat = [0.125, 0.6, 0.61, 0.8]
)
@test sol.retcode == sol2.retcode == ReturnCode.Success
@test symdiff(sol.t, sol2.t) == [0.125, 0.6, 0.61, 0.8]

sol = solve(prob_forward, Rosenbrock32(), dt = 1 / 2^(2), save_everystep = true)
sol2 = solve(
    prob_forward, Rosenbrock32(), dt = 1 / 2^(2), save_everystep = true,
    saveat = [0.125, 0.6, 0.61, 0.8]
)

@test sol.retcode == sol2.retcode == ReturnCode.Success
@test symdiff(sol.t, sol2.t) == [0.125, 0.6, 0.61, 0.8]

sol = solve(prob_forward, Trapezoid(), dt = 1 / 2^(2), save_everystep = true)
sol2 = solve(
    prob_forward, Trapezoid(), dt = 1 / 2^(2), save_everystep = true,
    saveat = [0.125, 0.6, 0.61, 0.8]
)

@test sol.retcode == sol2.retcode == ReturnCode.Success
@test symdiff(sol.t, sol2.t) == [0.125, 0.6, 0.61, 0.8]

sol = solve(prob_reverse, RK4(), dt = 1 / 2^(2), save_everystep = true, adaptive = false)
sol2 = solve(
    prob_reverse, RK4(), dt = 1 / 2^(2), save_everystep = true, adaptive = false,
    saveat = [0.8, 0.61, 0.6, 0.125]
)

@test sol.retcode == sol2.retcode == ReturnCode.Success
@test symdiff(sol.t, sol2.t) == [0.8, 0.61, 0.6, 0.125]

sol = solve(prob_reverse, Rosenbrock32(), dt = 1 / 2^(2), save_everystep = true)
sol2 = solve(
    prob_reverse, Rosenbrock32(), dt = 1 / 2^(2), save_everystep = true,
    saveat = [0.8, 0.61, 0.6, 0.125]
)

@test sol.retcode == sol2.retcode == ReturnCode.Success
@test symdiff(sol.t, sol2.t) == [0.8, 0.61, 0.6, 0.125]

sol = solve(prob_reverse, Trapezoid(), dt = 1 / 2^(2), save_everystep = true)
sol2 = solve(
    prob_reverse, Trapezoid(), dt = 1 / 2^(2), save_everystep = true,
    saveat = [0.8, 0.61, 0.6, 0.125]
)

@test sol.retcode == sol2.retcode == ReturnCode.Success
@test symdiff(sol.t, sol2.t) == [0.8, 0.61, 0.6, 0.125]

prob = prob_ode_2Dlinear

sol = solve(prob, DP5(), dt = 1 // 2^(2), save_everystep = true)
sol2 = solve(
    prob, DP5(), dt = 1 // 2^(2), save_everystep = true,
    saveat = [0.0, 1 / 2, 1.0]
)

@test sol.retcode == sol2.retcode == ReturnCode.Success
@test symdiff(sol.t, sol2.t) == [1 / 2]

sol = solve(prob, RK4(), dt = 1 / 2^(2), save_everystep = true, adaptive = false)
sol2 = solve(
    prob, RK4(), dt = 1 / 2^(2), save_everystep = true, adaptive = false,
    saveat = [0.0, 0.125, 0.6, 0.61, 0.8, 1.0]
)

@test sol.retcode == sol2.retcode == ReturnCode.Success
@test symdiff(sol.t, sol2.t) == [0.125, 0.6, 0.61, 0.8]

sol = solve(prob, Rosenbrock32(), dt = 1 / 2^(2), save_everystep = true)
sol2 = solve(
    prob, Rosenbrock32(), dt = 1 / 2^(2), save_everystep = true,
    saveat = [0.125, 0.6, 0.61, 0.8]
)

@test sol.retcode == sol2.retcode == ReturnCode.Success
@test symdiff(sol.t, sol2.t) == [0.125, 0.6, 0.61, 0.8]

sol = solve(prob, Trapezoid(), dt = 1 / 2^(2), save_everystep = false)
sol2 = solve(prob, Trapezoid(), dt = 1 / 2^(2), saveat = [0.125, 0.6, 0.61, 0.8])

@test sol.retcode == sol2.retcode == ReturnCode.Success
@test sort!(symdiff(sol.t, sol2.t)) == [0.0, 0.125, 0.6, 0.61, 0.8, 1.0]

sol = solve(
    prob, Trapezoid(), dt = 1 / 2^(2), save_everystep = true, dense = false,
    saveat = [0, 0.125, 0.6, 0.61, 0.8]
)

@test sol.retcode == ReturnCode.Success
@test !(sol.t[2] ≈ 0)

# Test Iterators

sol2 = solve(
    prob, DP5(), dt = 1 // 2^(2), save_everystep = false, dense = false,
    saveat = 0:(1 // 100):1
)

@test sol2.retcode == ReturnCode.Success
@test sol2.t ≈ collect(0:(1 // 100):1)

sol2 = solve(
    prob, DP5(), dt = 1 // 2^(2), save_everystep = false, dense = false,
    saveat = range(0, stop = 1, length = 100)
)

@test sol2.retcode == ReturnCode.Success
@test sol2.t ≈ range(0, stop = 1, length = 100)

f = (du, u, p, t) -> prob.f(du, u, p, t)
prob2 = ODEProblem(f, vec(prob.u0), prob.tspan, 1.01)

sol2 = solve(prob2, DP5(), dt = 1 // 2^(2), saveat = 0.1, save_idxs = 1:2:5)

for u in sol2.u
    @test length(u) == 3
end

sol2 = solve(
    prob2, DP5(), dt = 1 // 2^(2), saveat = 0.1, save_idxs = 1:2:5,
    save_everystep = true
)

sol = solve(prob2, DP5(), dt = 1 // 2^(2), save_start = false)

@test sol.t[1] == 1 // 2^(2)

# Test save_on switch
sol = solve(prob, DP5(), save_on = false, save_start = false, save_end = false)
@test isempty(sol.t) && isempty(sol.u)
sol = solve(
    prob, DP5(), saveat = 0.2, save_on = false, save_start = false,
    save_end = false
)
@test isempty(sol.t) && isempty(sol.u)

small_f(u, p, t) = u
u0 = 1.0
tspan = (0.0, 15.0)
prob = ODEProblem(small_f, u0, tspan)
sol = solve(prob, Tsit5(), saveat = 4.0)
@test sol.t == [0.0, 4, 8, 12, 15]

_saveat = [0.0, 0.25, 0.5, 1.0]
integ = init(ODEProblem((u, p, t) -> u, 0.0, (0.0, 1.0)), Tsit5(), saveat = _saveat)
add_tstop!(integ, 2.0)
solve!(integ)
@test integ.sol.t == _saveat

integ = init(
    ODEProblem((u, p, t) -> u, 0.0, (0.0, 1.0)), Tsit5(), saveat = _saveat,
    save_end = true
)
add_tstop!(integ, 2.0)
solve!(integ)
@test integ.sol.t == [0.0, 0.25, 0.5, 1.0, 2.0]

integ = init(
    ODEProblem((u, p, t) -> u, 0.0, (0.0, 1.0)), Tsit5(), saveat = _saveat,
    save_end = false
)
add_tstop!(integ, 2.0)
solve!(integ)
@test integ.t == 2.0
@test integ.sol.t == _saveat[1:(end - 1)]

_reverse_saveat = reverse(_saveat)
integ = init(
    ODEProblem((u, p, t) -> u, 0.0, (1.0, 0.0)), Tsit5(), saveat = _reverse_saveat,
    save_end = false
)
add_tstop!(integ, -1.0)
solve!(integ)
@test integ.t == -1.0
@test integ.sol.t == _reverse_saveat[1:(end - 1)]

# Catch save for maxiters
ode = ODEProblem((u, p, t) -> u, 1.0, (0.0, 1.0))
sol = solve(ode, Tsit5(), save_everystep = false) # okay, as expected
@test length(sol.t) == 2
@info "Warning Expected"
sol = solve(ode, Tsit5(), save_everystep = false, maxiters = 3) # doesn't save the final solution anymore!
@test length(sol.t) == 2

# Check that calck is appropriately set with just saveat
# https://discourse.julialang.org/t/dp5-algorithm-failing-to-solve-simple-sir-problem/64835
function SIR!(du, u, pars, t)
    β, γ = pars
    S, I, R = u

    dS = -β * S * I
    dI = β * S * I - γ * I
    dR = γ * I
    du .= [dS, dI, dR]
    return
end

t_obs = collect(0:1.0:218)
prob = ODEProblem(SIR!, [0.99, 0.01, 0.0], (t_obs[1], t_obs[end]), [0.2, 0.15])
sol = solve(prob, DP5(), reltol = 1.0e-6, abstol = 1.0e-6, saveat = t_obs)
@test maximum(maximum, sol.u) <= 1
@test minimum(minimum, sol.u) >= 0

@testset "Proper save_start and save_end behavior" begin
    function f2(du, u, p, t)
        du[1] = -cos(u[1]) * u[1]
    end
    prob = ODEProblem(f2, [10], (0.0, 0.4))

    @test solve(prob, Tsit5(); saveat = 0:0.1:0.4).t == [0.0; 0.1; 0.2; 0.3; 0.4]
    @test solve(prob, Tsit5(); saveat = 0:0.1:0.4, save_start = true, save_end = true).t ==
        [0.0; 0.1; 0.2; 0.3; 0.4]
    @test solve(
        prob, Tsit5(); saveat = 0:0.1:0.4, save_start = false, save_end = false
    ).t ==
        [0.1; 0.2; 0.3]

    ts = solve(prob, Tsit5()).t
    @test 0.0 in ts
    @test 0.4 in ts
    ts = solve(prob, Tsit5(); save_start = true, save_end = true).t
    @test 0.0 in ts
    @test 0.4 in ts
    ts = solve(prob, Tsit5(); save_start = false, save_end = false).t
    @test 0.0 ∉ ts
    @test 0.4 ∉ ts

    @test solve(prob, Tsit5(); saveat = [0.2]).t == [0.2]
    @test solve(prob, Tsit5(); saveat = [0.2], save_start = true, save_end = true).t ==
        [0.0; 0.2; 0.4]
    @test solve(prob, Tsit5(); saveat = [0.2], save_start = false, save_end = false).t ==
        [0.2]
end
