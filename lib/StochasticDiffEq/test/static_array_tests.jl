using StableRNGs
using StaticArrays, StochasticDiffEq, Test

f(du, u, p, t) = (du .= u)

u0 = zeros(MVector{2, Float64}, 2) .+ (ones(2),)
u0[1] = ones(MVector{2, Float64}) .+ ones(2)
ode = SDEProblem(f, f, u0, (0.0, 1.0))
@test_broken sol = solve(ode, EM(), dt = 1.0e-2, rng = StableRNG(100))
@test_broken sol = solve(ode, SRIW1(); rng = StableRNG(100))

u0 = zeros(SVector{2, Float64}, 2) .+ (ones(2),)
u0[1] = ones(SVector{2, Float64}) .+ ones(2)
ode = SDEProblem(f, f, u0, (0.0, 1.0))
@test_broken sol = solve(ode, EM(), dt = 1.0e-2, rng = StableRNG(100))
@test_broken sol = solve(ode, SRIW1(), dt = 1.0e-2, rng = StableRNG(100))

u0 = ones(MVector{2, Float64})
ode = SDEProblem(f, f, u0, (0.0, 1.0))
sol = solve(ode, EM(), dt = 1.0e-2, rng = StableRNG(100))
sol = solve(ode, SRIW1(); rng = StableRNG(100))

u0 = ones(SVector{2, Float64})
f(u, p, t) = u
prob = SDEProblem(f, f, u0, (0.0, 1.0))
sol = solve(ode, EM(), dt = 1.0e-2, rng = StableRNG(100))
sol = solve(ode, SRIW1(); rng = StableRNG(100))
