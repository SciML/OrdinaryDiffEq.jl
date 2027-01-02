using StableRNGs
using StochasticDiffEq, DiffEqNoiseProcess, Test

f(du, u, p, t) = (du .= u)
g(du, u, p, t) = (du .= u)
u0 = [0.2 0.6; 0.3 0.7; 0.4 0.8; 0.5 0.9]

W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(100))
prob = SDEProblem(f, g, u0, (0.0, 1.0), noise = W)
sol = solve(prob, SRIW1(); rng = StableRNG(100))
sol = solve(prob, SRIW1(); rng = StableRNG(100))

W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(100))
prob = SDEProblem(f, g, u0, (0.0, 1.0), noise = W)
sol = solve(prob, SRI(); rng = StableRNG(100))
sol = solve(prob, SRI(); rng = StableRNG(100))

W = WienerProcess(0.0, 0.0, 0.0, reset = false, rng = StableRNG(100))
prob = SDEProblem(f, g, u0, (0.0, 1.0), noise = W)
sol = solve(prob, SRI(); rng = StableRNG(100))
@test_throws ErrorException sol = solve(prob, SRI(); rng = StableRNG(100))

g(du, u, p, t) = (du .= 1)

W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(100))
prob = SDEProblem(f, g, u0, (0.0, 1.0), noise = W)
sol = solve(prob, SRA1(); rng = StableRNG(100))

W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(100))
prob = SDEProblem(f, g, u0, (0.0, 1.0), noise = W)
sol = solve(prob, SRA2(); rng = StableRNG(100))

W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(100))
prob = SDEProblem(f, g, u0, (0.0, 1.0), noise = W)
sol = solve(prob, SRA3(); rng = StableRNG(100))

W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(100))
prob = SDEProblem(f, g, u0, (0.0, 1.0), noise = W)
sol = solve(prob, SOSRA(); rng = StableRNG(100))

W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(100))
prob = SDEProblem(f, g, u0, (0.0, 1.0), noise = W)
sol = solve(prob, SOSRA2(); rng = StableRNG(100))

W = WienerProcess(0.0, 0.0, 0.0; rng = StableRNG(100))
prob = SDEProblem(f, g, u0, (0.0, 1.0), noise = W)
sol = solve(prob, SRA(); rng = StableRNG(100))
