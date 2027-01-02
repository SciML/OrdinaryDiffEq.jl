using OrdinaryDiffEqVerner, Test
using OrdinaryDiffEqCore: CompositeAlgorithm
import ODEProblemLibrary: prob_ode_linear,
    linear, f_2dlinear
using OrdinaryDiffEqLowOrderRK

# scalar, not in-place
prob = prob_ode_linear
sol = solve(prob, DP5(); save_idxs = 1)
sol(0.5) # test interpolation

# vector, not in-place
prob2 = ODEProblem(linear, [0.5], (0.0, 1.0), 1.01)
sol2 = solve(prob2, DP5(); save_idxs = 1)
@test sol.t ≈ sol2.t && sol.u ≈ sol2.u
sol2(0.5)

sol2b = solve(prob2, DP5(); save_idxs = [1])
@test sol.t ≈ sol2b.t && sol.u ≈ [u[1] for u in sol2b.u]
sol2b(0.5)

# vector, in-place
prob3 = ODEProblem(f_2dlinear, [0.5], (0.0, 1.0), 1.01)
sol3 = solve(prob3, DP5(); save_idxs = 1)
@test sol.t ≈ sol3.t && sol.u ≈ sol3.u
sol3(0.5)

sol3b = solve(prob3, DP5(); save_idxs = [1])
@test sol.t ≈ sol3b.t && sol2b.u ≈ sol3b.u
sol3b(0.5)

@testset "Lazy dense output with save_idxs" begin
    oscillator(u, p, t) = [u[2], -u[1]]
    function oscillator!(du, u, p, t)
        du[1] = u[2]
        du[2] = -u[1]
        return
    end
    for rhs in (oscillator, oscillator!)
        prob = ODEProblem(rhs, [1.0, 0.0], (0.0, 1.0))
        for save_idxs in (2, [2], [2, 1])
            sol = solve(prob, Vern9(); save_idxs, dt = 0.25, adaptive = false)
            for t in 0.125:0.25:0.875
                @test sol(t) ≈ [cos(t), -sin(t)][save_idxs] atol = 1.0e-10
                @test sol(t, Val{1}) ≈ [-sin(t), -cos(t)][save_idxs] atol = 1.0e-9
            end
        end
    end

    # The second member needs extra stages only on the intervals it advances.
    prob = ODEProblem(oscillator, [1.0, 0.0], (0.0, 1.0))
    alg = CompositeAlgorithm((DP5(), Vern9()), integ -> integ.t < 0.5 ? 1 : 2)
    full = solve(prob, alg; dt = 0.25, adaptive = false)
    projected = solve(prob, alg; dt = 0.25, adaptive = false, save_idxs = [2])
    for t in 0.125:0.25:0.875
        @test only(projected(t)) ≈ full(t)[2]
    end
end
