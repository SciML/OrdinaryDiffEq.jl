using OrdinaryDiffEqSDIRK, OrdinaryDiffEqDifferentiation
using OrdinaryDiffEqCore: TryAgain
using SciMLBase, Test

@testset "TryAgain refreshes a stale Jacobian after a large step change" begin
    function rober!(du, u, p, t)
        k1, k2, k3 = p
        du[1] = -k1 * u[1] + k3 * u[2] * u[3]
        du[2] = k1 * u[1] - k2 * u[2]^2 - k3 * u[2] * u[3]
        du[3] = k2 * u[2]^2
        return nothing
    end
    prob = ODEProblem(rober!, [1.0, 0.0, 0.0], (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4))
    integ = init(prob, KenCarp4(); abstol = 1.0e-8, reltol = 1.0e-5)
    while integ.iter <= 1 || integ.success_iter < 1
        step!(integ)
    end
    nl = integ.cache.nlsolver

    # Force a non-small step change (!smallstepchange) and stale J_t
    nl.cache.J_t = integ.t - 1.0
    nl.cache.W_γdt = 10.0 * nl.γ * integ.dt
    nl.status = TryAgain
    @test OrdinaryDiffEqDifferentiation.do_newJW(integ, integ.alg, nl, false) == (true, true)
end
