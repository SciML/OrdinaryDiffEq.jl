using OrdinaryDiffEqCore, OrdinaryDiffEqSDIRK, Test

# Issue #5145: after a rejected step, `step_reject_controller!` resets the Newton
# contraction-rate estimate `prev_θ` of the cache's nonlinear solver to 1.
function vdp!(du, u, p, t)
    du[1] = u[2]
    du[2] = p * ((1 - u[1]^2) * u[2] - u[1])
    return nothing
end
vdp(u, p, t) = [u[2], p * ((1 - u[1]^2) * u[2] - u[1])]

@testset "step_reject_controller! resets prev_θ ($(nameof(typeof(alg))), iip = $iip)" for alg in (
            ImplicitEuler(), TRBDF2(), KenCarp4(),
        ),
        iip in (true, false)

    prob = ODEProblem(iip ? vdp! : vdp, [2.0, 0.0], (0.0, 1.0), 1.0e3)
    integrator = init(prob, alg)
    step!(integrator)
    nlsolver = integrator.cache.nlsolver
    nlsolver.prev_θ = 0.5
    OrdinaryDiffEqCore.step_reject_controller!(integrator, integrator.alg)
    @test nlsolver.prev_θ == 1
end
