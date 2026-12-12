using OrdinaryDiffEqFIRK, Test

decay!(du, u, p, t) = (du .= -u; nothing)
decay(u, p, t) = -u
shrink!(u, integrator, p, t) = (u .*= 0.9; nothing)
probs(tspan) = (ODEProblem(decay!, [1.0], tspan), ODEProblem(decay, [1.0], tspan))

algs = (RadauIIA3(), RadauIIA5(), RadauIIA9(), AdaptiveRadau())

# A limiter change Δ of the endpoint moves the step's dense output by Θ * Δ
@testset "one limited step: $(nameof(typeof(alg)))" for alg in algs
    for prob in probs((0.0, 0.25))
        opts = (; dt = 0.25, adaptive = false)
        reference = solve(prob, alg; opts...)
        sol = solve(prob, alg; opts..., step_limiter = shrink!)
        Δ = sol.u[end] - reference.u[end]
        @test sol.u[end] ≈ 0.9 * reference.u[end]
        for θ in (0.0, 0.3, 0.5, 1.0)
            @test sol(0.25θ) ≈ reference(0.25θ) + θ * Δ
        end
    end
end

@testset "dense output at every step: $(nameof(typeof(alg)))" for alg in algs
    for prob in probs((0.0, 1.0))
        sol = solve(prob, alg; step_limiter = shrink!)
        @test all(i -> sol(sol.t[i]; continuity = :left) ≈ sol.u[i], 2:length(sol.t))
    end
end
