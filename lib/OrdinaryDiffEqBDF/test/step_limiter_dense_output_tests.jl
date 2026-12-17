using OrdinaryDiffEqBDF, Test
using OrdinaryDiffEqCore: CompositeAlgorithm
using SciMLBase: DAEProblem, ODEProblem, ContinuousCallback

decay!(du, u, p, t) = (du .= -u; nothing)
decay(u, p, t) = -u
residual!(r, du, u, p, t) = (r .= du .+ u; nothing)
residual(du, u, p, t) = du .+ u
shrink!(u, integrator, p, t) = (u .*= 0.99; nothing)

ode_probs(tspan) = (ODEProblem(decay!, [1.0], tspan), ODEProblem(decay, [1.0], tspan))
dae_probs(tspan) = map((residual!, residual)) do f
    DAEProblem(f, [-1.0], [1.0], tspan; differential_vars = [true])
end
matches_saved(sol) = all(2:length(sol.t)) do i
    sol(sol.t[i]; continuity = :left) ≈ sol.u[i] &&
        sol(sol.t[i - 1]; continuity = :right) ≈ sol.u[i - 1]
end

cases = (
    (QNDF(), ode_probs), (FBDF(), ode_probs), (NordsieckBDF(), ode_probs),
    (CompositeAlgorithm((QNDF(), FBDF()), integrator -> 2), ode_probs),
    (DFBDF(), dae_probs), (DNordsieckBDF(), dae_probs),
)

# A limiter change Δ of the endpoint moves the step's dense output by Θ * Δ
@testset "one limited step: $(nameof(typeof(alg)))" for (alg, probs) in cases
    for prob in probs((0.0, 0.25))
        opts = (; dt = 0.25, adaptive = false)
        reference = solve(prob, alg; opts...)
        sol = solve(prob, alg; opts..., step_limiter = shrink!)
        Δ = sol.u[end] - reference.u[end]
        @test sol.u[end] ≈ 0.99 * reference.u[end]
        for θ in (0.0, 0.3, 0.5, 1.0)
            @test sol(0.25θ) ≈ reference(0.25θ) + θ * Δ
        end
        @test sol(0.1, Val{1}) ≈ reference(0.1, Val{1}) + Δ / 0.25
    end
end

@testset "dense output at every step: $(nameof(typeof(alg)))" for (alg, probs) in cases
    for prob in probs((0.0, 1.0))
        sol = solve(prob, alg; abstol = 1.0e-4, reltol = 1.0e-4, step_limiter = shrink!)
        @test matches_saved(sol)
    end
end

@testset "limiter moving an identically zero solution" begin
    prob = ODEProblem((u, p, t) -> zero(u), [0.0], (0.0, 1.0))
    set_one!(u, integrator, p, t) = (u .= 1; nothing)
    for alg in (QNDF(), FBDF(), NordsieckBDF())
        sol = solve(prob, alg; dt = 1.0, adaptive = false, step_limiter = set_one!)
        @test sol(0.5) ≈ [0.5]
    end
end

@testset "limited step truncated by a callback: $(nameof(typeof(alg)))" for alg in (
        QNDF(), FBDF(), NordsieckBDF(),
    )
    f!(du, u, p, t) = (du[1] = -u[1]; du[2] = 1; nothing)
    f(u, p, t) = [-u[1], 1.0]
    first_only!(u, integrator, p, t) = (u[1] *= 0.99; nothing)
    for rhs in (f!, f)
        events = Float64[]
        callback = ContinuousCallback(
            (u, t, integrator) -> u[2] - 0.55, integrator -> push!(events, integrator.t)
        )
        prob = ODEProblem(rhs, [1.0, 0.0], (0.0, 1.0))
        sol = solve(prob, alg; callback, step_limiter = first_only!)
        @test length(events) == 1
        @test matches_saved(sol)
    end
end
