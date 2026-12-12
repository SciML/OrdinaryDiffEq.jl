using OrdinaryDiffEqRosenbrock, SciMLBase, Test
using OrdinaryDiffEqCore: CompositeAlgorithm

decay!(du, u, p, t) = (du .= -u; nothing)
decay(u, p, t) = -u
shrink!(u, integrator, p, t) = (u .*= 0.9; nothing)
probs(tspan) = (ODEProblem(decay!, [1.0], tspan), ODEProblem(decay, [1.0], tspan))

algs = (
    Rosenbrock23(), Rosenbrock32(), Rodas5P(),
    CompositeAlgorithm((Rodas5P(), Rosenbrock23()), integrator -> 2),
)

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
        @test sol(0.1, Val{1}) ≈ reference(0.1, Val{1}) + Δ / 0.25
        saved = solve(prob, alg; opts..., step_limiter = shrink!, saveat = [0.1])
        @test only(saved.u) ≈ sol(0.1)
    end
end

@testset "halved constant solution" begin
    prob = ODEProblem((u, p, t) -> zero(u), [1.0], (0.0, 1.0))
    halve!(u, integrator, p, t) = (u .*= 0.5; nothing)
    sol = solve(prob, Rosenbrock23(); dt = 1.0, dense = true, step_limiter = halve!)
    @test sol.u[end] == [0.5]
    @test sol(1.0) ≈ [0.5]
    @test sol(0.5) ≈ [0.75]
end

@testset "limited step truncated by a callback" begin
    f!(du, u, p, t) = (du[1] = -u[1]; du[2] = 1; nothing)
    f(u, p, t) = [-u[1], 1.0]
    first_only!(u, integrator, p, t) = (u[1] *= 0.99; nothing)
    callback = ContinuousCallback((u, t, integrator) -> u[2] - 0.55, integrator -> nothing)
    for rhs in (f!, f)
        prob = ODEProblem(rhs, [1.0, 0.0], (0.0, 1.0))
        sol = solve(prob, Rosenbrock23(); callback, step_limiter = first_only!)
        @test any(t -> isapprox(t, 0.55), sol.t)
        for i in 2:length(sol.t)
            @test sol(sol.t[i]; continuity = :left) ≈ sol.u[i]
        end
    end
end

@testset "state-preserving limiter keeps analytic derivatives" begin
    # these methods only accept Float64 states and times, so differentiating them errors
    rhs(u::Vector{Float64}, p, t::Float64) = -u
    jac(u, p, t) = fill(-1.0, 1, 1)
    tgrad(u, p, t) = [0.0]
    prob = ODEProblem(ODEFunction(rhs; jac, tgrad), [1.0], (0.0, 0.2))
    for alg in (Rosenbrock23(), Rodas5P()), adaptive in (true, false)
        opts = (; dt = 0.1, dense = true, adaptive)
        reference = solve(prob, alg; opts...)
        sol = solve(prob, alg; opts..., step_limiter = Returns(nothing))
        @test sol.retcode == ReturnCode.Success
        @test sol.u == reference.u
        @test sol(0.05) == reference(0.05)
    end
    # Rosenbrock32's FSAL derivative is not f(u), so refreshing it after a limiter
    # changes the later steps and there is no unlimited reference to compare with
    sol = solve(prob, Rosenbrock32(); dt = 0.1, step_limiter = Returns(nothing))
    @test sol.retcode == ReturnCode.Success
end
