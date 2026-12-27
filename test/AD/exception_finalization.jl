using OrdinaryDiffEq, SciMLSensitivity, Mooncake, ForwardDiff, Test
@testset "Mooncake through callback initialization and solve!" begin
    function rhs!(du, u, p, t)
        du[1] = p[1] * u[1]
        return nothing
    end
    cb = DiscreteCallback(
        (u, t, i) -> false, identity;
        initialize = (c, u, t, i) -> (i.u[1] = i.p[2]^2)
    )
    function loss(p)
        prob = ODEProblem{true, SciMLBase.FullSpecialize}(rhs!, [one(eltype(p))], (0.0, 1.0), p)
        integrator = init(prob, Tsit5(); callback = cb, dt = 0.02, adaptive = false)
        return sum(abs2, solve!(integrator).u[end])
    end
    p, v = [-0.2, 1.3], [0.3, -0.7]
    value, gradient = Mooncake.value_and_gradient!!(Mooncake.prepare_gradient_cache(loss, p), loss, p)
    expected = exp(2p[1]) * p[2]^4
    @test value ≈ expected rtol = 1.0e-9
    @test gradient[2] ≈ [2expected, 4exp(2p[1]) * p[2]^3] rtol = 1.0e-8
    _, _, hv = Mooncake.value_and_hvp!!(Mooncake.prepare_hvp_cache(loss, p), loss, v, p)
    @test hv ≈ ForwardDiff.hessian(loss, p) * v rtol = 1.0e-7
end
