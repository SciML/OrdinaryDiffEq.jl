using OrdinaryDiffEq, SciMLSensitivity, SparseArrays, Test
using DifferentiationInterface: DifferentiationInterface, AutoForwardDiff, AutoMooncake
import ForwardDiff, Mooncake

# The interpolation of the solution keeps the solver cache, with a sparse factorization in it.
@testset "Mooncake through a solve with a sparse Jacobian, $(nameof(typeof(alg)))" for alg in
    (FBDF(), Rodas5P())

    n = 10
    function diffusion!(du, u, p, t)
        for i in 1:n
            left = i > 1 ? u[i - 1] : zero(eltype(u))
            right = i < n ? u[i + 1] : zero(eltype(u))
            du[i] = p[1] * (left - 2u[i] + right) - p[2] * u[i]^2
        end
        return nothing
    end
    jac_prototype = spdiagm(-1 => ones(n - 1), 0 => ones(n), 1 => ones(n - 1))
    prob = ODEProblem(ODEFunction(diffusion!; jac_prototype), ones(n), (0.0, 1.0), [10.0, 0.5])
    kwargs = (; saveat = 0.25, abstol = 1.0e-9, reltol = 1.0e-9)
    loss(p; kw...) = sum(abs2, Array(solve(remake(prob; p), alg; kwargs..., kw...)))
    gradient = DifferentiationInterface.gradient(
        p -> loss(p; sensealg = GaussAdjoint()), AutoMooncake(), prob.p
    )
    @test gradient ≈ DifferentiationInterface.gradient(loss, AutoForwardDiff(), prob.p) rtol = 1.0e-5
end
