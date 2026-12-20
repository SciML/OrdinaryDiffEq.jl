using OrdinaryDiffEqBDF: FBDF, NLNewton, ODEFunction, ODEProblem, init, solve!
using OrdinaryDiffEqRosenbrock: Rodas5P
using LinearSolve: KLUFactorization, NonstructuralZeros
using SparseArrays: spdiagm, nonzeros
using Test

@testset "Sparse-zero policy reaches the ODE linear cache" begin
    rhs!(du, u, p, t) = (du .= -u)
    function jac!(J, u, p, t)
        fill!(nonzeros(J), 0.0)
        for i in eachindex(u)
            J[i, i] = -1.0
        end
        return nothing
    end
    u0 = ones(4)
    prototype = spdiagm(0 => fill(-1.0, 4), 1 => zeros(3))
    prob = ODEProblem(ODEFunction(rhs!; jac = jac!, jac_prototype = prototype), u0, (0.0, 0.5))

    for mode in (NonstructuralZeros.Auto, NonstructuralZeros.None)
        rodas = init(prob, Rodas5P(linsolve = KLUFactorization(), nonstructural_zeros = mode); dt = 0.01)
        fbdf = init(
            prob, FBDF(linsolve = KLUFactorization(), nlsolve = NLNewton(nonstructural_zeros = mode));
            dt = 0.01
        )
        @test rodas.cache.linsolve.assumptions.nonstructural_zeros == mode
        @test fbdf.cache.nlsolver.cache.linsolve.assumptions.nonstructural_zeros == mode
        for integrator in (rodas, fbdf)
            @test solve!(integrator).u[end] ≈ exp(-0.5) .* u0 rtol = 2.0e-3
        end
    end

    @test Rodas5P().nonstructural_zeros == NonstructuralZeros.Auto
    @test NLNewton().nonstructural_zeros == NonstructuralZeros.Auto
end
