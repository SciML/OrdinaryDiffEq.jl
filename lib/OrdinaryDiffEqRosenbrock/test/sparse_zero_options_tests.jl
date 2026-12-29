using OrdinaryDiffEqRosenbrock: Rodas5P, ODEFunction, ODEProblem, init, solve!
using LinearSolve: KLUFactorization, NonstructuralZeros
using SparseArrays: spdiagm
using Test

@testset "Sparse-zero policy reaches the Rosenbrock linear cache" begin
    u0 = ones(4)
    rhs!(du, u, p, t) = (du .= -u)
    prototype = spdiagm(0 => -u0, 1 => zeros(3))
    jac!(J, u, p, t) = (copyto!(J, prototype); nothing)
    prob = ODEProblem(ODEFunction(rhs!; jac = jac!, jac_prototype = prototype), u0, (0.0, 0.5))

    for mode in (NonstructuralZeros.Auto, NonstructuralZeros.None)
        alg = Rodas5P(linsolve = KLUFactorization(), nonstructural_zeros = mode)
        rodas = init(prob, alg; dt = 0.01)
        @test rodas.cache.linsolve.assumptions.nonstructural_zeros == mode
        @test solve!(rodas).u[end] ≈ exp(-0.5) .* u0 rtol = 2.0e-3
    end

    @test Rodas5P().nonstructural_zeros == NonstructuralZeros.Auto
end
