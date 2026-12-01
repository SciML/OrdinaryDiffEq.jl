using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqSDIRK
using SciMLBase
using SciMLOperators
using SparseArrays
using LinearAlgebra
using Random
using Test

# A `MatrixOperator` mass matrix with a concrete `jac_prototype` used to overflow the
# stack in `jacobian2W!`, which broadcast the operator into the concrete `W`.
@testset "MatrixOperator mass matrix with a sparse jac_prototype" begin
    N = 30
    A = sprand(MersenneTwister(12), N, N, 0.5) - 5I
    f!(du, u, p, t) = mul!(du, A, u)
    jac!(J, u, p, t) = (J .= A; nothing)
    u0 = ones(N)
    tspan = (0.0, 0.1)

    diagonal = sparse(Diagonal(1 .+ rand(MersenneTwister(1), N)))
    full = sparse(I, N, N) + 0.1 * sprand(MersenneTwister(123), N, N, 0.2)
    cases = (
        (diagonal, (Rosenbrock23(), Rodas5P(), ImplicitEuler(), Trapezoid())),
        (full, (ImplicitEuler(), Trapezoid())),
    )
    for (M, algs) in cases, alg in algs
        ref_f = ODEFunction(f!; jac_prototype = A, jac = jac!, mass_matrix = M)
        op_f = ODEFunction(f!; jac_prototype = A, jac = jac!, mass_matrix = MatrixOperator(M))
        ref = solve(ODEProblem(ref_f, u0, tspan), alg; reltol = 1.0e-8, abstol = 1.0e-8)
        sol = solve(ODEProblem(op_f, u0, tspan), alg; reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-6
    end
end

# The operator's stored array starts as the identity, so the result is only right if W is
# built from the mass matrix after `update_coefficients!`.
@testset "MatrixOperator mass matrix refreshed before building W" begin
    M = sparse(Diagonal([1.0, 2.0]))
    mm = MatrixOperator(sparse(1.0I, 2, 2); update_func = (A, u, p, t) -> M)
    A = sparse([-1.0 0.0; 0.0 -1.0])
    f!(du, u, p, t) = mul!(du, A, u)
    jac!(J, u, p, t) = (J .= A; nothing)
    prob = ODEProblem(
        ODEFunction(f!; jac_prototype = A, jac = jac!, mass_matrix = mm),
        ones(2), (0.0, 1.0)
    )
    for alg in (Rosenbrock23(), ImplicitEuler())
        sol = solve(prob, alg; reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        # M u' = -u, so u1 = exp(-t) and u2 = exp(-t / 2)
        @test sol.u[end] ≈ [exp(-1.0), exp(-0.5)] rtol = 1.0e-4
    end
end
