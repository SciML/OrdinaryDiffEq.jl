using OrdinaryDiffEqExtrapolation
using LinearSolve: KLUFactorization, KrylovJL_GMRES, LUFactorization
using LinearAlgebra, SparseArrays, Test

coupling(t) = max(t - 0.5, 0.0)

function rhs!(du, u, p, t)
    @. du = -u
    du[1] += coupling(t) * u[2]
    return nothing
end

function jac!(J, u, p, t)
    J[1, 1] = J[2, 2] = J[3, 3] = -1
    J[1, 2] = coupling(t)
    return nothing
end

exact(t) = exp(-t) .* [1 + coupling(t)^2 / 2, 1, 1]

# (3, 1) is a stored zero that `jac!` never writes
prototype = sparse([1, 2, 3, 1, 3], [1, 2, 3, 2, 1], [1.0, 1.0, 1.0, 1.0, 0.0])

# `Diagonal(ones(3))` takes the general mass matrix assembly of `W`, `I` the scalar one
@testset "$Alg, mass matrix $(nameof(typeof(mass_matrix)))" for Alg in (
            ImplicitEulerExtrapolation, ImplicitDeuflhardExtrapolation,
            ImplicitHairerWannerExtrapolation, ImplicitEulerBarycentricExtrapolation,
        ),
        mass_matrix in (I, Diagonal(ones(3)))

    f = ODEFunction(rhs!; jac = jac!, jac_prototype = prototype, mass_matrix)
    problem = ODEProblem(f, ones(3), (0.0, 1.0))

    @testset "threading = $threading, linsolve = $(nameof(typeof(linsolve)))" for threading in (
                false, true,
            ),
            linsolve in (nothing, KLUFactorization(), KrylovJL_GMRES())

        integ = init(
            problem, Alg(; threading, linsolve);
            abstol = 1.0e-9, reltol = 1.0e-9, tstops = [0.5]
        )
        @test integ.cache.J isa SparseMatrixCSC
        @test nnz(integ.cache.J) == nnz(prototype)
        @test all(W -> W isa SparseMatrixCSC && nnz(W) == nnz(prototype), integ.cache.W)
        sol = solve!(integ)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] ≈ exact(1.0) rtol = 1.0e-7
    end

    alg = Alg(; threading = false, linsolve = LUFactorization(; check_pattern = false))
    @test init(problem, alg).cache.W[1] isa SparseMatrixCSC
end
