using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqCore, LinearAlgebra, SparseArrays, StaticArrays, Test
import SciMLBase
using ADTypes: AutoFiniteDiff

# `_ode_addsteps!` recomputes the stages of the last step from scratch, so its dense-output
# coefficients have to match the ones stored by `perform_step!`.
rhs(u, p, t) = cos(t) .- p .* u .^ 2 .+ reverse(u)
rhs(u::Number, p, t) = cos(t) - p * u^2

# `StaticWOperator` stores an inverse for up to 7 states and an LU factorization above that.
states = (
    1.5,
    [1.0 + 0.1i for i in 1:3],
    SVector(ntuple(i -> 1.0 + 0.1i, 3)),
    SVector(ntuple(i -> 1.0 + 0.1i, 10)),
)
mass_matrices(::Number) = (I,)
mass_matrices(u::Vector) = (I, Diagonal(1.0 .+ eachindex(u)))
mass_matrices(u::SVector) = (I, SMatrix{length(u), length(u)}(Diagonal(1.0 .+ eachindex(u))))

@testset "Out-of-place addsteps" begin
    @testset "$(nameof(typeof(alg))), $(typeof(u0)), $(nameof(typeof(mass_matrix)))" for
        alg in (Rosenbrock23(), Rosenbrock32(), Rodas4(), Rodas5P()),
            u0 in states, mass_matrix in mass_matrices(u0)

        prob = ODEProblem(ODEFunction{false}(rhs; mass_matrix), u0, (0.0, 1.0), 2.0)
        integrator = init(prob, alg; dt = 0.1, adaptive = false)
        step!(integrator)
        (; k, tprev, uprev, u, t, f, p, cache) = integrator

        k_addsteps = empty(k)
        OrdinaryDiffEqCore._ode_addsteps!(k_addsteps, tprev, uprev, u, t - tprev, f, p, cache, true)
        @test length(k_addsteps) == length(k)
        # Compare the norms over all coefficients: the higher-order ones nearly cancel.
        @test k_addsteps ≈ k rtol = 1.0e-10
    end
end

# Independent reference: the recomputed dense output of `u' = A u` converges to `exp(A t) u0`
# with the order of the interpolant. The error within one step has one order more.
@testset "Out-of-place addsteps, exact solution: $(nameof(typeof(alg))), $(nameof(typeof(u0)))" for
    (alg, order) in ((Rosenbrock23(), 2), (Rosenbrock32(), 2), (Rodas4(), 3), (Rodas5P(), 4)),
        u0 in ([1.0, 2.0], SVector(1.0, 2.0))

    A = SMatrix{2, 2}(-1.0, 0.5, 1.0, -2.0)
    prob = ODEProblem{false}((u, p, t) -> A * u, u0, (0.0, 1.0))
    errors = map((0.04, 0.02)) do dt
        integrator = init(prob, alg; dt, adaptive = false)
        step!(integrator)
        (; k, tprev, uprev, u, f, p, cache) = integrator
        foreach(i -> k[i] = zero(k[i]), eachindex(k))
        OrdinaryDiffEqCore._ode_addsteps!(k, tprev, uprev, u, dt, f, p, cache, true)
        return maximum(θ -> norm(integrator(θ * dt) - exp(A * θ * dt) * u0), (0.25, 0.5, 0.75))
    end
    @test log2(errors[1] / errors[2]) ≈ order + 1 atol = 0.2
end

# If the parameters are changed after a step, `W` can be singular when the stages are recomputed
@testset "Out-of-place addsteps with a singular W: $(nameof(typeof(alg)))" for
    (alg, gamma) in ((Rosenbrock23(), 1 / (2 + sqrt(2))), (Rosenbrock32(), 1 / (2 + sqrt(2))), (Rodas4(), 0.25))

    prob = ODEProblem{false}((u, p, t) -> p[1] .* u, [1.0, 1.0], (0.0, 1.0), [-1.0])
    integrator = init(prob, alg; dt = 0.5, adaptive = false)
    step!(integrator)
    integrator.p[1] = inv(0.4 * gamma)
    @test_throws SingularException(1) SciMLBase.change_t_via_interpolation!(integrator, 0.4, Val{true})
end

# The zero pivot of a dense `W` without structure
@testset "Out-of-place addsteps with a singular dense W: $(nameof(typeof(alg)))" for
    (alg, gamma) in ((Rosenbrock23(), 1 / (2 + sqrt(2))), (Rosenbrock32(), 1 / (2 + sqrt(2))), (Rodas4(), 0.25))

    # `W = p * [1 1; 1 1]` has rank 1, so the second pivot is zero
    rhs_dense(u, p, t) = p[1] .* [u[1] + u[2], u[1] + u[2]] .+ p[2] .* u
    prob = ODEProblem{false}(rhs_dense, [1.0, 1.0], (0.0, 1.0), [-1.0, 0.0])
    integrator = init(prob, alg; dt = 0.5, adaptive = false)
    step!(integrator)
    integrator.p[2] = inv(0.4 * gamma)
    @test_throws SingularException(2) SciMLBase.change_t_via_interpolation!(integrator, 0.4, Val{true})
end

# `\` solves with a diagonal or triangular matrix of any type without factorizing it, and it
# supports more sparse matrices than `lu`
@testset "Out-of-place addsteps with a structured W" begin
    addsteps_W(W) = OrdinaryDiffEqRosenbrock._addsteps_W(lu(W), W)
    @testset "$wrap" for wrap in (identity, sparse, W -> view(W, :, :), W -> view(W, [1, 2], [1, 2]))
        for W in ([2.0 0.0; 0.0 3.0], [2.0 1.0; 0.0 3.0], [2.0 0.0; 1.0 3.0])
            @test addsteps_W(wrap(W)) isa typeof(wrap(W))
        end
        W = wrap([2.0 1.0; 1.0 3.0])
        @test addsteps_W(W) isa (W isa SparseMatrixCSC ? SparseMatrixCSC : Factorization)
    end
    @test addsteps_W(Diagonal([2.0, 3.0])) isa Diagonal
    @test addsteps_W(UpperTriangular([2.0 1.0; 0.0 3.0])) isa UpperTriangular

    # Independent reference: `u' = -u + p u^2` has the solution `1 / (p + (1 - p) exp(t))`
    @testset "$(nameof(typeof(alg)))" for (alg, rtol) in
        ((Rosenbrock23(autodiff = AutoFiniteDiff()), 1.0e-4), (Rodas5P(autodiff = AutoFiniteDiff()), 1.0e-6))

        p = big"0.01"
        prob = ODEProblem{false}((u, p, t) -> @.(-u + p * u^2), ones(BigFloat, 4), (big"0.0", big"1.0"), p)
        integrator = init(prob, alg; dt = big"0.1", adaptive = false)
        step!(integrator)
        SciMLBase.change_t_via_interpolation!(integrator, big"0.05", Val{true})
        for t in (big"0.0125", big"0.025", big"0.05")
            @test integrator(t) ≈ fill(inv(p + (1 - p) * exp(t)), 4) rtol = rtol
        end
    end

    # The recomputed Jacobian of a sparse right-hand side is sparse, and there is no sparse LU
    # factorization for `BigFloat`. Exact solution: `exp(-t)`
    @testset "Sparse: $(nameof(typeof(alg))), $A" for (alg, rtol) in
            ((Rosenbrock23(autodiff = AutoFiniteDiff()), 1.0e-4), (Rodas5P(autodiff = AutoFiniteDiff()), 1.0e-6)),
            A in (BigFloat[-1 0; 0 -1], BigFloat[-2 1; 1 -2])

        f = ODEFunction{false}(
            (u, p, t) -> sparsevec(A * u); jac = (u, p, t) -> A, tgrad = (u, p, t) -> zero(u)
        )
        prob = ODEProblem(f, ones(BigFloat, 2), (big"0.0", big"1.0"))
        integrator = init(prob, alg; dt = big"0.1", adaptive = false)
        step!(integrator)
        SciMLBase.change_t_via_interpolation!(integrator, big"0.05", Val{true})
        for t in (big"0.0125", big"0.025", big"0.05")
            @test integrator(t) ≈ fill(exp(-t), 2) rtol = rtol
        end
    end
end
