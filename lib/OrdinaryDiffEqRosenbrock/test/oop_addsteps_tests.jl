using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqCore, LinearAlgebra, SparseArrays, StaticArrays, Test
import SciMLBase
using ADTypes: AutoFiniteDiff

# `_ode_addsteps!` recomputes the stages of the last step from scratch, so its dense-output
# coefficients have to match the ones stored by `perform_step!`.
rhs(u, p, t) = cos(t) .- p .* u .^ 2 .+ reverse(u)
rhs(u::Number, p, t) = cos(t) - p * u^2

# Rodas6P has the most stages, and ROS34PW3 has no `H` matrix and uses Hermite interpolation.
algs = (Rosenbrock23(), Rosenbrock32(), Rodas4(), Rodas5P(), Rodas6P(), ROS34PW3())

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
        alg in algs,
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

# Recomputing the stages must not modify results of an earlier call or the previous state
@testset "Repeated out-of-place addsteps: $(nameof(typeof(alg)))" for alg in algs
    u0 = [1.0, 1.1, 1.2]
    prob = ODEProblem{false}((u, p, t) -> rhs(u, p[1], t), u0, (0.0, 1.0), [2.0])
    integrator = init(prob, alg; dt = 0.1, adaptive = false)
    step!(integrator)
    (; k, tprev, uprev, t, f, p, cache) = integrator
    addsteps(u) = (ks = empty(k); OrdinaryDiffEqCore._ode_addsteps!(ks, tprev, uprev, u, t - tprev, f, p, cache, true); ks)

    k1 = addsteps(integrator.u)
    k1_copy, uprev_copy = deepcopy(k1), copy(uprev)

    p[1] = 3.0
    fresh = init(SciMLBase.remake(prob; p = [3.0]), alg; dt = 0.1, adaptive = false)
    step!(fresh)
    k2 = addsteps(fresh.u)
    @test k2 ≈ fresh.k rtol = 1.0e-10
    @test !(k2 ≈ k1)
    @test k1 == k1_copy
    @test uprev == uprev_copy
end

@testset "Static number of stages" begin
    (; num_stages, check_num_stages, tabtype) = OrdinaryDiffEqRosenbrock
    # All `RodasTableauAlgorithms`
    algs = (
        Rodas4, Rodas42, Rodas4P, Rodas4P2, Rodas4PW, Rodas5, Rodas5P, Rodas5Pe, Rodas5Pr, Rodas6P,
        ROS3P, Rodas3, Rodas3d, Rodas3P, Rodas23W, ROS2, ROS2PR, ROS2S, ROS3, ROS3PR, Scholz4_7,
        ROS34PW1a, ROS34PW1b, ROS34PW2, ROS34PW3, ROS34PRw, ROS3PRL, ROS3PRL2, ROK4a,
        RosShamp4, Veldd4, Velds4, GRK4T, GRK4A, Ros4LStab, RosenbrockW6S4OS,
    )
    @test Union{algs...} === OrdinaryDiffEqRosenbrock.RodasTableauAlgorithms
    @testset "$(nameof(Alg))" for Alg in algs
        tab = tabtype(Alg())(Float64, Float64)
        @test num_stages(Alg()) === Val(size(tab.A, 1))
    end
    tab = tabtype(Rodas5())(Float64, Float64)
    @test_throws DimensionMismatch check_num_stages(tab, Val(7))
end

# Both methods have 4 stages and use Hermite interpolation, which needs `f` at both ends of the
# step. The first stage already evaluates `f` at the start, and stages 3 and 4 of `RosShamp4`
# evaluate `f` at the same point.
@testset "Evaluations of f in out-of-place addsteps: $(nameof(typeof(alg)))" for
    (alg, nf) in ((RosShamp4(), 4), (ROS34PW3(), 5))

    calls = Ref(0)
    function f(u, p, t)
        # Do not count the evaluations with dual numbers for the Jacobian and time derivative
        calls[] += u isa Vector{Float64} && t isa Float64
        return -u .^ 2
    end
    integrator = init(ODEProblem{false}(f, [1.0, 2.0], (0.0, 1.0)), alg; dt = 0.1, adaptive = false)
    step!(integrator)
    (; k, tprev, uprev, u, t, p, cache) = integrator
    calls[] = 0
    OrdinaryDiffEqCore._ode_addsteps!(empty(k), tprev, uprev, u, t - tprev, integrator.f, p, cache, true)
    @test calls[] == nf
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
