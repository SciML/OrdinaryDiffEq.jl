import ODEProblemLibrary: prob_ode_vanderpol_stiff
using SciMLOperators
using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqBDF
using OrdinaryDiffEqSDIRK: TRBDF2
using OrdinaryDiffEqCore: get_W, get_W_γdt
using SciMLBase: set_proposed_dt!
using LinearAlgebra
using LinearSolve
using Test

function shifted_W_operator(J)
    gamma_op = ScalarOperator(
        0.0;
        update_func = (old_val, u, p, t; gamma) -> gamma,
        accepted_kwargs = Val((:gamma,))
    )
    transform_op = ScalarOperator(
        0.0;
        update_func = (old_op, u, p, t; gamma) -> inv(gamma),
        accepted_kwargs = Val((:gamma,))
    )
    return -(I - gamma_op * J) * transform_op
end

for prob in (prob_ode_vanderpol_stiff,)
    # Ensure all solutions use the same linear solve for fair comparison.
    for alg in (
            Rosenbrock23(linsolve = KrylovJL_GMRES()),
            FBDF(linsolve = KrylovJL_GMRES()),
        )
        # Manually construct a custom W operator using the Jacobian
        N = length(prob.u0)
        J_op = MatrixOperator(zeros(N, N); update_func! = prob.f.jac)
        W_op = shifted_W_operator(J_op)

        # Make problem with custom MatrixOperator jac_prototype
        f_J = ODEFunction(prob.f.f; jac_prototype = J_op)
        prob_J = remake(prob; f = f_J)

        # Test that the custom jacobian is used
        integrator = init(prob_J, Rosenbrock23())
        @test integrator.cache.J isa typeof(J_op)

        # Make problem with custom SciMLOperator W_prototype
        f_W = ODEFunction(prob.f.f; jac_prototype = J_op, W_prototype = W_op)
        prob_W = remake(prob; f = f_W)

        # Test that the custom W operator is used
        integrator = init(prob_W, alg)
        if hasproperty(integrator.cache, :W)
            @test integrator.cache.W isa typeof(W_op)
        elseif hasproperty(integrator.cache.nlsolver.cache, :W)
            @test integrator.cache.nlsolver.cache.W isa typeof(W_op)
        else
            error("W-prototype test expected W in integrator.cache or integrator.cache.nlsolver.cache")
        end

        # Run solves
        sol = solve(prob, alg; abstol = 1.0e-7, reltol = 1.0e-4)
        sol_J = solve(prob_J, alg; abstol = 1.0e-7, reltol = 1.0e-4) # note: direct linsolve in this case is broken, see #1998
        sol_W = solve(prob_W, alg; abstol = 1.0e-7, reltol = 1.0e-4)

        rtol = 1.0e-2

        @test prob_J.f.sparsity.A == prob_W.f.sparsity.A

        solutions = (sol, sol_J, sol_W)
        @test all(s -> first(s.t) == first(prob.tspan) && last(s.t) == last(prob.tspan), solutions)

        # Adaptive solutions can select distinct grids, so compare every saved time from their union.
        sample_times = sort!(unique!(vcat(sol.t, sol_J.t, sol_W.t)))
        for (left, right) in ((sol_J, sol_W), (sol_J, sol), (sol_W, sol))
            @test all(t -> isapprox(left(t), right(t); rtol), sample_times)
        end
    end
end

@testset "Custom W reports its active shift" begin
    f!(du, u, p, t) = (du .= -2 .* u; nothing)
    J = MatrixOperator(-2 * Matrix{Float64}(I, 2, 2))
    f = ODEFunction(f!; jac_prototype = J, W_prototype = shifted_W_operator(J))
    prob = ODEProblem(f, ones(2), (0.0, 1.0))
    integrator = init(prob, TRBDF2(linsolve = KrylovJL_GMRES()); dt = 0.01, abstol = 1.0e-3, reltol = 1.0e-3)
    step!(integrator)
    nlsolver = integrator.cache.nlsolver
    first_scale = @inferred get_W_γdt(nlsolver)
    first_time = integrator.t

    set_proposed_dt!(integrator, 0.0105)
    step!(integrator)
    @test integrator.t - first_time ≈ 0.0105
    action = mul!(zeros(2), get_W(nlsolver), ones(2))
    active_scale = -inv(action[1] + 2)
    @test active_scale ≈ 1.05 * first_scale
    @test get_W_γdt(nlsolver) ≈ active_scale
end
