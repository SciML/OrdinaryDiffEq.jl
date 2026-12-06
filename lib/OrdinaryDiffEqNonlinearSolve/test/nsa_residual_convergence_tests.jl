using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, matrix_free_stage_solved
using NonlinearSolveBase: get_linear_cache
using SciMLOperators: MatrixOperator
using NonlinearSolve: DFSane, NewtonRaphson, Broyden, TrustRegion
using SimpleNonlinearSolve: SimpleNewtonRaphson
using LineSearch: BackTracking
using LinearSolve: KrylovJL_GMRES
using ADTypes, LinearAlgebra, SciMLBase
using SparseArrays: sparse
using Test

# The outer convergence test used to infer "close to the root" from the displacement the inner
# solver produced, and never from the residual. That inference is only sound for a step that
# solves the Newton system, where the displacement is `W⁻¹F`. An inner solver whose line search
# collapses leaves the iterate unmoved — either stopping the cache with a failure retcode that
# `compute_step!` only looked for on *entry*, or returning a step orders of magnitude below
# roundoff with the residual bit-for-bit unchanged. Either way `ndz` is tiny for a reason that
# has nothing to do with the distance to the root, `iter == 1 && ndz < 1e-5` fires, and the
# stage is accepted unconverged.
#
# `DFSane` and a back-tracking `Broyden` genuinely cannot solve these stages. The property
# under test is only that the failure reaches the step controller instead of being dressed up
# as a converged solve: on unfixed code ROBER + FBDF + DFSane runs 21 accepted steps and
# returns the initial condition with `ReturnCode.Success`.

function rober!(du, u, p, t)
    y1, y2, y3 = u
    k1, k2, k3 = p
    du[1] = -k1 * y1 + k3 * y2 * y3
    du[2] = k1 * y1 - k2 * y2^2 - k3 * y2 * y3
    du[3] = k2 * y2^2
    return nothing
end
const rober_prob = ODEProblem(
    rober!, [1.0, 0.0, 0.0], (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4)
)

function hires!(du, u, p, t)
    y1, y2, y3, y4, y5, y6, y7, y8 = u
    du[1] = -1.71y1 + 0.43y2 + 8.32y3 + 0.0007
    du[2] = 1.71y1 - 8.75y2
    du[3] = -10.03y3 + 0.43y4 + 0.035y5
    du[4] = 8.32y2 + 1.71y3 - 1.12y4
    du[5] = -1.745y5 + 0.43y6 + 0.43y7
    du[6] = -280.0y6 * y8 + 0.69y4 + 1.71y5 - 0.43y6 + 0.69y7
    du[7] = 280.0y6 * y8 - 1.81y7
    du[8] = -280.0y6 * y8 + 1.81y7
    return nothing
end
const hires_prob = ODEProblem(
    hires!, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0057], (0.0, 321.8122)
)

reference(prob) = solve(prob, Rodas5P(); reltol = 1.0e-13, abstol = 1.0e-15).u[end]
relerr(sol, ref) = norm(sol.u[end] .- ref) / norm(ref)

@testset "an unconverged stage is never reported as a successful solve" begin
    for (prob, ODEAlg, inner) in (
            (rober_prob, FBDF, () -> DFSane()),
            (rober_prob, KenCarp4, () -> DFSane()),
            (hires_prob, FBDF, () -> DFSane()),
            (hires_prob, FBDF, () -> Broyden(; linesearch = BackTracking())),
            (hires_prob, KenCarp4, () -> Broyden(; linesearch = BackTracking())),
        )
        ref = reference(prob)
        sol = solve(
            prob, ODEAlg(nlsolve = NonlinearSolveAlg(inner()));
            reltol = 1.0e-6, abstol = 1.0e-9, maxiters = 10^5
        )
        @test !SciMLBase.successful_retcode(sol) || relerr(sol, ref) < 1.0e-3
    end
end

@testset "a solvable stage still converges" begin
    for prob in (rober_prob, hires_prob), ODEAlg in (FBDF, KenCarp4)
        ref = reference(prob)
        sol = solve(
            prob,
            ODEAlg(nlsolve = NonlinearSolveAlg(NewtonRaphson(; autodiff = AutoForwardDiff())));
            reltol = 1.0e-6, abstol = 1.0e-9
        )
        @test SciMLBase.successful_retcode(sol)
        @test relerr(sol, ref) < 1.0e-4
    end
end

@testset "iteration exhaustion with early divergence detection disabled" begin
    @testset "a stale Jacobian is refreshed before accepting a stage" begin
        function rhs!(du, u, p, t)
            du .= (3 - 4t) .* u
            return nothing
        end
        prob = ODEProblem(rhs!, [1.0], (0.0, 2.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoFiniteDiff()); check_div = false
            )
        )
        integ = init(prob, alg; dt = 1.0, dtmax = 1.0, abstol = 1.0, reltol = 1.0e-3)
        step!(integ)
        @test integ.t == 1.0
        @test only(integ.u) ≈ 1 / 2

        set_proposed_dt!(integ, 1.0)
        step!(integ)
        @test integ.t == 2.0
        @test only(integ.u) ≈ 1 / 12
        @test integ.stats.njacs == 2
    end

    @testset "an out-of-place stage without a root fails within the budget" begin
        # A unit backward Euler step from zero requires u = 1 + u².
        prob = ODEProblem((u, p, t) -> 1 .+ u .^ 2, [0.0], (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoFiniteDiff()); max_iter = 1, check_div = false
            )
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 0.0
        @test sol.stats.nnonliniter == 1
    end

    @testset "an unmoved iterate at a root still converges" begin
        rhs(u, p, t) = t <= 1 ? 1 .- 2 .* u : 1 .+ u .^ 2
        prob = ODEProblem(rhs, [0.0], (0.0, 2.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoFiniteDiff()); max_iter = 5, check_div = false
            )
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 1.0
        @test only(sol.u[end]) ≈ 1 / 3
    end
end

@testset "An exhausted matrix-free stage needs a root" begin
    rhs(u, p, t) = 1 .+ u .^ 2
    rhs!(du, u, p, t) = (du .= rhs(u, p, t); nothing)
    for f in (rhs!, rhs)
        prob = ODEProblem(f, [0.0], (0.0, 1.0))
        inner = NewtonRaphson(; autodiff = AutoForwardDiff(), concrete_jac = false)
        alg = ImplicitEuler(;
            concrete_jac = false, linsolve = KrylovJL_GMRES(),
            nlsolve = NonlinearSolveAlg(inner; max_iter = 1, check_div = false)
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-10, reltol = 0.0)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 0.0
        @test sol.stats.nnonliniter == 1
    end
end

@testset "Exhaustion uses the analytic Jacobian at the candidate" begin
    decay!(du, u::Vector{Float64}, k, t) = (du .= -k .* u; nothing)
    jac_states = Float64[]
    function jac!(J, u, k, t)
        push!(jac_states, only(u))
        J[1, 1] = -k
        return nothing
    end
    k = 1.0e8
    prob = ODEProblem(ODEFunction(decay!; jac = jac!), [1.0], (0.0, 1.0), k)
    inner = NewtonRaphson(; autodiff = AutoForwardDiff())
    alg = ImplicitEuler(nlsolve = NonlinearSolveAlg(inner; max_iter = 1, check_div = false))
    sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-12, reltol = 0.0)
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == 1.0
    @test abs(only(sol.u[end]) - 1 / (1 + k)) <= eps(1.0)
    @test last(jac_states) == only(sol.u[end])
end

@testset "Exhaustion differentiates the stage like the configured solve" begin
    decay!(du, u::Vector{Float64}, k, t) = (du .= -k .* u; nothing)
    k = 1.0e8
    jac_op() = MatrixOperator(zeros(1, 1); update_func! = (A, u, k, t) -> (A[1, 1] = -k; nothing))
    matrix_free = (; concrete_jac = false, linsolve = KrylovJL_GMRES())
    @testset "$name" for (name, f, kw, inner) in (
            ("operator, direct", ODEFunction(decay!; jac_prototype = jac_op()), (;), NewtonRaphson()),
            (
                "operator, GMRES", ODEFunction(decay!; jac_prototype = jac_op()), matrix_free,
                NewtonRaphson(; concrete_jac = false),
            ),
            (
                "finite differences", ODEFunction(decay!), (; autodiff = AutoFiniteDiff()),
                NewtonRaphson(),
            ),
        )
        alg = ImplicitEuler(; kw..., nlsolve = NonlinearSolveAlg(inner; max_iter = 1, check_div = false))
        prob = ODEProblem(f, [1.0], (0.0, 1.0), k)
        sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-12, reltol = 0.0)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.stats.nnonliniter == 1
        @test abs(only(sol.u[end]) - 1 / (1 + k)) < 1.0e-12
    end
end

@testset "A zero residual row keeps the Krylov solve's tolerance" begin
    K = [10 2.5; 2.5 30]
    @testset "jac = $jac" for jac in (true, false)
        kw = jac ? (; jac = (J, u, p, t) -> (J .= -K; nothing)) : (;)
        rhs!(du, u, p, t) = (mul!(du, K, u); du .*= -1; nothing)
        f = ODEFunction(rhs!; mass_matrix = Diagonal([2.0, 3.0]), kw...)
        inner = NewtonRaphson(; concrete_jac = false)
        alg = ImplicitEuler(;
            concrete_jac = false, linsolve = KrylovJL_GMRES(),
            nlsolve = NonlinearSolveAlg(inner; max_iter = 1, check_div = false)
        )
        integ = init(ODEProblem(f, [1.0, 2.0], (0.0, 1.0)), alg; adaptive = false, dt = 1.0)
        step!(integ)
        nlsolver = integ.cache.nlsolver
        lincache = get_linear_cache(nlsolver.cache.cache)
        fu = [0.0, 1.0e-3]
        @test matrix_free_stage_solved(
            nlsolver, integ, fu, copy(fu), nlsolver.γ, fill(Inf, 2), lincache, false
        )
    end
end

@testset "DAE exhaustion uses the analytic residual Jacobian" begin
    residual!(r, du, u, k, t) = (r .= du .+ k .* u; nothing)
    jac_states = Float64[]
    function jac!(J, du, u, k, cj, t)
        push!(jac_states, only(u))
        J[1, 1] = cj + k
        return nothing
    end
    k = 1.0e8
    f = DAEFunction(residual!; jac = jac!)
    prob = DAEProblem(f, [-k], [1.0], (0.0, 1.0), k; differential_vars = [true])
    inner = NewtonRaphson(; autodiff = AutoFiniteDiff())
    alg = DImplicitEuler(nlsolve = NonlinearSolveAlg(inner; max_iter = 1, check_div = false))
    sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-12, reltol = 0.0)
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == 1.0
    @test abs(only(sol.u[end]) - 1 / (1 + k)) <= eps(1.0)
    @test jac_states == sol.u[end]
end

@testset "Coupling cannot mask the residual of a small component" begin
    s = 1.0e-9
    predict(uprev, p, t, dt) = [1000.0, 0.0]
    predict(out, uprev, p, t, dt) = (out .= (1000.0, 0.0); nothing)
    @testset "iip = $iip" for iip in (true, false)
        rhs(u, p, t) = [1000.0, 1.0e4 * (u[1] - 1000) + s * (1 + (u[2] / s)^2)]
        rhs!(du, u, p, t) = (du .= rhs(u, p, t); nothing)
        prob = ODEProblem(iip ? rhs! : rhs, zeros(2), (0.0, 1.0))
        alg = ImplicitEuler(;
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoForwardDiff()); max_iter = 1,
                check_div = false, predictor = predict
            )
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-13, reltol = 0.0)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 0.0
    end
end

@testset "A small incompatible row prevents exhaustion convergence" begin
    rhs(u, p, t) = [-1.0e8 * (u[1] - 1), u[2] + 1.0e-12]
    rhs!(du, u, p, t) = (du .= rhs(u, p, t); nothing)
    for f in (rhs, rhs!)
        prob = ODEProblem(f, zeros(2), (0.0, 1.0))
        alg = ImplicitEuler(;
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoForwardDiff()); max_iter = 1, check_div = false
            )
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-14, reltol = 0.0)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 0.0
    end
end

@testset "An exhausted Newton solve checks the equation at its current iterate" begin
    rhs(u, p, t) = [only(u) < 5.0e-13 ? 1 - 1.0e12 * only(u) : 0.5]
    rhs!(du, u, p, t) = (du .= rhs(u, p, t); nothing)
    for f in (rhs, rhs!)
        prob = ODEProblem(f, [0.0], (0.0, 1.0))
        alg = ImplicitEuler(;
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoForwardDiff()); max_iter = 1, check_div = false
            )
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-8, reltol = 0.0)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 0.0
    end
end

@testset "A zero conditioned residual does not certify the raw stage" begin
    prob = ODEProblem((u, p, t) -> 1 + u^2, 0.0, (0.0, 1.0))
    alg = ImplicitEuler(;
        nlsolve = NonlinearSolveAlg(
            NewtonRaphson(; autodiff = AutoForwardDiff()); max_iter = 1, check_div = false,
            precondition = (r, u, p) -> 1.0e-12 * (u - 0.5)
        )
    )
    sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-8, reltol = 0.0)
    @test sol.retcode == ReturnCode.ConvergenceFailure
    @test sol.t[end] == 0.0
end

@testset "TrustRegion stays inside the RHS domain at exhaustion" begin
    function rhs(u, p, t)
        only(u) <= 0.3 || throw(DomainError(only(u)))
        return [one(only(u))]
    end
    prob = ODEProblem(rhs, [0.0], (0.0, 1.0))
    alg = ImplicitEuler(;
        nlsolve = NonlinearSolveAlg(
            TrustRegion(; initial_trust_radius = 0.1); max_iter = 1, check_div = false
        )
    )
    sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-12, reltol = 0.0)
    @test sol.retcode == ReturnCode.ConvergenceFailure
    @test sol.t[end] == 0.0
    @test sol.stats.nnonliniter == 1
end

@testset "Complete and iterative inner solver convergence" begin
    @testset "a complete inner solver can use the entire outer budget" begin
        prob = ODEProblem((u, p, t) -> one(u), 0.0, (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson(); max_iter = 1, check_div = false)
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end] == 1.0

        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson(); max_iter = 0, check_div = false)
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 0.0
    end

    @testset "an unchanged trust-region trial must solve every component" begin
        rhs(u, p, t) = [2.0^60, 1 - 17u[2]^2 + 20u[2]^3]
        predict(uprev, p, t, dt) = [2.0^60, 0.0]
        prob = ODEProblem(rhs, [0.0, 0.0], (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                TrustRegion(; initial_trust_radius = 1); check_div = false, predictor = predict
            )
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end][2] ≈ 0.25
        @test sol.u[end][2] ≈ rhs(sol.u[end], nothing, 1.0)[2]
    end
end

@testset "Algebraic equation scaling cannot establish convergence" begin
    for scale in (1.0, 1.0e-18)
        rhs(u, p, t) = [zero(u[1]), scale * (u[2]^2 - (1 + 3t))]
        prob = ODEProblem(ODEFunction(rhs; mass_matrix = Diagonal([1.0, 0.0])), [0.0, 1.0], (0.0, 1.0))
        predict(uprev, p, t, dt) = [0.0, 0.25]
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(NewtonRaphson(); max_iter = 1, check_div = false, predictor = predict)
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-8, reltol = 1.0e-8)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 0.0
    end
end

@testset "Residual conditioning cannot establish convergence" begin
    for scale in (1.0, 1.0e-18)
        prob = ODEProblem((u, p, t) -> 1 + u^2, 0.0, (0.0, 1.0))
        predict(uprev, p, t, dt) = 0.25
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoFiniteDiff()); max_iter = 1, check_div = false,
                predictor = predict, precondition = (fu, u, p) -> scale * fu
            )
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-8, reltol = 1.0e-8)
        @test sol.retcode == ReturnCode.ConvergenceFailure
        @test sol.t[end] == 0.0
    end
end

@testset "A stiff linear stage converges at its rounded root" begin
    rhs(u, k, t) = -k .* (u .- 1)
    rhs!(du, u, k, t) = (du .= -k .* (u .- 1); nothing)
    @testset "iip = $(f === rhs!), k = $k, max_iter = $max_iter" for f in (rhs, rhs!),
            k in (1.0e4, 1.0e8), max_iter in (1, 5)

        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff()); max_iter, check_div = false
            )
        )
        sol = solve(ODEProblem(f, [0.0], (0.0, 1.0), k), alg; adaptive = false, dt = 1.0)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        stage = k / (1 + k)
        @test abs(only(sol.u[end]) - stage) <= eps(stage)
    end

    @testset "roundoff is measured in the precision of the state" begin
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(NewtonRaphson(); max_iter = 1, check_div = false)
        )
        prob = ODEProblem(rhs!, [0.0f0], (0.0, 1.0), 1.0e6)
        sol = solve(prob, alg; adaptive = false, dt = 1.0)
        @test sol.retcode == ReturnCode.Success
        @test only(sol.u[end]) ≈ 1.0f6 / (1 + 1.0f6)
    end
end

@testset "A coupled stiff stage converges at its backward-stable root" begin
    rhs(u, A, t) = A * u .+ 1
    rhs!(du, u, A, t) = (mul!(du, A, u); du .+= 1; nothing)
    H = I - fill(0.5, 4, 4)
    @testset "iip = $(f === rhs!), slowest rate = $slow" for f in (rhs, rhs!), slow in (-1.0, 1.0)
        A = H * Diagonal([slow, -1.0e2, -1.0e4, -1.0e6]) * H
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff()); max_iter = 1, check_div = false
            )
        )
        sol = solve(ODEProblem(f, zeros(4), (0.0, 1.0), A), alg; adaptive = false, dt = 1.0)
        # `I - A` is singular at `slow = 1`, and the stage has no root.
        @test SciMLBase.successful_retcode(sol) == (slow < 0)
        slow < 0 && @test sol.u[end] ≈ (I - A) \ ones(4)
    end
end

@testset "A stiff decay stage survives cancellation in its state" begin
    rhs(u, k, t) = -k * u
    rhs!(du, u, k, t) = (du .= rhs(u, k, t); nothing)
    @testset "mass = $(typeof(M)), iip = $(f === rhs!), k = $k, max_iter = $max_iter" for
        (f, u0, M, mass) in (
                (rhs, 1.0, I, 1.0), (rhs, [1.0], I, 1.0), (rhs!, [1.0], I, 1.0),
                (rhs, [1.0], Diagonal([2.0]), 2.0), (rhs!, [1.0], Diagonal([2.0]), 2.0),
                (rhs, [1.0], sparse(Diagonal([2.0])), 2.0),
                (rhs!, [1.0], sparse(Diagonal([2.0])), 2.0),
            ), k in (1.0e4, 1.0e8), max_iter in (1, 5)

        prob = ODEProblem(ODEFunction(f; mass_matrix = M), u0, (0.0, 1.0), k)
        alg = ImplicitEuler(;
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoForwardDiff()); max_iter, check_div = false
            )
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-10, reltol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test abs(only(sol.u[end]) - mass / (mass + k)) <= eps(1.0)
    end
end

@testset "A stiff stage converges with its configured linearization" begin
    rhs(u, k, t) = -k .* (u .- 1)
    rhs!(du, u, k, t) = (du .= rhs(u, k, t); nothing)
    function check_stage(prob, alg, k)
        sol = solve(prob, alg; adaptive = false, dt = 1.0, abstol = 1.0e-10, reltol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        stage = k / (1 + k)
        @test abs(only(sol.u[end]) - stage) <= eps(stage)
    end

    @testset "in-place left preconditioning" begin
        k = 1.0e8
        alg = ImplicitEuler(;
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoFiniteDiff()); max_iter = 1,
                check_div = false, precondition = (r, u, p) -> nothing
            )
        )
        check_stage(ODEProblem(rhs!, [0.0], (0.0, 1.0), k), alg, k)
    end

    @testset "matrix-free, iip = $(f === rhs!), k = $k" for f in (rhs!, rhs), k in (1.0e4, 1.0e8)
        alg = ImplicitEuler(;
            concrete_jac = false, linsolve = KrylovJL_GMRES(),
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; concrete_jac = false); max_iter = 1, check_div = false
            )
        )
        check_stage(ODEProblem(f, [0.0], (0.0, 1.0), k), alg, k)
    end

    dae(du, u, k, t) = du .- rhs(u, k, t)
    dae!(r, du, u, k, t) = (r .= dae(du, u, k, t); nothing)
    @testset "DAE, iip = $(f === dae!), max_iter = $max_iter" for f in (dae, dae!), max_iter in (1, 5)
        k = 1.0e4
        prob = DAEProblem(f, [k], [0.0], (0.0, 1.0), k; differential_vars = [true])
        alg = DImplicitEuler(;
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoFiniteDiff()); max_iter, check_div = false
            )
        )
        check_stage(prob, alg, k)
    end
end

@testset "An identity conditioning hook preserves an exact root" begin
    @testset "$(only(keys(hook)))" for hook in (
            (; precondition = (fu, u, p) -> fu),
            (; postcondition = (u, uprev, p, cache) -> u),
        )
        prob = ODEProblem((u, p, t) -> one(u), 0.0, (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(NewtonRaphson(); max_iter = 1, check_div = false, hook...)
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end] == 1.0
    end
end

@testset "An accurate stage survives cancellation in its right-hand side" begin
    rhs(u, B, t) = (B + 1) .- (B .+ 2 .* u)
    rhs!(du, u, B, t) = (du .= rhs(u, B, t); nothing)
    abstol, reltol, κ = 1.0e-10, 1.0e-8, 1 / 100
    @testset "iip = $(f === rhs!), B = $B" for f in (rhs, rhs!), B in (0.0, 1.0e2, 1.0e4, 1.0e5)
        alg = ImplicitEuler(;
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(; autodiff = AutoForwardDiff()); max_iter = 1, check_div = false
            )
        )
        sol = solve(ODEProblem(f, [0.0], (0.0, 1.0), B), alg; adaptive = false, dt = 1.0, abstol, reltol)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test abs(only(sol.u[end]) - 1 / 3) < κ * (abstol + reltol / 3)
    end
end

@testset "An accurate coupled stage converges with either linearization" begin
    b = [0.0, 1.0, -1.0]
    rhs(u, A, t) = A * u .+ b
    rhs!(du, u, A, t) = (mul!(du, A, u); du .+= b; nothing)
    v = [1.0, 2.0, -3.0] / sqrt(14.0)
    w = [3.0, 0.0, 1.0] / sqrt(10.0)
    H = (I - 2v * v') * (I - 2w * w')
    abstol, reltol = 1.0e-10, 1.0e-8
    @testset "iip = $(f === rhs!), rates = $rates, concrete = $concrete" for f in (rhs, rhs!),
            rates in ([1.0, 10.0, 100.0], [1.0, 100.0, 10000.0]), concrete in (true, false)

        A = -H * Diagonal(rates) * H'
        linear = concrete ? (;) : (; concrete_jac = false, linsolve = KrylovJL_GMRES())
        inner = NewtonRaphson(; autodiff = AutoForwardDiff(), concrete_jac = concrete ? nothing : false)
        alg = ImplicitEuler(;
            linear..., nlsolve = NonlinearSolveAlg(inner; max_iter = 1, check_div = false)
        )
        sol = solve(ODEProblem(f, zeros(3), (0.0, 1.0), A), alg; adaptive = false, dt = 1.0, abstol, reltol)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        stage = Float64.((I - big.(A)) \ big.(b))
        @test all(abs.(sol.u[end] .- stage) .<= abstol .+ reltol .* abs.(stage))
    end
end
