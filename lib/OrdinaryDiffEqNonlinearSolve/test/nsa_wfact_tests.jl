using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, NLNewton
using NonlinearSolve: NewtonRaphson, TrustRegion
using ADTypes: AutoFiniteDiff
using OrdinaryDiffEqNonlinearSolve: reuse_jac_kwargs
using LinearAlgebra, LinearSolve, SciMLBase, Test

# The layout DiffEqGPU uses for an ensemble with a user Jacobian: each column of `u` is one
# trajectory, `Wfact_t` leaves a factored block per trajectory in a 3-D `W`, and the linear
# solver only applies those blocks. Here the block is the inverse.
function vdp!(du, u, p, t)
    @. du[1, :] = u[2, :]
    @. du[2, :] = p * (1 - u[1, :]^2) * u[2, :] - u[1, :]
    return nothing
end

function wfact!(W, u, p, gamma, t)
    for i in axes(u, 2)
        x, y = u[1, i], u[2, i]
        J = [0.0 1.0; (-2p[i] * x * y - 1) p[i] * (1 - x^2)]
        W[:, :, i] .= inv(J - I / gamma)
    end
    return nothing
end

struct ApplyBlocks <: LinearSolve.SciMLLinearSolveAlgorithm end
LinearSolve.needs_concrete_A(::ApplyBlocks) = true
LinearSolve.init_cacheval(::ApplyBlocks, args...; kwargs...) = nothing
function SciMLBase.solve!(cache::LinearSolve.LinearCache, alg::ApplyBlocks; kwargs...)
    b, u = reshape(cache.b, 2, :), reshape(cache.u, 2, :)
    for i in axes(b, 2)
        mul!(view(u, :, i), view(cache.A, :, :, i), view(b, :, i))
    end
    return SciMLBase.build_linear_solution(
        alg, cache.u, nothing, cache; retcode = ReturnCode.Success
    )
end

@testset "user Wfact_t with a batched W, $(nameof(alg))" for alg in (
        TRBDF2, FBDF,
    )

    f = ODEFunction(vdp!; Wfact_t = wfact!, jac_prototype = zeros(2, 2, 2), sparsity = nothing)
    prob = ODEProblem(f, [2.0 2.0; 0.0 0.0], (0.0, 6.0), [1.0, 5.0])
    ref, sol = map((NLNewton(), NonlinearSolveAlg(NewtonRaphson()))) do nlsolve
        solve(prob, alg(; nlsolve, linsolve = ApplyBlocks()); reltol = 1.0e-6, abstol = 1.0e-8)
    end
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-3
    @test sol.stats.naccept ≈ ref.stats.naccept rtol = 0.1
    @test sol.stats.nnonliniter ≈ ref.stats.nnonliniter rtol = 0.1
end

# `Wfact_t` leaves no record of a current Jacobian, so without a limit `nlsolve!` retried a
# failed stage forever, which `maxiters` does not stop. The call limit turns that into an error.
@testset "a failed stage with a user Wfact_t ends, $(nameof(typeof(nlsolve)))" for nlsolve in (
        NLNewton(), NonlinearSolveAlg(NewtonRaphson()),
    )

    calls = Ref(0)
    function limited_wfact!(W, u, p, gamma, t)
        (calls[] += 1) > 20_000 && error("endless retry")
        return wfact!(W, u, p, gamma, t)
    end
    f = ODEFunction(
        vdp!; Wfact_t = limited_wfact!, jac_prototype = zeros(2, 2, 1), sparsity = nothing
    )
    prob = ODEProblem(f, [2.0; 0.0;;], (0.0, 2.0e3), [1.0e3])
    sol = solve(prob, KenCarp4(; nlsolve, linsolve = ApplyBlocks()); reltol = 1.0e-6, abstol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.nnonlinconvfail > 0
end

# A plain matrix `W`, which the default linear solver factorizes.
const A = [-1.0e3 1.0; 0.0 -1.0]
linear!(du, u, p, t) = mul!(du, A, u)
matrix_wfact!(W, u, p, gamma, t) = (W .= A - I / gamma; nothing)

@testset "user Wfact_t with a matrix W, $name" for (name, alg, f) in (
        ("TRBDF2", TRBDF2, ODEFunction(linear!; Wfact_t = matrix_wfact!)),
        (
            "split KenCarp4", KenCarp4,
            SplitFunction(linear!, (du, u, p, t) -> fill!(du, 0); Wfact_t = matrix_wfact!),
        ),
    )

    prob = ODEProblem(f, [1.0, 1.0], (0.0, 1.0))
    ref, sol = map((NLNewton(), NonlinearSolveAlg(NewtonRaphson()))) do nlsolve
        solve(prob, alg(; nlsolve); reltol = 1.0e-6, abstol = 1.0e-8)
    end
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ exp(A) * [1.0, 1.0] rtol = 1.0e-3
    @test sol.stats.naccept ≈ ref.stats.naccept rtol = 0.1
    @test sol.stats.nnonlinconvfail <= ref.stats.nnonlinconvfail
end


@testset "batched Wfact_t without a custom linear solver falls back cleanly" begin
    rhs_b!(du, u, p, t) = (du .= -u; nothing)
    function wfact_b!(W, u, p, γ, t)
        fill!(W, 0)
        for i in axes(W, 3), j in axes(W, 1)
            W[j, j, i] = -1 - inv(γ)
        end
        return nothing
    end
    f_b = ODEFunction(
        rhs_b!; Wfact_t = wfact_b!, jac_prototype = zeros(2, 2, 2), sparsity = nothing
    )
    prob_b = ODEProblem(f_b, ones(2, 2), (0.0, 1.0))
    for inner in (
            NonlinearSolveAlg(),
            NonlinearSolveAlg(TrustRegion(autodiff = AutoFiniteDiff())),
        )
        sol_b = solve(prob_b, TRBDF2(nlsolve = inner); reltol = 1.0e-6, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol_b)
        @test maximum(abs.(sol_b.u[end] .- exp(-1))) < 1.0e-4
    end

    assembled(W) = reuse_jac_kwargs(W, true)
    @test (@inferred assembled(ones(2, 2, 2))) isa NamedTuple{(:jac, :jac_prototype)}
end
