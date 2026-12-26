# `Wfact_t` has to be evaluated at the start of the step, like `jac`. After a rejected step
# `integrator.u` still holds the rejected state.
using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqSDIRK, LinearSolve
using SciMLBase, LinearAlgebra, Test

# `Wfact_t` doesn't request a refactorization, so factorize `W` in every solve.
struct AlwaysLU <: LinearSolve.SciMLLinearSolveAlgorithm end
LinearSolve.needs_concrete_A(::AlwaysLU) = true
function SciMLBase.solve!(cache::LinearSolve.LinearCache, alg::AlwaysLU; kwargs...)
    cache.u .= lu(cache.A) \ cache.b
    return SciMLBase.build_linear_solution(alg, cache.u, nothing, cache)
end

function vdp!(du, u, p, t)
    du[1] = u[2]
    du[2] = 100 * (1 - u[1]^2) * u[2] - u[1]
    return nothing
end
function vdp_jac!(J, u, p, t)
    J .= [0.0 1.0; -200 * u[1] * u[2] - 1 100 * (1 - u[1]^2)]
    return nothing
end

@testset "Wfact_t after rejected steps" begin
    # With `jac`, `Rodas5P` builds the same `W` in every step. `TRBDF2` reuses Jacobians, so there
    # the two solutions only agree to within its own error, which is about 4e-4 here.
    @testset "$(nameof(alg))" for (alg, rtol) in ((Rodas5P, 1.0e-10), (TRBDF2, 1.0e-3))
        states = Vector{Float64}[]
        function wfact_t!(W, u, p, dtgamma, t)
            push!(states, copy(u))
            vdp_jac!(W, u, p, t)
            W[1, 1] -= inv(dtgamma)
            W[2, 2] -= inv(dtgamma)
            return nothing
        end
        f = ODEFunction(vdp!; Wfact_t = wfact_t!, jac_prototype = zeros(2, 2))
        prob = ODEProblem(f, [2.0, 0.0], (0.0, 100.0))
        kwargs = (; abstol = 1.0e-8, reltol = 1.0e-6)

        integrator = init(prob, alg(linsolve = AlwaysLU()); kwargs...)
        ncalls = nwrong = 0
        while integrator.t < prob.tspan[2] && integrator.iter < 10_000
            empty!(states)
            step!(integrator)
            ncalls += length(states)
            nwrong += count(!=(integrator.uprev), states)
        end
        @test integrator.stats.nreject > 0
        @test ncalls > 0
        @test nwrong == 0

        jac_prob = ODEProblem(ODEFunction(vdp!; jac = vdp_jac!), prob.u0, prob.tspan)
        ref = solve(jac_prob, alg(); kwargs...)
        @test integrator.t == prob.tspan[2]
        @test integrator.u ≈ ref.u[end] rtol = rtol
    end
end
