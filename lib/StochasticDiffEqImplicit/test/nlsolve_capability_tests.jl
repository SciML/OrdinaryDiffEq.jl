using StochasticDiffEqImplicit
using OrdinaryDiffEqNonlinearSolve: NLNewton, NLFunctional, NonlinearSolveAlg
using OrdinaryDiffEqCore: get_EEst
using SciMLBase: SDEProblem, init, solve, step!, successful_retcode
using Test

f(u, p, t) = [-5u[1] + u[2], u[1] - u[2]^2]
f(du, u, p, t) = (du .= f(u, p, t); nothing)
g(u, p, t) = 0.1 .* u
g(du, u, p, t) = (du .= 0.1 .* u; nothing)

const U0 = [1.0, 1.0]
const OOP = SDEProblem{false}(f, g, U0, (0.0, 1.0); seed = 1)
const IIP = SDEProblem{true}(f, g, U0, (0.0, 1.0); seed = 1)

no_noise(u, p, t) = zero(u)
no_noise(du, u, p, t) = (du .= 0; nothing)

# With no noise the estimate is only the drift term, `δ * Δt^2 / 2 * J * f(uprev)` in the
# scaled norm, where `J` and `f` are taken at `uprev`.
@testset "Drift error estimate" begin
    in_place = (ImplicitEM, ImplicitEulerHeun, ImplicitRKMil, ISSEM, ISSEulerHeun)
    out_of_place = (ImplicitEM, ImplicitRKMil, ISSEM, ISSEulerHeun)
    J = [-5.0 1.0; 1.0 -2.0]
    dt = 0.01
    @testset "$(nameof(Alg)), iip = $iip, $(nameof(typeof(nlsolve)))" for (iip, algs) in
            ((true, in_place), (false, out_of_place)),
            Alg in algs, nlsolve in (NLNewton(), NonlinearSolveAlg(), NLFunctional())

        integrator = init(SDEProblem{iip}(f, no_noise, U0, (0.0, 1.0)), Alg(; nlsolve); dt)
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        drift = delta * dt^2 / 2 * (J * f(U0, nothing, 0.0))
        scale = abstol .+ max.(abs.(U0), abs.(integrator.u)) .* reltol
        @test integrator.t == dt
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, drift ./ scale) / 2) rtol = 1.0e-2
    end
end

@testset "Adaptive solves match NLNewton" begin
    for prob in (IIP, OOP), Alg in (ImplicitEM, ImplicitRKMil)
        reference = solve(prob, Alg(); reltol = 1.0e-3, abstol = 1.0e-3)
        sol = solve(prob, Alg(nlsolve = NonlinearSolveAlg()); reltol = 1.0e-3, abstol = 1.0e-3)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ reference.u[end] rtol = 5.0e-2
    end
end

@testset "SKenCarp error estimate without a W solve" begin
    # A scalar state has no reusable `W` under `NonlinearSolveAlg`, and `NLFunctional` has
    # none at all; `smooth_est = false` never asks for one.
    scalar = SDEProblem((u, p, t) -> -5u, (u, p, t) -> 0.02, 1.0, (0.0, 1.0); seed = 1)
    additive = SDEProblem(
        (du, u, p, t) -> (du .= -5 .* u; nothing), (du, u, p, t) -> (du .= 0.02; nothing),
        [1.0, 1.0], (0.0, 1.0); seed = 1
    )
    for prob in (scalar, additive),
            alg in (
                SKenCarp(nlsolve = NonlinearSolveAlg()), SKenCarp(nlsolve = NLFunctional()),
                SKenCarp(smooth_est = false),
            )
        sol = solve(prob, alg)
        @test successful_retcode(sol)
        @test all(abs.(sol.u[end]) .< 0.1)
    end
end
