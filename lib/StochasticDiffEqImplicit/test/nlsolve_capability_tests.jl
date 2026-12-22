using StochasticDiffEqImplicit
using OrdinaryDiffEqNonlinearSolve: NLNewton, NLFunctional, NonlinearSolveAlg
using OrdinaryDiffEqCore: get_EEst
using SciMLBase: SDEFunction, SDEProblem, init, solve, step!, successful_retcode
using Test

f(u, p, t) = [-5u[1] + u[2], u[1] - u[2]^2]
f(du, u, p, t) = (du .= f(u, p, t); nothing)
g(u, p, t) = 0.1 .* u
g(du, u, p, t) = (du .= 0.1 .* u; nothing)

const U0 = [1.0, 1.0]
const OOP = SDEProblem{false}(f, g, U0, (0.0, 1.0); seed = 1)
const IIP = SDEProblem{true}(f, g, U0, (0.0, 1.0); seed = 1)

const NLSOLVES = (NLNewton(), NonlinearSolveAlg(), NLFunctional())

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
            Alg in algs, nlsolve in NLSOLVES

        integrator = init(SDEProblem{iip}(f, no_noise, U0, (0.0, 1.0)), Alg(; nlsolve); dt)
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        drift = delta * dt^2 / 2 * (J * f(U0, nothing, 0.0))
        scale = abstol .+ max.(abs.(U0), abs.(integrator.u)) .* reltol
        @test integrator.t == dt
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, drift ./ scale) / 2) rtol = 1.0e-2
    end
end

# In place, `SDEFunction{true}` of the out-of-place `f` and `jac`.
function drift_function(iip, f, jac)
    iip || return SDEFunction{false}(f, no_noise; jac)
    jac! = jac === nothing ? nothing : (J, u, p, t) -> (J .= jac(u, p, t); nothing)
    return SDEFunction{true}((du, u, p, t) -> (du .= f(u, p, t); nothing), no_noise; jac = jac!)
end

# A component at rest next to one that is ten orders of magnitude smaller.
@testset "Drift error estimate of a small component" begin
    a = 1.0e-10
    drift(u, p, t) = [0.0, -p * tanh(u[2] / p)]
    jac(u, p, t) = [0.0 0.0; 0.0 -sech(u[2] / p)^2]
    @testset "$(nameof(Alg)), iip = $iip, $(nameof(typeof(nlsolve))), jac = $(J !== nothing)" for
        Alg in (ISSEM, ImplicitEM), iip in (true, false), nlsolve in NLSOLVES,
            J in (nothing, jac)

        prob = SDEProblem(drift_function(iip, drift, J), [1.0, a], (0.0, 0.1), a)
        integrator = init(prob, Alg(; nlsolve); dt = 0.1, reltol = 1.0e-4, abstol = a * 1.0e-6)
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 * a * tanh(1) * sech(1)^2
        @test integrator.stats.nreject > 0
        @test get_EEst(integrator) ≈ Ed / (abstol + a * reltol) / sqrt(2) rtol = 1.0e-2
    end
end

@testset "The drift error estimate stays in the domain of the drift" begin
    drift(u, p, t) = [zero(u[1]), -u[2] * sqrt(u[2] / p)]
    jac(u, p, t) = [zero(u[1]) zero(u[1]); zero(u[1]) -3 * sqrt(u[2] / p) / 2]
    @testset "$(nameof(Alg)), iip = $iip, $(nameof(typeof(nlsolve))), $(typeof(a)), jac = $(J !== nothing)" for
        Alg in (ISSEM, ImplicitEM), iip in (true, false), nlsolve in NLSOLVES,
            a in (1.0f-4, 1.0e-9), J in (nothing, jac)

        T = typeof(a)
        prob = SDEProblem(drift_function(iip, drift, J), T[1, a], (zero(T), T(0.1)), a)
        sol = solve(prob, Alg(; nlsolve); dt = T(0.01), reltol = T(1.0e-3), abstol = a * T(1.0e-5))
        @test successful_retcode(sol)
        @test sol.u[end][2] / a ≈ 1.05^-2 rtol = 1.0e-2
    end
end

@testset "Repeated drift actions reuse their buffers" begin
    square(du, u, p, t) = (du .= .-u .^ 2; nothing)
    integrator = init(
        SDEProblem{true}(square, no_noise, [1.0], (0.0, 1.0)), ISSEM(nlsolve = NLFunctional());
        dt = 0.1
    )
    Jf, fprev, scratch = zeros(1), zeros(1), zeros(1)
    for (u, action) in ((1.0, 2.0), (2.0, 16.0), (0.0, 0.0))
        integrator.uprev .= u
        square(fprev, integrator.uprev, nothing, 0.0)
        nf = integrator.stats.nf
        StochasticDiffEqImplicit.drift_jacobian_action!(
            Jf, integrator, integrator.cache.nlsolver, fprev, scratch
        )
        @test Jf[1] ≈ action rtol = 1.0e-6
        @test integrator.uprev == [u] && fprev == [-u^2]
        @test integrator.stats.nf == nf + 1
    end
end

@testset "A supplied Jacobian action is used, iip = $iip" for iip in (true, false)
    calls = Ref(0)
    jvp(v, u, p, t) = (calls[] += 1; [-5v[1] + v[2], v[1] - 2u[2] * v[2]])
    jvp(Jv, v, u, p, t) = (Jv .= jvp(v, u, p, t); nothing)
    prob = SDEProblem(SDEFunction{iip}(f, no_noise; jvp), U0, (0.0, 1.0))
    integrator = init(prob, ImplicitEM(nlsolve = NLFunctional()); dt = 0.01)
    step!(integrator)
    (; delta, abstol, reltol) = integrator.opts
    drift = delta * 0.01^2 / 2 * ([-5.0 1.0; 1.0 -2.0] * f(U0, nothing, 0.0))
    scale = abstol .+ max.(abs.(U0), abs.(integrator.u)) .* reltol
    @test calls[] == 1
    @test get_EEst(integrator) ≈ sqrt(sum(abs2, drift ./ scale) / 2) rtol = 1.0e-10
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
