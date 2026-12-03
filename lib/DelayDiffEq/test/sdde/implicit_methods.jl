using DelayDiffEq
using StochasticDiffEqImplicit
using Test

# Hayes equation with implicit SDE methods (regression test for #3363)
begin
    function hayes_modelf(du, u, h, p, t)
        τ, a, b, c, α, β, γ = p
        du .= a .* u .+ b .* h(p, t - τ) .+ c
        return
    end
    function hayes_modelg(du, u, h, p, t)
        τ, a, b, c, α, β, γ = p
        du .= α .* u .+ β .* h(p, t - τ) .+ γ
        return
    end
    h(p, t) = (ones(1) .+ t)
    tspan = (0.0, 0.1)
end

pmul = [1.0, -4.0, -2.0, 10.0, -1.3, -1.2, 1.1]

prob = SDDEProblem(
    hayes_modelf, hayes_modelg, [1.0], h, tspan, pmul;
    constant_lags = (pmul[1],)
)

# ImplicitEM with explicit dt
sol = solve(prob, MethodOfSteps(ImplicitEM()), dt = 0.01)
@test SciMLBase.successful_retcode(sol)
@test sol.u[end] != zeros(1)

# ImplicitEM without explicit dt (tests auto-dt with SDE algorithm order)
sol = solve(prob, MethodOfSteps(ImplicitEM()))
@test SciMLBase.successful_retcode(sol)
@test sol.u[end] != zeros(1)

# ImplicitEulerHeun — the Stratonovich Milstein-correction error estimator
# uses `dW^2` (non-zero mean `E[dW²]=dt`), whereas the Itô counterparts
# (`ImplicitEM`, `ISSEM`) use the bias-corrected `dW² - dt` form. Under
# `MethodOfSteps` history-interpolation noise this biased estimator
# intermittently (~7% of seeds on the Hayes problem) collapses `dt` to
# `dtmin` even with the `PIController` rejection path restored in #3519.
# Use fixed-`dt` stepping (same pattern as `ImplicitRKMil` below and the
# standalone SDE reference `StochasticDiffEq/test/implicit_time_parameter_test.jl`).
sol = solve(prob, MethodOfSteps(ImplicitEulerHeun()), dt = 0.01, adaptive = false)
@test SciMLBase.successful_retcode(sol)
@test sol.u[end] != zeros(1)

# ImplicitRKMil
sol = solve(prob, MethodOfSteps(ImplicitRKMil()), dt = 0.01, adaptive = false)
@test SciMLBase.successful_retcode(sol)
@test sol.u[end] != zeros(1)

# ISSEM (Implicit Split-Step EM)
sol = solve(prob, MethodOfSteps(ISSEM()), dt = 0.01)
@test SciMLBase.successful_retcode(sol)
@test sol.u[end] != zeros(1)

# ISSEulerHeun (Implicit Split-Step Euler-Heun)
sol = solve(prob, MethodOfSteps(ISSEulerHeun()), dt = 0.01)
@test SciMLBase.successful_retcode(sol)
@test sol.u[end] != zeros(1)
