using OrdinaryDiffEq, Test

import ODEProblemLibrary: prob_ode_linear

# Test that ODEAliasSpecifier works for alias_u0
u0_alias_sol = solve(
    prob_ode_linear, Tsit5(), alias = ODEAliasSpecifier(alias_u0 = true)
)
u0_no_alias_sol = solve(prob_ode_linear, Tsit5())

@test u0_alias_sol.u == u0_no_alias_sol.u

mutable struct MutableAliasingRHS
    rate::Float64
end

(rhs::MutableAliasingRHS)(u, p, t) = rhs.rate

@testset "RHS aliasing" begin
    cases = (
        ("alias_f = false", (; alias = ODEAliasSpecifier(alias_f = false)), 1.0),
        ("alias = false", (; alias = ODEAliasSpecifier(alias = false)), 1.0),
        ("alias_f = true", (; alias = ODEAliasSpecifier(alias_f = true)), 3.0),
        ("default", (;), 3.0),
    )
    @testset "$entrypoint" for entrypoint in (:solve, :init)
        @testset "$label" for (label, kwargs, expected) in cases
            rhs = MutableAliasingRHS(1.0)
            prob = ODEProblem(rhs, 0.0, (0.0, 1.0))
            callback = DiscreteCallback(
                (u, t, integrator) -> t == 0.5,
                integrator -> (rhs.rate = 5.0)
            )
            options = (; callback, tstops = [0.5], adaptive = false, dt = 0.125, kwargs...)
            sol = if entrypoint === :solve
                solve(prob, Tsit5(); options...)
            else
                solve!(init(prob, Tsit5(); options...))
            end

            @test rhs.rate == 5.0
            @test successful_retcode(sol)
            @test isapprox(sol.u[end], expected; atol = 64eps(Float64), rtol = 0)
        end
    end
end
