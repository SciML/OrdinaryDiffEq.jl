# There is no step right of the last time and none left of a duplicated first time, so the
# derivative on that side comes from the nearest step.
using OrdinaryDiffEqBDF, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqTsit5, Test
using SciMLBase: DiscreteCallback, ODEProblem, solve, u_modified!

decay!(du, u, p, t) = (du .= .-u; nothing)

function check_derivative(sol, t; continuity, expected)
    @test all(isfinite, expected)
    @test sol(t, Val{1}; continuity) ≈ expected
    @test sol(t, Val{1}; continuity, idxs = 2) ≈ expected[2]
    @test only(sol([t], Val{1}; continuity).u) ≈ expected
    out = zeros(2)
    sol(out, t, Val{1}; continuity)
    @test out ≈ expected
    outs = [zeros(2)]
    sol(outs, [t], Val{1}; continuity)
    @test only(outs) ≈ expected
    return nothing
end

algs = (Tsit5(), Rodas5P(), FBDF())
tspans = ((0.0, 1.0), (1.0, 0.0))

@testset "$(nameof(typeof(alg))), $tspan, $kwargs" for alg in algs, tspan in tspans,
        kwargs in ((;), (; saveat = 0.25))

    prob = ODEProblem(decay!, [1.0, 2.0], tspan)
    t₀, t₁ = tspan
    sol = solve(prob, alg; kwargs...)
    check_derivative(sol, t₁; continuity = :right, expected = sol(t₁, Val{1}))

    # with a jump at both ends, which are then saved twice
    jump!(integrator) = (integrator.u .+= 1; nothing)
    callback = DiscreteCallback(
        (u, t, integrator) -> t == t₁, jump!;
        initialize = (c, u, t, integrator) -> (jump!(integrator); u_modified!(integrator, true)),
    )
    sol = solve(prob, alg; callback, kwargs...)
    @test sol.t[1] == sol.t[2] && sol.t[end - 1] == sol.t[end]
    check_derivative(sol, t₀; continuity = :left, expected = sol(t₀, Val{1}; continuity = :right))
    check_derivative(sol, t₁; continuity = :right, expected = sol(t₁, Val{1}))
end
