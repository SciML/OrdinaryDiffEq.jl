using SciMLTesting, StochasticDiffEqWeak, Test
using JET
using OrdinaryDiffEqCore: perform_step!

run_qa(
    StochasticDiffEqWeak;
    reexports_allow = union(public_api_names(StochasticDiffEqCore), (:StochasticDiffEqCore,)),
    explicit_imports = true,
    ei_broken = (:no_implicit_imports, :no_stale_explicit_imports, :all_explicit_imports_via_owners, :all_explicit_imports_are_public),  # known-broken; see SciML/OrdinaryDiffEq.jl#3776
)

@testset "Out-of-place RI5 step inference: $name noise" for (name, u0, diffusion, kwargs) in (
        ("scalar", 0.5, (u, p, t) -> u, (;)),
        ("diagonal", [0.5, 1.0], (u, p, t) -> u, (;)),
        (
            "non-diagonal", [0.5, 1.0], (u, p, t) -> [1.0 0.5 0.2; 0.3 1.0 0.1] .* u,
            (; noise_rate_prototype = zeros(2, 3)),
        ),
    )
    drift(u, p, t) = u
    prob = SDEProblem(drift, diffusion, u0, (0.0, 1.0); kwargs...)
    integrator = init(prob, RI5(); dt = 0.01, seed = 7)
    JET.@test_opt target_modules = (StochasticDiffEqWeak,) perform_step!(integrator, integrator.cache)
    @test (@inferred perform_step!(integrator, integrator.cache)) === integrator.u
end
