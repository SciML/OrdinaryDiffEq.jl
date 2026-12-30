using SciMLTesting, StochasticDiffEqWeak, Test
using JET
using OrdinaryDiffEqCore: perform_step!

run_qa(
    StochasticDiffEqWeak;
    reexports_allow = union(public_api_names(StochasticDiffEqCore), (:StochasticDiffEqCore,)),
    explicit_imports = true,
    ei_broken = (:no_implicit_imports, :no_stale_explicit_imports, :all_explicit_imports_via_owners, :all_explicit_imports_are_public),  # known-broken; see SciML/OrdinaryDiffEq.jl#3776
)

@testset "Scalar out-of-place RI5 step inference" begin
    drift(u, p, t) = u
    diffusion(u, p, t) = u
    prob = SDEProblem(drift, diffusion, 0.5, (0.0, 1.0))
    integrator = init(prob, RI5(); dt = 0.01, seed = 7)
    JET.@test_opt target_modules = (StochasticDiffEqWeak,) perform_step!(integrator, integrator.cache)
    @test (@inferred perform_step!(integrator, integrator.cache)) === integrator.u
end
