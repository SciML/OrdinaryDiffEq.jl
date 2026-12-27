import OrdinaryDiffEqTsit5
using OrdinaryDiffEqTsit5
using OrdinaryDiffEqCore
using OrdinaryDiffEqCore: DiffEqBase
using SciMLBase
using JET
using Test

@testset "JET Tests" begin
    # Test package for typos - now passing
    test_package(
        OrdinaryDiffEqTsit5, target_modules = (OrdinaryDiffEqTsit5,), mode = :typo
    )

    # `AutoSpecialize` stores callbacks type-erased, which JET reports as dynamic dispatch.
    # `FullSpecialize` does not, so everything else in the solver loop has to be inferred.
    @testset "FullSpecialize solve is type stable" begin
        decay!(du, u, p, t) = (du .= .-u; nothing)
        prob = ODEProblem{true, SciMLBase.FullSpecialize}(decay!, [1.0, 1.0], (0.0, 1.0))
        for kwargs in ((;), (; saveat = 0.1), (; saveat = [0.5, 1.0]))
            integrator = init(prob, Tsit5(); kwargs...)
            @test all(isconcretetype, fieldtypes(typeof(integrator)))
            @test all(isconcretetype, fieldtypes(typeof(integrator.opts)))
            @test_opt target_modules = (OrdinaryDiffEqCore, OrdinaryDiffEqTsit5) solve!(integrator)
        end
    end

    @testset "Event location is type stable" begin
        decay!(du, u, p, t) = (du .= .-u; nothing)
        prob = ODEProblem{true, SciMLBase.FullSpecialize}(decay!, [1.0, 1.0], (0.0, 1.0))
        condition(u, t, integrator) = u[1] - 0.5
        derivative(u, t, integrator) = -u[1]
        for c in (condition, DiffEqBase.ConditionWithDerivative(condition, derivative))
            callback = ContinuousCallback(c, terminate!)
            integrator = init(prob, Tsit5(); callback)
            @inferred DiffEqBase.find_callback_time(integrator, callback, 1)
            @test_opt target_modules = (DiffEqBase,) DiffEqBase.find_callback_time(integrator, callback, 1)
        end
    end

    # Test individual solver type stability
    @testset "Solver Type Stability Tests" begin
        # Test problem
        function simple_system!(du, u, p, t)
            du[1] = -0.5 * u[1]
            du[2] = -1.5 * u[2]
        end
        prob = ODEProblem(simple_system!, [1.0, 1.0], (0.0, 1.0))

        # Test all exported Tsit5 solvers
        tsit5_solvers = [Tsit5()]

        for solver in tsit5_solvers
            @testset "$(typeof(solver)) type stability" begin
                try
                    @test_opt broken = true init(prob, solver, dt = 0.1, save_everystep = false, abstol = 1.0e-6, reltol = 1.0e-6)
                    integrator = init(prob, solver, dt = 0.1, save_everystep = false, abstol = 1.0e-6, reltol = 1.0e-6)
                    @test_opt broken = true step!(integrator)
                catch e
                    @test_broken false # Mark as broken if solver fails to initialize
                    println("$(typeof(solver)) failed with: $e")
                end
            end
        end
    end
end
