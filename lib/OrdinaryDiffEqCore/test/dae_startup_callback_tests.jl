using OrdinaryDiffEqBDF: DFBDF
using OrdinaryDiffEqCore: BrownFullBasicInit
using SciMLBase: CallbackSet, DAEProblem, DiscreteCallback, NoInit,
    derivative_discontinuity!, init, reinit!, solve!, successful_retcode
using Test

@testset "DAE startup callback consistency" begin
    function residual!(out, du, u, p, t)
        out[1] = du[1] - u[2]
        out[2] = u[2] - u[1]
        return nothing
    end
    prob = DAEProblem(
        residual!, [0.0, 0.0], [0.0, 0.0], (1.0, 0.0);
        differential_vars = [true, false]
    )
    function jump!(cb, u, t, integrator)
        integrator.u[1] += 1
        return derivative_discontinuity!(integrator, true)
    end
    observed = Float64[]
    function observe!(cb, u, t, integrator)
        push!(observed, u[2])
        return derivative_discontinuity!(integrator, false)
    end
    observer = DiscreteCallback(
        Returns(false), identity; initialize = observe!, initializealg = NoInit()
    )

    @testset "Inherited initializer and callback override" begin
        for override in (nothing, NoInit())
            jump = DiscreteCallback(
                Returns(false), identity; initialize = jump!, initializealg = override
            )
            empty!(observed)
            integ = init(
                prob, DFBDF(); dt = -0.125, callback = CallbackSet(jump, observer),
                initializealg = BrownFullBasicInit()
            )
            expected = override === nothing ? [1.0, 1.0] : [1.0, 0.0]
            @test integ.u ≈ expected atol = 1.0e-9
            @test only(observed) ≈ expected[2] atol = 1.0e-9
            @test integ.sol.t == [1.0, 1.0]
            @test first(integ.sol.u) == [0.0, 0.0]
            @test last(integ.sol.u) ≈ expected atol = 1.0e-9
            sol = solve!(integ)
            @test successful_retcode(sol)
            @test sol(1.0; continuity = :right) ≈ expected atol = 1.0e-9

            reinit!(integ)
            @test integ.u ≈ expected atol = 1.0e-9
            @test last(integ.sol.u) ≈ expected atol = 1.0e-9

            reinit!(integ; reinit_callbacks = false)
            @test integ.u == [0.0, 0.0]
            @test integ.sol.u == [[0.0, 0.0]]
        end
    end
end
