using OrdinaryDiffEqBDF: DFBDF, FBDF
using OrdinaryDiffEqCore: BrownFullBasicInit
using SciMLBase: CallbackSet, CheckInit, ContinuousCallback, DAEProblem, DiscreteCallback,
    NoInit, ODEFunction, ODEProblem, derivative_discontinuity!, init, initialize_dae!,
    reinit!, solve!, successful_retcode
using LinearAlgebra: Diagonal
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
            @test only(observed) == 0.0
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

@testset "DAE startup hooks construct one initial condition" begin
    function rhs!(out, u, p, t)
        out[1] = u[2]
        out[2] = u[2] - u[1]
        return nothing
    end
    function residual!(out, du, u, p, t)
        rhs!(out, u, p, t)
        out[1] = du[1] - out[1]
        return nothing
    end
    dae = DAEProblem(residual!, zeros(2), zeros(2), (1.0, 0.0); differential_vars = [true, false])
    mass = ODEProblem(ODEFunction(rhs!; mass_matrix = Diagonal([1.0, 0.0])), zeros(2), (1.0, 0.0))
    function produce!(cb, u, t, integrator)
        integrator.u[2] = 1
        return derivative_discontinuity!(integrator, true)
    end
    for (prob, alg) in ((dae, DFBDF()), (mass, FBDF()))
        function consume!(cb, u, t, integrator)
            integrator.u[1] = u[2]
            if prob isa DAEProblem
                integrator.du[1] = u[2]
            end
            return derivative_discontinuity!(integrator, true)
        end
        function combined!(cb, u, t, integrator)
            produce!(cb, u, t, integrator)
            return consume!(cb, u, t, integrator)
        end
        for callback in (
                CallbackSet(
                    ContinuousCallback(Returns(1.0), identity; initialize = produce!),
                    DiscreteCallback(Returns(false), identity; initialize = consume!)
                ),
                DiscreteCallback(Returns(false), identity; initialize = combined!),
            )
            integ = init(
                prob, alg; callback, initializealg = BrownFullBasicInit(),
                dt = -0.125, abstol = 1.0e-10, reltol = 1.0e-10
            )
            for restart in (false, true)
                restart && reinit!(integ)
                @test integ.u == [1.0, 1.0]
                @test integ.sol.t == [1.0, 1.0]
                @test integ.sol.u == [[0.0, 0.0], [1.0, 1.0]]
                sol = solve!(integ)
                @test successful_retcode(sol)
                @test sol.u[end] ≈ fill(exp(-1), 2) atol = 1.0e-8 rtol = 0.0
            end
        end
    end

    function set_x!(cb, u, t, integrator)
        integrator.u[1] = 1
        return derivative_discontinuity!(integrator, true)
    end
    function complete!(cb, u, t, integrator)
        integrator.u[2] = u[1]
        integrator.du[1] = u[1]
        return derivative_discontinuity!(integrator, true)
    end
    function no_change!(cb, u, t, integrator)
        return derivative_discontinuity!(integrator, false)
    end
    @testset "Only the last discontinuity selects the initializer" begin
        first = DiscreteCallback(Returns(false), identity; initialize = set_x!, initializealg = CheckInit())
        last = DiscreteCallback(Returns(false), identity; initialize = complete!, initializealg = CheckInit())
        integ = init(
            dae, DFBDF(); callback = CallbackSet(first, last),
            initializealg = BrownFullBasicInit(), dt = -0.125
        )
        @test integ.u == [1.0, 1.0]
        @test integ.duprev == [1.0, 0.0]
        @test successful_retcode(solve!(integ))
        reinit!(integ)
        @test integ.sol.u == [[0.0, 0.0], [1.0, 1.0]]

        first = DiscreteCallback(Returns(false), identity; initialize = set_x!, initializealg = CheckInit())
        observer = DiscreteCallback(Returns(false), identity; initialize = no_change!, initializealg = CheckInit())
        for (override, expected) in ((nothing, [1.0, 1.0]), (NoInit(), [1.0, 0.0]))
            last = DiscreteCallback(Returns(false), identity; initialize = set_x!, initializealg = override)
            integ = init(
                dae, DFBDF(); callback = CallbackSet(first, last, observer),
                initializealg = BrownFullBasicInit(), dt = -0.125
            )
            @test integ.u == expected
            @test integ.sol.u == [[0.0, 0.0], expected]
        end
    end

    @testset "Explicit consistency within a startup hook" begin
        function project!(cb, u, t, integrator)
            set_x!(cb, u, t, integrator)
            return initialize_dae!(integrator, BrownFullBasicInit())
        end
        first = DiscreteCallback(Returns(false), identity; initialize = project!)
        last = DiscreteCallback(
            Returns(false), identity; initialize = (cb, u, t, i) -> begin
                @test u == [1.0, 1.0]
                no_change!(cb, u, t, i)
            end
        )
        integ = init(dae, DFBDF(); callback = CallbackSet(first, last), initializealg = NoInit(), dt = -0.125)
        @test integ.sol.u == [[0.0, 0.0], [1.0, 1.0]]
    end
end
