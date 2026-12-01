using OrdinaryDiffEq, Test
@testset "Exception finalization" begin
    for entry in (:solve, :solve!), failure in (:callback, :rhs)
        finalized = Ref(0)
        original = ErrorException("injected step failure")
        f(u, p, t) = failure == :rhs && t > 0.2 ? throw(original) : -u
        cb = DiscreteCallback(
            (u, t, i) -> failure == :callback && t > 0.2,
            i -> throw(original); finalize = (c, u, t, i) -> (finalized[] += 1)
        )
        prob = ODEProblem(f, 1.0, (0.0, 1.0))
        caught = try
            entry == :solve ? solve(prob, Tsit5(); callback = cb, dt = 0.1, adaptive = false) :
                solve!(init(prob, Tsit5(); callback = cb, dt = 0.1, adaptive = false))
            nothing
        catch err
            err
        end
        @test caught === original
        @test finalized[] == 1
        println("entry=$entry failure=$failure finalizations=$(finalized[])")
    end
end

@testset "Finalization paths" begin
    for mode in (:normal, :terminate, :maxiters, :finalizer_error, :maxiters_finalizer_error)
        count = Ref(0)
        cleanup_error = ErrorException("injected finalizer failure")
        cb = DiscreteCallback(
            (u, t, i) -> mode == :terminate,
            terminate!; finalize = (c, u, t, i) -> begin
                count[] += 1
                mode in (:finalizer_error, :maxiters_finalizer_error) && throw(cleanup_error)
            end
        )
        prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
        if mode in (:finalizer_error, :maxiters_finalizer_error)
            @test_throws cleanup_error solve(
                prob, Tsit5(); callback = cb,
                maxiters = mode == :maxiters_finalizer_error ? 1 : 1000,
                verbose = DEVerbosity(SciMLLogging.None())
            )
        else
            sol = solve(
                prob, Tsit5(); callback = cb,
                maxiters = mode == :maxiters ? 1 : 1000, verbose = DEVerbosity(SciMLLogging.None())
            )
            expected = mode == :normal ? ReturnCode.Success :
                mode == :terminate ? ReturnCode.Terminated : ReturnCode.MaxIters
            @test sol.retcode == expected
        end
        @test count[] == 1
    end
end

@testset "Cleanup failure preserves the step exception" begin
    original = ErrorException("original step error")
    counts = zeros(Int, 2)
    callbacks = CallbackSet(
        (
            DiscreteCallback(
                (u, t, i) -> t > 0.2,
                i -> throw(original); finalize = (c, u, t, i) -> begin
                    counts[n] += 1
                    n == 1 && error("cleanup failed")
                end
            ) for n in 1:2
        )...
    )
    prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    @test_logs (:error, "Callback finalization failed while handling a solve exception") begin
        @test_throws original solve(prob, Tsit5(); callback = callbacks)
    end
    @test counts == [1, 1]
end
