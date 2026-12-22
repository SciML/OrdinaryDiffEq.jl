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

@testset "Initialization abort finalization" begin
    for kind in (:discrete, :continuous), failure in (1, 2, 3, :rhs), cleanup_error in (false, true), erased in (false, true)
        entered = Int[]
        finalized = Int[]
        original = ErrorException("initialization failure")
        armed = Ref(false)
        fail_initialization() = throw(original)
        rhs(u, p, t) = armed[] ? fail_initialization() : -u
        callbacks = map(1:3) do n
            initialize = (c, u, t, i) -> begin
                push!(entered, n)
                n == failure && fail_initialization()
                n == 3 && (armed[] = true)
            end
            finalize = (c, u, t, i) -> begin
                push!(finalized, n)
                cleanup_error && n == 1 && error("initialization cleanup failure")
            end
            if kind == :discrete
                DiscreteCallback((u, t, i) -> false, identity; initialize, finalize)
            else
                ContinuousCallback((u, t, i) -> 1.0, identity; initialize, finalize)
            end
        end
        callback = if erased
            kind == :discrete ? CallbackSet(Any[], Any[callbacks...]) :
                CallbackSet(Any[callbacks...], Any[])
        else
            CallbackSet(callbacks...)
        end
        prob = ODEProblem(rhs, 1.0, (0.0, 1.0))
        function run_failure()
            err, bt = try
                solve(prob, Tsit5(); callback, dt = 0.1, adaptive = false)
                (nothing, nothing)
            catch err
                (err, catch_backtrace())
            end
            @test err === original
            @test any(frame -> frame.func == :fail_initialization, stacktrace(bt))
        end
        if cleanup_error
            @test_logs (:error, "Callback finalization failed while handling a solve exception") run_failure()
        else
            run_failure()
        end
        expected = collect(1:(failure == :rhs ? 3 : failure))
        @test entered == expected
        @test finalized == expected
    end
end

@testset "Finalization state after reinit" begin
    for reinit_callbacks in (false, true), failure in (:none, :rhs, :callback)
        finalized = Ref(0)
        initialized = Ref(0)
        armed = Ref(false)
        original = ErrorException("step failure after reinit")
        cb = DiscreteCallback(
            (u, t, i) -> armed[] && failure == :callback && t > 0.2,
            i -> throw(original);
            initialize = (c, u, t, i) -> (initialized[] += 1),
            finalize = (c, u, t, i) -> (finalized[] += 1)
        )
        rhs(u, p, t) = armed[] && failure == :rhs && t > 0.2 ? throw(original) : -u
        prob = ODEProblem(rhs, 1.0, (0.0, 1.0))
        integrator = init(prob, Tsit5(); callback = cb, dt = 0.1, adaptive = false)
        solve!(integrator)
        @test finalized[] == 1
        reinit!(integrator; reinit_callbacks)
        @test initialized[] == (reinit_callbacks ? 2 : 1)
        armed[] = true
        if failure == :none
            @test solve!(integrator).retcode == ReturnCode.Success
        else
            @test_throws original solve!(integrator)
        end
        @test finalized[] == 2
    end
end

@testset "Initializer state arguments" begin
    for erased in (false, true)
        seen = Float64[]
        first_callback = ContinuousCallback(
            (u, t, i) -> 1.0, identity;
            initialize = (c, u, t, i) -> begin
                push!(seen, u)
                i.u = 2.0
            end
        )
        second_callback = DiscreteCallback(
            (u, t, i) -> false, identity;
            initialize = (c, u, t, i) -> push!(seen, u)
        )
        callback = erased ? CallbackSet(Any[first_callback], Any[second_callback]) :
            CallbackSet(first_callback, second_callback)
        prob = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
        sol = solve(prob, Tsit5(); callback, abstol = 1.0e-10, reltol = 1.0e-10)
        @test seen == [1.0, 1.0]
        @test sol.u[end] ≈ 2exp(-1) rtol = 1.0e-8
    end
end
