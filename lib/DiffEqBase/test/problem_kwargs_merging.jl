using DiffEqBase, Test
import SciMLBase

# Test merge_problem_kwargs function - only using DiffEqBase directly

@testset "merge_problem_kwargs API" begin
    # Create a simple problem for testing
    function f(du, u, p, t)
        du[1] = -u[1]
    end

    # The despecializing levels (the default `AutoSpecialize` included) rewrite `callback`
    # into a type-erased CallbackSet, so identity checks become membership checks.
    # Erasure only runs on Julia >= 1.12; before that the callback stays as given.
    erased_callbacks(kwargs) = _callback_list(get(kwargs, :callback, nothing))
    _callback_list(::Nothing) = Any[]
    _callback_list(cb::DiffEqBase.CallbackSet) = vcat(cb.continuous_callbacks, cb.discrete_callbacks)
    _callback_list(cb) = Any[cb]
    without_callback(kwargs) = Base.structdiff((; kwargs...), (; callback = nothing))

    # Test 1: Problem with no kwargs
    prob_no_kwargs = ODEProblem(f, [1.0], (0.0, 1.0))
    kwargs_in = (abstol = 1.0e-6, reltol = 1.0e-6)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_no_kwargs; kwargs_in...)
    @test without_callback(kwargs_out) == kwargs_in
    @test isempty(erased_callbacks(kwargs_out))

    # Test 2: Problem with empty kwargs
    prob_empty_kwargs = ODEProblem(f, [1.0], (0.0, 1.0); Dict{Symbol, Any}()...)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_empty_kwargs; kwargs_in...)
    @test without_callback(kwargs_out) == kwargs_in
    @test isempty(erased_callbacks(kwargs_out))

    # Test 3: Problem kwargs are preserved, passed kwargs take precedence
    prob_with_kwargs = ODEProblem(f, [1.0], (0.0, 1.0); abstol = 1.0e-8, reltol = 1.0e-8)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_with_kwargs; (abstol = 1.0e-6,)...)
    @test kwargs_out.abstol == 1.0e-6  # Passed kwarg takes precedence
    @test kwargs_out.reltol == 1.0e-8  # Problem kwarg is preserved

    # Test 4: Multiple kwargs from problem and passed
    prob_multi = ODEProblem(f, [1.0], (0.0, 1.0); abstol = 1.0e-8, saveat = 0.1)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_multi; (reltol = 1.0e-6, maxiters = 1000)...)
    @test kwargs_out.abstol == 1.0e-8    # From problem
    @test kwargs_out.saveat == 0.1     # From problem
    @test kwargs_out.reltol == 1.0e-6    # From passed kwargs
    @test kwargs_out.maxiters == 1000  # From passed kwargs

    # Test 5: Callback merging disabled
    condition(u, t, integrator) = t - 0.5
    affect!(integrator) = (integrator.u[1] += 1.0)
    cb1 = ContinuousCallback(condition, affect!)
    cb2 = ContinuousCallback(condition, affect!)

    prob_with_cb = ODEProblem(f, [1.0], (0.0, 1.0); callback = cb1)
    kwargs_out = DiffEqBase.merge_problem_kwargs(
        prob_with_cb; merge_callbacks = false,
        (callback = cb2,)...
    )
    @test only(erased_callbacks(kwargs_out)) === cb2  # cb2 should override cb1

    # Test 6: Callback merging enabled (default)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_with_cb; (callback = cb2,)...)
    @test kwargs_out.callback isa DiffEqBase.CallbackSet
    @test length(kwargs_out.callback.continuous_callbacks) == 2

    # Test 7: Callback merging with CallbackSet
    cb3 = ContinuousCallback(condition, affect!)
    cbset = CallbackSet(cb3)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_with_cb; (callback = cbset,)...)
    @test kwargs_out.callback isa DiffEqBase.CallbackSet
    @test length(kwargs_out.callback.continuous_callbacks) == 2

    # Test 8: Only problem has callback
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_with_cb; (abstol = 1.0e-6,)...)
    @test only(erased_callbacks(kwargs_out)) === cb1
    @test kwargs_out.abstol == 1.0e-6

    # Test 9: Only passed kwargs have callback
    prob_no_cb = ODEProblem(f, [1.0], (0.0, 1.0); abstol = 1.0e-8)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_no_cb; (callback = cb2, reltol = 1.0e-6)...)
    @test only(erased_callbacks(kwargs_out)) === cb2
    @test kwargs_out.abstol == 1.0e-8
    @test kwargs_out.reltol == 1.0e-6

    # Test 10: DiscreteCallback merging
    dcb1 = DiscreteCallback((u, t, integrator) -> true, integrator -> nothing)
    dcb2 = DiscreteCallback((u, t, integrator) -> true, integrator -> nothing)
    prob_with_dcb = ODEProblem(f, [1.0], (0.0, 1.0); callback = dcb1)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_with_dcb; (callback = dcb2,)...)
    @test kwargs_out.callback isa DiffEqBase.CallbackSet
    @test length(kwargs_out.callback.discrete_callbacks) == 2

    # Test 11: Mixed Continuous and Discrete callback merging
    prob_with_ccb = ODEProblem(f, [1.0], (0.0, 1.0); callback = cb1)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_with_ccb; (callback = dcb1,)...)
    @test kwargs_out.callback isa DiffEqBase.CallbackSet
    @test length(kwargs_out.callback.continuous_callbacks) == 1
    @test length(kwargs_out.callback.discrete_callbacks) == 1

    # Test 12: full specialization keeps callbacks exactly as given
    prob_full = ODEProblem{true, SciMLBase.FullSpecialize}(f, [1.0], (0.0, 1.0); callback = cb1)
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_full; (abstol = 1.0e-6,)...)
    @test kwargs_out.callback === cb1
    kwargs_out = DiffEqBase.merge_problem_kwargs(prob_full; kwargs_in...)
    @test kwargs_out.callback === cb1

    # Test 13: a problem callback that is already a `Vector{Any}`-backed CallbackSet
    # merges into `CallbackSet(prob_cb, solve_cb)`, erased only where erasure runs
    erased_set(cs) = CallbackSet(collect(Any, cs.continuous_callbacks), collect(Any, cs.discrete_callbacks))
    same_callbacks(a, b) = length(a) == length(b) && all(splat(===), zip(a, b))
    prob_cbs = (CallbackSet(Any[], Any[]), CallbackSet(Any[cb1], Any[dcb1]), cb1)
    solve_cbs = (dcb2, nothing, CallbackSet(cb2, dcb2))
    for specialize in (SciMLBase.FullSpecialize, SciMLBase.AutoSpecialize, SciMLBase.NoSpecialize),
            prob_cb in prob_cbs, solve_cb in solve_cbs

        prob = ODEProblem{true, specialize}(f, [1.0], (0.0, 1.0); callback = prob_cb)
        expected = CallbackSet(prob_cb, solve_cb)
        if VERSION >= v"1.12" && specialize !== SciMLBase.FullSpecialize
            expected = erased_set(expected)
        end
        merged = DiffEqBase.merge_problem_kwargs(prob; callback = solve_cb).callback
        @test typeof(merged) === typeof(expected)
        @test merged isa CallbackSet &&
            same_callbacks(merged.continuous_callbacks, expected.continuous_callbacks) &&
            same_callbacks(merged.discrete_callbacks, expected.discrete_callbacks)
    end

    if VERSION >= v"1.12"
        @testset "Merged callback storage is independent" begin
            for specialize in (SciMLBase.AutoSpecialize, SciMLBase.AutoDespecialize, SciMLBase.NoSpecialize),
                    nonempty in (false, true),
                    solve_cb in (nothing, CallbackSet(), CallbackSet(Any[], Any[]), erased_set(CallbackSet(cb2, dcb2)))

                prob_cb = nonempty ? erased_set(CallbackSet(cb1, dcb1)) : CallbackSet(Any[], Any[])
                prob = ODEProblem{true, specialize}(f, [1.0], (0.0, 1.0); callback = prob_cb)
                merged = DiffEqBase.merge_problem_kwargs(prob; callback = solve_cb).callback
                other = DiffEqBase.merge_problem_kwargs(prob; callback = solve_cb).callback
                for field in (:continuous_callbacks, :discrete_callbacks)
                    containers = (getproperty(prob_cb, field), getproperty(other, field))
                    if solve_cb isa CallbackSet
                        containers = (containers..., getproperty(solve_cb, field))
                    end
                    snapshots = map(collect, containers)
                    callbacks = getproperty(merged, field)
                    empty!(callbacks)
                    push!(callbacks, field === :continuous_callbacks ? cb3 : dcb2)
                    for (container, snapshot) in zip(containers, snapshots)
                        @test same_callbacks(container, snapshot)
                    end
                end
            end
        end
    end

end

# Counts the calls to it; `instantiate_callback` gives each copy its own counter
struct CountingCondition
    count::Base.RefValue{Int}
end
CountingCondition() = CountingCondition(Ref(0))
(c::CountingCondition)(u, t, integrator) = (c.count[] += 1; false)

function SciMLBase.instantiate_callback(cb::DiscreteCallback{<:CountingCondition})
    return SciMLBase.DiscreteCallback(CountingCondition(), cb.affect!)
end

@testset "merge_problem_kwargs instantiates callbacks" begin
    f(du, u, p, t) = (du .= -u; nothing)
    callback_list(cb::CallbackSet) = vcat(cb.continuous_callbacks, cb.discrete_callbacks)
    callback_list(cb) = Any[cb]
    counters(kwargs) = [
        cb.condition.count for cb in callback_list(kwargs.callback)
            if cb.condition isa CountingCondition
    ]

    counting = DiscreteCallback(CountingCondition(), integrator -> nothing)
    plain = DiscreteCallback((u, t, integrator) -> true, integrator -> nothing)

    # Passed to solve, stored in the problem, or both
    prob = ODEProblem(f, [1.0], (0.0, 1.0))
    stored = ODEProblem(f, [1.0], (0.0, 1.0); callback = counting)
    for kwargs in (
            DiffEqBase.merge_problem_kwargs(prob; callback = CallbackSet(counting, plain)),
            DiffEqBase.merge_problem_kwargs(stored),
            DiffEqBase.merge_problem_kwargs(stored; callback = plain),
        )
        @test only(counters(kwargs)) !== counting.condition.count
    end

    # Callbacks without state are passed on unchanged
    kwargs = DiffEqBase.merge_problem_kwargs(stored; callback = plain)
    @test plain in callback_list(kwargs.callback)

    # Every merge, i.e. every solve, gets fresh state
    a = only(counters(DiffEqBase.merge_problem_kwargs(stored)))
    b = only(counters(DiffEqBase.merge_problem_kwargs(stored)))
    @test a !== b
end
