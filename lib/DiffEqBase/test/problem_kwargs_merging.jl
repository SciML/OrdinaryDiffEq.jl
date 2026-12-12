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
            prob_cb in prob_cbs, solve_cb in solve_cbs, erase_callbacks in (nothing, false)

        prob = ODEProblem{true, specialize}(f, [1.0], (0.0, 1.0); callback = prob_cb)
        expected = CallbackSet(prob_cb, solve_cb)
        if VERSION >= v"1.12" && specialize !== SciMLBase.FullSpecialize && erase_callbacks !== false
            expected = erased_set(expected)
        end
        merged = DiffEqBase.merge_problem_kwargs(prob; callback = solve_cb, erase_callbacks).callback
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

@testset "callback erasure keyword" begin
    f(u, p, t) = u
    cb = ContinuousCallback((u, t, integrator) -> t - 0.5, integrator -> nothing)
    prob = ODEProblem(f, 1.0, (0.0, 1.0); callback = cb, erase_callbacks = false)
    @test DiffEqBase.merge_problem_kwargs(prob; erase_callbacks = nothing).callback === cb
    @test_throws ArgumentError DiffEqBase.merge_problem_kwargs(prob; erase_callbacks = 0)
    unset = ODEProblem(f, 1.0, (0.0, 1.0); callback = cb, erase_callbacks = nothing)
    @test !haskey(DiffEqBase.merge_problem_kwargs(unset), :erase_callbacks)
end

struct CallbackCacheAlg{OwnsErasure, C} <: SciMLBase.AbstractODEAlgorithm
    cache::C
end
CallbackCacheAlg{OwnsErasure}(cache::C) where {OwnsErasure, C} =
    CallbackCacheAlg{OwnsErasure, C}(cache)
SciMLBase.isadaptive(::CallbackCacheAlg) = true
DiffEqBase.solver_specific_kwargs(::CallbackCacheAlg{true}) = (:erase_callbacks,)
function DiffEqBase.prepare_alg(::CallbackCacheAlg{OwnsErasure, Nothing}, u0, p, prob) where {OwnsErasure}
    return CallbackCacheAlg{OwnsErasure !== false}(Ref(prob))
end
function SciMLBase.__init(prob::ODEProblem, alg::CallbackCacheAlg; callback, erase_callbacks = nothing, kwargs...)
    same_problem = alg.cache[] === prob
    alg.cache[] = prob
    return (; same_problem, callback, erase_callbacks)
end
SciMLBase.__solve(prob::ODEProblem, alg::CallbackCacheAlg; kwargs...) =
    SciMLBase.__init(prob, alg; kwargs...)

@testset "prepared algorithm caches the concrete problem" begin
    cb = ContinuousCallback((u, t, integrator) -> t - 0.5, integrator -> nothing)
    prob = ODEProblem{false, SciMLBase.AutoSpecialize}((u, p, t) -> -u, 1.0, (0.0, 1.0); callback = cb)
    @testset "$(nameof(run))" for run in (init, solve)
        @test run(prob, CallbackCacheAlg{false}(nothing)).same_problem
        @testset "solver owns erasure from $owns_erasure" for (owns_erasure, alg) in (
                "dispatch" => CallbackCacheAlg{true}(nothing),
                "preparation" => CallbackCacheAlg{:after_prepare}(nothing),
            )
            result = run(prob, alg; erase_callbacks = false)
            @test result.same_problem
            @test result.erase_callbacks === false
            if VERSION >= v"1.12"
                @test result.callback isa CallbackSet{Vector{Any}, Vector{Any}}
                @test only(result.callback.continuous_callbacks) === cb
            else
                @test result.callback === cb
            end
        end
    end
end

struct ErasureOwningAlg <: SciMLBase.AbstractODEAlgorithm end
SciMLBase.isadaptive(::ErasureOwningAlg) = true
DiffEqBase.solver_specific_kwargs(::ErasureOwningAlg) = (:erase_callbacks,)
owning_hook(; erase_callbacks = :default, callback = nothing, kwargs...) = (erase_callbacks, callback)
SciMLBase.__init(::ODEProblem, ::ErasureOwningAlg; kwargs...) = owning_hook(; kwargs...)
SciMLBase.__solve(::ODEProblem, ::ErasureOwningAlg; kwargs...) = owning_hook(; kwargs...)

struct UnpreparedErasureAlg <: SciMLBase.AbstractODEAlgorithm end
SciMLBase.isadaptive(::UnpreparedErasureAlg) = true
DiffEqBase.prepare_alg(::UnpreparedErasureAlg, u0, p, prob) = ErasureOwningAlg()

struct OwningSenseAlg end
function SciMLBase._concrete_solve_adjoint(prob, alg, ::OwningSenseAlg, u0, p, originator; kwargs...)
    return owning_hook(; kwargs...)
end
function SciMLBase._concrete_solve_forward(prob, alg, ::OwningSenseAlg, u0, p, originator; kwargs...)
    return owning_hook(; kwargs...)
end

@testset "solver-owned erase_callbacks" begin
    f(u, p, t) = -u
    cb = ContinuousCallback((u, t, integrator) -> t - 0.5, integrator -> nothing)
    alg = ErasureOwningAlg()
    problem(; kwargs...) = ODEProblem(f, 1.0, (0.0, 1.0); callback = cb, kwargs...)
    sensitivity(run) = (prob; kwargs...) -> run(
        prob, OwningSenseAlg(), prob.u0, prob.p, nothing, alg; kwargs...
    )
    entry_points = (
        "init" => (prob; kwargs...) -> init(prob, alg; kwargs...),
        "solve" => (prob; kwargs...) -> solve(prob, alg; kwargs...),
        "init with prepared alg" => (prob; kwargs...) -> init(prob, UnpreparedErasureAlg(); kwargs...),
        "solve with prepared alg" => (prob; kwargs...) -> solve(prob, UnpreparedErasureAlg(); kwargs...),
        "init with alg keyword" => (prob; kwargs...) -> init(prob; alg, kwargs...),
        "solve with stored alg" => (prob; kwargs...) -> solve(remake(prob; kwargs = (; prob.kwargs..., alg)); kwargs...),
        "adjoint" => sensitivity(DiffEqBase._solve_adjoint),
        "forward" => sensitivity(DiffEqBase._solve_forward),
    )
    # (stored kwargs, passed kwargs, value the hook receives)
    cases = (
        ((;), (;), :default),
        ((;), (; erase_callbacks = true), true),
        ((;), (; erase_callbacks = false), false),
        ((;), (; erase_callbacks = :raw), :raw),
        ((; erase_callbacks = true), (;), true),
        ((; erase_callbacks = :stored), (;), :stored),
        ((; erase_callbacks = :stored), (; erase_callbacks = :passed), :passed),
        ((; erase_callbacks = true), (; erase_callbacks = nothing), nothing),
    )
    @testset "$name" for (name, run) in entry_points
        for (stored, passed, expected) in cases
            value, callback = run(problem(; stored...); passed...)
            @test value === expected
            if VERSION >= v"1.12"
                @test callback.continuous_callbacks isa Vector{Any}
            end
        end
    end
    merged = DiffEqBase.merge_problem_kwargs(problem(; erase_callbacks = :stored); alg)
    @test merged[:erase_callbacks] === :stored
end

struct ErasureDAEAlg{Prepared} <: SciMLBase.AbstractDAEAlgorithm end
SciMLBase.isadaptive(::ErasureDAEAlg) = true
DiffEqBase.prepare_alg(::ErasureDAEAlg{false}, u0, p, prob) = ErasureDAEAlg{true}()
DiffEqBase.solver_specific_kwargs(::ErasureDAEAlg{true}) = (:erase_callbacks,)
SciMLBase.__init(::DAEProblem, ::ErasureDAEAlg{true}; kwargs...) = owning_hook(; kwargs...)
SciMLBase.__solve(::DAEProblem, ::ErasureDAEAlg{true}; kwargs...) = owning_hook(; kwargs...)

@testset "prepared DAE algorithm owns erase_callbacks" begin
    f = DAEFunction{false, SciMLBase.NoSpecialize}((du, u, p, t) -> du + u)
    cb = ContinuousCallback((u, t, integrator) -> t - 0.5, integrator -> nothing)
    prob = DAEProblem(f, -1.0, 1.0, (0.0, 1.0); callback = cb, erase_callbacks = :stored)
    @testset "$(nameof(run))" for run in (init, solve)
        value, callback = run(prob, ErasureDAEAlg{false}(); erase_callbacks = :raw)
        @test value === :raw
        if VERSION >= v"1.12"
            @test callback.continuous_callbacks isa Vector{Any}
        end
    end
end

@testset "progress keywords pass the keyword check without an algorithm" begin
    progress_kw = (; progress_tspan = 0.1, progress_min_interval = 0)
    check(alg; kwargs...) = DiffEqBase.checkkwargs_for_alg(SciMLBase.KeywordArgError, alg; kwargs...)
    @test DiffEqBase.PROGRESS_KWARGS == (:progress_tspan, :progress_min_interval)
    # no algorithm: a solver package picks the default after the check
    @test check(nothing; progress_kw...) === nothing
    @test_throws SciMLBase.CommonKwargError check(nothing; not_a_solve_keyword = 1)
    # an algorithm that doesn't list them still rejects them
    @test_throws SciMLBase.CommonKwargError check(ErasureOwningAlg(); progress_kw...)
    # the exemption doesn't make the missing algorithm own other keywords
    @test DiffEqBase.solver_specific_kwargs(nothing) == ()
    @test !DiffEqBase._solver_owns_erase_callbacks(nothing)
end
