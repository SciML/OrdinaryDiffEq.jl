"""
    TestSolution

"""
mutable struct TestSolution{T, N, hasinterp, tType, uType, iType} <:
    AbstractTimeseriesSolution{T, N, uType}
    t::tType
    u::uType
    interp::iType
    dense::Bool
    retcode::ReturnCode.T
end
(T::TestSolution)(t) = T.interp(t)
function TestSolution(t, u)
    T = eltype(eltype(u))
    N = length((size(u[1])..., length(u)))
    return TestSolution{T, N, false, typeof(t), typeof(u), Nothing}(
        t, u, nothing, false,
        ReturnCode.Success
    )
end
function TestSolution(t, u, interp)
    T = eltype(eltype(u))
    N = length((size(u[1])..., length(u)))
    return TestSolution{T, N, true, typeof(t), typeof(u), typeof(interp)}(
        t, u, interp, is_dense_interp(interp),
        ReturnCode.Success
    )
end
function TestSolution(interp::AbstractTimeseriesSolution)
    return TestSolution{Nothing, 0, true, Nothing, Nothing, typeof(interp)}(
        nothing, nothing,
        interp, interp.dense,
        ReturnCode.Success
    )
end

is_dense_interp(interp) = hasproperty(interp, :dense) ? interp.dense : true

function hasinterp(
        ::TestSolution{
            T, N, hi, tType, uType, iType,
        }
    ) where {
        T, N, hi, tType,
        uType, iType,
    }
    return hi
end
function test_reference_storage(reference)
    stored = reference
    while stored isa TestSolution && (stored.t === nothing || stored.u === nothing)
        stored = stored.interp
    end
    return stored
end

# Resolve the wrapper chain once, then sample behind a function barrier so the
# stored arrays are concrete and no reassigned variable is captured by a closure.
function aligned_test_samples(reference, times)
    stored = test_reference_storage(reference)
    return _aligned_test_samples(reference, stored.t, stored.u, times)
end

function _aligned_test_samples(reference, stored_t, stored_u, times)
    reverse = stored_t[end] < stored_t[1]
    lt = (a, b) -> a != b && isless(a, b)
    occurrence = ones(Int, length(times))
    for k in 2:length(times)
        i = firstindex(times) + k - 1
        if times[i] == times[i - 1]
            occurrence[k] = occurrence[k - 1] + 1
        end
    end
    return map(eachindex(times)) do i
        t = times[i]
        first = searchsortedfirst(stored_t, t; lt, rev = reverse)
        if first <= lastindex(stored_t) && stored_t[first] == t
            last = searchsortedlast(stored_t, t; lt, rev = reverse)
            stored_u[min(first + occurrence[i - firstindex(times) + 1] - 1, last)]
        else
            reference(t)
        end
    end
end

"""
`appxtrue(sol::AbstractODESolution,sol2::TestSolution)`

Approximates errors for sol using the reference sol2. Wrapped nondense references
are aligned to sol.t: exact saved times use stored states, pairing repeated times
in saved order and clamping extra occurrences to the last reference occurrence.
Times between saved points use the reference interpolant. The aligned samples
also determine the final error. Dense references retain interpolated sampling.

Sampled errors (:l∞, :l2) are included when the reference can be sampled on sol.t,
or when a reference without an interpolant has the same saved times as sol.
Dense errors (:L∞, :L2) are included only for dense references. The :final error
is always included.
"""
function appxtrue(sol::AbstractODESolution, sol2::TestSolution)
    if sol2.u === nothing && hasinterp(sol2)
        samples = sol2.dense ? sol2(sol.t).u : aligned_test_samples(sol2.interp, sol.t)
        _sol = TestSolution(sol.t, samples, sol2)
    else
        _sol = sol2
    end

    errors = Dict(:final => recursive_mean(abs.(sol.u[end] - _sol.u[end])))
    if _sol.dense
        timeseries_analytic = _sol(sol.t)
        sampled_errors = Dict(
            :l∞ => maximum(vecvecapply((x) -> abs.(x), sol - timeseries_analytic)),
            :l2 => sqrt(
                recursive_mean(
                    vecvecapply(
                        (x) -> abs2.(float(x)),
                        sol - timeseries_analytic
                    )
                )
            )
        )
        errors = merge(errors, sampled_errors)
        densetimes = collect(range(sol.t[1], stop = sol.t[end], length = 100))
        interp_u = sol(densetimes)
        interp_analytic = _sol(densetimes)
        interp_errors = Dict(
            :L∞ => maximum(
                vecvecapply(
                    (x) -> abs.(x),
                    interp_u - interp_analytic
                )
            ),
            :L2 => sqrt(
                recursive_mean(
                    vecvecapply(
                        (x) -> abs2.(float(x)),
                        interp_u -
                            interp_analytic
                    )
                )
            )
        )
        errors = merge(errors, interp_errors)
    else
        timeseries_analytic = _sol.u
        if sol.t == _sol.t
            sampled_errors = Dict(
                :l∞ => maximum(vecvecapply((x) -> abs.(x), sol.u - timeseries_analytic)),
                :l2 => sqrt(
                    recursive_mean(
                        vecvecapply(
                            (x) -> abs2.(float(x)),
                            sol.u - timeseries_analytic
                        )
                    )
                )
            )
            errors = merge(errors, sampled_errors)
        end
    end
    return SciMLBase.build_solution(sol, timeseries_analytic, errors)
end

"""
    appxtrue(sol::AbstractODESolution, sol2::AbstractODESolution)

Uses the interpolant from the higher order solution sol2 to approximate
errors for sol. If sol2 has no interpolant, only the final error is
calculated.
"""
function appxtrue(
        sol::AbstractODESolution, sol2::AbstractODESolution;
        timeseries_errors = sol2.dense, dense_errors = sol2.dense
    )
    errors = Dict(:final => recursive_mean(abs.(sol.u[end] - sol2.u[end])))
    if sol2.dense
        timeseries_analytic = sol2(sol.t)
        sampled_errors = Dict(
            :l∞ => maximum(vecvecapply((x) -> abs.(x), sol - timeseries_analytic)),
            :l2 => sqrt(
                recursive_mean(
                    vecvecapply(
                        (x) -> abs2.(float(x)),
                        sol - timeseries_analytic
                    )
                )
            )
        )
        errors = merge(errors, sampled_errors)
        if dense_errors
            densetimes = collect(range(sol.t[1], stop = sol.t[end], length = 100))
            interp_u = sol(densetimes)
            interp_analytic = sol2(densetimes)
            interp_errors = Dict(
                :L∞ => maximum(
                    vecvecapply(
                        (x) -> abs.(x),
                        interp_u - interp_analytic
                    )
                ),
                :L2 => sqrt(
                    recursive_mean(
                        vecvecapply(
                            (x) -> abs2.(float(x)),
                            interp_u -
                                interp_analytic
                        )
                    )
                )
            )
            errors = merge(errors, interp_errors)
        end
    else
        timeseries_analytic = sol2.u
        if timeseries_errors && sol.t == sol2.t
            sampled_errors = Dict(
                :l∞ => maximum(vecvecapply((x) -> abs.(x), sol.u - timeseries_analytic)),
                :l2 => sqrt(
                    recursive_mean(
                        vecvecapply(
                            (x) -> abs2.(float(x)),
                            sol.u - timeseries_analytic
                        )
                    )
                )
            )
            errors = merge(errors, sampled_errors)
        end
    end
    return SciMLBase.build_solution(sol, timeseries_analytic, errors)
end

function appxtrue(sim::EnsembleSolution, appx_setup; kwargs...)
    _new_sols = Vector{AbstractTimeseriesSolution}(length(sim.u))
    for i in eachindex(sim)
        prob = sim[i].prob
        prob2 = SDEProblem(
            prob.f, prob.g, prob.u0, prob.tspan,
            noise = NoiseWrapper(sim.u[i].W)
        )
        true_sol = solve(prob2, appx_setup[:alg]; appx_setup...)
        _new_sols[i] = appxtrue(sim.u[i], true_sol)
    end
    new_sols = convert(Vector{typeof(_new_sols[1])}, _new_sols)
    calculate_ensemble_errors(
        new_sols; sim.converged,
        sim.elapsedTime, kwargs...
    )
end
