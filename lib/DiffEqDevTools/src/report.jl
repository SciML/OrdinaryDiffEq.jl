function SciMLBenchmarkTools._collect_extra_metadata(
        ::BenchmarkPlan,
        ::Union{NonstiffODE, StiffODE, NonstiffDDE, StiffDDE, DAE, NonstiffSDE, StiffSDE},
    )
    pkg_ver = string(Base.pkgversion(@__MODULE__))
    return ("diffeqdevtools_version" => pkg_ver,)
end

function _ensemble_alg(parallel_type::Symbol)
    parallel_type === :threads && return SciMLBase.EnsembleThreads()
    parallel_type === :none && return SciMLBase.EnsembleSerial()
    throw(ArgumentError(lazy"Unknown parallel_type :$parallel_type; expected :none or :threads"))
end

function _direct_weak_endpoint_output(sol, _i)
    if SciMLBase.successful_retcode(sol)
        return (sol.u[end], false)
    end
    ref = isempty(sol.u) ? sol.prob.u0 : sol.u[end]
    nan_val = convert(float(real(eltype(ref))), NaN)
    return (ref .* nan_val, false)
end

function SciMLBenchmarkTools._execute_lane(
        plan::BenchmarkPlan,
        ::Union{NonstiffSDE, StiffSDE},
        lane::LaneSpec;
        verbose = nothing,
    )
    if plan.prob isa AbstractEnsembleProblem ||
            (
            plan.prob isa AbstractRODEProblem &&
                lane.default_error_estimate in WEAK_ERRORS &&
                get(lane.solve_kwargs, :expected_value, nothing) !== nothing
        )
        test_dt = get(lane.solve_kwargs, :test_dt, nothing)
        is_direct = !(plan.prob isa AbstractEnsembleProblem)
        ens_prob = is_direct ?
            EnsembleProblem(plan.prob; output_func = _direct_weak_endpoint_output) :
            plan.prob
        ens_kwargs = Dict{Symbol, Any}()
        for (k, v) in pairs(lane.solve_kwargs)
            k in (:test_dt, :numruns_error, :parallel_type) && continue
            is_direct && k === :trajectories && continue
            ens_kwargs[k] = v
        end
        if is_direct
            ens_kwargs[:trajectories] = get(lane.solve_kwargs, :numruns_error, 20)
        end
        ens_kwargs[:ensemblealg] = _ensemble_alg(get(lane.solve_kwargs, :parallel_type, :none))
        ens_kwargs[:numruns] = plan.budget.numruns
        ens_kwargs[:maxiters] = plan.budget.maxiters
        plan.budget.timeout !== nothing && (ens_kwargs[:timeout] = plan.budget.timeout)
        verbose !== nothing && (ens_kwargs[:verbose] = verbose)
        return WorkPrecisionSet(
            ens_prob,
            lane.abstols,
            lane.reltols,
            lane.setups,
            test_dt;
            error_estimates = lane.error_estimates,
            error_estimate = lane.default_error_estimate,
            pairs(ens_kwargs)...,
        )
    end
    test_dt = get(lane.solve_kwargs, :test_dt, nothing)
    rode_kwargs = Dict{Symbol, Any}()
    for (k, v) in pairs(lane.solve_kwargs)
        k in (:test_dt, :trajectories, :expected_value) && continue
        rode_kwargs[k] = v
    end
    rode_kwargs[:numruns] = plan.budget.numruns
    rode_kwargs[:maxiters] = plan.budget.maxiters
    plan.budget.timeout !== nothing && (rode_kwargs[:timeout] = plan.budget.timeout)
    verbose !== nothing && (rode_kwargs[:verbose] = verbose)
    return WorkPrecisionSet(
        plan.prob,
        lane.abstols,
        lane.reltols,
        lane.setups,
        test_dt;
        error_estimates = lane.error_estimates,
        error_estimate = lane.default_error_estimate,
        pairs(rode_kwargs)...,
    )
end
