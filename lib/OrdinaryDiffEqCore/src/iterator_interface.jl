# Shared implementation — no type annotation so SDE can call it too.
function _step!(integrator)
    if integrator.initdt_pending && has_tstop(integrator) &&
            integrator.tdir * integrator.t == first_tstop(integrator)
        handle_tstop!(integrator)
        return integrator.sol.retcode
    end
    prepare_initial_step!(integrator) || return integrator.sol.retcode
    if integrator.opts.advance_to_tstop
        while !isempty(integrator.opts.tstops) &&
                integrator.tdir * integrator.t < first(integrator.opts.tstops)
            loopheader!(integrator)
            (integrator.do_error_check && check_error!(integrator) != ReturnCode.Success) &&
                return integrator.sol.retcode
            clear_singular_stepfail!(integrator)
            perform_step!(integrator, integrator.cache)
            _loopfooter!(integrator)
            if integrator.sol.retcode ∉ (ReturnCode.Default, ReturnCode.Success)
                return check_error!(integrator)
            end
        end
    else
        loopheader!(integrator)
        (integrator.do_error_check && check_error!(integrator) != ReturnCode.Success) &&
            return integrator.sol.retcode
        clear_singular_stepfail!(integrator)
        perform_step!(integrator, integrator.cache)
        _loopfooter!(integrator)
        while !integrator.accept_step
            loopheader!(integrator)
            (integrator.do_error_check && check_error!(integrator) != ReturnCode.Success) &&
                return integrator.sol.retcode
            clear_singular_stepfail!(integrator)
            perform_step!(integrator, integrator.cache)
            _loopfooter!(integrator)
        end
    end
    handle_tstop!(integrator)
    return integrator.sol.retcode
end

step!(integrator::ODEIntegrator) = _step!(integrator)

function step!(integrator::ODEIntegrator, dt, stop_at_tdt = false)
    if integrator.initdt_pending && dt * integrator.tdir > zero(dt)
        handle_tstop!(integrator)
        if !has_tstop(integrator) && !stop_at_tdt
            if integrator.do_error_check && integrator.sol.retcode ∉ (ReturnCode.Default, ReturnCode.Success)
                return nothing
            end
            stop_at_tdt = true
        end
    end
    return invoke(
        step!, Tuple{SciMLBase.DEIntegrator, Any, Any}, integrator, dt, stop_at_tdt
    )
end
