# Shared implementation — no type annotation so SDE can call it too.
function _step!(integrator)
    if integrator.opts.advance_to_tstop
        while !isempty(integrator.opts.tstops) &&
                integrator.tdir * integrator.t < first(integrator.opts.tstops)
            handle_pending_initdt!(integrator)
            loopheader!(integrator)
            (integrator.do_error_check && check_error!(integrator) != ReturnCode.Success) &&
                return integrator.sol.retcode
            clear_singular_stepfail!(integrator)
            perform_step!(integrator, integrator.cache)
            _loopfooter!(integrator)
            may_step(integrator) || return check_error!(integrator)
        end
    else
        handle_pending_initdt!(integrator)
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
