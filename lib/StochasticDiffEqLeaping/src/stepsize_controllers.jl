function stepsize_controller!(integrator, alg::TauLeaping)
    return nothing
end

function step_accept_controller!(integrator, alg::TauLeaping)
    q = min(integrator.alg.gamma / OrdinaryDiffEqCore.get_EEst(integrator), integrator.alg.qmax)
    return integrator.dt * q
end

function step_reject_controller!(integrator, alg::TauLeaping)
    integrator.dt = integrator.alg.gamma * integrator.dt / OrdinaryDiffEqCore.get_EEst(integrator)
    return
end

function stepsize_controller!(integrator, alg::CaoTauLeaping)
    return nothing
end

function step_accept_controller!(integrator, alg::CaoTauLeaping)
    return OrdinaryDiffEqCore.get_EEst(integrator) # use EEst for the τ
end

function step_reject_controller!(integrator, alg::CaoTauLeaping)
    error("CaoTauLeaping should never reject steps")
end
