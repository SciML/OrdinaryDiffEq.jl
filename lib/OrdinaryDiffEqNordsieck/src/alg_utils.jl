alg_order(alg::AN5) = 5
alg_order(alg::JVODE) = 1  #dummy value

alg_adaptive_order(alg::AN5) = 5
dt_deadband_min_default(alg::AN5) = 2 // 3
resumes_dt_after_tstop(::AN5) = false

# JVODE-tuned CommonControllerOptions defaults match the alg-struct kwargs
# `JVODE(qmin=1/5, qmax=10, dt_deadband_min=2//3, dt_deadband_max=3//2)`.
# Like CVODE, an accepted step only grows dt once `dt_new / dt ≥ dt_deadband_max`.
qmin_default(::JVODE) = 1 // 5
qmax_default(::JVODE) = 10 // 1
dt_deadband_min_default(::JVODE) = 2 // 3
dt_deadband_max_default(::JVODE) = 3 // 2

get_current_alg_order(alg::JVODE, cache) = get_current_adaptive_order(alg, cache)

function default_controller(QT, alg::JVODE)
    # Thread the alg-struct kwargs through to the controller so that
    # `JVODE(qmax = 20)` keeps working.
    return JVODEController(
        QT, alg;
        qmin = alg.qmin, qmax = alg.qmax,
        dt_deadband_min = alg.dt_deadband_min, dt_deadband_max = alg.dt_deadband_max,
    )
end
