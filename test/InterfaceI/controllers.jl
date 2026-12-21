using OrdinaryDiffEq, OrdinaryDiffEqCore, Test
using OrdinaryDiffEqLowStorageRK
using OrdinaryDiffEqCore: IController, PIController, PIDController

f(u, p, t) = zero(u)
prob = ODEProblem(f, 1.0, (0.0, 10.0))

# Shouldn't error
sol = solve(prob, Tsit5(), controller = IController())
@test sol.retcode == ReturnCode.Success

sol = solve(prob, Tsit5(), controller = PIController(7 // 10, -2 // 5))
@test sol.retcode == ReturnCode.Success

sol = solve(prob, Tsit5(), controller = PIDController(0.7, -0.4))
@test sol.retcode == ReturnCode.Success

# OrdinaryDiffEq.jl#1703
# https://github.com/SciML/OrdinaryDiffEq.jl/issues/1703
prob = ODEProblem((du, u, p, t) -> du[1] = 1, [0.0], (0.0, 5.0))
sol = solve(prob, RDPK3SpFSAL49())
@test sol.retcode == ReturnCode.Success

# DifferentialEquations.jl#299
# Test that qmax_first_step allows larger step size growth on the first step.
# The initial dt from the automatic step size algorithm is only approximate,
# so the solver should allow larger step size ratios on the first step
# (matching Sundials CVODE behavior: 10^4 on first step vs 10 on later steps).
@testset "qmax_first_step" begin
    # Exponential decay - the auto dt init may pick a very conservative initial dt
    prob_exp = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 100.0))

    # Custom qmax_first_step via controller API
    ctrl = OrdinaryDiffEqCore.PIController(Tsit5(), qmax_first_step = 500)
    @test ctrl.basic.qmax_first_step == 500.0

    # Verify that qmax_first_step=10000 still produces correct solutions
    for alg in (Tsit5(), Vern7(), RDPK3SpFSAL49())
        sol_default = solve(prob_exp, alg)
        @test sol_default.retcode == ReturnCode.Success
        @test isapprox(sol_default[end], exp(-100.0), atol = 1.0e-6)

        # With a very restrictive qmax_first_step (same as normal qmax),
        # the solution should still be correct
        ctrl_restricted = OrdinaryDiffEqCore.PIController(alg, qmax_first_step = 10)
        sol_restricted = solve(prob_exp, alg, controller = ctrl_restricted)
        @test sol_restricted.retcode == ReturnCode.Success
        @test isapprox(sol_restricted[end], exp(-100.0), atol = 1.0e-6)
    end

    # Test get_current_qmax: default 10000 on first step for all controllers
    integrator = init(prob_exp, Tsit5())
    @test integrator.success_iter == 0
    @test OrdinaryDiffEqCore.get_current_qmax(integrator, 10.0) == 10000.0
    # After a successful step, normal qmax is used
    integrator.success_iter = 1
    @test OrdinaryDiffEqCore.get_current_qmax(integrator, 10.0) == 10.0

    # Test get_current_qmax with controller (custom qmax_first_step)
    ctrl_new = OrdinaryDiffEqCore.PIController(Tsit5(), qmax_first_step = 500)
    integrator_new = init(prob_exp, Tsit5(), controller = ctrl_new)
    @test integrator_new.success_iter == 0
    @test OrdinaryDiffEqCore.get_current_qmax(integrator_new, 10.0) == 500.0
    integrator_new.success_iter = 1
    @test OrdinaryDiffEqCore.get_current_qmax(integrator_new, 10.0) == 10.0

    # Test that all controllers have qmax_first_step field
    ctrl_i = OrdinaryDiffEqCore.IController(Tsit5(), qmax_first_step = 200)
    @test ctrl_i.basic.qmax_first_step == 200.0

    ctrl_pred = OrdinaryDiffEqCore.PredictiveController(Tsit5(), qmax_first_step = 300)
    @test ctrl_pred.basic.qmax_first_step == 300.0
end

@testset "reinit! can preserve the PI controller history (#4371)" begin
    decay(u, p, t) = -20u
    prob_decay = ODEProblem(decay, 1.0, (0.0, 1.0))

    function stepped(n)
        integ = init(
            prob_decay, Tsit5(); controller = PIController(7 // 4, -1 // 1),
            abstol = 1.0e-8, reltol = 1.0e-8
        )
        for _ in 1:n
            step!(integ)
        end
        return integ
    end

    mid_reinit!(integ; kwargs...) = reinit!(
        integ, integ.u; t0 = integ.t, erase_sol = false, reset_dt = false,
        reinit_dae = false, reinit_callbacks = false, reinit_cache = false, kwargs...
    )

    integ = stepped(12)
    erroldinit = integ.controller_cache.controller.erroldinit
    mid_reinit!(integ)
    @test integ.controller_cache.errold == erroldinit
    @test isone(integ.controller_cache.q11)

    integ = stepped(12)
    errold_before = integ.controller_cache.errold
    q11_before = integ.controller_cache.q11
    @test errold_before != erroldinit
    mid_reinit!(integ; reinit_controller = false)
    @test integ.controller_cache.errold == errold_before
    @test integ.controller_cache.q11 == q11_before
end

struct DoublingController <: OrdinaryDiffEqCore.AbstractController end
mutable struct DoublingControllerCache{E} <: OrdinaryDiffEqCore.AbstractControllerCache
    EEst::E
end
function OrdinaryDiffEqCore.setup_controller_cache(
        alg, alg_cache, ::DoublingController, ::Type{E}, disco_probs
    ) where {E}
    return DoublingControllerCache(zero(E))
end
OrdinaryDiffEqCore.stepsize_controller!(integ, ::DoublingControllerCache, alg) = nothing
function OrdinaryDiffEqCore.step_accept_controller!(integ, ::DoublingControllerCache, alg)
    return integ.dt *= 2
end

@testset "Callbacks see the accepted step when the accept hook mutates dt" begin
    seen = Ref{Any}()
    cb = DiscreteCallback(
        (u, t, i) -> !isassigned(seen),
        i -> begin
            midpoint = (i.t + i.tprev) / 2
            seen[] = (;
                i.dt, accepted_dt = i.t - i.tprev, proposed = get_proposed_dt(i),
                midpoint, interp = i(midpoint),
            )
        end
    )
    prob_growth = ODEProblem((u, p, t) -> u, 1.0, (0.0, 2.0))
    integ = init(
        prob_growth, Tsit5(); dt = 0.125, callback = cb,
        controller = DoublingController(), abstol = 1.0e-6, reltol = 1.0e-6
    )
    step!(integ)
    @test seen[].proposed == 0.25
    @test seen[].dt == seen[].accepted_dt == 0.125
    @test seen[].interp ≈ exp(seen[].midpoint) rtol = 1.0e-7
end

@testset "Deprecated controller option spellings are converted" begin
    alg = Tsit5()
    opts = OrdinaryDiffEqCore.resolve_basic(
        (; qsteady_min = 9 // 10, qsteady_max = 6 // 5, gamma = 6 // 5, failfactor = 2),
        alg, Float64
    )
    @test opts.dt_deadband_min ≈ 5 / 6
    @test opts.dt_deadband_max ≈ 10 / 9
    @test opts.gamma ≈ 5 / 6
    @test opts.failfactor ≈ 1 / 2

    # Tsit5's PI defaults are the classic 0.7/p, 0.4/p exponents with k = p = 5.
    pi_default = OrdinaryDiffEqCore.PIController(Float64, alg)
    @test pi_default.beta1 ≈ 7 / 10
    @test pi_default.beta2 ≈ -2 / 5
    pi_old = OrdinaryDiffEqCore.PIController(Float64, alg; beta1 = 7 // 50, beta2 = 2 // 25)
    @test pi_old.beta1 ≈ pi_default.beta1
    @test pi_old.beta2 ≈ pi_default.beta2
    @test PIController(7 // 10, -2 // 5; qoldinit = 1 // 1000).erroldinit == 1 // 1000

    prob_exp = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))
    sol_old = solve(prob_exp, Tsit5(); controller = PIController(7 // 50, 2 // 25))
    sol_new = solve(prob_exp, Tsit5(); controller = PIController(7 // 10, -2 // 5))
    @test sol_old.t ≈ sol_new.t
end
