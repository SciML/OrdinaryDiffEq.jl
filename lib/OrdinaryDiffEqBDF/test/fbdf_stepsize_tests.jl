using OrdinaryDiffEqBDF, LinearAlgebra, Test, ODEProblemLibrary
import OrdinaryDiffEqCore, SciMLBase

# FBDF step sizing (https://github.com/SciML/OrdinaryDiffEq.jl/issues/5003): order-1 steps
# sized from the local error, step growth limited to qmax_first_step / qmax, and a retried
# first step predicted from `uprev`.

decay(u, p, t) = -u
decay!(du, u, p, t) = (du .= -u)

# Capacitor discharging into an RL load, the current I as an algebraic unknown:
# V′ = -I/C, λ′ = V - R I, 0 = λ - L I, starting from rest (I = λ = 0).
const C_, L_, R_, V0_ = 2.0e-3, 1.0e-5, 0.05, 2000.0
const RLC_A = [0 0 -1 / C_; 1 0 -R_; 0 1 -L_]
rlc!(du, u, p, t) = mul!(du, RLC_A, u)
function rlc_exact(t)
    x = exp([0 -1 / (C_ * L_); 1 -R_ / L_] * t) * [V0_, 0.0]
    return [x; x[2] / L_]
end

# Step growth ratios of `sol`, without the last step (clipped to tspan), are at most
# qmax_first after the first step and qmax after that. diff(sol.t) carries the rounding of t,
# hence the 1e-4 margin.
function check_growth(sol, qmax_first, qmax)
    d = diff(sol.t)[1:(end - 1)]
    growth = d[2:end] ./ d[1:(end - 1)]
    @test growth[1] <= qmax_first * (1 + 1.0e-4)
    return @test maximum(growth[2:end]) <= qmax * (1 + 1.0e-4)
end

@testset "Step growth is limited by qmax" begin
    # Stiff Van der Pol starts from a tiny initial dt; without a limit the second step grew
    # by about 1e10. Growth is limited to qmax_first_step after the first step and to qmax
    # per step after that.
    prob = ODEProblemLibrary.prob_ode_vanderpol_stiff
    qmax_first = OrdinaryDiffEqCore.qmax_first_step_default(FBDF())
    for qmax in (10 // 1, 5 // 1)   # 10 // 1 is the default; Rational like the qsteady defaults
        sol = solve(prob, FBDF(; qmax); reltol = 1.0e-6, abstol = 1.0e-6)
        @test sol.retcode == ReturnCode.Success
        check_growth(sol, qmax_first, qmax)
    end
end

@testset "Order-1 steps are sized from the local error" begin
    # Restricted to order 1, the step count must scale like tol^(-1/2) (local error h²),
    # not like 1/tol, which sizing from ‖h y′‖ gives (1.3e6 steps at tol = 1e-6).
    prob = ODEProblem(decay, [1.0], (0.0, 1.0))
    sol(tol) = solve(prob, FBDF(max_order = Val(1)); reltol = tol, abstol = tol, maxiters = 10_000)
    s4, s6 = sol(1.0e-4), sol(1.0e-6)
    @test s6.retcode == ReturnCode.Success
    @test 5 < s6.stats.naccept / s4.stats.naccept < 20
end

# The proposed next step is no longer than the step just taken.
no_growth(integ) = abs(integ.dtpropose) <= abs(integ.t - integ.tprev) * (1 + 1.0e-12)

# Steps `integ` to `tf` and checks that every accepted step that followed a rejected attempt
# proposes no growth. Returns the number of such steps.
function check_no_growth_after_rejection!(integ, tf)
    retried = 0
    while integ.tdir * (tf - integ.t) > 0
        nreject = integ.stats.nreject
        step!(integ)
        ok = SciMLBase.check_error(integ) == ReturnCode.Success
        @test ok
        ok || break
        if integ.stats.nreject > nreject && integ.t != tf
            retried += 1
            @test no_growth(integ)
        end
    end
    return retried
end

@testset "FBDF does not grow the step after a rejected attempt" begin
    fall!(du, u, p, t) = (du[1] = u[2]; du[2] = -9.8; nothing)
    fall(u, p, t) = [u[2], -9.8]
    for prob in (
            ODEProblem(fall!, [50.0, 0.0], (0.0, 3.0)), ODEProblem(fall, [50.0, 0.0], (0.0, 3.0)),
        )
        integ = init(prob, FBDF(); reltol = 1.0e-10, abstol = 1.0e-10)
        @test check_no_growth_after_rejection!(integ, 3.0) > 0
        @test integ.u[2] ≈ -9.8 * integ.t rtol = 1.0e-9
    end
end

@testset "FBDF does not grow the step after an isoutofdomain rejection" begin
    # `isoutofdomain` rejections shrink dt in OrdinaryDiffEqCore without FBDF's reject controller.
    drain!(du, u, p, t) = (du[1] = -1.0; nothing)
    drain(u, p, t) = [-1.0]
    for f in (drain!, drain)
        integ = init(
            ODEProblem(f, [0.05], (0.0, 1.0)), FBDF(); isoutofdomain = (u, p, t) -> u[1] < 0,
            dt = 1 / 1024, reltol = 1.0e-3, abstol = 1.0e-3
        )
        step!(integ)
        set_proposed_dt!(integ, 0.125)   # overshoots u = 0
        step!(integ)
        @test integ.stats.nreject == 1
        @test integ.u[1] > 0
        @test no_growth(integ)
    end
end

@testset "FBDF does not grow the step after rejections that restart the history" begin
    # A sharp onset rejects the large initial dt four times, which restarts the history and
    # resets FBDF's failure counter; the step after the accepted retry grew by 1e4.
    onset(t) = -(1 + tanh((t - 1.0e-4) / 1.0e-6)) / 2
    onset!(du, u, p, t) = (du[1] = onset(t); nothing)
    onset_oop(u, p, t) = [onset(t)]
    for f in (onset!, onset_oop)
        integ = init(
            ODEProblem(f, [1.0], (0.0, 1.0)), FBDF(); dt = 0.5, reltol = 1.0e-8, abstol = 1.0e-8
        )
        step!(integ)
        @test integ.stats.nreject >= 4
        @test no_growth(integ)
    end
end

@testset "Time-filtered FBDF does not grow the step after a rejected attempt" begin
    for (f, tf, alg, kwargs) in (
            # zero error estimate on the accepted retry, so the filter asked for full growth
            (
                (u, p, t) -> [max(0.0, t - 0.2)^2], 2.0, FBDF(; max_order = Val(1), time_filter = true),
                (; dt = 0.05, dtmax = 0.5, reltol = 1.0e-6, abstol = 1.0e-6),
            ),
            ((u, p, t) -> [t^3], 8.0, FBDF(; time_filter = true), (; dt = 0.1, reltol = 1.0e-3, abstol = 1.0e-3)),
        )
        integ = init(ODEProblem(f, [0.0], (0.0, tf)), alg; kwargs...)
        @test check_no_growth_after_rejection!(integ, tf) > 0
    end
end

@testset "FBDF clock rounding stays within the growth limit" begin
    # Constant slope on a coarse clock (eps(t0) ≈ 2.4e-4 for Float64, 4.9e-4 for Float32): the
    # error estimate is zero, so every step asks for the full growth limit, and nearest rounding
    # of 3 ticks × 8/5 gave 5 ticks. A Float32 time is not rounded by `calc_dt_propose!`, and a
    # first dt of 2.49 ticks takes 2, so the limit must follow the clock's steps.
    slope!(du, u, p, t) = (du .= 1.0; nothing)
    slope(u, p, t) = one.(u)
    for (t0, f) in ((1.5 * 2.0^40, slope!), (1.5 * 2.0^40, slope), (Float32(6144), slope!)),
            direction in (1, -1), dt_ticks in (2, 2.49),
            (qmax_first, qmax) in ((1 // 1, 8 // 5), (8 // 5, 10 // 1), (4 // 1, 10 // 1))
        tick = eps(t0)
        controller = OrdinaryDiffEqBDF.BDFController(; qmax_first_step = qmax_first, qmax)
        sol = solve(
            ODEProblem(f, [0.0], (t0, t0 + direction * 200tick)), FBDF();
            dt = direction * dt_ticks * tick, controller, reltol = 1.0, abstol = 1.0
        )
        @test SciMLBase.successful_retcode(sol)
        h = abs.(diff(sol.t))[1:(end - 1)]   # the last step is set by the stop, not the controller
        @test h[2] <= qmax_first * h[1]
        @test all(h[(k + 1)] <= qmax * h[k] for k in 2:(length(h) - 1))
    end
end

@testset "No step jump on the mass-matrix DAE of #5003" begin
    # On master the step grew by more than 1000x in one step after the collapsed start.
    prob = ODEProblem(
        ODEFunction(rlc!; mass_matrix = Diagonal([1.0, 1.0, 0.0])), [V0_, 0.0, 0.0], (0.0, 1.0e-4)
    )
    sol = solve(prob, FBDF(); reltol = 1.0e-6, abstol = [1.0e-6, 1.0e-12, 1.0e-9])
    @test sol.retcode == ReturnCode.Success
    check_growth(sol, OrdinaryDiffEqCore.qmax_first_step_default(FBDF()), 10)
    @test sol.u[end] ≈ rlc_exact(1.0e-4) rtol = 1.0e-5
end

@testset "A retried first step is predicted from uprev" begin
    # `integrator.u` still holds the rejected trial; the retry must give the same error
    # estimate as a fresh start with the retried step.
    for f in (decay!, decay), dt0 in (2.0, 0.5)
        prob = ODEProblem(f, [1.0], (0.0, 10.0))
        integ = init(prob, FBDF(); dt = dt0, reltol = 1.0e-6, abstol = 1.0e-6)
        step!(integ)
        @test integ.stats.nreject > 0
        fresh = init(prob, FBDF(); dt = integ.t, reltol = 1.0e-6, abstol = 1.0e-6)
        step!(fresh)
        @test fresh.stats.nreject == 0
        @test OrdinaryDiffEqCore.get_EEst(integ) ≈ OrdinaryDiffEqCore.get_EEst(fresh) rtol = 1.0e-8
        @test integ.u ≈ fresh.u rtol = 1.0e-12
    end
end
