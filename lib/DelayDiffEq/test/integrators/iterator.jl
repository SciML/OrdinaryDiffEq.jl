using DelayDiffEq, DDEProblemLibrary
using DelayDiffEq: SciMLBase
using OrdinaryDiffEqLowOrderRK
using OrdinaryDiffEqTsit5
using Test

const prob = prob_dde_constant_1delay_scalar

@testset "Basic iterator" begin
    # compute the solution of the DDE
    sol = solve(
        prob, MethodOfSteps(BS3());
        dt = 1 // 2^(4), tstops = [1.5], saveat = 0.01, save_everystep = true
    )

    # initialize integrator
    integrator = init(
        prob, MethodOfSteps(BS3());
        dt = 1 // 2^(4), tstops = [1.5], saveat = 0.01, save_everystep = true
    )

    # perform one step
    step!(integrator)
    @test integrator.iter == 1

    # move to next grid point
    integrator.opts.advance_to_tstop = true
    step!(integrator)
    @test integrator.t == 1.5

    # solve the DDE
    solve!(integrator)
    @test integrator.t == 10
    @test integrator.sol(9) ≈ sol(9)

    # move to next grid point
    push!(integrator.opts.tstops, 15)
    step!(integrator)
    @test integrator.t == 15

    # move just one step
    integrator.opts.advance_to_tstop = false
    step!(integrator)
    @test integrator.t > 15
end

@testset "Advanced iterators" begin
    # move to grid point in one step
    integrator1 = init(
        prob, MethodOfSteps(Tsit5());
        dt = 1 // 2^(4), tstops = [0.5], advance_to_tstop = true
    )
    for integ in integrator1
        @test 0.5 ≤ integ.t ≤ 10
    end

    # move to grid point in one step and stop there
    integrator2 = init(
        prob, MethodOfSteps(Tsit5());
        dt = 1 // 2^(4), tstops = [0.5], advance_to_tstop = true,
        stop_at_next_tstop = true
    )
    for integ in integrator2
        @test integ.t == 0.5
    end
    integrator2([10; 20])

    # step and show intervals
    integrator3 = init(prob, MethodOfSteps(Tsit5()); dt = 1 // 2^(4), tstops = [0.5])
    for integ in integrator3
        @show integ.tprev, integ.t
    end
    integrator3([10; 20])

    # iterator for chosen time points
    integrator4 = init(prob, MethodOfSteps(Tsit5()); dt = 1 // 2^(4))
    ts = 1:10
    us = Float64[]
    for t in ts
        while integrator4.t < t && !isempty(integrator4.opts.tstops)
            step!(integrator4)
        end
        while integrator4.t < t
            step!(integrator4)
        end
        push!(us, integrator4(t))
    end
    @test us ≈ integrator4.sol(ts).u
end

@testset "iter" begin
    integrator = init(prob, MethodOfSteps(RK4()); dt = 1 // 2^(9), adaptive = false)
    for i in Base.Iterators.take(integrator, 12)
    end
    @test integrator.iter == 12
    for i in Base.Iterators.take(integrator, 12)
    end
    @test integrator.iter == 24
end

# A change flagged with `derivative_discontinuity!` between steps is seen by the delayed terms
function f_bolus!(du, u, h, p, t)
    du[1] = -0.5 * u[1]
    du[2] = 0.5 * h(p, t - 10)[1] - 0.2 * u[2]
    return nothing
end
f_bolus(u, h, p, t) = [-0.5 * u[1], 0.5 * h(p, t - 10)[1] - 0.2 * u[2]]
# Analytic value of the second component at time `t` after a bolus of 10 at time `td`
function bolus_solution(t, td)
    s = t - td - 10
    return 0.5 * 10 / (0.2 - 0.5) * (exp(-0.5 * s) - exp(-0.2 * s))
end
@testset "derivative_discontinuity! between steps: $(nameof(typeof(alg))), iip = $iip, t = $td, constant_lags = $constant_lags" for alg in (BS3(), Tsit5()),
        iip in (true, false), td in (0.0, 2.0), constant_lags in ((), (10,))
    prob = DDEProblem(
        iip ? f_bolus! : f_bolus, zeros(2), Returns(zeros(2)), (0.0, 20.0); constant_lags
    )
    integrator = init(
        prob, MethodOfSteps(alg); tstops = [td], abstol = 1.0e-10, reltol = 1.0e-10
    )
    while integrator.t < td
        step!(integrator)
    end
    if iip
        integrator.u[1] += 10
    else
        integrator.u = integrator.u + [10.0, 0.0]
    end
    SciMLBase.derivative_discontinuity!(integrator, true)
    solve!(integrator)
    @test SciMLBase.successful_retcode(integrator.sol)
    # The bolus reaches the second component after the delay of 10
    @test integrator.u[2] ≈ bolus_solution(20, td) rtol = 1.0e-6
    # The propagated discontinuity is tracked if the lag is known
    if !isempty(constant_lags)
        @test td + 10 ∈ integrator.sol.t
    end
end

# A non-trivial step limiter keeps Core from calling the hook that saves the change in the
# history (it sets `reeval_fsal`, which also marks changes by callbacks)
@testset "derivative_discontinuity! between steps with step limiter" begin
    prob = DDEProblem(f_bolus!, zeros(2), Returns(zeros(2)), (0.0, 20.0))
    integrator = init(
        prob, MethodOfSteps(Tsit5()); tstops = [2.0], abstol = 1.0e-10, reltol = 1.0e-10,
        step_limiter = (u, integrator, p, t) -> nothing
    )
    while integrator.t < 2
        step!(integrator)
    end
    integrator.u[1] += 10
    SciMLBase.derivative_discontinuity!(integrator, true)
    solve!(integrator)
    @test SciMLBase.successful_retcode(integrator.sol)
    @test_broken integrator.u[2] ≈ bolus_solution(20, 2) rtol = 1.0e-6
end

# A step limiter that changes nothing does not introduce discontinuities, whose propagation
# would add stops after each step. A change of the state by a callback still does.
@testset "Step limiter and discontinuities" begin
    prob = DDEProblem(
        (du, u, h, p, t) -> (du[1] = -h(p, t - 1)[1]; nothing), [1.0], Returns([1.0]), (0.0, 10.0);
        constant_lags = (1.0,)
    )
    step_limiter = (u, integrator, p, t) -> nothing
    sol = solve(prob, MethodOfSteps(Tsit5()))
    sol_limiter = solve(prob, MethodOfSteps(Tsit5()); step_limiter)
    @test sol_limiter.stats.naccept == sol.stats.naccept
    @test sol_limiter.t ≈ sol.t

    tjump = 2.5
    callback = DiscreteCallback((u, t, integrator) -> t == tjump, integrator -> (integrator.u[1] += 1))
    sol_jump = solve(prob, MethodOfSteps(Tsit5()); step_limiter, callback, tstops = [tjump])
    @test SciMLBase.successful_retcode(sol_jump)
    @test tjump + 1 ∈ sol_jump.t
end

# A change flagged with `derivative_discontinuity!` before the first step is not discarded if
# a callback initializer changed the state as well
function f_exp!(du, u, h, p, t)
    du[1] = u[1]
    return nothing
end
function initialize_bolus!(cb, u, t, integrator)
    integrator.u[1] = 2.0
    SciMLBase.derivative_discontinuity!(integrator, true)
    return nothing
end
@testset "derivative_discontinuity! after callback initialization" begin
    cb = DiscreteCallback((u, t, integrator) -> false, identity; initialize = initialize_bolus!)
    prob = DDEProblem(f_exp!, [1.0], (p, t) -> [1.0], (0.0, 1.0); constant_lags = (2.0,))
    integrator = init(prob, MethodOfSteps(BS3()); callback = cb, dt = 0.1, adaptive = false)
    integrator.u[1] = 3.0
    SciMLBase.derivative_discontinuity!(integrator, true)
    step!(integrator)
    @test SciMLBase.successful_retcode(integrator.sol)
    @test integrator.u[1] ≈ 3 * exp(0.1) rtol = 1.0e-5
end
