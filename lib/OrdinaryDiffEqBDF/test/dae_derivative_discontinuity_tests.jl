using OrdinaryDiffEqBDF, DiffEqBase, Test
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit
import OrdinaryDiffEqCore: _initialize_dae!

# Test that derivative_discontinuity! triggers DAE initialization
# Regression test for https://github.com/SciML/DifferentialEquations.jl/issues/1127

# Custom init algorithm that counts how many times initialize_dae! is called
struct CountingInit{T} <: SciMLBase.DAEInitializationAlgorithm
    alg::T
    count::Ref{Int}
end

function _initialize_dae!(integrator, prob, alg::CountingInit, isinplace)
    alg.count[] += 1
    return _initialize_dae!(integrator, prob, alg.alg, isinplace)
end

function f(out, du, u, _, _)
    out[1] = -0.04u[1] + 1.0e4 * u[2] * u[3] - du[1]
    out[2] = +0.04u[1] - 3.0e7 * u[2]^2 - 1.0e4 * u[2] * u[3] - du[2]
    out[3] = u[1] + u[2] + u[3] - 1.0
    return
end

u₀ = [1.0, 0, 0]
du₀ = [-0.04, 0.04, 0.0]

prob = DAEProblem(f, du₀, u₀, (0.0, 1.0), differential_vars = [true, true, false])

# With CheckInit, modifying u to break constraints and calling derivative_discontinuity!
# should trigger the initialization check and error
int = init(prob, DFBDF(), initializealg = DiffEqBase.CheckInit())
int.u[1] = 2.0 # Breaks algebraic constraint u[1] + u[2] + u[3] = 1
derivative_discontinuity!(int, true)
@test_throws SciMLBase.CheckInitFailureError step!(int)

# With BrownFullBasicInit, modifying u and calling derivative_discontinuity! should
# reinitialize the algebraic variables to satisfy constraints
int2 = init(prob, DFBDF(), initializealg = BrownFullBasicInit())
int2.u[1] = 2.0 # Breaks algebraic constraint
derivative_discontinuity!(int2, true)
step!(int2)
@test int2.u[1] + int2.u[2] + int2.u[3] ≈ 1.0 atol = 1.0e-10

# Test that derivative_discontinuity! calls initialize_dae! exactly once
counter = CountingInit(DiffEqBase.CheckInit(), Ref(0))
int3 = init(prob, DFBDF(), initializealg = counter)
init_after_init = counter.count[]  # init() calls initialize_dae! once
@test init_after_init == 1
# Modify u without breaking constraints (just set same values)
int3.u .= u₀
derivative_discontinuity!(int3, true)
step!(int3)
@test counter.count[] == init_after_init + 1  # exactly one more init call

# Test that callbacks don't trigger double initialization.
# A callback that modifies u should trigger initialize_dae! exactly once
# (via reeval_internals_due_to_modification!, NOT again in loopheader!)
prob2 = DAEProblem(
    f, du₀, u₀, (0.0, 100.0),
    differential_vars = [true, true, false]
)
counter2 = CountingInit(DiffEqBase.CheckInit(), Ref(0))
condition(u, t, integrator) = true  # fire every step
affect!(integrator) = (integrator.u .= integrator.u)  # no-op modification
cb = DiscreteCallback(condition, affect!)
int4 = init(prob2, DFBDF(), initializealg = counter2, callback = cb)
init_count_before = counter2.count[]
step!(int4)
# Callback fires once → reeval_internals_due_to_modification! → initialize_dae! once
# If double-init existed, this would be 2
@test counter2.count[] == init_count_before + 1

# Regression for #3932: after a successful step (iter > 0), manual
# derivative_discontinuity! must still trigger DAE reinitialization. Previously
# loopheader! only handled the flag when iter == 0, so a later modification was
# silently accepted with broken algebraic constraints.
@testset "derivative_discontinuity after first step (#3932)" begin
    int5 = init(prob, DFBDF(), initializealg = DiffEqBase.CheckInit())
    step!(int5)
    @test int5.iter > 0
    int5.u[1] = 2.0
    derivative_discontinuity!(int5, true)
    @test_throws SciMLBase.CheckInitFailureError step!(int5)

    int6 = init(prob, DFBDF(), initializealg = BrownFullBasicInit())
    step!(int6)
    @test int6.iter > 0
    int6.u[1] = 2.0
    derivative_discontinuity!(int6, true)
    step!(int6)
    @test int6.u[1] + int6.u[2] + int6.u[3] ≈ 1.0 atol = 1.0e-10

    # Callback path after the first step still reinitializes (and must not
    # double-count in the following loopheader!).
    counter3 = CountingInit(DiffEqBase.CheckInit(), Ref(0))
    fired = Ref(false)
    condition3(u, t, integrator) = fired[]  # arm after first step
    affect3!(integrator) = (integrator.u .= integrator.u)
    cb3 = DiscreteCallback(condition3, affect3!)
    int7 = init(prob2, DFBDF(), initializealg = counter3, callback = cb3)
    step!(int7)  # no callback fire yet
    count_before_fire = counter3.count[]
    fired[] = true
    step!(int7)  # callback fires → exactly one initialize_dae!
    @test counter3.count[] == count_before_fire + 1
    step!(int7)  # fires again on next accept → +1 more, not +2 from loopheader
    @test counter3.count[] == count_before_fire + 2
end

# The first step after an event has to restart at first order. It used to take the order from
# before the event; once the solution was below the tolerance that step was accepted with a NaN
# error estimate and the solve stopped with `DtNaN`.
@testset "DFBDF event below the tolerance, inplace = $inplace" for inplace in (true, false)
    decay!(res, du, u, p, t) = (res[1] = du[1] + u[1]; res[2] = u[2] - u[1]; nothing)
    decay(du, u, p, t) = [du[1] + u[1], u[2] - u[1]]
    decay_prob = DAEProblem{inplace}(
        inplace ? decay! : decay, [-1.0, -1.0], [1.0, 1.0], (0.0, 100.0);
        differential_vars = [true, false]
    )
    for event_time in 10.0:10.0:90.0
        event = DiscreteCallback(
            (u, t, integrator) -> t == event_time,
            integrator -> derivative_discontinuity!(integrator, true)
        )
        sol = solve(
            decay_prob, DFBDF(); abstol = 1.0e-3, reltol = 1.0e-3, callback = event,
            tstops = [event_time], initializealg = BrownFullBasicInit()
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] ≈ [0.0, 0.0] atol = 1.0e-3
    end
end
