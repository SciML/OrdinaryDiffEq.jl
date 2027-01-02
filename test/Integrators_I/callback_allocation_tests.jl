using OrdinaryDiffEq, Test
using OrdinaryDiffEqCore
using OrdinaryDiffEqTsit5

# Setup a simple ODE problem with several callbacks (to test LLVM code gen)
# We will manually trigger the first callback and check its allocations.
function f!(du, u, p, t)
    du .= .-u
    return
end

cond_1(u, t, integrator) = u[1] - 0.5
cond_2(u, t, integrator) = u[2] + 0.5
cond_3(u, t, integrator) = u[2] + 0.6
cond_4(u, t, integrator) = u[2] + 0.7
cond_5(u, t, integrator) = u[2] + 0.8
cond_6(u, t, integrator) = u[2] + 0.9
cond_7(u, t, integrator) = u[2] + 0.1
cond_8(u, t, integrator) = u[2] + 0.11
cond_9(u, t, integrator) = u[2] + 0.12

function cb_affect!(integrator)
    integrator.p[1] += 1
    return
end

cbs = CallbackSet(
    ContinuousCallback(cond_1, cb_affect!),
    ContinuousCallback(cond_2, cb_affect!),
    ContinuousCallback(cond_3, cb_affect!),
    ContinuousCallback(cond_4, cb_affect!),
    ContinuousCallback(cond_5, cb_affect!),
    ContinuousCallback(cond_6, cb_affect!),
    ContinuousCallback(cond_7, cb_affect!),
    ContinuousCallback(cond_8, cb_affect!),
    ContinuousCallback(cond_9, cb_affect!)
)

integrator = init(
    ODEProblem{true, SciMLBase.FullSpecialize}(
        f!, [0.8, 1.0],
        (0.0, 100.0), [0, 0]
    ), Tsit5(), callback = cbs,
    save_on = false
);
# Force a callback event to occur so we can call handle_callbacks! directly.
# Step to a point where u[1] is still > 0.5, so we can force it below 0.5 and
# call handle callbacks
step!(integrator, 0.1, true)

function handle_allocs(integrator)
    integrator.u[1] = 0.4
    return @allocations OrdinaryDiffEqCore.handle_callbacks!(integrator)
end
handle_allocs(integrator)
@test_skip handle_allocs(integrator) == 0

@testset "AutoSpecialize erased callback step! allocations" begin
    noop!(integrator) = (derivative_discontinuity!(integrator, false); nothing)
    cond_never(u, t, integrator) = u[1] + 10.0
    f_alloc!(du, u, p, t) = (du .= .-u; nothing)
    u0 = [1.0, 0.0]
    tspan = (0.0, 1.0e6)
    prob = ODEProblem{true, SciMLBase.AutoSpecialize}(f_alloc!, u0, tspan)

    function measure_steps!(integ, n)
        return @allocated begin
            for _ in 1:n
                step!(integ)
            end
        end
    end
    function bytes_per_step(callback::CB; nwarm = 200, n = 1000) where {CB}
        integ = init(
            prob, Tsit5(); callback = callback,
            save_everystep = false, save_start = false, save_end = false, dense = false
        )
        for _ in 1:nwarm
            step!(integ)
        end
        measure_steps!(integ, 10)
        return measure_steps!(integ, n) / n
    end

    disc = DiscreteCallback((u, t, i) -> false, noop!; save_positions = (false, false))
    cont = ContinuousCallback(cond_never, noop!; save_positions = (false, false))

    @test bytes_per_step(disc) == 0
    @test bytes_per_step(cont) <= 64
end

@testset "AutoSpecialize NaN continuous condition does not throw" begin
    # Master treats NaN condition values as non-events (`is_event_occurrence` false).
    # The erased path must map NaN to Int8(0) via comparisons, not Int8(sign(NaN)).
    f_nan!(du, u, p, t) = (du[1] = u[2]; du[2] = -u[1]; nothing)
    cond_nan(u, t, i) = u[1] > 0.9 ? NaN : u[1] - 0.5
    cb = ContinuousCallback(cond_nan, i -> nothing, i -> nothing)
    prob = ODEProblem{true, SciMLBase.AutoSpecialize}(f_nan!, [1.0, 0.0], (0.0, 10.0))
    sol = solve(prob, Tsit5(); callback = cb)
    @test SciMLBase.successful_retcode(sol)
end

@testset "Repeated callback sampling allocations" begin
    times = Float64[]
    cb = ContinuousCallback(
        (u, t, integrator) -> sinpi(20 * (t - 0.025)),
        integrator -> push!(times, integrator.t); save_positions = (false, false)
    )
    prob = ODEProblem((u, p, t) -> zero(u), 0.0, (0.0, 20.0))
    run() = solve(
        prob, Tsit5(); dt = 0.04, adaptive = false, callback = cb,
        erase_callbacks = false, save_everystep = false
    )
    run()
    empty!(times)
    bytes = @allocated run()
    @test length(times) == 400
    @test times ≈ [0.025 + k / 20 for k in 0:399] atol = 1.0e-12 rtol = 0
    @test bytes < 200_000
end

@testset "Vector window stops at the earliest event" begin
    prob = ODEProblem((u, p, t) -> zero(u), 0.0, (0.0, 1.0))
    function condition!(out, u, t, integrator)
        out[1] = (t - 0.5) * (t - 0.502) * (t - 0.6)
        out[2] = t - 0.5002
        return
    end
    function second_step_calls(interp_points)
        times = Float64[]
        components = Int[]
        function affect!(integrator, events)
            push!(times, integrator.t)
            append!(components, findall(!iszero, events))
            2 in components && terminate!(integrator)
            return
        end
        cb = VectorContinuousCallback(
            condition!, affect!, 2; interp_points, save_positions = (false, false)
        )
        integrator = init(
            prob, Tsit5(); callback = cb, dt = 0.5, adaptive = false,
            erase_callbacks = false, save_everystep = false
        )
        step!(integrator)
        calls = integrator.sol.stats.ncondition
        step!(integrator)
        @test times ≈ [0.5, 0.5002] atol = 1.0e-12 rtol = 0
        @test components == [1, 2]
        @test integrator.sol.retcode == SciMLBase.ReturnCode.Terminated
        return integrator.sol.stats.ncondition - calls
    end
    sparse_calls = second_step_calls(1_000)
    dense_calls = second_step_calls(10_000)
    @test dense_calls <= sparse_calls + 32
end
