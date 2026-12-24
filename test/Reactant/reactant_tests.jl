using OrdinaryDiffEqLowOrderRK: Euler
using OrdinaryDiffEqCore: IController, PIController, PIDController
using OrdinaryDiffEq
using OrdinaryDiffEqCore
using DiffEqBase
using FastPower
using Logging
using Reactant
using Random
using SciMLBase
using Test

f(u, p, t) = p .* u

function f!(du, u, p, t)
    du .= p .* u
    return nothing
end

struct CompiledODESolve{F, A, K}
    f::F
    alg::A
    kwargs::K
end

function (s::CompiledODESolve)(u, p)
    prob = ODEProblem(s.f, u, (0.0f0, 1.0f0), p)
    return solve(prob, s.alg; s.kwargs...)
end

u0 = Reactant.to_rarray(Float32[1, 2])
p0 = Reactant.to_rarray(Float32[-1])

@testset "Rejected first step" for rhs in (f, f!)
    maxiters_solver = CompiledODESolve(
        rhs, Tsit5(), (; maxiters = 1, dt = 1.0f0, abstol = eps(Float32), reltol = eps(Float32))
    )
    maxiters_sol = Reactant.@jit maxiters_solver(u0, p0)
    @test maxiters_sol.retcode == ReturnCode.MaxIters
    @test !SciMLBase.successful_retcode(maxiters_sol)
    @test maxiters_sol.t == Float32[0]
    @test Array(maxiters_sol.u[end]) == Float32[1, 2]
end

fixed_implicit_solver = CompiledODESolve(
    f, Rosenbrock23(), (; adaptive = false, dt = 0.1f0)
)
@test_throws ArgumentError Reactant.@jit fixed_implicit_solver(u0, p0)
fixed_solver_without_dt = CompiledODESolve(f, Tsit5(), (; adaptive = false))
@test_throws ArgumentError Reactant.@jit fixed_solver_without_dt(u0, p0)

solver_cases = (
    ("PIDController Tsit5", CompiledODESolve(f, Tsit5(), (; controller = PIDController(0.7, -0.4), abstol = 1.0f-7, reltol = 1.0f-5))),
    ("adaptive Tsit5", CompiledODESolve(f, Tsit5(), (;))),
    ("fixed Tsit5", CompiledODESolve(f, Tsit5(), (; adaptive = false, dt = 0.1f0))),
    ("in-place adaptive Tsit5", CompiledODESolve(f!, Tsit5(), (;))),
    ("custom PIController Tsit5", CompiledODESolve(f, Tsit5(), (; controller = PIController(0.14, 0.08)))),
    ("IController Tsit5", CompiledODESolve(f, Tsit5(), (; controller = IController(), abstol = 1.0f-7, reltol = 1.0f-5))),
    ("in-place fixed Tsit5", CompiledODESolve(f!, Tsit5(), (; adaptive = false, dt = 0.1f0))),
    ("adaptive Vern7", CompiledODESolve(f, Vern7(), (;))),
)

@testset "$name" for (name, solver) in solver_cases
    compiled = Reactant.compile(solver, (u0, p0))
    for rate in (0.0f0, -1.0f0, -3.0f0)
        sol = compiled(
            Reactant.to_rarray(Float32[1, 2]), Reactant.to_rarray(Float32[rate])
        )
        @test sol.u[end] isa Reactant.ConcreteRArray
        @test Array(sol.u[end]) ≈ Float32[exp(rate), 2exp(rate)] rtol = 5.0f-4
        @test sol.t == Float32[1]
        @test sol.retcode == ReturnCode.Success
        @test SciMLBase.successful_retcode(sol)
        @test sol.prob isa ODEProblem
        @test sol.stats === nothing
        @test sol.interp === nothing
    end
end

@testset "Fixed-step endpoint clipping" for rhs in (f, f!), direction in (1.0f0, -1.0f0),
        dt in (0.01f0, 0.001f0)

    function step_count(u, p)
        integrator = init(
            ODEProblem(rhs, u, (0.0f0, direction), p), Tsit5();
            adaptive = false, dt = direction * dt, save_everystep = false
        )
        solve!(integrator)
        return integrator.iter
    end
    @test Reactant.@jit(step_count(u0, p0)) == step_count(Float32[1, 2], Float32[-1])
end

# At `t = 1.0f6` the tstop tolerance `100eps(t)` is 6.25, many steps long.
@testset "Large time offset, adaptive = $adaptive, dt = $dt, span = $span" for rhs in (f, f!),
        adaptive in (false, true), direction in (1.0f0, -1.0f0),
        dt in (0.125f0, 0.375f0), span in (8.0f0, 8.0625f0)

    t0 = 1.0f6
    tend = t0 + direction * span
    steps = ceil(Int, span / dt)
    function endpoint(u, p)
        integrator = init(
            ODEProblem(rhs, u, (t0, tend), p), Tsit5();
            adaptive, dt = direction * dt, dtmax = dt, maxiters = 100, save_everystep = false
        )
        sol = solve!(integrator)
        return (; sol.retcode, t = sol.t[end], u = sol.u[end], integrator.dt, integrator.iter)
    end
    result = Reactant.@jit endpoint(u0, Reactant.to_rarray(Float32[-direction]))
    @test result.retcode == ReturnCode.Success
    @test result.t == tend
    @test result.iter == steps
    @test result.dt == direction * (span - (steps - 1) * dt)
    @test Array(result.u) ≈ exp(-span) .* Float32[1, 2] rtol = 5.0f-4
end

@testset "Initial-step NaN fallback" for rhs in (f, f!)
    function first_dt(u, p)
        return init(ODEProblem(rhs, u, (0.0f0, 1.0f0), p), Tsit5(); dtmin = 1.0f-5).dt
    end
    nan_p = Reactant.to_rarray(Float32[NaN])
    @test Reactant.@jit(first_dt(u0, nan_p)) == first_dt(Float32[1, 2], Float32[NaN])
end

unstable_check_solver = CompiledODESolve(
    f, Tsit5(), (; adaptive = false, dt = 0.1f0, unstable_check = (dt, u, p, t) -> false)
)
@test_throws ArgumentError Reactant.@jit unstable_check_solver(u0, p0)

@testset "Compiled failure retcodes match host" for (name, kwargs) in (
        ("fixed Tsit5", (; adaptive = false, dt = 0.1f0)),
        ("adaptive Tsit5", (;)),
    )
    solver = CompiledODESolve(f, Tsit5(), kwargs)
    u = Float32[1]
    compiled = Reactant.compile(
        solver, (Reactant.to_rarray(u), Reactant.to_rarray(Float32[-1]))
    )
    for p in (Float32[-1], Float32[NaN], Float32[1.0f30])
        host = solver(u, p)
        traced = compiled(Reactant.to_rarray(u), Reactant.to_rarray(p))
        @test traced.retcode == host.retcode
        if p == Float32[-1]
            @test host.retcode == ReturnCode.Success
            @test Array(traced.u[end]) ≈ Float32[0.3678795] rtol = 5.0f-4
        else
            @test !SciMLBase.successful_retcode(host)
            @test !Bool(SciMLBase.successful_retcode(traced))
            if isempty(kwargs) && all(isnan, p)
                @test host.retcode == ReturnCode.Unstable
                @test traced.t == host.t == Float32[0]
                @test Array(traced.u[end]) == host.u[end] == u
            end
        end
    end
end

@testset "Compiled failure retcodes equal the host's" begin
    u = Float32[1]
    cases = (
        ("small first step", (1.5f0, 2.0f0), (; dt = 1.5f0 * eps(1.5f0)), ((Float32[-1], ReturnCode.Success),)),
        (
            "dtmin after rejected steps", (0.0f0, 1.0f0), (; dt = 0.1f0, dtmin = 1.0f-5),
            ((Float32[NaN], ReturnCode.DtLessThanMin), (Float32[1.0f30], ReturnCode.DtLessThanMin), (Float32[-1], ReturnCode.Success)),
        ),
        ("NaN dt", (0.0f0, 1.0f0), (; dt = NaN32), ((Float32[-1], ReturnCode.DtNaN),)),
        (
            "PIDController", (0.0f0, 1.0f0), (; controller = PIDController(0.7, -0.4), maxiters = 1000),
            ((Float32[-1], ReturnCode.Success), (Float32[NaN], ReturnCode.DtNaN), (Float32[1.0f30], ReturnCode.DtNaN)),
        ),
    )
    @testset "$name" for (name, tspan, kwargs, params) in cases
        solver = (u, p) -> solve(ODEProblem(f, u, tspan, p), Tsit5(); kwargs...)
        compiled = Reactant.compile(
            solver, (Reactant.to_rarray(u), Reactant.to_rarray(Float32[-1]))
        )
        for (p, expected) in params
            host = solver(u, p)
            traced = compiled(Reactant.to_rarray(u), Reactant.to_rarray(p))
            @test host.retcode == expected
            @test traced.retcode == host.retcode
        end
    end

    @testset "existing failure code, adaptive = $adaptive" for adaptive in (false, true)
        function solve_failed(u, p)
            integrator = init(
                ODEProblem(f, u, (0.0f0, 1.0f0), p), Tsit5(); adaptive, dt = 0.1f0
            )
            integrator.sol = SciMLBase.solution_new_retcode(integrator.sol, ReturnCode.Unstable)
            return solve!(integrator)
        end
        host = solve_failed(u, Float32[-1])
        traced = Reactant.@jit solve_failed(Reactant.to_rarray(u), Reactant.to_rarray(Float32[-1]))
        @test host.retcode == ReturnCode.Unstable
        @test traced.retcode == host.retcode
    end
end

constant_rhs(u, p, t) = p
constant_rhs!(du, u, p, t) = (du .= p; nothing)

@testset "Fixed steps to $tend" for tend in (1.0f-37, 1.0e-307), rhs in (constant_rhs, constant_rhs!)
    solver = (u, p) -> solve(ODEProblem(rhs, u, (zero(tend), tend), p), Tsit5(); adaptive = false, dt = oftype(tend, 0.3) * tend)
    u, p = [zero(tend)], [inv(tend)]
    host = solver(u, p)
    traced = Reactant.@jit solver(Reactant.to_rarray(u), Reactant.to_rarray(p))
    @test host.u[end] ≈ [one(tend)]
    @test traced.retcode == host.retcode == ReturnCode.Success
    @test traced.t == [tend]
    @test Array(traced.u[end]) ≈ [one(tend)]
end

# End times below `100 floatmin(T)`, where `t` has a subnormal spacing.
@testset "End time $tend" for tend in (1.0f-37, 1.0f-36, 1.0e-306)
    solver = (u, p) -> solve(ODEProblem(f, u, (zero(tend), tend), p), Tsit5())
    u = [one(tend)]
    p = [-inv(tend)]
    host = solver(u, p)
    traced = Reactant.@jit solver(Reactant.to_rarray(u), Reactant.to_rarray(p))
    @test host.retcode == ReturnCode.Success
    @test traced.retcode == host.retcode
    @test traced.t == [tend]
    @test Array(traced.u[end]) ≈ [exp(-one(tend))] rtol = 5.0e-4
end

@testset "Staged error check equals the host check" begin
    prob = ODEProblem(f, Float32[1], (0.0f0, 1.0f0), Float32[-1])
    nchecked = 0
    for adaptive in (true, false), dt in (NaN32, 1.0f-30, 1.0f-6, 0.1f0),
            iter in (1, 11), accept_step in (false, true), unew in (1.0f0, NaN32),
            last_stepfail in (false, true), stored in (ReturnCode.Default, ReturnCode.MaxIters)

        integrator = init(prob, Tsit5(); adaptive, dt = 0.1f0, dtmin = 1.0f-5, maxiters = 10)
        integrator.dt = dt
        integrator.iter = iter
        integrator.accept_step = accept_step
        integrator.u .= unew
        integrator.last_stepfail = last_stepfail
        integrator.sol = SciMLBase.solution_new_retcode(integrator.sol, stored)
        host = with_logger(() -> SciMLBase.check_error(integrator), NullLogger())
        failed, code = DiffEqBase.staged_check_error(integrator)
        @test code == host
        @test failed == (host != ReturnCode.Success)
        nchecked += 1
    end
    @test nchecked == 256
end

@testset "Compiled timestep bounds" for T in (Float32, Float64), direction in (1, -1)
    floor = 4 * eps(zero(T))
    function bound(u, dt)
        prob = ODEProblem(f, u, (zero(T), T(direction)), u)
        integ = init(prob, Tsit5(); dt = T(0.1) * direction, dtmin = floor)
        integ.dt = dt
        at_min = DiffEqBase.check_error_dt_at_min(integ)
        OrdinaryDiffEqCore.fix_dt_at_bounds!(integ)
        return integ.dt, at_min
    end
    u = T[1]
    device_u = Reactant.to_rarray(u)
    compiled = Reactant.compile(bound, (device_u, Reactant.ConcreteRNumber(one(T))))
    for dt in (zero(T), -floor, prevfloat(floor), floor, nextfloat(floor), one(T), typemax(T), T(NaN))
        step = direction * dt
        host, at_min = bound(u, step)
        traced, traced_at_min = compiled(device_u, Reactant.ConcreteRNumber(step))
        @test isequal(T(traced), host)
        @test Bool(traced_at_min) == at_min
    end
end

@testset "Compiled eps(t) is exact" begin
    Random.seed!(0)
    below(dt, t) = OrdinaryDiffEqCore.dt_below_time_eps.(dt, t)
    @testset "$T" for T in (Float32, Float64)
        U = Base.uinttype(T)
        ts = T[]
        for biased in 0:(Base.exponent_mask(T) >> Base.significand_bits(T))
            x = reinterpret(T, U(biased) << Base.significand_bits(T))
            append!(ts, (x, nextfloat(x), prevfloat(max(x, nextfloat(zero(T))))))
        end
        append!(ts, (zero(T), floatmin(T), prevfloat(floatmin(T)), floatmax(T), T(NaN)))
        append!(ts, reinterpret.(T, rand(U, 2000)))
        append!(ts, -ts)
        epss = eps.(ts)
        for dts in (epss, nextfloat.(epss), prevfloat.(epss), -epss, zero(ts), reinterpret.(T, rand(U, length(ts))))
            traced = Array(Reactant.@jit below(Reactant.to_rarray(dts), Reactant.to_rarray(ts)))
            @test traced == (abs.(dts) .<= abs.(eps.(ts)))
        end
        # Compiled code flushes subnormals, so a subnormal spacing is raised to `floatmin`.
        spacing(t) = OrdinaryDiffEqCore.value_eps.(t)
        traced = Array(Reactant.@jit spacing(Reactant.to_rarray(ts)))
        @test isequal(traced, map(t -> isfinite(t) ? max(eps(t), floatmin(T)) : T(NaN), ts))
    end
end

@testset "Compiled controller power follows FastPower" begin
    fp(x, y) = OrdinaryDiffEqCore.controller_fastpower(x, y)
    @testset "$T" for T in (Float32, Float64)
        compiled = Reactant.compile(
            fp, (Reactant.ConcreteRNumber(one(T)), Reactant.ConcreteRNumber(one(T)))
        )
        Random.seed!(1)
        # The `Float32` subnormal range: subnormal `Float32` inputs, and normal `Float64`
        # inputs whose `Float32` conversion is subnormal or rounds up to `floatmin(Float32)`.
        sub32 = T[
            nextfloat(0.0f0), 3.0f-45, 1.0f-40, prevfloat(floatmin(Float32)),
            prevfloat(T(floatmin(Float32))), -prevfloat(floatmin(Float32)),
        ]
        xs = T[0, -0.0, NaN, Inf, 1.0e30, floatmax(T), floatmin(T), floatmin(Float32), 1.0e-30, 0.5, 1, 1.5, 2, 100]
        ys = T[0.14, -0.08, 0.7, -0.4, 1 // 6, 0.2, Inf, 0]
        pairs = vcat(
            vec(collect(Iterators.product(vcat(xs, sub32), ys))),
            [(T(exp(20randn())), T(rand() - 0.5)) for _ in 1:200],
            [(T(rand() * floatmin(Float32)), T(rand() - 0.5)) for _ in 1:200],
        )
        for (x, y) in pairs
            host = FastPower.fastpower(x, y)
            traced = Float64(compiled(Reactant.ConcreteRNumber(x), Reactant.ConcreteRNumber(y)))
            # Both round an `exp2` evaluated in `Float32`, by different implementations.
            @test isfinite(traced) == isfinite(host)
            @test isapprox(traced, host; rtol = 2 * eps(Float32), nans = true)
        end
    end
    @test_throws ArgumentError Reactant.@jit fp(
        Reactant.ConcreteRNumber(Float16(0.5)), Reactant.ConcreteRNumber(Float16(0.2))
    )
end


@testset "Floatmin-scale spacing" for T in (Float32, Float64), alg in (Euler(), Tsit5())
    a = floatmin(T)
    function bounded(u, p; bounds = (; dtmax = T(3.5) * a))
        prob = ODEProblem((u, p, t) -> p .* u, u, (32a, 40a), p)
        return init(prob, alg; adaptive = false, dt = T(3.5) * a, save_everystep = false, bounds...)
    end
    u, p = T[1 / 64], T[-T(0.5) / a]
    integ = bounded(u, p)
    sol = solve!(integ)
    @test integ.iter == 3
    @test sol.t[end] == 40a
    @test sol.retcode == ReturnCode.Success
    if alg isa Euler
        @test only(sol.u[end]) == T(1 / 64) * (1 - T(1.75))^2 * T(0.5)
    else
        @test only(sol.u[end]) > 0
    end
    init_time = (u, p) -> bounded(u, p).t
    @test_throws ArgumentError Reactant.@jit init_time(Reactant.to_rarray(u), Reactant.to_rarray(p))
    for bounds in ((;), (; dtmax = 8a), (; dtmax = 16a))
        grid = (u, p) -> bounded(u, p; bounds).t
        @test_throws ArgumentError Reactant.@jit grid(Reactant.to_rarray(u), Reactant.to_rarray(p))
    end
end


@testset "Initial-state aliasing rejection and host parity" begin
    function alias_endpoint(u, p; alias = ODEAliasSpecifier())
        prob = ODEProblem(f!, u, (0.0f0, 1.0f0), p)
        sol = solve(
            prob, Tsit5(); adaptive = false, dt = 0.125f0, alias
        )
        return (; sol.retcode, endpoint = sol.u[end], buffer = u)
    end
    u_host = Float32[1]
    p_host = Float32[-1]
    host = alias_endpoint(u_host, p_host; alias = ODEAliasSpecifier(; alias_u0 = true))
    @test host.retcode == ReturnCode.Success
    @test host.endpoint ≈ Float32[exp(-1.0f0)] rtol = 5.0f-4
    @test u_host == host.endpoint

    u_dev = Reactant.to_rarray(Float32[1])
    p_dev = Reactant.to_rarray(Float32[-1])
    @test_throws ArgumentError Reactant.@jit alias_endpoint(
        u_dev, p_dev; alias = ODEAliasSpecifier(; alias_u0 = true)
    )
    default_compiled = Reactant.@jit alias_endpoint(u_dev, p_dev)
    @test default_compiled.retcode == ReturnCode.Success
    @test Array(default_compiled.endpoint) ≈ Float32[exp(-1.0f0)] rtol = 5.0f-4
    @test Array(default_compiled.buffer) == Float32[1]
end

@testset "Callable tstops and CallbackSet validation" begin
    callable_tstops = CompiledODESolve(
        f, Tsit5(), (; tstops = (p, span) -> Float32[0.5])
    )
    @test_throws ArgumentError Reactant.@jit callable_tstops(u0, p0)

    empty_cb = CompiledODESolve(f, Tsit5(), (; callback = CallbackSet()))
    sol_cb = Reactant.@jit empty_cb(u0, p0)
    @test sol_cb.retcode == ReturnCode.Success
    @test Array(sol_cb.u[end]) ≈ Float32[exp(-1.0f0), 2exp(-1.0f0)] rtol = 5.0f-4

    nonempty_cb = CompiledODESolve(
        f, Tsit5(), (; callback = DiscreteCallback((u, t, integrator) -> false, terminate!))
    )
    @test_throws ArgumentError Reactant.@jit nonempty_cb(u0, p0)
end

include("adams_history.jl")

include("implicit_tests.jl")
