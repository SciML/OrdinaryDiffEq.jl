using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqNonlinearSolve, DiffEqBase, LinearAlgebra, Test

function linear_dae!(du, u, p, t)
    du[1] = -1
    du[2] = u[2] - u[1]
    return nothing
end
linear_dae(u, p, t) = [-1, u[2] - u[1]]

mass_matrix = Diagonal([1.0, 0.0])
callback = ContinuousCallback((u, t, integrator) -> u[1] - 0.3, terminate!)

@testset "Callback-truncated interpolation" begin
    @testset "Mass-matrix DAE" begin
        for f in (linear_dae!, linear_dae), alg in (Rodas4(), Rodas4P(), Rodas5P())
            prob = ODEProblem(ODEFunction(f; mass_matrix), [1.0, 1.0], (0.0, 1.0))
            sol = solve(prob, alg; adaptive = false, dt = 1.0, callback, initializealg = NoInit())

            @test sol.t[end] ≈ 0.7 atol = 1.0e-12
            @test sol.u[end] ≈ [0.3, 0.3] atol = 1.0e-12
            @test sol(0.35) ≈ [0.65, 0.65] atol = 1.0e-12
        end
    end

    @testset "Out-of-place ODE" begin
        prob = ODEProblem((u, p, t) -> u, [1.0], (0.0, 1.0))
        callback = ContinuousCallback((u, t, integrator) -> u[1] - exp(0.7), terminate!)

        for alg in (Rodas4(), Rodas4P(), Rodas5P())
            sol = solve(prob, alg; adaptive = false, dt = 1.0, callback)
            tmiddle = sol.t[end] / 2
            @test sol(tmiddle)[1] ≈ exp(tmiddle) rtol = 1.0e-2
        end
    end

    # These methods have no `H` matrix and use Hermite interpolation.
    @testset "Hermite interpolation: $(nameof(typeof(alg)))" for alg in (Rodas3(), ROS34PW3())
        callback = ContinuousCallback((u, t, integrator) -> t - 0.7, terminate!)
        sol_oop, sol_iip = map(((u, p, t) -> -u .^ 2, (du, u, p, t) -> du .= .-u .^ 2)) do f
            solve(ODEProblem(f, [1.0], (0.0, 1.0)), alg; adaptive = false, dt = 1.0, callback)
        end
        @test sol_oop.t[end] ≈ 0.7
        @test sol_oop(0.35) ≈ sol_iip(0.35) rtol = 1.0e-10
    end
end


@testset "Adaptive DAE callback interpolation" begin
    function exponential_dae!(du, u, p, t)
        du[1] = -u[1]
        du[2] = u[2] + u[1] - 1
        return nothing
    end
    exponential_dae(u, p, t) = [-u[1], u[2] + u[1] - 1]
    exact(t) = [exp(-t), 1 - exp(-t)]

    @testset "$(nameof(typeof(alg))), inplace=$(f === exponential_dae!), terminate=$stop, saveat=$(saveat !== ())" for
        alg in (Rodas4(), Rodas4P(), Rodas5P()),
            f in (exponential_dae!, exponential_dae), stop in (true, false),
            saveat in ((), range(0.0, stop ? 0.7 : 1.0; length = 101))
        affect! = stop ? terminate! : integrator -> nothing
        callback = ContinuousCallback((u, t, integrator) -> t - 0.7, affect!)
        prob = ODEProblem(ODEFunction(f; mass_matrix), [1.0, 0.0], (0.0, 1.0))
        sol = solve(prob, alg; callback, initializealg = CheckInit(), saveat)
        @test sol.retcode == (stop ? SciMLBase.ReturnCode.Terminated : SciMLBase.ReturnCode.Success)
        @test sol.t[end] ≈ (stop ? 0.7 : 1.0) atol = 1.0e-12
        @test sol.u[end] ≈ exact(sol.t[end]) atol = 1.0e-4
        for t in range(0.0, sol.t[end]; length = 101)
            @test sol(t) ≈ exact(t) atol = 1.0e-2
        end
    end
end

# Nonlinear algebraic constraint so truncation leaves a residual that forces
# BrownFullBasicInit to run (and previously overwrite uprev; #4485).
@testset "BrownFullBasicInit saveat matches post-solve interpolant" begin
    function cubic_dae!(du, u, p, t)
        du[1] = -u[1]
        du[2] = u[2]^3 - u[1]
        return nothing
    end
    callback = ContinuousCallback(
        (u, t, integrator) -> u[1] - 0.2, terminate!;
        save_positions = (true, false)
    )
    prob = ODEProblem(
        ODEFunction(cubic_dae!; mass_matrix), [1.0, 1.0], (0.0, 10.0);
        callback, initializealg = BrownFullBasicInit()
    )
    tgrid = range(0.0, 5.0; length = 101)
    for alg in (Rodas4(), Rodas4P(), Rodas5P())
        sol_saveat = solve(prob, alg; saveat = tgrid)
        sol_dense = solve(prob, alg)
        @test sol_saveat.retcode == SciMLBase.ReturnCode.Terminated
        @test sol_dense.retcode == SciMLBase.ReturnCode.Terminated
        @test sol_saveat.t[end] ≈ sol_dense.t[end] atol = 1.0e-10
        for (t, u) in zip(sol_saveat.t, sol_saveat.u)
            @test sol_dense(t) ≈ u atol = 1.0e-8
        end
    end
end

@testset "Rosenbrock32 dense output reaches the accepted state" begin
    f(u, p, t) = -u
    f!(du, u, p, t) = (du .= .-u; nothing)
    for rhs in (f, f!), dt in (0.4, -0.4)
        u0 = [1.0, 2.0]
        s = solve(ODEProblem(rhs, u0, (0.0, dt)), Rosenbrock32(); dt, adaptive = false, dense = true)
        @test SciMLBase.successful_retcode(s)
        @test s.t == [0.0, dt]
        near = dt > 0 ? prevfloat(dt) : nextfloat(dt)
        slope_t = 0.65dt
        δ = 1.0e-5
        vals = similar(u0)
        subset = zeros(1)
        s(vals, near)
        s(subset, near; idxs = [2])
        @test s(near) ≈ s.u[end] rtol = 2.0e-14
        @test s(near; idxs = 2) ≈ s.u[end][2] rtol = 2.0e-14
        @test vals ≈ s.u[end] rtol = 2.0e-14
        @test only(subset) ≈ s.u[end][2] rtol = 2.0e-14
        fd = (s(slope_t + δ) - s(slope_t - δ)) / (2δ)
        s(vals, slope_t, Val{1})
        s(subset, slope_t, Val{1}; idxs = [2])
        @test s(slope_t, Val{1}) ≈ fd rtol = 1.0e-9
        @test s(slope_t, Val{1}; idxs = 2) ≈ fd[2] rtol = 1.0e-9
        @test vals ≈ fd rtol = 1.0e-9
        @test only(subset) ≈ fd[2] rtol = 1.0e-9
        @test s(slope_t) ≈ exp(-slope_t) .* u0 rtol = 1.5e-2
        @test s(slope_t, Val{1}) ≈ -exp(-slope_t) .* u0 rtol = 1.0e-2
    end
end

@testset "Rosenbrock32 dense slopes below state spacing" begin
    unit_rate(u, p, t) = one.(u)
    unit_rate!(du, u, p, t) = (fill!(du, one(eltype(du))); nothing)
    for f in (unit_rate, unit_rate!), (u0, dt) in ((Float32[1, 2], 1.0f-8), ([1.0e8, 2.0e8], 1.0e-9))
        prob = ODEProblem(f, u0, (zero(dt), dt))
        sol = solve(prob, Rosenbrock32(); dt, adaptive = false, dense = true)
        @test SciMLBase.successful_retcode(sol)
        @test sol.t == [zero(dt), dt]
        @test sol.u[end] == u0

        midpoint = dt / 2
        slopes = similar(u0)
        subset = similar(u0, 1)
        sol(slopes, midpoint, Val{1})
        sol(subset, midpoint, Val{1}; idxs = [2])
        @test all(isone, sol(midpoint, Val{1}))
        @test isone(sol(midpoint, Val{1}; idxs = 1))
        @test all(isone, slopes)
        @test isone(only(subset))

        callback = ContinuousCallback(
            (u, t, integrator) -> integrator(t, Val{1}; idxs = 1) - one(dt) / 2,
            terminate!
        )
        triggered = solve(prob, Rosenbrock32(); dt, adaptive = false, dense = true, callback)
        @test triggered.retcode == SciMLBase.ReturnCode.Success
        @test triggered.t[end] == dt

        stop = ContinuousCallback((u, t, integrator) -> t - midpoint, terminate!)
        truncated = solve(prob, Rosenbrock32(); dt, adaptive = false, dense = true, callback = stop)
        @test truncated.retcode == SciMLBase.ReturnCode.Terminated
        @test truncated.t[end] == midpoint
        @test all(isone, truncated(truncated.t[end] / 2, Val{1}))
    end
end

@testset "Rosenbrock32 preserves the polynomial when a callback truncates a step" begin
    e = eps(Float32)
    rate(t) = e * (1.0f0 - 0.04f0 * t)
    f(u, p, t) = [rate(t)]
    f!(du, u, p, t) = (fill!(du, rate(t)); nothing)

    for rhs in (f, f!), dt in (1.0f0, -1.0f0)
        u0 = Float32[1]
        prob = ODEProblem(rhs, u0, (0.0f0, dt))
        full = solve(prob, Rosenbrock32(); dt, adaptive = false, dense = true)
        event_time = 0.51f0 * dt
        midpoint = event_time / 2
        slope = Ref(NaN32)
        function affect!(i)
            slope[] = i(midpoint, Val{1}; idxs = 1) / e
            if slope[] > 1.5f0
                terminate!(i)
            else
                SciMLBase.derivative_discontinuity!(i, false)
            end
        end
        callback = ContinuousCallback((u, t, i) -> (t - event_time) / dt, affect!)
        sol = solve(prob, Rosenbrock32(); dt, adaptive = false, dense = true, callback)
        @test slope[] ≈ rate(midpoint) / e atol = 0.02f0
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.t[end] == dt

        # Force post-affect reevaluation as well and keep both sides of a state jump.
        function jump!(i)
            i.u[1] += 1.0f0
            return nothing
        end
        jump = ContinuousCallback((u, t, i) -> (t - event_time) / dt, jump!)
        jumped = solve(prob, Rosenbrock32(); dt, adaptive = false, dense = true, callback = jump)
        @test jumped.retcode == SciMLBase.ReturnCode.Success
        @test jumped(event_time; continuity = :left) == full(event_time)
        @test jumped(event_time; continuity = :right) == full(event_time) .+ 1.0f0
        @test jumped(midpoint) == full(midpoint)
        @test jumped(midpoint, Val{1}; idxs = 1) ≈ full(midpoint, Val{1}; idxs = 1) rtol = 8eps(Float32)
        buffer = similar(u0)
        jumped(buffer, midpoint, Val{1}; idxs = [1])
        @test buffer ≈ full(midpoint, Val{1}) rtol = 8eps(Float32)
    end
end
