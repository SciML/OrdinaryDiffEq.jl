using OrdinaryDiffEqCore, OrdinaryDiffEqTsit5, SciMLBase, Test

noop!(integrator) = nothing
noop_vector!(integrator, idx) = nothing

# Discontinuity detection hands conditions the same arguments as event handling does: the state
# restricted to `callback.idxs`, and the integrator.
@testset "Discontinuity scan condition arguments ($spec)" for spec in
    (SciMLBase.FullSpecialize, SciMLBase.AutoSpecialize)
    # u' = (1, 2), u(0) = 0 over one step of length 1, so u(θ) = (θ, 2θ).
    f!(du, u, p, t) = (du[1] = 1.0; du[2] = 2.0; nothing)
    prob = ODEProblem{true, spec}(f!, [0.0, 0.0], (0.0, 2.0), [0.2, 0.5])
    function scan(cb; kwargs...)
        integrator = init(prob, Tsit5(); callback = cb, dt = 0.5, adaptive = false, kwargs...)
        integrator.dt = 1.0
        integrator.u .= integrator.uprev .+ [1.0, 2.0]
        foreach(k -> copyto!(k, [1.0, 2.0]), integrator.k)
        return OrdinaryDiffEqCore.find_discontinuity(integrator)
    end

    reads_p(u, t, i) = u[1] - i.p[1]
    reads_sol(u, t, i) = u[2] - i.sol.prob.p[2]
    # Without `idxs` these two would cross at θ = 0.5 and θ = 0.1.
    vector!(out, x, t, i) = (out[1] = x[1] - i.p[2]; out[2] = x[2] - i.p[1]; nothing)

    @testset "$name" for (name, cb, θ) in (
            ("integrator parameters", ContinuousCallback(reads_p, noop!), 0.2),
            ("integrator solution", ContinuousCallback(reads_sol, noop!), 0.25),
            ("integer idxs", ContinuousCallback((x, t, i) -> x - i.p[2], noop!; idxs = 2), 0.25),
            ("array idxs", ContinuousCallback((x, t, i) -> only(x) - i.p[2], noop!; idxs = [2]), 0.25),
            ("vector callback", VectorContinuousCallback(vector!, noop_vector!, 2; idxs = [2, 1]), 0.2),
        )
        @test scan(cb) ≈ θ atol = 1.0e-8
    end

    @testset "save_idxs does not restrict the condition state" begin
        @test scan(ContinuousCallback(reads_p, noop!); save_idxs = [2]) ≈ 0.2 atol = 1.0e-8
    end
end

# u = (1/(1 + t), exp(-t)), so u[1] crosses 0.7 at t = 3/7, inside the rejected first step.
@testset "Solve with discontinuity detection: $name" for (name, condition, kwargs) in (
        ("condition reads the integrator", (u, t, i) -> u[1] - 0.7 * i.sol.u[1][1], (;)),
        ("integer idxs", (x, t, i) -> x - 0.7, (; idxs = 1)),
    )
    f!(du, u, p, t) = (du[1] = -u[1]^2; du[2] = -u[2]; nothing)
    scan_calls = Ref(0)
    function counted(u, t, i)
        i.t < t < i.t + i.dt && (scan_calls[] += 1)
        return condition(u, t, i)
    end
    event_times = Float64[]
    cb = ContinuousCallback(counted, i -> push!(event_times, i.t); kwargs...)
    sol = solve(
        ODEProblem(f!, [1.0, 1.0], (0.0, 2.0)), Tsit5(); callback = cb, dt = 0.6,
        abstol = 1.0e-10, reltol = 1.0e-10,
        controller = OrdinaryDiffEqCore.PIController(Tsit5(); discontinuity_detection = true)
    )
    @test sol.retcode == ReturnCode.Success
    @test scan_calls[] > 0
    @test only(event_times) ≈ 3 / 7 atol = 1.0e-8
    @test sol.u[end] ≈ [1 / 3, exp(-2)] rtol = 1.0e-8
end
