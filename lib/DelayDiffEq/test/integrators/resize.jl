using DelayDiffEq, Test
using OrdinaryDiffEqSDIRK
using OrdinaryDiffEqTsit5
using OrdinaryDiffEqVerner
using OrdinaryDiffEqLowOrderRK
using OrdinaryDiffEqRosenbrock
using SciMLBase: ReturnCode, MatrixOperator
using ADTypes: AutoFiniteDiff, AutoForwardDiff
using LinearSolve: KrylovJL_GMRES
using DiffEqBase: full_cache
using OrdinaryDiffEqCore: CompositeAlgorithm

@testset "Grow a Tsit5 DDE state in a callback" begin
    function rhs!(du, u, h, p, t)
        p1, lag, p3 = p
        delayed = h(p, t - lag)
        for i in eachindex(u)
            du[i] = p1 * delayed[i] - p3 * u[i]
        end
        return nothing
    end

    function rhs(u, h, p, t)
        du = similar(u)
        rhs!(du, u, h, p, t)
        return du
    end

    function grow!(integrator)
        resize!(integrator, 2)
        integrator.u[2] = 1.0
        return nothing
    end

    # The lag exceeds the solve interval, so both components read prehistory.
    history(p, t) = [1.0, 0.0]
    callback = DiscreteCallback((u, t, integrator) -> t == 5.0, grow!)
    @testset "$(f)" for f in (rhs, rhs!)
        problem = DDEProblem(f, [1.0], history, (0.0, 10.0), (0.2, 20.0, 0.1))
        sol = solve(
            problem, MethodOfSteps(Tsit5()); callback, tstops = [5.0],
            abstol = 1.0e-10, reltol = 1.0e-10,
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] ≈ [2 - exp(-1), exp(-0.5)] rtol = 1.0e-8
    end
end

ddef!(du, u, h, p, t) = (du .= -50 .* (u .- 0.5 .* h(p, t - 0.1; idxs = 1)); nothing)
h0(p, t; idxs = nothing) = idxs === nothing ? ones(3) : 1.0
const prob = DDEProblem(ddef!, ones(3), h0, (0.0, 1.0); constant_lags = [0.1])

function state_buffers(integ)
    bufs = Any[integ.u, integ.uprev, integ.uprev2, integ.integrator.u]
    append!(bufs, integ.k, integ.integrator.k, full_cache(integ.cache))
    for c in (integ.fsalfirst, integ.fsallast)
        c isa AbstractArray && push!(bufs, c)
    end
    return bufs
end

@testset "deleteat!/addat! with $(nameof(typeof(alg)))" for alg in (
        Tsit5(), Vern7(), BS3(), Trapezoid(autodiff = AutoFiniteDiff()),
        KenCarp4(autodiff = AutoFiniteDiff()), Rosenbrock23(autodiff = AutoFiniteDiff()),
    )
    integ = init(prob, MethodOfSteps(alg))
    for _ in 1:3
        step!(integ)
    end
    u = copy(integ.u)
    deleteat!(integ, 2)
    @test integ.u == u[[1, 3]]
    @test all(c -> length(c) == 2, state_buffers(integ))
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success

    integ = init(prob, MethodOfSteps(alg))
    for _ in 1:3
        step!(integ)
    end
    addat!(integ, 4:4)
    integ.u[4] = 1.0
    u_modified!(integ, true)
    @test all(c -> length(c) == 4, state_buffers(integ))
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
end

# A lag of 8 fixed steps puts every propagated discontinuity on the step grid of both
# integrators, so the continued and the fresh solve take identical steps and differ only
# by rounding (largest observed: 1.3e-13 for Rodas5P with a finite-difference Jacobian).
@testset "deleteat! matches a fresh solve of the reduced system with $(nameof(typeof(alg)))" for alg in (
        Tsit5(), Vern7(), BS3(), Trapezoid(autodiff = AutoFiniteDiff()),
        KenCarp4(autodiff = AutoFiniteDiff()), Rodas5P(autodiff = AutoFiniteDiff()),
    )
    u0 = [1.0, 2.0, 3.0]
    hist(p, t; idxs = nothing) = idxs === nothing ? u0 : u0[idxs]
    lag = 1 / 8
    f!(du, u, h, p, t) = (du .= -50 .* (u .- 0.5 .* h(p, t - lag; idxs = 1)); nothing)
    kwargs = (; adaptive = false, dt = 1 / 64)
    integ = init(
        DDEProblem(f!, u0, hist, (0.0, 1.0); constant_lags = [lag]), MethodOfSteps(alg);
        kwargs...
    )
    for _ in 1:4
        step!(integ)
    end
    kept = [1, 3]
    pre = deepcopy(integ.sol)
    href(p, t; idxs = nothing) = t < 0 ? hist(p, t; idxs = kept[something(idxs, :)]) :
        idxs === nothing ? pre(t)[kept] : pre(t; idxs = kept[idxs])
    ref = solve(
        DDEProblem(f!, integ.u[kept], href, (integ.t, 1.0); constant_lags = [lag]),
        MethodOfSteps(alg); kwargs...
    )
    deleteat!(integ, 2)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.t == ref.t[end] == 1.0
    @test integ.u ≈ ref.u[end] rtol = 1.0e-12
end

@testset "grown step history is zeroed" begin
    # Leftover array capacity stands in for uninitialized memory; this relies on
    # shrinking a Vector keeping its contents.
    poison = 2.4e77
    v = resize!(fill!(Vector{Float64}(undef, 5), poison), 3)
    resize!(v, 5)
    @test all(==(poison), v[4:5])

    history(integ) = (integ.uprev, integ.uprev2, integ.cache.uprev3)
    shrink_grow = (
        "resize!" => integ -> (resize!(integ, 3); resize!(integ, 5)),
        "deleteat!/addat!" => integ -> (deleteat!(integ, 4:5); addat!(integ, 1:2)),
    )
    @testset "$name" for (name, shrink_grow!) in shrink_grow
        integ = init(prob, MethodOfSteps(Trapezoid()))
        for _ in 1:4
            step!(integ)
        end
        resize!(integ, 5)
        foreach(v -> v[4:5] .= poison, history(integ))
        shrink_grow!(integ)
        @test all(v -> length(v) == 5 && iszero(v[4:5]), history(integ))
        integ.u[4:5] .= 1.0
        u_modified!(integ, true)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
    end
end

@testset "addat! with a value" begin
    integ = init(prob, MethodOfSteps(Trapezoid()))
    for _ in 1:4
        step!(integ)
    end
    addat!(integ, 4:5, [1.0, 2.0])
    @test integ.u[4:5] == [1.0, 2.0]
    @test all(v -> v[4:5] == [1.0, 2.0], (integ.uprev, integ.uprev2, integ.cache.uprev3))
    @test_throws ArgumentError addat!(integ, 1:1, 2.0)
    @test length(integ.u) == 5
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
end

@testset "addat! initializes composite step history with $nalgs methods" for nalgs in (2, 6)
    alg = CompositeAlgorithm(ntuple(k -> isodd(k) ? Tsit5() : Trapezoid(autodiff = AutoFiniteDiff()), nalgs), integ -> 2)
    integ = init(prob, MethodOfSteps(alg))
    full_cache(integ)
    caches = nalgs == 2 ? (integ.cache.caches[2],) : (integ.cache.cache2, integ.cache.cache4, integ.cache.cache6)
    foreach(cache -> cache.uprev3[3] = -99.0, caches)
    deleteat!(integ, 3)
    addat!(integ, 3:4, [2.0, 3.0])
    @test all(cache -> cache.uprev3[3:4] == [2.0, 3.0], caches)
    if nalgs == 2
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
    end
end

@testset "Trapezoid advances an enlarged state after $op" for op in (:resize, :append, :append_value)
    f!(du, u, h, p, t) = (du .= -u; nothing)
    dt = 1 / 64
    prob = DDEProblem(f!, [1.0, 2.0], (p, t) -> [1.0, 2.0], (0.0, 16dt))
    integ = init(prob, MethodOfSteps(Trapezoid()); dt, adaptive = false)
    step!(integ)
    if op === :append_value
        addat!(integ, 3:3, 3.0)
    else
        op === :resize ? resize!(integ, 3) : addat!(integ, 3:3)
        integ.u[3] = integ.uprev[3] = 3.0
        u_modified!(integ, true)
    end
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    factor = (1 - dt / 2) / (1 + dt / 2)
    @test integ.u ≈ [factor^16, 2 * factor^16, 3 * factor^15] rtol = 1.0e-8
end

@testset "composite Rosenbrock resize keeps each differentiation backend" begin
    f!(du, u, h, p, t) = (du .= -u; nothing)
    alg = CompositeAlgorithm((Rodas5P(autodiff = AutoForwardDiff()), Rodas5P(autodiff = AutoFiniteDiff())), integ -> 1)
    integ = init(DDEProblem(f!, ones(3), h0, (0.0, 0.02); constant_lags = [0.1]), MethodOfSteps(alg); dt = 0.001, adaptive = false)
    addat!(integ, 4, 2.0)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u ≈ [1.0, 1.0, 1.0, 2.0] .* exp(-0.02) rtol = 1.0e-6
end

@testset "resize! with a Rosenbrock member of a composite algorithm (#4952)" begin
    f!(du, u, h, p, t) = (du .= -1000 .* (u .- 0.5); nothing)
    prob = DDEProblem(f!, [1.0], (p, t) -> [0.5], (0.0, 3.0); constant_lags = [1.0])
    integ = init(prob, MethodOfSteps(AutoTsit5(Rosenbrock23())))
    while integ.cache.current == 1 && integ.t < 1
        step!(integ)
    end
    @test integ.cache.current == 2
    step!(integ)
    resize!(integ, 2)
    integ.u[2] = 1.0
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u ≈ [0.5, 0.5]
end

@testset "resize! with composite members on different AD backends" begin
    f!(du, u, h, p, t) = (du .= -1000 .* (u .- 0.5); nothing)
    prob = DDEProblem(f!, [1.0], (p, t) -> [0.5], (0.0, 0.1); constant_lags = [1.0])
    fd = Rosenbrock23(autodiff = AutoFiniteDiff())
    fdk = Rosenbrock23(autodiff = AutoFiniteDiff(), linsolve = KrylovJL_GMRES())
    adk = Rosenbrock23(linsolve = KrylovJL_GMRES())
    for algs in ((fd, Rosenbrock23()), (Rosenbrock23(), fd), (fdk, adk), (adk, fdk))
        integ = init(prob, MethodOfSteps(CompositeAlgorithm(algs, i -> length(i.u))))
        step!(integ)
        resize!(integ, 2)
        integ.u[2] = 1.0
        u_modified!(integ, true)
        step!(integ)
        @test integ.cache.current == 2
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.u ≈ [0.5, 0.5]
    end
end

@testset "resize! with a matrix-free Rosenbrock member of AutoTsit5" begin
    f!(du, u, h, p, t) = (du .= -1.0 .* (u .- 0.5); nothing)
    prob = DDEProblem(f!, [1.0], (p, t) -> [0.5], (0.0, 0.5); constant_lags = [1.0])
    integ = init(prob, MethodOfSteps(AutoTsit5(Rosenbrock23(linsolve = KrylovJL_GMRES()))))
    step!(integ)
    resize!(integ, 2)
    integ.u[2] = 1.0
    u_modified!(integ, true)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
end

@testset "same-size resize! with a MatrixOperator jac_prototype" begin
    f!(du, u, h, p, t) = (du .= -u; nothing)
    jac!(J, u, h, p, t) = (J[1, 1] = -1; nothing)
    f = DDEFunction(f!; jac = jac!, jac_prototype = MatrixOperator(fill(-1.0, 1, 1)))
    prob = DDEProblem(f, [1.0], (p, t) -> [1.0], (0.0, 0.5); constant_lags = [1.0])
    alg = MethodOfSteps(CompositeAlgorithm((Tsit5(), Rosenbrock23()), _ -> 1))
    integ = init(prob, alg; reltol = 1.0e-8, abstol = 1.0e-10)
    step!(integ)
    resize!(integ, 1)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u[1] ≈ exp(-0.5) rtol = 1.0e-6

    integ = init(
        prob, MethodOfSteps(CompositeAlgorithm((Tsit5(), Rosenbrock23()), i -> length(i.u) == 1 ? 2 : 1));
        reltol = 1.0e-8, abstol = 1.0e-10
    )
    step!(integ)
    t1 = integ.t
    resize!(integ, 2)
    integ.u[2] = 0.375
    integ.uprev[2] = 0.375
    u_modified!(integ, true)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u ≈ [exp(-0.5), 0.375 * exp(-(0.5 - t1))] rtol = 1.0e-6

    integ = init(prob, MethodOfSteps(CompositeAlgorithm((Tsit5(), Rosenbrock23()), _ -> 2)))
    step!(integ)
    resize!(integ, 2)
    integ.u[2] = 1.0
    u_modified!(integ, true)
    @test_throws DimensionMismatch step!(integ)

    integ = init(prob, MethodOfSteps(Rosenbrock23()))
    step!(integ)
    @test_throws ArgumentError resize!(integ, 2)
end

@testset "resize! with an inactive BigFloat concrete_jac Krylov member" begin
    f!(du, u, h, p, t) = (du .= -u; nothing)
    prob = DDEProblem(
        f!, BigFloat[1], (p, t) -> BigFloat[1], (big"0.0", big"0.5"); constant_lags = [big"1.0"]
    )
    krylov = Rosenbrock23(linsolve = KrylovJL_GMRES(), concrete_jac = true)
    alg = MethodOfSteps(CompositeAlgorithm((Tsit5(), krylov), _ -> 1))
    for n in (1, 2)
        integ = init(prob, alg; reltol = 1.0e-8, abstol = 1.0e-10)
        step!(integ)
        t1 = integ.t
        resize!(integ, n)
        integ.u[2:n] .= 1
        integ.uprev[2:n] .= 1
        u_modified!(integ, true)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.u ≈ [exp(-0.5), exp(-(0.5 - t1))][1:n] rtol = 1.0e-6
    end
end
