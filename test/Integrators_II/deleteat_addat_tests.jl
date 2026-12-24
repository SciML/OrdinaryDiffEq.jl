using OrdinaryDiffEq, OrdinaryDiffEqSDIRK, Test
using OrdinaryDiffEqBDF: FBDFCache, SBDF2, SBDF4
using OrdinaryDiffEqCore: CompositeAlgorithm, default_subcaches, full_cache
using ADTypes: AutoForwardDiff, AutoFiniteDiff, AutoSparse
using OrdinaryDiffEqNonlinearSolve: NLNewton, NonlinearSolveAlg
using NonlinearSolve: NewtonRaphson
using SparseConnectivityTracer: TracerLocalSparsityDetector
using SparseMatrixColorings: GreedyColoringAlgorithm

decay!(du, u, p, t) = (du .= -p .* u; nothing)
decay_prefix!(du, u, p, t) = (du .= -view(p, 1:length(u)) .* u; nothing)

const DELETEAT_ADDAT_ALGS = (
    Trapezoid(), ImplicitEuler(), KenCarp4(), Tsit5(), Vern7(), Rodas5P(),
)

function reduced_reference(integ, alg, p, tend; kwargs...)
    prob = ODEProblem(decay!, copy(integ.u), (integ.t, tend), p)
    return solve(prob, alg; kwargs...).u[end]
end

function step_history(integ)
    uprev3 = hasfield(typeof(integ.cache), :uprev3) ? integ.cache.uprev3 : nothing
    return filter(v -> v isa AbstractVector && v !== integ.u, Any[integ.uprev, integ.uprev2, uprev3])
end

@testset "deleteat!/addat! mid-solve with $(nameof(typeof(alg)))" for alg in
    DELETEAT_ADDAT_ALGS
    tend = 1.0
    kwargs = (; adaptive = false, dt = 1 / 64, save_everystep = false)

    @testset "deleteat!" begin
        p = collect(1.0:6.0)
        integ = init(ODEProblem(decay!, collect(1.0:6.0), (0.0, tend), p), alg; kwargs...)
        for _ in 1:5
            step!(integ)
        end
        kept = integ.u[[1, 4, 5, 6]]
        deleteat!(integ, [2, 3])
        deleteat!(p, [2, 3])
        @test integ.u == kept
        ref = reduced_reference(integ, alg, copy(p), tend; kwargs...)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.t == tend
        @test integ.u ≈ ref rtol = 1.0e-12
    end

    @testset "addat!" begin
        p = collect(1.0:6.0)
        integ = init(ODEProblem(decay!, collect(1.0:6.0), (0.0, tend), p), alg; kwargs...)
        for _ in 1:5
            step!(integ)
        end
        old = copy(integ.u)
        addat!(integ, 7:8)
        append!(p, [7.0, 8.0])
        @test integ.u[1:6] == old
        integ.u[7:8] .= [10.0, 20.0]
        u_modified!(integ, true)
        ref = reduced_reference(integ, alg, copy(p), tend; kwargs...)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.t == tend
        @test integ.u ≈ ref rtol = 1.0e-12
    end

    @testset "addat! with a value" begin
        p = collect(1.0:6.0)
        integ = init(ODEProblem(decay!, collect(1.0:6.0), (0.0, tend), p), alg; kwargs...)
        for _ in 1:5
            step!(integ)
        end
        old = copy(integ.u)
        addat!(integ, 7:8, [10.0, 20.0])
        append!(p, [7.0, 8.0])
        @test integ.u == [old; 10.0; 20.0]
        @test all(v -> v[7:8] == [10.0, 20.0], step_history(integ))
        ref = reduced_reference(integ, alg, copy(p), tend; kwargs...)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.u ≈ ref rtol = 1.0e-12
    end

    @testset "addat! without a value starts the new components at zero" begin
        integ = init(ODEProblem(decay!, collect(1.0:6.0), (0.0, tend), collect(1.0:6.0)), alg; kwargs...)
        for _ in 1:5
            step!(integ)
        end
        # Shrinking keeps a Vector's contents, so without a fill the old values come back.
        deleteat!(integ, 5:6)
        addat!(integ, 5:6)
        @test iszero(integ.u[5:6])
        @test all(v -> iszero(v[5:6]), step_history(integ))
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test iszero(integ.u[5:6])
    end
end

@testset "addat! only appends" begin
    integ = init(ODEProblem(decay!, [1.0, 2.0], (0.0, 1.0), [1.0, 2.0]), Tsit5())
    step!(integ)
    @test_throws ArgumentError addat!(integ, 1:1, 2.0)
    @test_throws ArgumentError addat!(integ, [3, 5], 2.0)
    @test_throws DimensionMismatch addat!(integ, 3:4, [1.0, 2.0, 3.0])
    @test_throws DimensionMismatch addat!(integ, 3:4, [1.0 2.0])
    @test_throws InexactError addat!(integ, 3:3, 1.0im)
    @test length(integ.u) == 2
    addat!(integ, Int[])
    @test length(integ.u) == 2
    addat!(integ, 1)
    @test length(integ.u) == 3
end

# The added components decay fast, so the problem becomes stiff when they are added.
@testset "default solver switches to a stiff method after $name" for (name, grow!) in (
        "addat!" => integ -> addat!(integ, 7:8, 1.0),
        "resize!" => integ -> (resize!(integ, 8); integ.u[7:8] .= 1.0),
    )
    λ = [1.0:6.0; 5000.0; 5000.0]
    prob = ODEProblem(decay_prefix!, collect(1.0:6.0), (0.0, 1.0), λ)
    @test all(==(2), solve(prob; abstol = 1.0e-8, reltol = 1.0e-8).alg_choice)
    cb = DiscreteCallback((u, t, integ) -> t >= 0.3 && length(u) == 6, grow!)
    sol = solve(prob; callback = cb, abstol = 1.0e-8, reltol = 1.0e-8)
    @test sol.retcode == ReturnCode.Success
    @test 4 in sol.alg_choice
    @test sol.u[end][1:6] ≈ (1:6) .* exp.(-λ[1:6]) rtol = 1.0e-6
    @test all(x -> abs(x) < 1.0e-7, sol.u[end][7:8])
end

@testset "addat! writes values before sparse Jacobian preparation with $nalgs methods" for nalgs in (0, 2, 6)
    checked_f!(du, u, p, t) = (
        any(x -> x <= 0, u) && throw(DomainError(u));
        du .= -u;
        nothing
    )
    alg = Rodas5P(
        autodiff = AutoSparse(
            AutoForwardDiff();
            sparsity_detector = TracerLocalSparsityDetector(),
            coloring_algorithm = GreedyColoringAlgorithm()
        )
    )
    if nalgs != 0
        alg = CompositeAlgorithm(ntuple(k -> k == 1 ? alg : k == nalgs ? Rodas5P(autodiff = AutoFiniteDiff()) : Tsit5(), nalgs), integ -> 1)
    end
    integ = init(ODEProblem(checked_f!, [1.0, 1.0, 1.0], (0.0, 1.0)), alg; abstol = 1.0e-10, reltol = 1.0e-10)
    integ.u[3] = -99.0
    deleteat!(integ, 3)
    addat!(integ, 3, 2.0)
    @test integ.u == [1.0, 1.0, 2.0]
    @test all(v -> v[3] == 2.0, step_history(integ))
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u ≈ [1.0, 1.0, 2.0] .* exp(-1) rtol = 1.0e-7
end

@testset "default cache hooks tolerate uninitialized sub-caches" begin
    integ = init(ODEProblem(decay!, [1.0, 1.0], (0.0, 1.0), [1.0, 1.0]))
    @test resize_non_user_cache!(integ, 2) === nothing
    @test deleteat_non_user_cache!(integ, 1:1) === nothing
    @test addat_non_user_cache!(integ, 3:3) === nothing
    @test integ.u == [1.0, 1.0]
end

@testset "FBDF non-user cache resizing leaves state buffers intact" for alg in (FBDF(), DefaultODEAlgorithm(stiffalgfirst = true))
    u0 = ones(52)
    integ = init(ODEProblem(decay!, u0, (0.0, 0.01), 2000.0), alg)
    resize_non_user_cache!(integ, 53)
    @test integ.u == integ.uprev == u0
    @test length(integ.fsalfirst) == length(u0)
    step!(integ)
    @test integ.t > 0
    @test integ.u ≈ fill(exp(-2000 * integ.t), length(u0)) rtol = 1.0e-3
end

function default_fbdf_integrator(n)
    p = fill(0.5, n + 2)
    p[(end - 1):end] .= 2000.0
    integ = init(
        ODEProblem(decay_prefix!, ones(n), (0.0, 0.002), p),
        DefaultODEAlgorithm(stiffalgfirst = true);
        abstol = 1.0e-8, reltol = 1.0e-8
    )
    full_cache(integ)
    fbdf_caches = filter(
        c -> c isa FBDFCache,
        default_subcaches(integ.cache)
    )
    @test length(fbdf_caches) == 2
    return integ, fbdf_caches
end

@testset "default solver resizes both FBDF nonlinear solvers" begin
    for (name, n, target, change!) in (
            ("addat!", 52, 54, integ -> addat!(integ, 53:54, [1.0, 1.0])),
            ("resize!", 52, 54, integ -> (resize!(integ, 54); integ.u[53:54] .= 1.0)),
            ("deleteat!", 54, 52, integ -> deleteat!(integ, 53:54)),
        )
        integ, fbdf_caches = default_fbdf_integrator(n)
        change!(integ)
        @test length(integ.u) == target
        @test all(fbdf_caches) do cache
            nlsolver = cache.nlsolver
            length(nlsolver.z) == length(nlsolver.tmp) == length(nlsolver.ztmp) == target &&
                length(nlsolver.cache.dz) == target &&
                size(nlsolver.cache.J) == (target, target) &&
                size(nlsolver.cache.W) == (target, target) &&
                length(nlsolver.cache.linsolve.b) == target
        end
        step!(integ)
    end
end

@testset "default solver callback $name resizes FBDF caches" for (name, n, target, change!) in (
        ("addat!", 52, 54, integ -> addat!(integ, 53:54, [1.0, 1.0])),
        ("resize!", 52, 54, integ -> (resize!(integ, 54); integ.u[53:54] .= 1.0)),
        ("deleteat!", 54, 52, integ -> deleteat!(integ, 53:54)),
    )
    p = fill(2000.0, n + 2)
    prob = ODEProblem(decay_prefix!, ones(n), (0.0, 0.2), p)
    cb = DiscreteCallback(
        (u, t, integ) -> t >= 0.1 && length(u) == n,
        integ -> change!(integ);
        save_positions = (false, false)
    )
    sol = solve(
        prob, DefaultODEAlgorithm(stiffalgfirst = true);
        callback = cb, tstops = [0.1], abstol = 1.0e-8, reltol = 1.0e-8
    )
    @test sol.retcode == ReturnCode.Success
    @test length(sol.u[end]) == target
    @test any(k -> sol.t[k] > 0.1 && sol.alg_choice[k] in (5, 6), eachindex(sol.t))
end

@testset "addat! grows the direct FBDF state" begin
    integ = init(ODEProblem(decay!, ones(3), (0.0, 1.0), 1.0), FBDF(); abstol = 1.0e-10, reltol = 1.0e-10)
    addat!(integ, 4, 2.0)
    @test integ.u == integ.uprev == [1.0, 1.0, 1.0, 2.0]
    solve!(integ)
    @test integ.u ≈ [1.0, 1.0, 1.0, 2.0] .* exp(-1) rtol = 1.0e-7
end

@testset "addat! initializes step history with $(nameof(typeof(subalg))) and $nalgs methods" for (subalg, nalgs) in ((Trapezoid(), 2), (Trapezoid(), 6), (SBDF4(), 0))
    choice = Ref(2)
    alg = subalg isa Trapezoid ? CompositeAlgorithm(ntuple(k -> k == 6 ? Trapezoid(autodiff = AutoFiniteDiff()) : isodd(k) ? Tsit5() : subalg, nalgs), integ -> choice[]) : subalg
    zero_rate!(du, u, p, t) = fill!(du, 0)
    integ = init(SplitODEProblem(decay!, zero_rate!, ones(3), (0.0, 1.0), 1.0), alg; dt = 1 / 64, adaptive = false)
    full_cache(integ)
    history = nalgs == 2 ? (integ.cache.caches[2].uprev3,) :
        nalgs == 6 ? (integ.cache.cache2.uprev3, integ.cache.cache4.uprev3, integ.cache.cache6.uprev3) :
        (integ.cache.uprev2, integ.cache.uprev3, integ.cache.uprev4)
    foreach(v -> v[3] = -99.0, history)
    deleteat!(integ, 3)
    addat!(integ, 3:4, [2.0, 3.0])
    @test all(v -> v[3:4] == [2.0, 3.0], history)
    if subalg isa Trapezoid
        if nalgs == 6
            step!(integ)
            choice[] = 6
        end
        solve!(integ)
        @test integ.u ≈ [1.0, 1.0, 2.0, 3.0] .* exp(-1) rtol = 1.0e-3
    end
end

@testset "composite nonlinear resize with $(nameof(typeof(nlsolve)))" for nlsolve in (NLNewton(), NonlinearSolveAlg(NewtonRaphson()))
    ad = AutoSparse(
        AutoForwardDiff(); sparsity_detector = TracerLocalSparsityDetector(),
        coloring_algorithm = GreedyColoringAlgorithm()
    )
    alg = CompositeAlgorithm(
        (Trapezoid(autodiff = ad, nlsolve = nlsolve), Trapezoid(autodiff = AutoFiniteDiff(), nlsolve = nlsolve)),
        integ -> 1
    )
    integ = init(ODEProblem(decay!, ones(3), (0.0, 0.1), 1.0), alg; dt = 0.001, adaptive = false, abstol = 1.0e-10, reltol = 1.0e-10)
    resize!(integ, length(integ.u))
    step!(integ)
    @test integ.t == 0.001
    added_at = integ.t
    addat!(integ, 4, 2.0)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u ≈ [fill(exp(-0.1), 3); 2exp(-(0.1 - added_at))] rtol = 1.0e-6
end

@testset "SBDF restarts its explicit derivative and multistep history after append" begin
    dt = 1 / 64
    for alg in (SBDF2(), SBDF4()), warm_steps in (0, 4)
        prob = SplitODEProblem(decay!, decay!, [1.0, 1.0, 1.0, 100.0], (0.0, 8dt), 1.0)
        integ = init(prob, alg; dt, adaptive = false)
        for _ in 1:warm_steps
            step!(integ)
        end
        deleteat!(integ, 4)
        addat!(integ, 4, 2.0)
        reference = init(remake(prob; u0 = copy(integ.u), tspan = (integ.t, 8dt)), alg; dt, adaptive = false)
        step!(integ)
        step!(reference)
        @test integ.u ≈ reference.u rtol = 1.0e-9
        solve!(integ)
        solve!(reference)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.u ≈ reference.u rtol = 1.0e-9
    end
end

@testset "Shrinking below the original ForwardDiff chunk size" begin
    implicit!(du, u, p, t) = (du .= -u .^ 2; nothing)
    dt = 1 / 64
    alg = SBDF4()
    prob = SplitODEProblem(implicit!, decay!, [0.25, 0.5], (0.0, 6dt), 1.0)
    integ = init(prob, alg; dt, adaptive = false)
    for _ in 1:4
        step!(integ)
    end
    deleteat!(integ, 2)
    reference = solve(remake(prob; u0 = copy(integ.u), tspan = (integ.t, 6dt)), alg; dt, adaptive = false)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u ≈ reference.u[end] rtol = 1.0e-9

    callback = DiscreteCallback((u, t, integ) -> t == 0.25, integ -> deleteat!(integ, 2:4))
    prob = ODEProblem(implicit!, ones(4), (0.0, 0.5))
    sol = solve(
        prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4));
        callback, tstops = [0.25], abstol = 1.0e-10, reltol = 1.0e-10
    )
    @test sol.retcode == ReturnCode.Success
    @test sol.u[end] ≈ [1 / 1.5] rtol = 1.0e-8
end

@testset "Vern7 interpolates saved intervals across an append" for lazy in (Val(true), Val(false))
    callback = DiscreteCallback(
        (u, t, integ) -> t == 0.5 && length(u) == 2,
        integ -> addat!(integ, 3, 3.0)
    )
    prob = ODEProblem(decay!, [1.0, 2.0], (0.0, 1.0), 1.0)
    sol = solve(prob, Vern7(; lazy); callback, tstops = [0.5], abstol = 1.0e-10, reltol = 1.0e-10)
    @test sol.retcode == ReturnCode.Success
    @test sol(0.25) ≈ [1.0, 2.0] .* exp(-0.25) rtol = 1.0e-8
    @test sol(0.75) ≈ exp(-0.75) .* [1.0, 2.0, 3exp(0.5)] rtol = 1.0e-8
end
