using OrdinaryDiffEqBDF, LinearAlgebra, OffsetArrays, Test
using ADTypes: AutoFiniteDiff, AutoForwardDiff
using OrdinaryDiffEqTsit5
using OrdinaryDiffEqCore: CompositeAlgorithm
using OrdinaryDiffEqNonlinearSolve: NLFunctional

const A = [-1.0 0.35 0.1; 0.2 -1.4 0.25; 0.15 0.3 -1.2]
const U0 = [1.0, -0.5]
const UNEW = 0.3
const TG = 0.5
const TS = 1.0
const TF = 2.0

f!(du, u, p, t) = (mul!(du, view(A, 1:length(u), 1:length(u)), u); nothing)

function exact(t)
    u = exp(A[1:2, 1:2] * min(t, TG)) * U0
    t <= TG && return u
    u3 = exp(A * (min(t, TS) - TG)) * vcat(u, UNEW)
    t <= TS && return u3
    return exp(A[1:2, 1:2] * (t - TS)) * u3[1:2]
end

function resize_callback!(disc, restart_orders)
    grew = Ref(false)
    shrank = Ref(false)
    function condition(u, t, integrator)
        return (!grew[] && t >= TG) || (!shrank[] && t >= TS)
    end
    function affect(integrator)
        n = grew[] ? 2 : 3
        resize!(integrator, n)
        n == 3 && (integrator.u[3] = UNEW)
        push!(restart_orders, integrator.cache.order)
        grew[] ? (shrank[] = true) : (grew[] = true)
        return derivative_discontinuity!(integrator, disc)
    end
    return DiscreteCallback(condition, affect; save_positions = (false, false))
end

@testset "BDF state resizing" begin
    prob = ODEProblem(f!, copy(U0), (0.0, TF))

    for alg in (FBDF(), QNDF()), disc in (true, false)
        restart_orders = Int[]
        sol = solve(
            prob, alg; callback = resize_callback!(disc, restart_orders),
            tstops = [TG, TS], reltol = 1.0e-10, abstol = 1.0e-12
        )
        @test sol(0.75) ≈ exact(0.75) rtol = 1.0e-7 atol = 1.0e-10
        @test sol.u[end] ≈ exact(TF) rtol = 1.0e-7 atol = 1.0e-10
        @test restart_orders == [1, 1]
    end
end

const ACTIVE = Ref([1, 3])
const ACTIVE_A = Ref(A)
# Every principal submatrix squares to zero, making fixed-step BDF1 exact.
const NILPOTENT_A = [0.0 0.35 0.1; 0.0 0.0 0.0; 0.0 0.0 0.0]
f_active!(du, u, p, t) = (mul!(du, view(ACTIVE_A[], ACTIVE[], ACTIVE[]), u); nothing)

@testset "BDF deleteat!/addat! mid-solve" begin
    cases = (
        ([1, 3], [1, 3, 2], integ -> (addat!(integ, [2]); integ.u[3] = UNEW)),
        ([1, 2, 3], [1, 3], integ -> deleteat!(integ, [2])),
    )
    algs = (
        FBDF(), QNDF(),
        CompositeAlgorithm((FBDF(), FBDF(time_filter = true)), i -> 1),
        CompositeAlgorithm((FBDF(), FBDF(time_filter = true)), i -> 2),
        CompositeAlgorithm((FBDF(), QNDF()), i -> 1),
        CompositeAlgorithm((QNDF(), FBDF()), i -> 1),
    )
    @testset "$(nameof(typeof(alg))) $before => $after" for alg in algs, (before, after, edit!) in cases
        ACTIVE[] = before
        ACTIVE_A[] = alg isa CompositeAlgorithm ? NILPOTENT_A : A
        stepping = if alg isa CompositeAlgorithm
            # Fixed-step QNDF needs a finer step for the analytic comparison.
            dt = first(alg.algs) isa QNDF ? 1 / 2^20 : 1 / 64
            (; adaptive = false, dt, maxiters = 10^7)
        else
            (;)
        end
        integ = init(
            ODEProblem(f_active!, [1.0, -0.5, 0.2][1:length(before)], (0.0, TF)), alg;
            tstops = [TG], reltol = 1.0e-10, abstol = 1.0e-12, stepping...
        )
        step!(integ, TG, true)
        @test integ.t == TG
        u_before = copy(integ.u)
        edit!(integ)
        expected = length(after) > length(before) ? vcat(u_before, UNEW) : u_before[[1, 3]]
        @test integ.u == expected
        ACTIVE[] = after
        u_edit = copy(integ.u)
        @test length(u_edit) == length(after)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success

        fresh = solve(
            ODEProblem(f_active!, u_edit, (TG, TF)), alg;
            reltol = 1.0e-10, abstol = 1.0e-12, stepping...
        )
        @test integ.u ≈ fresh.u[end] rtol = 1.0e-7 atol = 1.0e-10
        @test integ.u ≈ exp(ACTIVE_A[][after, after] * (TF - TG)) * u_edit rtol = 1.0e-7 atol = 1.0e-10
    end
end

# Shrinking a vector with `resize!` keeps its trailing memory, so growing it back exposes the old
# values. QNDF keeps its difference history across a resize when the derivative discontinuity is
# cleared, so the rows a resize adds to that history must not carry such values.
@testset "QNDF history rows added by a resize" begin
    prob = ODEProblem(f!, [U0; UNEW], (0.0, TF))
    integrator = init(prob, QNDF(); reltol = 1.0e-10, abstol = 1.0e-12)
    for _ in 1:10
        step!(integrator)
    end
    history = (integrator.cache.D, integrator.cache.Dtmp, integrator.cache.prevD)
    foreach(d -> foreach(x -> x[3] = NaN, d), history)
    u3 = integrator.u[3]
    resize!(integrator, 2)
    resize!(integrator, 3)
    integrator.u[3] = u3
    derivative_discontinuity!(integrator, false)
    @test all(x[3] == 0 for d in history for x in d)
    solve!(integrator)
    @test integrator.sol.retcode == ReturnCode.Success
    @test integrator.u ≈ exp(A * TF) * [U0; UNEW] rtol = 1.0e-7
end

decay!(du, u, p, t) = (du .= -u; nothing)

@testset "QNDF history resize with offset axes ($offset)" for offset in (-2, 2)
    prob = ODEProblem(decay!, OffsetArray(collect(1.0:5.0), offset), (0.0, 1.0))
    integrator = init(prob, QNDF(nlsolve = NLFunctional()); reltol = 1.0e-8, abstol = 1.0e-10)
    for _ in 1:5
        step!(integrator)
    end
    cache = integrator.cache
    history = [x for d in (cache.D, cache.Dtmp, cache.prevD) for x in d]
    kept = map(x -> copy(parent(x)), history)
    resize!(integrator, 6)
    @test all(parent(x)[1:5] == k for (x, k) in zip(history, kept))
    @test all(x[end] == 0 for x in history)
    integrator.u[end] = 0.0
    derivative_discontinuity!(integrator, false)
    solve!(integrator)
    @test integrator.sol.retcode == ReturnCode.Success
    @test parent(integrator.u) ≈ [exp(-1.0) .* (1:5); 0.0] rtol = 1.0e-6
end

function composite_resize_rhs!(du, u, p, t)
    fill!(du, 0)
    du[1] = sum(@view u[2:end])
    return nothing
end

@testset "FBDF composite resize algorithm context" begin
    algorithms = (
        (FBDF(), Tsit5()),
        (Tsit5(), FBDF()),
        (FBDF(autodiff = AutoForwardDiff()), FBDF(autodiff = AutoFiniteDiff())),
        (FBDF(autodiff = AutoFiniteDiff()), FBDF(autodiff = AutoForwardDiff())),
    )
    @testset "case=$case, active=$initial, $operation" for (case, components) in enumerate(algorithms),
            initial in 1:2, operation in (:resize, :delete, :add)
        active = Ref(initial)
        alg = CompositeAlgorithm(components, _ -> active[])
        integrator = init(
            ODEProblem(composite_resize_rhs!, [1.0, 2.0, 3.0, 4.0], (0.0, 1.0)),
            alg; adaptive = false, dt = 1 / 64
        )
        step!(integrator)
        before = copy(integrator.u)
        if operation == :delete
            deleteat!(integrator, [2])
            expected = before[[1, 3, 4]]
        else
            operation == :resize ? resize!(integrator, 5) : addat!(integrator, [2])
            integrator.u[5] = 5.0
            integrator.uprev[5] = 5.0
            expected = vcat(before, 5.0)
        end
        @test integrator.u == expected
        for cache in integrator.cache.caches
            if hasproperty(cache, :nlsolver)
                @test length(cache.nlsolver.z) == length(expected)
                @test length(cache.nlsolver.cache.du1) == length(expected)
            end
        end
        derivative_discontinuity!(integrator, true)
        for selection in (3 - initial, initial)
            active[] = selection
            step!(integrator)
            expected[1] += sum(@view expected[2:end]) / 64
            @test integrator.u ≈ expected rtol = 1.0e-10 atol = 1.0e-12
            @test integrator.cache.current == selection
        end
    end
end
