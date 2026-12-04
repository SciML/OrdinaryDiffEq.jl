using OrdinaryDiffEqBDF, LinearAlgebra, OffsetArrays, Test
using ADTypes: AutoForwardDiff
using OrdinaryDiffEqNonlinearSolve: NLFunctional
using SciMLBase: addat_non_user_cache!, deleteat_non_user_cache!, full_cache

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

f_active!(du, u, active, t) = (mul!(du, view(A, active[], active[]), u); nothing)

@testset "BDF deleteat!/addat! mid-solve" begin
    cases = (
        ([1, 3], [1, 3, 2], integ -> (addat!(integ, [2]); integ.u[3] = UNEW)),
        ([1, 2, 3], [1, 3], integ -> deleteat!(integ, [2])),
    )
    @testset "$(nameof(typeof(alg))) $before => $after" for alg in (FBDF(), QNDF()), (before, after, edit!) in cases
        active = Ref(before)
        integ = init(
            ODEProblem(f_active!, [1.0, -0.5, 0.2][1:length(before)], (0.0, TF), active), alg;
            tstops = [TG], reltol = 1.0e-10, abstol = 1.0e-12
        )
        step!(integ, TG, true)
        @test integ.t == TG
        u_before = copy(integ.u)
        edit!(integ)
        expected = length(after) > length(before) ? vcat(u_before, UNEW) : u_before[[1, 3]]
        @test integ.u == expected
        active[] = after
        u_edit = copy(integ.u)
        @test length(u_edit) == length(after)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success

        fresh = solve(
            ODEProblem(f_active!, u_edit, (TG, TF), active), alg;
            reltol = 1.0e-10, abstol = 1.0e-12
        )
        @test integ.u ≈ fresh.u[end] rtol = 1.0e-7 atol = 1.0e-10
        @test integ.u ≈ exp(A[after, after] * (TF - TG)) * u_edit rtol = 1.0e-7 atol = 1.0e-10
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

@testset "FBDF direct state edit hook: $hook!" for (edit!, hook!, idxs, retained, added) in (
        (deleteat!, deleteat_non_user_cache!, [2, 4], [1, 3, 5], Float64[]),
        (addat!, addat_non_user_cache!, [6, 7], 1:5, [6.0, 7.0]),
    )
    dt = 1 / 64
    prob = ODEProblem(decay!, collect(1.0:5.0), (0.0, 1.0))
    # Keep the ForwardDiff chunk size valid across the state edits.
    integrator = init(prob, FBDF(autodiff = AutoForwardDiff(chunksize = 1)); dt, adaptive = false)
    step!(integrator)
    (; u, uprev, cache, fsalfirst, fsallast) = integrator
    expected = [u[retained]; added]
    uprev .= 2 .* u
    buffers = Base.IdSet()
    union!(buffers, (u, uprev, full_cache(integrator)..., fsalfirst, fsallast))
    delete!(buffers, nothing)
    for buffer in buffers
        edit!(buffer, idxs)
        if edit! === addat!
            buffer[idxs] .= buffer === uprev ? 2 .* added : added
        end
    end

    hook!(integrator, idxs)
    @test u == expected
    @test uprev == 2 .* expected
    n = length(expected)
    history = Iterators.flatten((cache.u_history, cache.u_corrector, cache.dense))
    @test all(buffer -> length(buffer) == n, buffers)
    @test all(buffer -> length(buffer) == n, history)
    (; nlsolver) = cache
    (; z, tmp, ztmp) = nlsolver
    (; ustep, k, atmp, dz, du1, weight, J, W) = nlsolver.cache
    @test all(buffer -> length(buffer) == n, (z, tmp, ztmp, ustep, k, atmp, dz, du1, weight))
    @test size(J) == (n, n)
    @test size(W) == (n, n)
    step!(integrator)
    @test integrator.u ≈ expected ./ (1 + dt)
end

half_decay!(du, u, p, t) = (du .= -u ./ 2; nothing)

@testset "FBDF split RHS state edit: $(edit!)" for edit! in (deleteat!, addat!, resize!)
    dt = 1 / 64
    prob = SplitODEProblem(half_decay!, half_decay!, [1.0, 2.0, 3.0], (0.0, 1.0))
    # Keep the ForwardDiff chunk size valid across the state edits.
    integrator = init(prob, FBDF(autodiff = AutoForwardDiff(chunksize = 1)); dt, adaptive = false)
    step!(integrator)
    u_before = copy(integrator.u)

    if edit! === deleteat!
        edit!(integrator, [2])
        expected = u_before[[1, 3]]
    else
        edit!(integrator, edit! === resize! ? 4 : [2])
        integrator.u[4] = UNEW
        expected = [u_before; UNEW]
    end

    @test integrator.u == expected
    step!(integrator)
    @test integrator.u ≈ expected ./ (1 + dt)
end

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

function repeated_edit_rhs!(du, u, p, t)
    fill!(du, 0)
    du[1] = sum(@view u[2:end])
    return nothing
end

@testset "FBDF repeated edits, time_filter=$time_filter" for time_filter in (false, true)
    dt = 1 / 64
    integrator = init(
        ODEProblem(repeated_edit_rhs!, [1.0, 2.0, 3.0, 4.0, 5.0], (0.0, 1.0)),
        FBDF(; time_filter); adaptive = false, dt
    )
    step!(integrator)
    expected = [1.0 + 14.0 * dt, 2.0, 3.0, 4.0, 5.0]
    @test integrator.u ≈ expected
    for (op, idxs, retained) in (
            (:delete, [2, 4], [1, 3, 5]), (:add, [2], [1, 2, 3]),
            (:delete, [3], [1, 2, 4]),
        )
        expected = expected[retained]
        if op === :add
            addat!(integrator, idxs)
            integrator.u[4] = 6.0
            push!(expected, 6.0)
        else
            deleteat!(integrator, idxs)
        end
        @test integrator.u ≈ expected rtol = 1.0e-10 atol = 1.0e-12
        @test integrator.cache.order == 1
        step!(integrator)
        expected[1] += sum(@view expected[2:end]) * dt
        @test integrator.u ≈ expected rtol = 1.0e-10 atol = 1.0e-12
    end

    switched = solve(
        ODEProblem(repeated_edit_rhs!, copy(integrator.u), (integrator.t, 1.0)), QNDF();
        reltol = 1.0e-10, abstol = 1.0e-12
    )
    expected[1] += sum(@view expected[2:end]) * (1.0 - integrator.t)
    solve!(integrator)
    @test integrator.sol.retcode == switched.retcode == ReturnCode.Success
    @test integrator.u ≈ expected rtol = 1.0e-10 atol = 1.0e-12
    @test switched.u[end] ≈ expected rtol = 1.0e-10 atol = 1.0e-12
end
