using ADTypes: AutoForwardDiff
using ForwardDiff: Dual, partials, value
using LinearAlgebra: I, issuccess, ldiv!, lu!
using OrdinaryDiffEqCore: ODEIntegrator, batch_stats
import OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqRosenbrock: Rodas4, Rodas5P
using SciMLBase: ODEFunction, ODEProblem, ReturnCode, init, remake, solve, solve!
using Test

struct TestBatchLU
    fail_column::Int
    nfactor::Base.RefValue{Int}
end

function (::TestBatchLU)(::Val{:init}, W)
    n = size(W, 1)
    return [lu!(Matrix{eltype(W)}(I, n, n)) for _ in axes(W, 3)]
end

function (backend::TestBatchLU)(::Val{:factor}, factors, W, active, failed)
    backend.nfactor[] += 1
    for i in eachindex(active)
        active[i] || continue
        if backend.nfactor[] == 1 && i == backend.fail_column
            failed[i] = true
        else
            factors[i] = lu!(W[:, :, i]; check = false)
            failed[i] = !issuccess(factors[i])
        end
    end
    return nothing
end

function (::TestBatchLU)(::Val{:solve}, factors, dest, W, rhs, active, failed)
    for i in eachindex(active)
        x = @view dest[:, i]
        if active[i] && !failed[i]
            ldiv!(x, factors[i], @view(rhs[:, i]))
        else
            fill!(x, zero(eltype(x)))
        end
    end
    return nothing
end

function stiff_rhs!(du, u, rate, t)
    coefficient = rate + t
    du[1] = -coefficient * (u[1] - sin(t) + u[2] - cos(t)) + cos(t)
    du[2] = -2coefficient * (u[2] - cos(t)) - sin(t)
    return nothing
end

function stiff_tgrad!(dT, u, rate, t)
    coefficient = rate + t
    dT[1] = -(u[1] - sin(t) + u[2] - cos(t)) + coefficient * (cos(t) - sin(t)) - sin(t)
    dT[2] = -2 * (u[2] - cos(t)) - 2coefficient * sin(t) - cos(t)
    return nothing
end

function stiff_jac!(J, u, rate, t)
    coefficient = rate + t
    J[1, 1] = -coefficient
    J[1, 2] = -coefficient
    J[2, 1] = 0
    J[2, 2] = -2coefficient
    return nothing
end

function batch_stiff_rhs!(du, u, rates, t)
    for i in eachindex(rates)
        @views stiff_rhs!(du[:, i], u[:, i], rates[i], t.values[i])
    end
    return nothing
end

function batch_stiff_tgrad!(dT, u, rates, t)
    for i in eachindex(rates)
        @views stiff_tgrad!(dT[:, i], u[:, i], rates[i], t.values[i])
    end
    return nothing
end

function batch_stiff_jac!(J, u, rates, t)
    for i in eachindex(rates)
        @views stiff_jac!(J[:, :, i], u[:, i], rates[i], t.values[i])
    end
    return nothing
end

@testset "Independent physical clocks for batched Rodas5P" begin
    t0 = [0.0, 0.3, 0.32]
    tf = [0.8, 0.9, 0.3]
    dt = [0.07, 0.09, 0.005]
    rates = [3.0, 120.0, 15.0]
    u0 = [sin.(t0)' .+ 0.1; cos.(t0)' .- 0.05]
    rhs = ODEFunction(batch_stiff_rhs!; jac = batch_stiff_jac!, tgrad = batch_stiff_tgrad!)
    batch_problem = ODEProblem(rhs, u0, (t0, tf), rates)
    integral = @. (rates + (t0 + tf) / 2) * (tf - t0)
    fast_transient = 0.05 .* exp.(-2 .* integral)
    expected = [sin.(tf)' .+ 0.15 .* exp.(-integral)' .- fast_transient'; cos.(tf)' .- fast_transient']
    options = (; abstol = 1.0e-9, reltol = 1.0e-7)
    backend = TestBatchLU(0, Ref(0))
    observed = Any[]
    function observer(integrator, _accepted, _targets)
        push!(observed, integrator)
        return nothing
    end
    integrator = init(batch_problem, Rodas5P(; linsolve = backend); dt, observer, options...)
    result = solve!(integrator)
    stats = batch_stats(integrator)
    @test integrator isa ODEIntegrator && !isempty(observed) && all(x -> x === integrator, observed)
    @test result.retcode == ReturnCode.Success
    @test stats.retcode == fill(ReturnCode.Success, 3)
    @test last(result.t) == tf
    @test last(result.u) ≈ expected atol = 2.0e-7
    @test stats.naccept[1] != stats.naccept[2]
    @test stats.nreject[2] > 0
    @test result.stats.nsolve == 8 * backend.nfactor[]

    scalar_rhs = ODEFunction(stiff_rhs!; jac = stiff_jac!, tgrad = stiff_tgrad!)
    for i in eachindex(t0)
        prob = ODEProblem(scalar_rhs, u0[:, i], (t0[i], tf[i]), rates[i])
        reference = solve(prob, Rodas5P(); dt = copysign(dt[i], tf[i] - t0[i]), options...)
        @test last(result.u)[:, i] ≈ last(reference.u) atol = 2.0e-7
    end

    backend = TestBatchLU(3, Ref(0))
    retry_integrator = init(batch_problem, Rodas5P(; linsolve = backend); dt, options...)
    retried = solve!(retry_integrator)
    retry_stats = batch_stats(retry_integrator)
    @test retried.retcode == ReturnCode.Success
    @test retry_stats.retcode == fill(ReturnCode.Success, 3)
    @test last(retried.u) ≈ expected atol = 2.0e-7
    @test last(retried.u)[:, 1] == last(result.u)[:, 1]
    @test retry_stats.naccept[1] == stats.naccept[1]
    @test retry_stats.nreject[1] == stats.nreject[1]
    @test retry_stats.nreject[3] > stats.nreject[3]

    @test_throws ArgumentError init(batch_problem, Rodas5P(); dt)
    @test_throws "Rodas4 does not support independent time vectors" init(batch_problem, Rodas4())
    @test_throws ArgumentError solve(
        batch_problem, Rodas5P(; step_limiter! = (args...) -> nothing, linsolve = backend); dt
    )

    derivative_cases = (
        ("default", nothing, nothing, nothing),
        ("analytic Jacobian", batch_stiff_jac!, nothing, nothing),
        ("analytic time gradient", nothing, batch_stiff_tgrad!, nothing),
        ("chunk size 1", nothing, nothing, 1),
    )
    @testset "ForwardDiff with $label" for (label, jac, tgrad, chunksize) in derivative_cases
        state_chunk_sizes = Set{Int}()
        seeded_time = Ref(false)
        seeded_time_after_start = Ref(false)
        function traced_rhs!(du, u, p, t)
            if eltype(u) <: Dual && any(x -> any(!iszero, partials(x)), u)
                push!(state_chunk_sizes, length(partials(first(u))))
            end
            if eltype(t.values) <: Dual && any(x -> any(!iszero, partials(x)), t.values)
                seeded_time[] = true
                seeded_time_after_start[] |= value(first(t.values)) != first(t0)
            end
            return batch_stiff_rhs!(du, u, p, t)
        end

        prob = ODEProblem(ODEFunction(traced_rhs!; jac, tgrad), u0, (t0, tf), rates)
        linsolve = TestBatchLU(0, Ref(0))
        alg = isnothing(chunksize) ? Rodas5P(; linsolve) : Rodas5P(; linsolve, autodiff = AutoForwardDiff(; chunksize))
        integrator = init(prob, alg; dt, options...)
        @test integrator.cache isa OrdinaryDiffEqRosenbrock.RosenbrockCache
        sol = solve!(integrator)
        @test sol.retcode == ReturnCode.Success
        @test batch_stats(integrator).retcode == fill(ReturnCode.Success, 3)
        @test last(sol.t) == tf
        @test last(sol.u) ≈ expected atol = 2.0e-7
        @test isempty(state_chunk_sizes) == !isnothing(jac)
        @test seeded_time[] == isnothing(tgrad)
        @test seeded_time_after_start[] == isnothing(tgrad)
        if !isnothing(chunksize)
            @test state_chunk_sizes == Set([chunksize])
        end
    end
end

@testset "First RHS failure is isolated to the flagged lane" begin
    calls = Ref(0)
    function one_shot_rhs!(du, u, failed, t)
        fill!(du, 1)
        calls[] += 1
        if calls[] == 1
            failed[1] = true
            du[1, 1] = 0
        end
        return nothing
    end
    zero_derivative!(dest, u, p, t) = fill!(dest, 0)

    failed = falses(2)
    active = trues(2)
    u0 = [1.0 1.0]
    rhs = ODEFunction(one_shot_rhs!; jac = zero_derivative!, tgrad = zero_derivative!)
    prob = ODEProblem(rhs, u0, ([0.0, 0.0], [1.0, 1.0]), failed)
    integrator = init(
        prob, Rodas5P(; linsolve = TestBatchLU(0, Ref(0)));
        dt = 0.25, abstol = 1.0e-9, reltol = 1.0e-7, active, failed
    )
    @test active == [false, true]
    sol = solve!(integrator)
    stats = batch_stats(integrator)
    @test stats.retcode == [ReturnCode.InitialFailure, ReturnCode.Success]
    @test stats.naccept[1] == stats.nreject[1] == 0
    @test sol.retcode == ReturnCode.InitialFailure
    @test last(sol.t) == [0.0, 1.0]
    @test last(sol.u)[1, 1] == u0[1, 1]
    @test last(sol.u)[1, 2] ≈ u0[1, 2] + 1 atol = 2.0e-7
end

@testset "Block linear solver supplied through remake" begin
    function decay!(du, u, p, t)
        @. du = -u
        return nothing
    end

    base = Rodas5P()
    backend = TestBatchLU(0, Ref(0))
    alg = remake(base; linsolve = backend)
    @test alg.linsolve === backend
    @test alg.autodiff == base.autodiff
    @test alg.autodiff isa AutoForwardDiff

    prob = ODEProblem(decay!, [1.0 2.0; 3.0 4.0], ([0.0, 0.25], [1.0, 0.75]))
    integrator = init(prob, alg; abstol = 1.0e-9, reltol = 1.0e-7)
    @test integrator.cache isa OrdinaryDiffEqRosenbrock.RosenbrockCache
    sol = solve!(integrator)
    @test sol.retcode == ReturnCode.Success
    @test backend.nfactor[] > 0
    @test last(sol.u) ≈ prob.u0 .* exp.([-1.0 -0.5]) atol = 2.0e-7
end

@testset "Matrix state with a scalar clock" begin
    function scalar_clock_rhs!(du, u, p, t::Real)
        @. du = t - u
        return nothing
    end

    u0 = [1.0 2.0; 3.0 4.0]
    prob = ODEProblem(scalar_clock_rhs!, u0, (0.0, 0.5))
    sol = solve(prob, Rodas5P(); abstol = 1.0e-9, reltol = 1.0e-7, save_everystep = false)
    @test sol.retcode == ReturnCode.Success
    @test sol.t == [0.0, 0.5]
    @test last(sol.u) ≈ (u0 .+ 1) .* exp(-0.5) .- 0.5 atol = 2.0e-7
end

@testset "Clipped endpoints for batched Rodas5P" begin
    t0 = [-1.0, 1.0]
    tf = [0.1, -0.1]
    zero_derivative!(dest, u, p, t) = fill!(dest, 0)

    @testset "Out-of-interval value: $outside" for outside in (nothing, 1.8e-6)
        function bounded_rhs!(du, u, p, t)
            for j in eachindex(t.values)
                lo, hi = minmax(t0[j], tf[j])
                inside = lo <= t.values[j] <= hi
                inside || outside !== nothing || error("RHS time $(t.values[j]) outside [$lo, $hi]")
                du[1, j] = inside ? 0.0 : outside
            end
            return nothing
        end

        rhs = ODEFunction(bounded_rhs!; jac = zero_derivative!, tgrad = zero_derivative!)
        prob = ODEProblem(rhs, zeros(1, 2), (t0, tf), nothing)
        observed = Ref{ODEIntegrator}()
        function observer(integrator, _accepted, _targets)
            observed[] = integrator
            return nothing
        end
        sol = solve(
            prob, Rodas5P(; linsolve = TestBatchLU(0, Ref(0)));
            dt = 1.1, abstol = 1.0e-6, reltol = 0.0, observer
        )
        @test sol.retcode == ReturnCode.Success
        @test isassigned(observed) && batch_stats(observed[]).retcode == fill(ReturnCode.Success, 2)
        @test last(sol.t) == tf
        @test last(sol.u) == zeros(1, 2)
    end
end
