using LinearAlgebra: I
using OrdinaryDiffEqTsit5: Tsit5
using OrdinaryDiffEqCore: BatchTime, ODEIntegrator, batch_stats, get_EEst, set_EEst!
using SciMLBase: ODEFunction, ODEProblem, ReturnCode, init, solve, solve!, step!
using Test

function rhs!(du, u, rate, t)
    du .= transpose(rate) .* u .+ cos.(t)
    return nothing
end

function run_batch(rates, initial, final)
    n = length(rates)
    grids = [Float64[] for _ in rates]
    function observe(integrator, accepted, targets)
        for j in findall(accepted)
            push!(grids[j], integrator.t.values[j])
        end
        return
    end
    prob = ODEProblem(rhs!, ones(2, n), (initial, final), rates)
    integrator = init(
        prob, Tsit5(); dt = 0.1, abstol = 1.0e-8, reltol = 1.0e-5,
        observer = observe, save_everystep = false
    )
    sol = solve!(integrator)
    return sol, batch_stats(integrator), grids
end

@testset "Each column controls its own clock" begin
    sol, stats, grids = run_batch([-1.0, -200.0, -1.0, -1.0], [0.0, 0.0, 0.5, 1.0], [1.0, 1.0, 0.5, 0.0])
    easy, _, easygrids = run_batch([-1.0], [0.0], [1.0])
    @test sol.retcode == ReturnCode.Success
    @test sol.stats.nf > 0
    @test stats.retcode == fill(ReturnCode.Success, 4)
    @test stats.nreject[2] > 0
    @test stats.naccept[2] > stats.naccept[1]
    @test grids[1] == only(easygrids)
    @test sol.u[end][:, 1] == easy.u[end][:, 1]
    @test isempty(grids[3])
    @test issorted(grids[4]; rev = true)
    @test sol.t[end] == [1.0, 1.0, 0.5, 0.0]
end

@testset "Reject nonidentity mass matrix before evaluating the RHS" begin
    calls = Ref(0)
    function counted_rhs!(du, u, p, t)
        calls[] += 1
        fill!(du, 1)
        return nothing
    end

    f = ODEFunction(counted_rhs!; mass_matrix = 2I)
    prob = ODEProblem(f, zeros(1, 1), ([0.0], [1.0]))
    @test_throws ArgumentError("Vector-time stepping requires a plain ODE with an identity mass matrix.") init(prob, Tsit5())
    @test calls[] == 0
end

@testset "Clipped endpoints for batched Tsit5" begin
    t0 = [-1.0, 1.0]
    tf = [0.1, -0.1]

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

        prob = ODEProblem(bounded_rhs!, zeros(1, 2), (t0, tf))
        sol = solve(
            prob, Tsit5(); dt = 1.1, abstol = 1.0e-6, reltol = 0.0, save_everystep = false
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == tf
        @test sol.u[end] == zeros(1, 2)
    end
end

@testset "Batch clocks and masks" begin
    function unit_rhs!(du, u, p, t)
        fill!(du, 1)
        return nothing
    end

    @testset "Inactive clocks with final time $short_stop" for short_stop in (0.03, 0.0)
        function bounded_rhs!(du, u, final, t)
            all((0 .<= t.values) .& (t.values .<= final)) ||
                error("RHS times $(t.values) outside column intervals ending at $final")
            return unit_rhs!(du, u, final, t)
        end

        tf = [short_stop, 1.0]
        prob = ODEProblem(bounded_rhs!, zeros(1, 2), (zeros(2), tf), tf)
        sol = solve(prob, Tsit5(); dt = 0.05, save_everystep = false)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == tf
        @test isapprox(vec(sol.u[end]), tf; atol = 8eps(Float64), rtol = 0)
    end

    @testset "Range clocks" begin
        t0 = range(0.0, 0.2; length = 3)
        tf = range(0.3, 0.5; length = 3)
        prob = ODEProblem(unit_rhs!, zeros(1, 3), (t0, tf))
        sol = solve(prob, Tsit5(); save_everystep = false)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == tf
        @test isapprox(vec(sol.u[end]), tf .- t0; atol = 8eps(Float64), rtol = 0)
    end

    @testset "Range targets" begin
        tf = range(0.3, 0.4; length = 2)
        accepted_times = Float64[]
        intermediate = 0.125
        function observe(integrator, accepted, targets)
            accepted[1] || return nothing
            push!(accepted_times, integrator.t.values[1])
            targets[1] = last(accepted_times) < intermediate ? intermediate : tf[1]
            return nothing
        end

        prob = ODEProblem(unit_rhs!, zeros(1, 2), (range(0.0, 0.0; length = 2), tf))
        sol = solve(prob, Tsit5(); dt = 0.05, observer = observe, save_everystep = false)
        @test intermediate in accepted_times
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == tf
        @test isapprox(vec(sol.u[end]), tf; atol = 8eps(Float64), rtol = 0)
    end

    @testset "Integer endpoints take fractional observer targets" begin
        accepted_times = Float64[]
        function observe(integrator, accepted, targets)
            accepted[1] || return nothing
            push!(accepted_times, integrator.t.values[1])
            targets[1] = last(accepted_times) < 0.5 ? 0.5 : 1
            return nothing
        end

        prob = ODEProblem(unit_rhs!, zeros(1, 1), ([0], [1]))
        sol = solve(prob, Tsit5(); dt = 0.25, observer = observe, save_everystep = false)
        @test 0.5 in accepted_times
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == [1.0]
        @test isapprox(sol.u[end][1], 1; atol = 8eps(Float64), rtol = 0)
    end

    @testset "Targets stay inside each remaining interval" begin
        t0, tf = [0.0, 1.0], [1.0, 0.0]
        rhs_times = Vector{Float64}[]
        function record_rhs!(du, u, p, t)
            push!(rhs_times, copy(t.values))
            return unit_rhs!(du, u, p, t)
        end
        prob = ODEProblem(record_rhs!, zeros(1, 2), (t0, tf))
        message = ArgumentError("Active batch targets must advance toward the final time without passing it.")

        for targets in ([2.0, 0.0], [1.0, -1.0], [0.0, 0.0], [1.0, NaN])
            empty!(rhs_times)
            @test_throws message init(prob, Tsit5(); targets)
            @test isempty(rhs_times)
        end

        empty!(rhs_times)
        function observe(integrator, accepted, targets)
            targets[2] = -1.0
            return nothing
        end
        @test_throws message solve(prob, Tsit5(); dt = 0.25, observer = observe)
        @test !isempty(rhs_times)
        @test all(times -> all(0 .<= times .<= 1), rhs_times)
    end

    @testset "Initial RHS failure is isolated to the flagged lane" begin
        function guarded_rhs!(du, u, failed, t)
            unit_rhs!(du, u, failed, t)
            failed[1] |= iszero(t.values[1])
            failed[3] |= iszero(t.values[3])
            failed[1] && (du[1, 1] = 0)
            return nothing
        end

        failed = falses(3)
        active = trues(3)
        t0 = zeros(3)
        u0 = [2.0 3.0 4.0]
        prob = ODEProblem(guarded_rhs!, u0, (t0, [1.0, 1.0, 0.0]), failed)
        integrator = init(prob, Tsit5(); dt = 0.25, dtmin = 0.01, active, failed)
        @test active == [false, true, false]
        sol = solve!(integrator)
        stats = batch_stats(integrator)
        @test stats.retcode == [ReturnCode.InitialFailure, ReturnCode.Success, ReturnCode.Success]
        @test stats.naccept[1] == stats.nreject[1] == 0
        @test sol.retcode == ReturnCode.InitialFailure
        @test sol.t[end] == [0.0, 1.0, 0.0]
        @test sol.u[end][1] == u0[1]
        @test sol.u[end][2] ≈ u0[2] + 1
        @test sol.u[end][3] == u0[3]
    end

    @testset "Snapshots and input validation" begin
        t0, tf = [0, 0], [0, 1]
        prob = ODEProblem(unit_rhs!, zeros(1, 2), (t0, tf); dt = [0.1, 0.2])
        sol = solve(prob, Tsit5(); save_everystep = true)
        @test length(sol.t) > 2
        @test first(sol.t) == t0
        @test last(sol.t) == tf
        @test all(ts -> iszero(ts[1]), sol.t)
        @test all(isapprox(u, transpose(ts)) for (u, ts) in zip(sol.u, sol.t))
        @test sol.stats.naccept == length(sol.t) - 1
        @test solve(prob, Tsit5(); save_everystep = true, save_end = false).t == sol.t[1:(end - 1)]
        @test_throws ArgumentError sol(0.25)
        @test_throws DimensionMismatch init(prob, Tsit5(); dt = [0.1])
        @test_throws DimensionMismatch init(ODEProblem(unit_rhs!, zeros(1, 2), ([0.0], [1.0])), Tsit5())
        integrator = init(prob, Tsit5())
        @test length(collect(integrator)) == sol.stats.naccept
        @test integrator.sol.retcode == ReturnCode.Success
    end

    @testset "Error estimates retain the state precision" begin
        prob = ODEProblem(unit_rhs!, zeros(1, 2), (Float32[0, 0], Float32[1, 1]))
        integrator = init(prob, Tsit5())
        errors = [nextfloat(1.0), 1.0]
        set_EEst!(integrator, errors)
        @test get_EEst(integrator) == errors
    end

    @testset "Initialize and step an ODEIntegrator with vector dt" begin
        t0 = [0.0, 1.0]
        tf = [0.25, 0.5]
        steps = [0.0625, 0.125]
        signed_steps = [0.0625, -0.125]
        u0 = zeros(1, 2)
        observed = Ref(false)
        function observe(integrator, accepted, targets)
            observed[] && return nothing
            observed[] = true
            @test integrator isa ODEIntegrator
            @test integrator.cache !== nothing
            @test integrator.t isa BatchTime
            @test integrator.dt isa BatchTime
            @test integrator.tprev isa BatchTime
            @test all(accepted)
            @test integrator.tprev.values == t0
            @test integrator.dt.values == signed_steps
            @test integrator.t.values == t0 .+ signed_steps
            return nothing
        end

        prob = ODEProblem(unit_rhs!, u0, (t0, tf))
        integrator = init(prob, Tsit5(); dt = steps, observer = observe, save_everystep = false)
        @test integrator isa ODEIntegrator
        @test integrator.u == u0
        @test integrator.t.values == t0
        @test integrator.dt.values == signed_steps
        @test integrator.sol.t == [t0]
        @test integrator.sol.u == [u0]
        @test batch_stats(integrator).naccept == [0, 0]
        @test !observed[]

        step!(integrator)
        @test observed[]
        @test integrator.t.values == t0 .+ signed_steps
        @test vec(integrator.u) ≈ signed_steps
        @test batch_stats(integrator).naccept == [1, 1]

        sol = solve!(integrator)
        @test sol.retcode == ReturnCode.Success
        @test sol.t == [t0, tf]
        @test sol.u[1] == zeros(1, 2)
        @test vec(sol.u[end]) ≈ tf .- t0
    end

    @testset "Independent mask types" begin
        active = trues(2)
        failed = fill(false, 2)
        observed = Ref(false)
        function observe(integrator, accepted, targets)
            @test integrator.controller_cache.lanes.active === active
            @test integrator.controller_cache.lanes.failed === failed
            observed[] = true
            return nothing
        end

        tf = [0.3, 0.4]
        prob = ODEProblem(unit_rhs!, zeros(1, 2), (zeros(2), tf))
        sol = solve(prob, Tsit5(); dt = 0.05, active, failed, observer = observe, save_everystep = false)
        @test observed[]
        @test sol.retcode == ReturnCode.Success
        @test !any(active)
    end
end

@testset "Trait inference for supports_vector_time" begin
    using OrdinaryDiffEqCore: supports_vector_time
    using OrdinaryDiffEqBDF: FBDF, QNDF
    using OrdinaryDiffEqFIRK: RadauIIA5
    using OrdinaryDiffEqRosenbrock: Rodas5P, Rosenbrock23
    using OrdinaryDiffEqTsit5: AutoTsit5

    @test supports_vector_time(Tsit5())
    @test supports_vector_time(Rodas5P())
    @test supports_vector_time(Rosenbrock23())
    @test !supports_vector_time(FBDF())
    @test !supports_vector_time(QNDF())
    @test !supports_vector_time(RadauIIA5())
    @test !supports_vector_time(AutoTsit5(Rosenbrock23()))
end
