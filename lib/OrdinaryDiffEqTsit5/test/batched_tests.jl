using OrdinaryDiffEqTsit5: Tsit5
using OrdinaryDiffEqCore: BatchTime, ODEIntegrator, solve_batched
using SciMLBase: ODEFunction, ReturnCode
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
    result = solve_batched(
        ODEFunction(rhs!), Tsit5(), ones(2, n), rates, initial, final;
        dt = 0.1, abstol = 1.0e-8, reltol = 1.0e-5, observer = observe
    )
    return result, grids
end

@testset "Each column controls its own clock" begin
    sol, grids = run_batch([-1.0, -200.0, -1.0, -1.0], [0.0, 0.0, 0.5, 1.0], [1.0, 1.0, 0.5, 0.0])
    easy, easygrids = run_batch([-1.0], [0.0], [1.0])
    @test sol.retcode == fill(ReturnCode.Success, 4)
    @test sol.nreject[2] > 0
    @test sol.naccept[2] > sol.naccept[1]
    @test grids[1] == only(easygrids)
    @test sol.u[:, 1] == easy.u[:, 1]
    @test isempty(grids[3])
    @test issorted(grids[4]; rev = true)
    @test sol.t == [1.0, 1.0, 0.5, 0.0]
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

        sol = solve_batched(
            ODEFunction(bounded_rhs!), Tsit5(), zeros(1, 2), nothing, t0, tf;
            dt = 1.1, abstol = 1.0e-6, reltol = 0.0
        )
        @test sol.retcode == fill(ReturnCode.Success, 2)
        @test sol.t == tf
        @test sol.u == zeros(1, 2)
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
        sol = solve_batched(ODEFunction(bounded_rhs!), Tsit5(), zeros(1, 2), tf, zeros(2), tf; dt = 0.05)
        @test sol.retcode == fill(ReturnCode.Success, 2)
        @test sol.t == tf
        @test isapprox(vec(sol.u), tf; atol = 8eps(Float64), rtol = 0)
    end

    @testset "Range clocks" begin
        t0 = range(0.0, 0.2; length = 3)
        tf = [0.3, 0.4, 0.5]
        sol = solve_batched(ODEFunction(unit_rhs!), Tsit5(), zeros(1, 3), nothing, t0, tf)
        @test sol.retcode == fill(ReturnCode.Success, 3)
        @test sol.t == tf
        @test isapprox(vec(sol.u), tf .- t0; atol = 8eps(Float64), rtol = 0)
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

        sol = solve_batched(
            ODEFunction(unit_rhs!), Tsit5(), zeros(1, 2), nothing, zeros(2), tf;
            dt = 0.05, observer = observe
        )
        @test intermediate in accepted_times
        @test sol.retcode == fill(ReturnCode.Success, 2)
        @test sol.t == tf
        @test isapprox(vec(sol.u), tf; atol = 8eps(Float64), rtol = 0)
    end

    @testset "Batched observer receives an ODEIntegrator" begin
        t0 = [0.0, 1.0]
        steps = [0.0625, 0.125]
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
            @test integrator.dt.values == steps
            @test integrator.t.values == t0 .+ steps
            return nothing
        end

        tf = [0.25, 1.5]
        sol = solve_batched(
            ODEFunction(unit_rhs!), Tsit5(), zeros(1, 2), nothing, t0, tf;
            dt = steps, observer = observe
        )
        @test observed[]
        @test sol.retcode == fill(ReturnCode.Success, 2)
        @test sol.t == tf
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
        sol = solve_batched(
            ODEFunction(unit_rhs!), Tsit5(), zeros(1, 2), nothing, zeros(2), tf;
            dt = 0.05, active, failed, observer = observe
        )
        @test observed[]
        @test sol.retcode == fill(ReturnCode.Success, 2)
        @test !any(active)
    end
end
