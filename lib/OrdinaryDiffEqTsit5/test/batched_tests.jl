using OrdinaryDiffEqTsit5: Tsit5
using OrdinaryDiffEqCore: solve_batched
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
