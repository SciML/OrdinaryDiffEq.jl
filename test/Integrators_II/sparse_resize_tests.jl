using OrdinaryDiffEqRosenbrock: Rodas5P
using SciMLBase: ODEFunction, ODEProblem, DiscreteCallback, ReturnCode, solve
using SparseArrays: spdiagm
using Test

@testset "callback resizing with a sparse analytic Jacobian" begin
    rhs!(du, u, p, t) = (du .= -u; nothing)
    function jac!(J, u, p, t)
        for i in eachindex(u)
            J[i, i] = -1.0
        end
        return nothing
    end
    for (n, m) in ((2, 3), (3, 2))
        f = ODEFunction(rhs!; jac = jac!, jac_prototype = spdiagm(fill(-1.0, n)))
        prob = ODEProblem(f, ones(n), (0.0, 0.25))
        function affect!(integrator)
            resize!(integrator, m)
            if m > n
                integrator.u[(n + 1):m] .= 1.0
            end
            return nothing
        end
        callback = DiscreteCallback((u, t, integrator) -> t == 0.125, affect!)
        sol = solve(prob, Rodas5P(); callback, tstops = [0.125], reltol = 1.0e-8, abstol = 1.0e-10)
        expected = [fill(exp(-0.25), min(n, m)); fill(exp(-0.125), max(0, m - n))]
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] ≈ expected rtol = 1.0e-6
    end
end
