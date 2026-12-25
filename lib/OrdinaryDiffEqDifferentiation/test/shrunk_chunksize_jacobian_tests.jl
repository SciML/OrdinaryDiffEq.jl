using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqRosenbrock, SciMLBase, ADTypes, Test
import OrdinaryDiffEqDifferentiation as ODD

# The configured chunk (4) is larger than the state (2).
f!(du, u, p, t) = (du[1] = u[1] * u[2]; du[2] = -u[2]^2; nothing)
prob = ODEProblem{true, SciMLBase.FullSpecialize}(f!, [1.0, 0.5], (0.0, 1.0))
integ = init(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4)))
c = integ.cache

J = zeros(2, 2)
ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
@test J ≈ [0.5 1.0; 0.0 -1.0]

# `juliac --trim` needs both `evaluate_jacobian!` calls to be statically dispatched.
args = (ODD.unwrap_alg(integ, true), integ, J, c.uf, integ.u, c.du1, c.jac_config)
ci, _ = only(code_typed(ODD._jacobian!, typeof.(args)))
is_static(st) = Meta.isexpr(st, :invoke) && occursin("evaluate_jacobian!", string(st))
@test count(is_static, ci.code) == 2

@testset "RHS counts with an oversized chunk" begin
    for n in (2, 4)
        calls = Ref(0)
        function counted!(du, u, p, t)
            calls[] += 1
            du .= -u .^ 2
            return nothing
        end
        prob = ODEProblem(counted!, ones(n), (0.0, 1.0))
        cb = DiscreteCallback(
            (u, t, integrator) -> t == 0.5 && length(u) == 4,
            integrator -> deleteat!(integrator, 3:4)
        )
        sol = solve(
            prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4));
            callback = cb, tstops = [0.5]
        )
        @test SciMLBase.successful_retcode(sol)
        @test length(sol.u[end]) == 2
        @test sol.stats.nf == calls[]
    end
end
