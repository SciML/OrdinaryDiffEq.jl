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
