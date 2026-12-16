# `RODESolution` stores floats and pointers inline, which Enzyme rejects as the return type
# of the `solve_up` rule before Julia 1.12 unless the solution is returned boxed.
using DiffEqBase, StochasticDiffEq, SciMLSensitivity, Test
using Enzyme: Enzyme
using ForwardDiff: ForwardDiff

f!(du, u, p, t) = (du[1] = p[1] * u[1]; nothing)
g!(du, u, p, t) = (du[1] = p[2] * u[1]; nothing)
sde_solve(p) = solve(
    SDEProblem(f!, g!, [1.0], (0.0, 1.0), p), EM(); dt = 0.5, seed = UInt64(1)
)
loss(p) = sum(Array(sde_solve(p)))
p0 = [1.0, 0.1]

g = Enzyme.gradient(Enzyme.set_runtime_activity(Enzyme.Reverse), loss, p0)[1]
@test g ≈ ForwardDiff.gradient(loss, p0) rtol = 1.0e-10

# Outside of Enzyme the solve stays inferred.
prob = SDEProblem(f!, g!, [1.0], (0.0, 1.0), p0)
sde_resolve(prob) = solve(prob, EM(); dt = 0.5)
@test isconcretetype(Core.Compiler.return_type(sde_resolve, Tuple{typeof(prob)}))
