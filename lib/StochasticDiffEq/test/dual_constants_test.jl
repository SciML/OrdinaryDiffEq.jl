using StochasticDiffEq, SciMLBase, DiffEqBase, Test
using ForwardDiff: ForwardDiff, Dual
using Random: Xoshiro

# Tolerances and `delta` are constants of the integration, not states: with dual states
# they are plain numbers.
lv(u, p, t) = [p[1] * u[1] - p[2] * u[1] * u[2], -p[3] * u[2] + p[4] * u[1] * u[2]]
lv!(du, u, p, t) = (du .= lv(u, p, t); nothing)
noise(u, p, t) = 0.01 .* u
noise!(du, u, p, t) = (du .= noise(u, p, t); nothing)

inner_function(x) = x
outer_function(x) = x
const InnerTag = typeof(ForwardDiff.Tag(inner_function, Float64))
const OuterTag = typeof(ForwardDiff.Tag(outer_function, Dual{InnerTag, Float64, 1}))

dual_states = (
    "dual" => [Dual{InnerTag}(1.0, 1.0, 0.0), Dual{InnerTag}(1.0, 0.0, 1.0)],
    "nested dual" => [
        Dual{OuterTag}(Dual{InnerTag}(1.0, 1.0), Dual{InnerTag}(0.5, 0.0)),
        Dual{OuterTag}(Dual{InnerTag}(1.0, 0.0), Dual{InnerTag}(0.0, 0.5)),
    ],
)

@testset "Constants of $name SDE solves: $alg, iip=$iip" for (name, u0) in dual_states,
        alg in (SOSRI(), SRIW1(), SRA1()), iip in (true, false)

    p = [2.2, 1.0, 2.0, 0.4]
    prob = SDEProblem{iip}(iip ? lv! : lv, iip ? noise! : noise, u0, (0.0, 1.0), p)

    integrator = init(prob, alg; rng = Xoshiro(1))
    @test integrator.opts.abstol isa Float64
    @test integrator.opts.reltol isa Float64
    @test integrator.opts.delta isa Float64
    @test integrator.opts.delta == (alg isa SRIW1 ? 1 / 6 : 1.0)

    # user-supplied dual tolerances are stripped as well
    tol = Dual{InnerTag}(1.0e-3, 1.0, 1.0)
    integrator = init(prob, alg; abstol = tol, reltol = tol, rng = Xoshiro(1))
    @test integrator.opts.abstol === 1.0e-3
    @test integrator.opts.reltol === 1.0e-3
    # and so is a user-supplied dual `delta`
    integrator = init(prob, alg; delta = Dual{InnerTag}(0.5, 1.0, 1.0), rng = Xoshiro(1))
    @test integrator.opts.delta === 0.5
    # the norm is evaluated on the states of the sensitivity system
    @test integrator.opts.internalnorm isa DiffEqBase.StepControlNorm

    sol = solve(prob, alg; rng = Xoshiro(1))
    @test SciMLBase.successful_retcode(sol)
    @test eltype(sol.u[end]) === eltype(u0)
end
