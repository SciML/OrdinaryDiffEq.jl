using OrdinaryDiffEq, OrdinaryDiffEqCore, Test, LinearAlgebra
import ODEProblemLibrary: prob_ode_linear, prob_ode_2Dlinear
using DiffEqDevTools, ADTypes
using OrdinaryDiffEqAdamsBashforthMoulton, OrdinaryDiffEqExplicitRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqFIRK
using OrdinaryDiffEqLowOrderRK
using OrdinaryDiffEqBDF: QNDF, FBDF
using OrdinaryDiffEqDifferentiation: calc_J
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using OrdinaryDiffEqSDIRK: TRBDF2
using LinearSolve: KrylovJL_GMRES
using NonlinearSolve: NewtonRaphson
import OrdinaryDiffEqExplicitTableaus
using OrdinaryDiffEqCore: CompositeAlgorithm

prob = prob_ode_2Dlinear
choice_function(integrator) = (Int(integrator.t < 0.5) + 1)
alg_double = CompositeAlgorithm((Tsit5(), Tsit5()), choice_function)
alg_double2 = CompositeAlgorithm((Vern6(), Vern6()), choice_function)
alg_switch = CompositeAlgorithm((Tsit5(), Vern7()), choice_function)

@time sol1 = solve(prob_ode_linear, alg_double)
@time sol2 = solve(prob_ode_linear, Tsit5())
@test sol1.t == sol2.t
@test sol1(0.8) == sol2(0.8)

alg_double_erk = CompositeAlgorithm((ExplicitRK(), ExplicitRK()), choice_function)
@time sol1 = solve(prob_ode_linear, alg_double_erk)
@time sol2 = solve(prob_ode_linear, ExplicitRK())
@test sol1.t == sol2.t
@test sol1(0.8) == sol2(0.8)

integrator1 = init(prob, alg_double2)
integrator2 = init(prob, Vern6())
solve!(integrator1)
solve!(integrator2)

@test integrator1.sol.t == integrator2.sol.t

sol = solve(prob, alg_switch)
@inferred SciMLBase.__init(prob, alg_switch)
v = @inferred OrdinaryDiffEqCore.ode_interpolant(
    1.0, integrator1, integrator1.opts.save_idxs,
    Val{0}
)
@inferred OrdinaryDiffEqCore.ode_interpolant!(
    v, 1.0, integrator1, integrator1.opts.save_idxs,
    Val{0}
)
v = @inferred OrdinaryDiffEqCore.ode_extrapolant(
    1.0, integrator1, integrator1.opts.save_idxs,
    Val{0}
)
@inferred OrdinaryDiffEqCore.ode_extrapolant!(
    v, 1.0, integrator1, integrator1.opts.save_idxs,
    Val{0}
)

@testset "Mixed adaptivity" begin
    reverse_choice(integrator) = (Int(integrator.t > 0.5) + 1)
    alg_mixed = CompositeAlgorithm((Tsit5(), ABM54()), choice_function)
    alg_mixed_r = CompositeAlgorithm((ABM54(), Tsit5()), reverse_choice)
    alg_mixed2 = CompositeAlgorithm((Tsit5(), ABM54()), reverse_choice)

    @test_throws ArgumentError solve(prob_ode_linear, alg_mixed)
    sol2 = solve(prob_ode_linear, Tsit5())
    sol3 = solve(prob_ode_linear, alg_mixed; dt = 0.05, adaptive = false)
    sol4 = solve(prob_ode_linear, alg_mixed_r; dt = 0.05, adaptive = false)
    sol5 = solve(prob_ode_linear, alg_mixed2; dt = 0.05, adaptive = false)
    @test sol3.t == sol4.t && sol3.u == sol4.u
    @test sol3(0.8) ≈ sol2(0.8) atol = 1.0e-4
    @test sol5(0.8) ≈ sol2(0.8) atol = 1.0e-4
end

condition(u, t, integrator) = t == 192.0
function affect!(integrator)
    integrator.u[1] += 14000
    integrator.u[2] += 14000
    return
end
A = [
    -0.027671669470584172 -0.0 -0.0 -0.0 -0.0 -0.0;
    -0.0 -0.05540281553537378 -0.0 -0.0 -0.0 -0.0;
    0.011534597161021629 0.011933539591245327 -0.24891886153387743 0.023054812171672122 0.0 0.0;
    0.0 0.0 0.17011732278405356 -0.023054812171672122 0.0 0.0;
    0.01613707230956254 0.04346927594412846 0.03148193084515083 0.0 -1.5621055510998967e9 7.293040577236404;
    0.0 0.0 0.0 0.0 1.559509231932001e9 -7.293040577236404
]
prob = ODEProblem(
    (du, u, p, t) -> mul!(du, A, u), zeros(6), (0.0, 1000), tstops = [192],
    callback = DiscreteCallback(condition, affect!)
);
sol = solve(prob, alg = AutoVern7(Rodas5()))
@test sol.t[end] == 1000.0

sol = solve(
    prob,
    alg = OrdinaryDiffEqCore.AutoAlgSwitch(ExplicitRK(OrdinaryDiffEqExplicitTableaus.Verner7()), Rodas5())
)
@test sol.t[end] == 1000.0

prob = remake(prob_ode_2Dlinear, u0 = rand(ComplexF64, 2, 2))
sol = solve(prob, AutoTsit5(Rosenbrock23(autodiff = AutoFiniteDiff()))) # Complex and AD don't mix
@test sol.retcode == ReturnCode.Success

# https://github.com/SciML/ModelingToolkit.jl/issues/3043
function rober(du, u, p, t)
    y₁, y₂, y₃ = u
    k₁, k₂, k₃ = p
    du[1] = -k₁ * y₁ + k₃ * y₂ * y₃
    du[2] = k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2
    du[3] = y₁ + y₂ + y₃ - 1
    return nothing
end
M = [
    1.0 0 0
    0 1.0 0
    0 0 0
]
f = ODEFunction(rober, mass_matrix = M)
prob_mm = ODEProblem(f, [1.0, 0.0, 0.0], (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4))
cb = DiscreteCallback(
    (u, t, integrator) -> true, (integrator) -> derivative_discontinuity!(integrator, true)
)
sol = solve(prob_mm, DefaultODEAlgorithm(), callback = cb)

@testset "AutoSwitch composite with a FIRK stiff member (#4364)" begin
    function rober_stiff!(du, u, p, t)
        y1, y2, y3 = u
        du[1] = -0.04 * y1 + 1.0e4 * y2 * y3
        du[2] = 0.04 * y1 - 1.0e4 * y2 * y3 - 3.0e7 * y2^2
        du[3] = 3.0e7 * y2^2
        return nothing
    end
    prob_stiff = ODEProblem(rober_stiff!, [1.0, 0.0, 0.0], (0.0, 1.0e5))

    for alg in (
            AutoVern7(RadauIIA3(autodiff = AutoFiniteDiff()); stiffalgfirst = true),
            AutoVern7(RadauIIA5(autodiff = AutoFiniteDiff()); stiffalgfirst = true),
            AutoTsit5(RadauIIA5(autodiff = AutoFiniteDiff()); stiffalgfirst = true),
        )
        sol = solve(prob_stiff, alg)
        @test sol.retcode == ReturnCode.Success
    end

    integ = init(prob_stiff, AutoTsit5(RadauIIA5(autodiff = AutoFiniteDiff()); stiffalgfirst = true))
    @test @inferred(OrdinaryDiffEqCore.current_newton_iter(integ.cache)) isa Int
end

@testset "CompositeAlgorithm with 3+ algorithms (#4648)" begin
    n = 3
    choice3(integrator) = mod(integrator.iter, n) + 1
    alg3 = CompositeAlgorithm((Tsit5(), Vern7(), BS3()), choice3)
    sol3 = solve(prob_ode_linear, alg3)
    @test sort(unique(sol3.alg_choice)) == [1, 2, 3]
    @test sol3.retcode == ReturnCode.Success
end

@testset "QNDF inside a CompositeAlgorithm (#4953)" begin
    f(u, p, t) = -1000 .* (u .- 0.5)
    f!(du, u, p, t) = (du .= -1000 .* (u .- 0.5); nothing)
    for prob in (ODEProblem(f!, [1.0], (0.0, 1.0)), ODEProblem(f, [1.0], (0.0, 1.0)))
        sol = solve(prob, AutoTsit5(QNDF()))
        @test sol.retcode == ReturnCode.Success
        @test 2 in sol.alg_choice
        @test all(i -> abs(sol.u[i][1] - (0.5 + 0.5exp(-1000 * sol.t[i]))) < 1.0e-2, eachindex(sol.t))
    end

    vdp!(du, u, p, t) = (du[1] = u[2]; du[2] = p * ((1 - u[1]^2) * u[2] - u[1]); nothing)
    vdp(u, p, t) = [u[2], p * ((1 - u[1]^2) * u[2] - u[1])]
    vdp_iip = ODEProblem(vdp!, [2.0, 0.0], (0.0, 6.3), 1.0e3)
    vdp_oop = ODEProblem(vdp, [2.0, 0.0], (0.0, 6.3), 1.0e3)
    ref = solve(vdp_iip, Rodas5P(); reltol = 1.0e-12, abstol = 1.0e-14).u[end]
    for prob in (vdp_iip, vdp_oop)
        sol = solve(prob, AutoTsit5(QNDF()); reltol = 1.0e-6, abstol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test count(i -> sol.alg_choice[i] != sol.alg_choice[i - 1], 2:length(sol.alg_choice)) > 5
        @test norm(sol.u[end] - ref) / norm(ref) < 1.0e-3
    end

    sol1 = solve(vdp_iip, CompositeAlgorithm((FBDF(), Tsit5()), integrator -> 1))
    sol2 = solve(vdp_iip, FBDF())
    @test sol1.t == sol2.t
    @test sol1.u == sol2.u
end

@testset "Out-of-place Rosenbrock member before an explicit one (#4951)" begin
    prob = ODEProblem((u, p, t) -> -1000 .* (u .- cos(t)), [1.0], (0.0, 1.0))
    a = 1.0e6 / (1.0e6 + 1)
    exact = (1 - a) * exp(-1000) + a * cos(1.0) + a / 1000 * sin(1.0)
    fd = Rosenbrock23(autodiff = AutoFiniteDiff())
    for (algs, ref) in (((Rosenbrock23(), Tsit5()), Rosenbrock23()), ((fd, Rosenbrock23()), fd))
        sol = solve(prob, CompositeAlgorithm(algs, _ -> 1))
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] == solve(prob, ref).u[end]
        @test sol.u[end][1] ≈ exact rtol = 1.0e-5
    end
end

@testset "Krylov NonlinearSolveAlg member of a CompositeAlgorithm, $order" for order in (:first, :last)
    calls = Ref(0)
    decay!(du, u, p, t) = (calls[] += 1; du .= .-u; nothing)
    implicit = TRBDF2(
        linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg(NewtonRaphson())
    )
    alg = if order === :first
        CompositeAlgorithm((implicit, Tsit5()), integrator -> integrator.t < 0.5 ? 1 : 2)
    else
        CompositeAlgorithm((Tsit5(), implicit), integrator -> integrator.t < 0.5 ? 2 : 1)
    end
    prob = ODEProblem(decay!, ones(3), (0.0, 1.0))
    sol = solve(prob, alg; tstops = [0.5], reltol = 1.0e-5, abstol = 1.0e-8)
    @test sol.retcode == ReturnCode.Success
    @test sol.u[end] ≈ fill(exp(-1), 3) rtol = 1.0e-3
    @test sol.stats.nf ≈ calls[] rtol = 0.05
end

# `Tsit5` has no `autodiff`, and a supplied Jacobian needs none.
@testset "$query of a supplied Jacobian inside an explicit method" for query in
    (calc_J, OrdinaryDiffEqCore.get_fresh_jacobian)

    calls = Ref(0)
    f = ODEFunction((u, p, t) -> -2u; jac = (u, p, t) -> (calls[] += 1; [-2.0;;]))
    seen = []
    affect!(integrator) = push!(seen, query(integrator, integrator.cache))
    sol = solve(
        ODEProblem(f, [1.0], (0.0, 1.0)), Tsit5();
        callback = DiscreteCallback((u, t, integrator) -> t == 0.5, affect!), tstops = [0.5]
    )
    @test sol.retcode == ReturnCode.Success
    @test seen == [[-2.0;;]]
    @test calls[] == 1
    @test sol.stats.njacs == (query === calc_J)
end
