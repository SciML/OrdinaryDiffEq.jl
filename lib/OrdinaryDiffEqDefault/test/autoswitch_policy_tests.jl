using OrdinaryDiffEqDefault, Test, LinearAlgebra
using ADTypes: AutoFiniteDiff
import OrdinaryDiffEqCore

const ODD = OrdinaryDiffEqDefault

@testset "Experimental NativeFallback state and lifecycle" begin
    alg = DefaultODEAlgorithm(; experimental_native_fallback = true, autodiff = AutoFiniteDiff())
    base = DefaultODEAlgorithm(; autodiff = AutoFiniteDiff())
    @test base.choice_function.policy === nothing
    @test alg.choice_function.policy isa ODD.NativeFallbackPolicy
    function f!(du, u, p, t)
        du .= -p .* u
        return nothing
    end
    prob = ODEProblem(f!, ones(64), (0.0, 1.0), collect(range(1.0, 300.0; length = 64)))
    a = init(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
    b = init(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
    sa, sb = a.alg.choice_function.policy, b.alg.choice_function.policy
    @test sa isa ODD.NativeFallbackState
    @test sa !== sb
    @test sa.guard !== sb.guard
    @test sa.probe !== sb.probe
    @test sa.recovery !== sb.recovery
    # Interleave integrators sharing the same immutable algorithm object.
    step!(a)
    step!(b)
    solve!(a)
    solve!(b)
    @test successful_retcode(a.sol)
    @test successful_retcode(b.sol)
    @test a.u == b.u
    @test maximum(abs.(a.u .- exp.(-prob.p))) < 1.0e-5

    # Exercise the exact same state-machine trigger without depending on a
    # floating-point stiffness trajectory to encounter two bad cycles.
    sa.guard.status = :release_nonfinite
    sa.last_exit_accept = 10
    sa.last_exit_refreshed = true
    ODD.check_recovery_cycle!(sa, 20)
    @test sa.bad_cycles == 1
    @test !sa.native
    sa.last_exit_accept = 30
    sa.last_exit_refreshed = true
    ODD.check_recovery_cycle!(sa, 40)
    @test sa.native
    @test sa.fallback_accept == 40
    @test sb.fallback_accept == -1
    reinit!(a, prob.u0)
    @test sa.fallback_accept == -1
    @test sa.bad_cycles == 0
    @test !sa.native
    @test sa.recovery.evaluations == 0
    solve!(a)
    @test successful_retcode(a.sol)
    @test a.u == b.u

    # A normal FBDF entry must not inherit refresh evidence from an earlier
    # FBDF episode, or a subsequent short return can be misclassified.
    sa.recovery.pending = true
    sa.recovery.attempted = true
    sa.recovery.refreshed = true
    sa.recovery.evaluations = 2
    sa.guard.status = :persist
    ODD.recovery_on_entry!(sa, a)
    @test !sa.recovery.pending
    @test !sa.recovery.attempted
    @test !sa.recovery.refreshed
    @test sa.recovery.evaluations == 2

    # Below the dimension cutoff, no experimental decision may alter a solve.
    small = ODEProblem(f!, ones(8), (0.0, 1.0), collect(range(1.0, 300.0; length = 8)))
    old = solve(small, base; reltol = 1.0e-8, abstol = 1.0e-10, saveat = 0.01)
    new = solve(small, alg; reltol = 1.0e-8, abstol = 1.0e-10, saveat = 0.01)
    @test successful_retcode(old)
    @test old.t == new.t
    @test Array(old) == Array(new)
    @test old.stats.naccept == new.stats.naccept
    @test old.stats.nreject == new.stats.nreject

    # Nonidentity mass matrices and non-Float64 states retain native switching.
    mass_prob = ODEProblem(ODEFunction(f!; mass_matrix = 2I), prob.u0, prob.tspan, prob.p)
    mass_int = init(mass_prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
    @test mass_int.alg.choice_function.policy.native
    float32_prob = ODEProblem(f!, Float32.(prob.u0), (0.0f0, 1.0f0), Float32.(prob.p))
    float32_int = init(float32_prob, alg; reltol = 1.0f-5, abstol = 1.0f-7)
    @test float32_int.alg.choice_function.policy.native
end

@testset "Experimental autoswitch with default differentiation and callbacks" begin
    rates = collect(range(1.0, 300.0; length = 64))
    function f!(du, u, p, t)
        du .= -p .* u
        return nothing
    end
    f(u, p, t) = -p .* u
    alg = DefaultODEAlgorithm(; experimental_native_fallback = true)
    for rhs in (f!, f)
        prob = ODEProblem(rhs, ones(64), (0.0, 1.0), rates)
        sol = solve(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
        @test successful_retcode(sol)
        @test maximum(abs.(sol.u[end] .- exp.(-rates))) < 1.0e-6
    end
    backward = ODEProblem((u, p, t) -> p .* u, ones(64), (1.0, 0.0), rates)
    sol = solve(backward, alg; reltol = 1.0e-7, abstol = 1.0e-9)
    @test successful_retcode(sol)
    @test maximum(abs.(sol.u[end] .- exp.(-rates))) < 1.0e-6

    prob = ODEProblem(f!, ones(64), (0.0, 1.0), rates)
    callback = DiscreteCallback((u, t, integrator) -> t == 0.5, integrator -> (integrator.u .*= 2))
    sol = solve(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9, tstops = [0.5], callback)
    @test successful_retcode(sol)
    @test maximum(abs.(sol.u[end] .- 2 .* exp.(-rates))) < 1.0e-6
end
