using StochasticDiffEqImplicit
using OrdinaryDiffEqNonlinearSolve: NLNewton, NLFunctional, NonlinearSolveAlg
using OrdinaryDiffEqCore: get_EEst
using SciMLBase: SDEFunction, SDEProblem, SplitSDEFunction, SplitSDEProblem, init, solve,
    solve!, step!, successful_retcode
using ADTypes: AutoFiniteDiff, AutoForwardDiff
using LinearAlgebra: Diagonal
using Test

f(u, p, t) = [-5u[1] + u[2], u[1] - u[2]^2]
f(du, u, p, t) = (du .= f(u, p, t); nothing)
g(u, p, t) = 0.1 .* u
g(du, u, p, t) = (du .= 0.1 .* u; nothing)

const U0 = [1.0, 1.0]
const OOP = SDEProblem{false}(f, g, U0, (0.0, 1.0); seed = 1)
const IIP = SDEProblem{true}(f, g, U0, (0.0, 1.0); seed = 1)

const NLSOLVES = (NLNewton(), NonlinearSolveAlg(), NLFunctional())

no_noise(u, p, t) = zero(u)
no_noise(du, u, p, t) = (du .= 0; nothing)

# With no noise the estimate is only the drift term, `δ * Δt^2 / 2 * J * f(uprev)` in the
# scaled norm, where `J` and `f` are taken at `uprev`.
@testset "Drift error estimate" begin
    in_place = (ImplicitEM, ImplicitEulerHeun, ImplicitRKMil, ISSEM, ISSEulerHeun)
    out_of_place = (ImplicitEM, ImplicitRKMil, ISSEM, ISSEulerHeun)
    J = [-5.0 1.0; 1.0 -2.0]
    dt = 0.01
    @testset "$(nameof(Alg)), iip = $iip, $(nameof(typeof(nlsolve)))" for (iip, algs) in
            ((true, in_place), (false, out_of_place)),
            Alg in algs, nlsolve in NLSOLVES

        integrator = init(SDEProblem{iip}(f, no_noise, U0, (0.0, 1.0)), Alg(; nlsolve); dt)
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        drift = delta * dt^2 / 2 * (J * f(U0, nothing, 0.0))
        scale = abstol .+ max.(abs.(U0), abs.(integrator.u)) .* reltol
        @test integrator.t == dt
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, drift ./ scale) / 2) rtol = 1.0e-2
    end
end

# In place, `SDEFunction{true}` of the out-of-place `f` and `jac`.
function drift_function(iip, f, jac)
    iip || return SDEFunction{false}(f, no_noise; jac)
    jac! = jac === nothing ? nothing : (J, u, p, t) -> (J .= jac(u, p, t); nothing)
    return SDEFunction{true}((du, u, p, t) -> (du .= f(u, p, t); nothing), no_noise; jac = jac!)
end

# A component at rest next to one that is ten orders of magnitude smaller.
@testset "Drift error estimate of a small component" begin
    a = 1.0e-10
    drift(u, p, t) = [0.0, -p * tanh(u[2] / p)]
    jac(u, p, t) = [0.0 0.0; 0.0 -sech(u[2] / p)^2]
    @testset "$(nameof(Alg)), iip = $iip, $(nameof(typeof(nlsolve))), jac = $(J !== nothing)" for
        Alg in (ISSEM, ImplicitEM), iip in (true, false), nlsolve in NLSOLVES,
            J in (nothing, jac)

        prob = SDEProblem(drift_function(iip, drift, J), [1.0, a], (0.0, 0.1), a)
        integrator = init(prob, Alg(; nlsolve); dt = 0.1, reltol = 1.0e-4, abstol = a * 1.0e-6)
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 * a * tanh(1) * sech(1)^2
        @test integrator.stats.nreject > 0
        @test get_EEst(integrator) ≈ Ed / (abstol + a * reltol) / sqrt(2) rtol = 1.0e-2
    end
end

@testset "The drift error estimate stays in the domain of the drift" begin
    drift(u, p, t) = [zero(u[1]), -u[2] * sqrt(u[2] / p)]
    jac(u, p, t) = [zero(u[1]) zero(u[1]); zero(u[1]) -3 * sqrt(u[2] / p) / 2]
    @testset "$(nameof(Alg)), iip = $iip, $(nameof(typeof(nlsolve))), $(typeof(a)), jac = $(J !== nothing)" for
        Alg in (ISSEM, ImplicitEM), iip in (true, false), nlsolve in NLSOLVES,
            a in (1.0f-4, 1.0e-9), J in (nothing, jac)

        T = typeof(a)
        prob = SDEProblem(drift_function(iip, drift, J), T[1, a], (zero(T), T(0.1)), a)
        sol = solve(prob, Alg(; nlsolve); dt = T(0.01), reltol = T(1.0e-3), abstol = a * T(1.0e-5))
        @test successful_retcode(sol)
        @test sol.u[end][2] / a ≈ 1.05^-2 rtol = 1.0e-2
    end
end

# The slow first component must not set the scale at which the second one is differentiated.
@testset "Drift error estimate of a component that starts at zero" begin
    bounded(u, p, t) = [-p * u[1], exp(-u[2])]
    root(u, p, t) = [-p * u[1], sqrt(1 - u[2])]
    @testset "$(nameof(Alg)), iip = $iip, $(nameof(typeof(nlsolve))), $(nameof(typeof(autodiff))), p = $p" for
        Alg in (ISSEM, ImplicitEM), iip in (true, false), nlsolve in NLSOLVES,
            (drift, J22, p, dt, autodiff) in (
                (bounded, 1, 1.0f-6, 0.1f0, AutoForwardDiff()),
                (bounded, 1, 1.0e-12, 0.1, AutoFiniteDiff()),
                (root, 0.5, 1.0e-10, 0.01, AutoForwardDiff()),
            )

        T = typeof(p)
        prob = SDEProblem(drift_function(iip, drift, nothing), T[1, 0], (zero(T), T(0.1)), p)
        integrator = init(
            prob, Alg(; nlsolve, autodiff); dt, reltol = T(1.0e-3), abstol = T(1.0e-6)
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 * J22
        @test integrator.stats.nreject > 0
        @test get_EEst(integrator) ≈ Ed / (abstol + integrator.u[2] * reltol) / sqrt(2) rtol = 1.0e-3
        @test successful_retcode(solve!(integrator))
    end
end

# These methods step `f1 + f2`, while the `jvp` of a split function is that of `f1`.
@testset "Drift error estimate of a split drift" begin
    f1(u, p, t) = [10 * (1 - u[1]), zero(u[2])]
    f2(u, p, t) = [zero(u[1]), -5u[2]]
    jvp(v, u, p, t) = [-10v[1], zero(v[2])]
    in_place(h) = (du, args...) -> (du .= h(args...); nothing)
    @testset "$(nameof(Alg)), iip = $iip, $(nameof(typeof(nlsolve))), $(keys(derivative))" for
        Alg in (ISSEM, ImplicitEM), iip in (true, false), nlsolve in NLSOLVES,
            derivative in ((;), (; jvp))

        fs = iip ? map(in_place, (f1, f2)) : (f1, f2)
        derivative = iip ? map(in_place, derivative) : derivative
        # In place, the nonlinear solvers cannot send dual numbers through a split function.
        autodiff = iip ? AutoFiniteDiff() : AutoForwardDiff()
        prob = SplitSDEProblem(
            SplitSDEFunction{iip}(SDEFunction{iip}(fs[1], no_noise; derivative...), fs[2], no_noise),
            [1.0, 1.0], (0.0, 0.1)
        )
        integrator = init(prob, Alg(; nlsolve, autodiff); dt = 0.05, abstol = 1.0e-6, reltol = 1.0e-3)
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * 25 * integrator.t^2 / 2
        @test integrator.stats.nreject > 0
        @test get_EEst(integrator) ≈ Ed / (abstol + reltol) / sqrt(2) rtol = 1.0e-5
        @test solve!(integrator).u[end][2] ≈ exp(-0.5) rtol = 1.0e-2
    end
end

# One finite-difference step for all components would lose the slow one here.
@testset "Drift error estimate of components that move at different rates" begin
    drift(u, p, t) = [1.0, -100 * (u[2] - p)]
    p = 0.99999
    @testset "iip = $iip, $(nameof(typeof(nlsolve))), $autodiff" for iip in (true, false),
            nlsolve in (NLNewton(), NLFunctional()),
            autodiff in (AutoForwardDiff(), AutoFiniteDiff(), AutoFiniteDiff(fdtype = Val(:central)))

        prob = SDEProblem(drift_function(iip, drift, nothing), [1.0e-8, 1.0], (0.0, 0.01), p)
        integrator = init(prob, ISSEM(; nlsolve, autodiff); dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-7)
        step!(integrator)
        Ed = integrator.opts.delta * integrator.t^2 / 2 * 1.0e4 * (1 - p)
        @test integrator.stats.nreject > 0
        @test get_EEst(integrator) ≈ Ed / 1.1e-7 / sqrt(2) rtol = 1.0e-2
        @test solve!(integrator).u[end][2] ≈ p + (1 - p) * exp(-1) atol = 5.0e-7
    end
end

@testset "The drift error estimate stays above a shifted boundary" begin
    drift(u, p, t) = [-p * sqrt(u[1] - 1)]
    u0, dt = 1.0001f0, 0.001f0
    @testset "iip = $iip, $(nameof(typeof(nlsolve))), $(nameof(typeof(autodiff)))" for iip in (true, false),
            nlsolve in (NLNewton(), NLFunctional()), autodiff in (AutoForwardDiff(), AutoFiniteDiff())

        prob = SDEProblem(drift_function(iip, drift, nothing), [u0], (0.0f0, dt), 1.0f0)
        sol = solve(prob, ISSEM(; nlsolve, autodiff); dt, abstol = 1.0f-6, reltol = 1.0f-4)
        @test successful_retcode(sol)
        @test sol.u[end][1] ≈ 1 + (sqrt(u0 - 1) - dt / 2)^2 atol = 1.0e-6
    end
end

@testset "The drift error estimate uses the given finite-difference step, iip = $iip" for iip in (true, false)
    samples = Float64[]
    drift(u, p, t) = (push!(samples, u[1]); -u)
    prob = SDEProblem(drift_function(iip, drift, nothing), [1.0], (0.0, 1.0))
    autodiff = AutoFiniteDiff(relstep = 1.0e-4, absstep = 1.0e-4)
    # `NLFunctional` takes no derivative itself.
    integrator = init(prob, ISSEM(; nlsolve = NLFunctional(), autodiff); dt = 0.01)
    step!(integrator)
    @test any(≈(1 + 1.0e-4; rtol = 1.0e-10), samples)
end

# Scales and domains as above, with a quarter of the drift in `f2`. In place, `NLNewton`
# cannot send dual numbers through a split function.
@testset "Split drift: derivative and scale together" begin
    small(u, p, t) = [zero(u[1]), -p * tanh(u[2] / p)]
    small_jac(u, p, t) = [0.0 0.0; 0.0 -sech(u[2] / p)^2]
    root(u, p, t) = [-p * u[1], sqrt(1 - u[2])]
    root_jac(u, p, t) = [-p 0.0; 0.0 -1 / (2 * sqrt(1 - u[2]))]
    decay(u, p, t) = [zero(u[1]), -u[2] * sqrt(u[2] / p)]
    decay_jac(u, p, t) = [0.0 0.0; 0.0 -3 * sqrt(u[2] / p) / 2]
    in_place(h) = (du, args...) -> (du .= h(args...); nothing)
    @testset "$drift, iip = $iip, jvp = $with_jvp, $(nameof(typeof(nlsolve)))" for
        (drift, J, p, u2, dt, abstol) in (
                (small, small_jac, 1.0e-10, 1.0e-10, 0.1, 1.0e-16),
                (root, root_jac, 1.0e-10, 0.0, 0.01, 1.0e-6),
                (decay, decay_jac, 1.0e-9, 1.0e-9, 0.1, 1.0e-14),
            ),
            with_jvp in (true, false),
            (iip, nlsolve) in ((true, NLFunctional()), (false, NLFunctional()), (false, NLNewton()))

        form = iip ? in_place : identity
        jvp = with_jvp ? form((v, u, p, t) -> 0.75 .* (J(u, p, t) * v)) : nothing
        f1 = SDEFunction{iip}(form((u, p, t) -> 0.75 .* drift(u, p, t)), no_noise; jvp)
        f2 = form((u, p, t) -> 0.25 .* drift(u, p, t))
        u0 = [1.0, u2]
        prob = SplitSDEProblem(SplitSDEFunction{iip}(f1, f2, no_noise), u0, (0.0, 0.1), p)
        integrator = init(prob, ISSEM(; nlsolve); dt, abstol, reltol = 1.0e-4)
        step!(integrator)
        (; delta, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 * (J(u0, p, 0.0) * drift(u0, p, 0.0))
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test integrator.stats.nreject > 0
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
        @test successful_retcode(solve!(integrator))
    end
end

@testset "A split drift with a supplied `jac` need not accept dual numbers" begin
    f1(u::Vector{Float64}, p, t) = -2u
    f1(du::Vector{Float64}, u::Vector{Float64}, p, t) = (du .= -2 .* u; nothing)
    f2(u::Vector{Float64}, p, t) = u ./ 4
    f2(du::Vector{Float64}, u::Vector{Float64}, p, t) = (du .= u ./ 4; nothing)
    jac(u, p, t) = [-2.0 0.0; 0.0 -2.0]
    jac(J, u, p, t) = (J .= jac(u, p, t); nothing)
    @testset "$(nameof(Alg)), iip = $iip, $(nameof(typeof(nlsolve)))" for
        Alg in (ISSEM, ImplicitEM), iip in (true, false), nlsolve in NLSOLVES

        f = SplitSDEFunction{iip}(SDEFunction{iip}(f1, no_noise; jac), f2, no_noise)
        integrator = init(
            SplitSDEProblem(f, ones(2), (0.0, 0.1)), Alg(; nlsolve);
            dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        @test integrator.t == 0.01
        # `f2` is left out: https://github.com/SciML/OrdinaryDiffEq.jl/issues/5465
        estimate = J -> integrator.opts.delta * 0.01^2 / 2 * J * 1.75 / 1.001e-3
        @test get_EEst(integrator) ≈ estimate(2) rtol = 1.0e-5
        @test_broken get_EEst(integrator) ≈ estimate(1.75) rtol = 1.0e-5
        @test successful_retcode(solve!(integrator))
    end
end

# A full Jacobian would grow with the square of the length.
@testset "The drift estimate forms no matrix, split = $split, jac = $with_jac" for
    split in (true, false), with_jac in (true, false)

    f1(u, p, t) = -2 .* u
    f2(u, p, t) = u ./ 4
    jac(u, p, t) = Diagonal(fill(-2.0, length(u)))
    function step_cost(n)
        f = SDEFunction{false}(f1, no_noise; jac = with_jac ? jac : nothing)
        prob = split ? SplitSDEProblem(SplitSDEFunction{false}(f, f2, no_noise), ones(n), (0.0, 1.0)) :
            SDEProblem(f, ones(n), (0.0, 1.0))
        integrator = init(
            prob, ISSEM(nlsolve = NLFunctional()); dt = 0.01, dtmax = 0.01,
            abstol = 1.0e-3, reltol = 0.1, save_everystep = false
        )
        step!(integrator)
        step!(integrator)
        nf = integrator.stats.nf
        return @allocated(step!(integrator)), integrator.stats.nf - nf
    end
    step_cost(8)
    (bytes, nf), (bytes2, nf2) = step_cost(512), step_cost(1024)
    @test bytes2 < 2.5 * bytes
    @test nf2 == nf <= 4
end

@testset "The split drift is differentiated with dual numbers in place" begin
    f1(du, u, p, t) = (du .= 0; du[1] = 10 * (1 - u[1]); nothing)
    f2(du, u, p, t) = (du[2] = -5u[2]; nothing)
    integrator = init(
        SplitSDEProblem(SplitSDEFunction{true}(f1, f2, no_noise), [1.0, 1.0], (0.0, 0.1)),
        ISSEM(nlsolve = NLFunctional()); dt = 0.05
    )
    Jf = zeros(2)
    StochasticDiffEqImplicit.drift_jacobian_action!(Jf, integrator, [2.0, 3.0])
    @test Jf == [-20.0, -15.0]
end

@testset "Repeated drift actions keep their inputs" begin
    square(du, u, p, t) = (du .= .-u .^ 2; nothing)
    integrator = init(
        SDEProblem{true}(square, no_noise, [1.0], (0.0, 1.0)), ISSEM(nlsolve = NLFunctional());
        dt = 0.1
    )
    Jf, fprev = zeros(1), zeros(1)
    for (u, action) in ((1.0, 2.0), (2.0, 16.0), (0.0, 0.0))
        integrator.uprev .= u
        square(fprev, integrator.uprev, nothing, 0.0)
        nf = integrator.stats.nf
        StochasticDiffEqImplicit.drift_jacobian_action!(
            Jf, integrator, fprev
        )
        @test Jf[1] ≈ action rtol = 1.0e-6
        @test integrator.uprev == [u] && fprev == [-u^2]
        @test integrator.stats.nf == nf + 1
    end
end

@testset "A supplied Jacobian action is used, iip = $iip" for iip in (true, false)
    calls = Ref(0)
    jvp(v, u, p, t) = (calls[] += 1; [-5v[1] + v[2], v[1] - 2u[2] * v[2]])
    jvp(Jv, v, u, p, t) = (Jv .= jvp(v, u, p, t); nothing)
    prob = SDEProblem(SDEFunction{iip}(f, no_noise; jvp), U0, (0.0, 1.0))
    integrator = init(prob, ImplicitEM(nlsolve = NLFunctional()); dt = 0.01)
    step!(integrator)
    (; delta, abstol, reltol) = integrator.opts
    drift = delta * 0.01^2 / 2 * ([-5.0 1.0; 1.0 -2.0] * f(U0, nothing, 0.0))
    scale = abstol .+ max.(abs.(U0), abs.(integrator.u)) .* reltol
    @test calls[] == 1
    @test get_EEst(integrator) ≈ sqrt(sum(abs2, drift ./ scale) / 2) rtol = 1.0e-10
end

@testset "Adaptive solves match NLNewton" begin
    for prob in (IIP, OOP), Alg in (ImplicitEM, ImplicitRKMil)
        reference = solve(prob, Alg(); reltol = 1.0e-3, abstol = 1.0e-3)
        sol = solve(prob, Alg(nlsolve = NonlinearSolveAlg()); reltol = 1.0e-3, abstol = 1.0e-3)
        @test successful_retcode(sol)
        @test sol.u[end] ≈ reference.u[end] rtol = 5.0e-2
    end
end

@testset "SKenCarp error estimate without a W solve" begin
    # A scalar state has no reusable `W` under `NonlinearSolveAlg`, and `NLFunctional` has
    # none at all; `smooth_est = false` never asks for one.
    scalar = SDEProblem((u, p, t) -> -5u, (u, p, t) -> 0.02, 1.0, (0.0, 1.0); seed = 1)
    additive = SDEProblem(
        (du, u, p, t) -> (du .= -5 .* u; nothing), (du, u, p, t) -> (du .= 0.02; nothing),
        [1.0, 1.0], (0.0, 1.0); seed = 1
    )
    for prob in (scalar, additive),
            alg in (
                SKenCarp(nlsolve = NonlinearSolveAlg()), SKenCarp(nlsolve = NLFunctional()),
                SKenCarp(smooth_est = false),
            )
        sol = solve(prob, alg)
        @test successful_retcode(sol)
        @test all(abs.(sol.u[end]) .< 0.1)
    end
end
