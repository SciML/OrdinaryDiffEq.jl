using OrdinaryDiffEqBDF, LinearAlgebra, Test, ODEProblemLibrary
using ADTypes: AutoFiniteDiff
using OrdinaryDiffEqNonlinearSolve: NLFunctional
import OrdinaryDiffEqCore, LinearSolve, SciMLBase
import OrdinaryDiffEqNonlinearSolve
using SciMLOperators: ScalarOperator

@test isdefined(OrdinaryDiffEqNonlinearSolve, :solve_state_error!)
@test isdefined(OrdinaryDiffEqNonlinearSolve, :get_W_γdt)

# Start-up of FBDF (https://github.com/SciML/OrdinaryDiffEq.jl/issues/5003): the first step
# after a (re)start has no history, and order-1 steps used to be sized from ‖h y′‖.

# Capacitor discharging into an RL load, the current I as an algebraic unknown:
# V′ = -I/C, λ′ = V - R I, 0 = λ - L I, starting from rest (I = λ = 0).
const C_, L_, R_, V0_ = 2.0e-3, 1.0e-5, 0.05, 2000.0
const RLC_A = [0 0 -1 / C_; 1 0 -R_; 0 1 -L_]
const RLC_M = Diagonal([1.0, 1.0, 0.0])
const RLC_U0 = [V0_, 0.0, 0.0]
rlc!(du, u, p, t) = mul!(du, RLC_A, u)
# Exact solution: (V, λ) solve a linear ODE, I = λ / L.
function rlc_exact(t)
    x = exp([0 -1 / (C_ * L_); 1 -R_ / L_] * t) * [V0_, 0.0]
    return [x; x[2] / L_]
end
rlc_prob(t0) = ODEProblem(ODEFunction(rlc!; mass_matrix = RLC_M), RLC_U0, (t0, t0 + 1.0e-4))
rlc_solve(prob) = solve(prob, FBDF(); reltol = 1.0e-6, abstol = [1.0e-6, 1.0e-12, 1.0e-9])

decay(u, p, t) = -u
decay!(du, u, p, t) = (du .= -u)
scaled_decay!(du, u, p, t) = (du .= -p .* u)   # with mass matrix p·I: still y′ = -y

# Weighted RMS norm of the true local error of one backward-Euler step from u0, with
# abstol = reltol = 1: an independent reference for EEst.
function true_EEst(M, A, u0, exact, h)
    u = (M - h * A) \ (M * u0)
    return sqrt(sum(abs2, (u - exact(h)) ./ (1 .+ max.(abs.(u0), abs.(u)))) / length(u))
end

@testset "First-step error estimate is the backward-Euler local error" begin
    for h in (1.0e-7, 1.0e-9)
        # Huge tolerances so the first attempt is accepted at the given dt.
        integ = init(rlc_prob(0.0), FBDF(); dt = h, reltol = 1.0, abstol = 1.0)
        step!(integ)
        @test integ.t == h
        @test OrdinaryDiffEqCore.get_EEst(integ) ≈
            true_EEst(RLC_M, RLC_A, RLC_U0, rlc_exact, h) rtol = 0.02
    end
    # y′ = -y: in place with Newton (filtered), in place with functional iteration and
    # out of place (both unfiltered).
    expected = true_EEst(I, -ones(1, 1), [1.0], t -> [exp(-t)], 1.0e-3)
    for (f, alg) in ((decay!, FBDF()), (decay!, FBDF(nlsolve = NLFunctional())), (decay, FBDF()))
        integ = init(ODEProblem(f, [1.0], (0.0, 1.0)), alg; dt = 1.0e-3, reltol = 1.0, abstol = 1.0)
        step!(integ)
        @test OrdinaryDiffEqCore.get_EEst(integ) ≈ expected rtol = 0.02
    end
end

@testset "Scaled mass matrix first-step estimate" begin
    for h in (1.0e-3, 0.1), scale in (1.0, 1.0e-9)
        prob = ODEProblem(
            ODEFunction(scaled_decay!; mass_matrix = Diagonal([scale])),
            [1.0], (0.0, 1.0), scale
        )
        integ = init(prob, FBDF(); dt = h, abstol = 1.0, reltol = 1.0)
        step!(integ)
        @test integ.t == h
        @test OrdinaryDiffEqCore.get_EEst(integ) ≈ h^2 / (4 * (1 + h)^2)
        if h == 1.0e-3
            exact = true_EEst(Diagonal([scale]), -scale .* ones(1, 1), [1.0], t -> [exp(-t)], h)
            @test OrdinaryDiffEqCore.get_EEst(integ) ≈ exact rtol = 0.02
        end
    end
end

@testset "Uniform-scaling mass matrix first step" begin
    tol = 1.0e-6
    first_step(M, scale) = init(
        ODEProblem(ODEFunction(scaled_decay!; mass_matrix = M), [1.0], (0.0, 1.0), scale),
        FBDF(); dt = 0.01, abstol = tol, reltol = tol
    )
    for scale in (2, 1.0)
        integ = first_step(scale * I, scale)
        step!(integ)
        @test integ.stats.naccept == 1
        @test 0 < integ.t <= 0.01
        @test abs(integ.u[1] - exp(-integ.t)) <= tol * (1 + 1.0)   # abstol + reltol * |uprev|
        diagonal = first_step(Diagonal([float(scale)]), scale)
        step!(diagonal)
        @test integ.t == diagonal.t
        @test integ.u ≈ diagonal.u rtol = 1.0e-12
    end
end

sol0 = rlc_solve(rlc_prob(0.0))
dts0 = diff(sol0.t)

@testset "Start-up does not depend on the absolute start time" begin
    for t0 in (1.0e-8, 1.0e-3, 1.0)
        sol = rlc_solve(rlc_prob(t0))
        # Only rounding of t differs (eps(1.0) / dt ≈ 1e-6 at t0 = 1), so the start-up
        # must be the same to well below the factor-of-1e3 to 1e8 differences seen before.
        @test diff(sol.t)[1:10] ≈ dts0[1:10] rtol = 1.0e-3
        @test abs(sol.stats.naccept - sol0.stats.naccept) <= 3
        @test sol.u[end] ≈ rlc_exact(1.0e-4) rtol = 1.0e-5
    end
end

@testset "Start-up far from t = 0 (rounding of t + dt)" begin
    # Far from t = 0, eps(t) is a sizable part of the first step (~2.6e-10); the solve must
    # still succeed with the same start-up.
    for t0 in (256.0, 1000.0, 1.0e4)
        sol = rlc_solve(rlc_prob(t0))
        @test abs(sol.stats.naccept - sol0.stats.naccept) <= 3
        @test sol.u[end] ≈ rlc_exact(1.0e-4) rtol = 1.0e-5
    end
    # Out of place, M = I, from dt = 2^-36 ≈ 1.5e-11, a whole number of clock ticks at
    # every t0 here: the same step sequence at any t0.
    decay_solve(t0) = solve(
        ODEProblem(decay, [1.0], (t0, t0 + 1.0)), FBDF();
        dt = 2.0^-36, reltol = 1.0e-8, abstol = 1.0e-10
    )
    ref = decay_solve(0.0)
    for t0 in (1.0e3, 1.0e4)
        sol = decay_solve(t0)
        @test sol.stats.naccept == ref.stats.naccept
        @test sol.u[end][1] ≈ exp(-1.0) rtol = 1.0e-6
    end
end

@testset "No start-up collapse on the mass-matrix DAE" begin
    # The first step is limited by backward Euler's local error (h ≈ 3e-10 s here); the
    # steps after it may not collapse below it or jump by orders of magnitude.
    @test minimum(dts0[1:(end - 1)]) >= dts0[1] / 2
    @test maximum(dts0[2:end] ./ dts0[1:(end - 1)]) < 20
    @test sol0.stats.naccept < 60
    @test sol0.u[end] ≈ rlc_exact(1.0e-4) rtol = 1.0e-5
    # Out of place, a mass-matrix problem keeps the history-based first-step estimate.
    oop = ODEProblem(ODEFunction((u, p, t) -> RLC_A * u; mass_matrix = RLC_M), RLC_U0, (0.0, 1.0e-4))
    sol = solve(oop, FBDF(); reltol = 1.0e-6, abstol = [1.0e-6, 1.0e-12, 1.0e-9])
    @test sol.retcode == ReturnCode.Success
    @test sol.u[end] ≈ rlc_exact(1.0e-4) rtol = 1.0e-4
end

@testset "FBDF startup supports multidimensional state arrays" begin
    prob = ODEProblem(decay!, ones(2, 2, 2), (0.0, 1.0))
    for alg in (FBDF(), FBDF(nlsolve = NLFunctional()))
        sol = solve(prob, alg; reltol = 1.0e-6, abstol = 1.0e-6)
        @test sol.retcode == ReturnCode.Success
        @test size(sol.u[end]) == size(prob.u0)
        @test sol.u[end] ≈ exp(-1) .* prob.u0 rtol = 1.0e-5
    end
end

# Fail only an extra error-estimator solve, after Newton has converged: one whose right-hand
# side is the buffer `rhs` and satisfies `pick`. A failed solver is allowed to overwrite its
# input and output buffers.
struct FailFBDFEstimate{F} <: LinearSolve.AbstractSolveFunction
    rhs::Base.RefValue{Any}
    failures::Base.RefValue{Int}
    persistent::Bool
    pick::F
end

LinearSolve.needs_concrete_A(::FailFBDFEstimate) = true

function SciMLBase.solve!(cache::LinearSolve.LinearCache, alg::FailFBDFEstimate; kwargs...)
    if cache.b === alg.rhs[] && (alg.persistent || alg.failures[] == 0) && alg.pick(cache.b)
        alg.failures[] += 1
        fill!(cache.b, NaN)
        fill!(cache.u, NaN)
        return SciMLBase.build_linear_solution(
            alg, cache.u, nothing, nothing; retcode = ReturnCode.ConvergenceFailure
        )
    end
    cache.u .= cache.A \ cache.b
    return SciMLBase.build_linear_solution(
        alg, cache.u, nothing, nothing; retcode = ReturnCode.Success
    )
end

# An FBDF integrator whose first-step estimator solve fails (once, or every time); by default
# the solve of the endpoint defect in `terkp1_tmp`.
function init_failing_estimate(
        prob, persistent; buffer = :terkp1_tmp, pick = Returns(true),
        reltol = 1.0e-6, abstol = 1.0e-6, kwargs...
    )
    linsolve = FailFBDFEstimate(Ref{Any}(nothing), Ref(0), persistent, pick)
    integ = init(prob, FBDF(; linsolve); reltol, abstol, kwargs...)
    linsolve.rhs[] = getproperty(integ.cache, buffer)   # identifies the estimator solve
    return integ, linsolve
end

@testset "FBDF rejects a failed first-step error-estimator solve" begin
    # Rescaling y' = -y must not make an inaccurate step acceptable. An unfiltered
    # residual would be smaller by 1e-9 even though the state error is unchanged.
    for scale in (1.0, 1.0e-9), persistent in (false, true)
        prob = ODEProblem(
            ODEFunction(scaled_decay!; mass_matrix = Diagonal([scale])), [1.0], (0.0, 1.0),
            scale
        )
        integ, linsolve = init_failing_estimate(prob, persistent; dt = 0.1, maxiters = 10)
        if persistent
            sol = solve!(integ)
            @test !SciMLBase.successful_retcode(sol)
            @test integ.stats.naccept == 0
            @test integ.t == prob.tspan[1]
            @test linsolve.failures[] > 1
        else
            step!(integ)
            @test linsolve.failures[] == 1
            @test 0 < integ.t < 0.1
            @test isfinite(OrdinaryDiffEqCore.get_EEst(integ))
            true_error = abs(integ.u[1] - exp(-integ.t)) / (2.0e-6)
            @test true_error < 1
        end
    end
end

@testset "FBDF rejects a failed algebraic curvature solve" begin
    # x′ = 0, 0 = z - t²: the curvature correction is the only solve whose right-hand side in
    # `terk_tmp` is zero on x and nonzero on z. If it fails, the trial must be rejected rather
    # than read as having no curvature (that accepted dt = 0.5 and saved z(0.25) = 0.125).
    dae!(du, u, p, t) = (du[1] = 0; du[2] = u[2] - t^2; nothing)
    prob = ODEProblem(ODEFunction(dae!; mass_matrix = Diagonal([1.0, 0.0])), [0.0, 0.0], (0.0, 1.0))
    tol = 1.0e-8
    integ, linsolve = init_failing_estimate(
        prob, false; buffer = :terk_tmp, pick = b -> iszero(b[1]) && !iszero(b[2]),
        dt = 0.5, saveat = [0.25, 0.5, 1.0], reltol = tol, abstol = tol
    )
    step!(integ)
    @test linsolve.failures[] == 1
    @test integ.stats.nreject >= 1
    @test integ.t < 0.5
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test abs(sol.u[1][2] - 0.0625) <= 10 * tol * (1 + 0.0625)
end

@testset "FBDF falls back to the unfiltered estimate for M = I" begin
    # For M = I the residual is a state error, so a failing estimator solve must not stop the solve.
    integ, linsolve = init_failing_estimate(ODEProblem(decay!, [1.0], (0.0, 1.0)), true)
    sol = solve!(integ)
    @test sol.retcode == ReturnCode.Success
    @test linsolve.failures[] >= 1
    @test sol.u[end][1] ≈ exp(-1) rtol = 1.0e-4
end

@testset "FBDF representable step bounds" begin
    t0 = 1.5 * 2.0^40
    tick = eps(t0)
    nonsnapped = (; opts = (; adaptive = true), t = t0, dt = 1 // 10)
    @test !OrdinaryDiffEqCore.uses_representable_step(nonsnapped, FBDF())
    for direction in (-1, 1), iip in (false, true)
        f = iip ? (du, u, p, t) -> (du[1] = p; nothing) : (u, p, t) -> [p]
        prob = ODEProblem(f, [0.0], (t0, t0 + direction * 1024tick), inv(tick))
        cap = 1.6tick
        integ = init(prob, FBDF(); dt = direction * cap, dtmax = cap, abstol = 1.0e-6, reltol = 1.0e-6)
        step!(integ)
        @test abs(integ.t - t0) <= cap
        @test integ.u[1] ≈ (integ.t - t0) / tick
        nearby = ODEProblem(f, [0.0], (t0, t0 + direction * 3tick), inv(tick))
        sol = solve(nearby, FBDF(); dt = direction * cap, dtmax = cap, abstol = 1.0e-6, reltol = 1.0e-6)
        @test sol.retcode == ReturnCode.Success
        @test abs(sol.t[2] - t0) <= cap
        @test sol.u[2][1] ≈ (sol.t[2] - t0) / tick
        @test sol.u[end][1] ≈ (sol.t[end] - t0) / tick
        f = iip ? (du, u, p, t) -> (du[1] = -p * u[1]; nothing) : (u, p, t) -> -p .* u
        prob = ODEProblem(f, [1.0], (t0, t0 + direction * 1024tick), direction / tick)
        integ = init(prob, FBDF(); dt = direction * cap, dtmin = cap, force_dtmin = true, abstol = 1.0e-6, reltol = 1.0e-6, maxiters = 7)
        step!(integ)
        @test integ.stats.naccept == 1
        @test integ.stats.nreject == 0
        @test abs(integ.t - t0) == 2tick
        @test OrdinaryDiffEqCore.get_EEst(integ) > 1
    end
end

@testset "FBDF clipped and inadmissible clock steps" begin
    t0 = 2.0^40
    tick = t0 - prevfloat(t0)
    for iip in (false, true)
        f = iip ? (du, u, p, t) -> (du[1] = p; nothing) : (u, p, t) -> [p]
        prob = ODEProblem(f, [0.0], (t0, t0 - tick), inv(tick))
        sol = solve(prob, FBDF(); dt = -2tick, dtmin = 2tick, force_dtmin = true)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == t0 - tick
        @test sol.u[end][1] ≈ -1
        prob = ODEProblem(f, [0.0], (t0, t0 - 1024tick), inv(tick))
        sol = solve(prob, FBDF(); dt = -0.75tick, dtmin = 0.5tick, dtmax = 0.75tick, force_dtmin = true)
        @test sol.retcode == ReturnCode.DtLessThanMin
        @test sol.stats.naccept == 0
        @test sol.t[end] == t0
    end
end

@testset "FBDF representable minimum under a composite controller" begin
    t0 = 1.5 * 2.0^40
    tick = eps(t0)
    f!(du, u, p, t) = (du .= -u ./ tick)
    prob = ODEProblem(f!, [1.0], (t0, t0 + 1024tick))
    alg = OrdinaryDiffEqCore.CompositeAlgorithm((FBDF(), FBDF()), integrator -> 2)
    integ = init(prob, alg; dt = 1.6tick, dtmin = 1.6tick, force_dtmin = true, abstol = 1.0e-6, reltol = 1.0e-6, maxiters = 7)
    step!(integ)
    @test integ.stats.naccept == 1
    @test integ.stats.nreject == 0
    @test integ.t - t0 == 2tick
    @test OrdinaryDiffEqCore.get_EEst(integ) > 1
end

@testset "FBDF clock overflow" begin
    for direction in (-1, 1), iip in (false, true)
        f = iip ? (du, u, p, t) -> (du .= 0.0; nothing) : (u, p, t) -> zero(u)
        t = direction * prevfloat(floatmax(Float64))
        tick = eps(abs(t))
        integ = init(
            ODEProblem(f, [1.0], (t, direction * Inf)), FBDF();
            dt = direction * 2tick, dtmax = 2tick, force_dtmin = true, maxiters = 4
        )
        step!(integ)
        @test integ.t == direction * floatmax(Float64)
        @test abs(integ.dt) <= 2tick
        @test integ.stats.naccept == 1
        @test integ.u == [1.0]
        t = direction * floatmax(Float64)
        integ = init(
            ODEProblem(f, [1.0], (t, direction * Inf)), FBDF();
            dt = direction * 2tick, dtmax = 2tick, force_dtmin = true, maxiters = 4
        )
        step!(integ)
        @test integ.sol.retcode == ReturnCode.DtLessThanMin
        @test integ.t == t
        @test integ.stats.naccept == 0
    end
end

@testset "FBDF reaches a stop whose distance rounds to the step" begin
    # t0 + (tf - t0) rounds to 0 here, but the step must still end exactly at tf.
    for (t0, tf) in ((-1.0, -1.0e-20), (1.0, 1.0e-20)), iip in (false, true)
        f = iip ? (du, u, p, t) -> (du[1] = 1.0; nothing) : (u, p, t) -> [1.0]
        sol = solve(ODEProblem(f, [0.0], (t0, tf)), FBDF(); dt = tf - t0)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == tf
        @test sol.u[end][1] ≈ tf - t0
    end
end

@testset "Representable steps keep the last step within the growth limit" begin
    # Constant slope on a coarse clock (eps(t0) ≈ 2.4e-4): every step asks for the full growth
    # limit. With representable steps the final step to the stop also stays within it.
    t0 = 1.5 * 2.0^40
    tick = eps(t0)
    slope!(du, u, p, t) = (du .= 1.0; nothing)
    for direction in (1, -1)
        controller = OrdinaryDiffEqBDF.BDFController(; qmax_first_step = 1 // 1, qmax = 8 // 5)
        sol = solve(
            ODEProblem(slope!, [0.0], (t0, t0 + direction * 200tick)), FBDF();
            dt = direction * 2tick, controller, reltol = 1.0, abstol = 1.0
        )
        @test SciMLBase.successful_retcode(sol)
        h = abs.(diff(sol.t))
        @test h[2] <= h[1]
        @test all(h[(k + 1)] <= 8 // 5 * h[k] for k in 2:(length(h) - 1))
    end
end

@testset "FBDF starts an index-1 DAE with an initialization residual" begin
    # x′ = -x, 0 = s (z - x), integrated backward; the residual left by initialization
    # must not enter the first-step error estimate, where reducing dt cannot shrink it.
    dae!(du, u, s, t) = (du[1] = -u[1]; du[2] = s * (u[2] - u[1]); nothing)
    f = ODEFunction(dae!; mass_matrix = Diagonal([1.0, 0.0]))
    for (s, initializealg) in (
            (1.0e-4, OrdinaryDiffEqCore.DefaultInit()),
            (1.0, OrdinaryDiffEqCore.BrownFullBasicInit(abstol = 1.0e-5)),
        )
        prob = ODEProblem(f, [1.0, 1.000001], (10.0, 9.0), s)
        sol = solve(prob, FBDF(); initializealg, reltol = 1.0e-8, abstol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 9.0
        @test sol.u[end] ≈ [exp(1), exp(1)] rtol = 1.0e-6
        @test sol.u[end][2] ≈ sol.u[end][1] rtol = 1.0e-12
    end
end

@testset "FBDF first-step estimate sees interior variation" begin
    # y′ = 1 + 6t(t - 1) has equal slopes at t = 0 and t = 1, where backward Euler's
    # error is 1 (y(1) = 0); the first accepted step must be accurate.
    exact(t) = t + 2t^3 - 3t^2
    tol = 1.0e-6
    for iip in (false, true)
        f = iip ? (du, u, p, t) -> (du[1] = 1 + 6t * (t - 1); nothing) :
            (u, p, t) -> [1 + 6t * (t - 1)]
        integ = init(ODEProblem(f, [0.0], (0.0, 1.0)), FBDF(); dt = 1.0, reltol = tol, abstol = tol)
        step!(integ)
        @test 0 < integ.t < 1
        @test abs(integ.u[1] - exact(integ.t)) <= tol * (1 + abs(integ.u[1]))
    end
end

@testset "FBDF midpoint estimate keeps a finite state" begin
    # y′ = (y∞ - y) / 4 at its equilibrium y∞ = 1e308, where (u + uprev) / 2 overflows.
    function slope(y, y∞)
        isfinite(y) || throw(DomainError(y, "the RHS requires a finite state"))
        return (y∞ - y) / 4
    end
    for iip in (false, true)
        f = iip ? (du, u, p, t) -> (du[1] = slope(u[1], p); nothing) :
            (u, p, t) -> [slope(u[1], p)]
        integ = init(ODEProblem(f, [1.0e308], (0.0, 4.0), 1.0e308), FBDF(); dt = 2.0, reltol = 1.0e-6, abstol = 1.0e-6)
        step!(integ)
        @test integ.t == 2.0
        @test integ.u == [1.0e308]
        @test integ.stats.nreject == 0
    end
end

@testset "FBDF midpoint estimate keeps a tiny positive state" begin
    # y′ = 0 on y > 0 at y = nextfloat(0.0): uprev / 2 + u / 2 underflows to zero.
    pos!(du, u, p, t) = (all(>(0), u) || error("nonpositive state"); du .= 0; nothing)
    pos(u, p, t) = (all(>(0), u) || error("nonpositive state"); zero(u))
    for f in (pos!, pos)
        sol = solve(ODEProblem(f, [nextfloat(0.0)], (1.0, 2.0)), FBDF(); dt = 0.25)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] == [nextfloat(0.0)]
    end
end

@testset "FBDF starts from inconsistent algebraic values" begin
    # y′ = z, 0 = z - 2y started with z = 0 instead of 2y and no DAE initialization, as adjoint
    # solves start. The first Newton solve makes z consistent; the first-step estimate must not
    # read the O(1) slope error at uprev as an O(h) local error (that rejected down to eps(t)).
    inconsistent!(du, u, p, t) = (du[1] = u[2]; du[2] = u[2] - 2u[1]; nothing)
    f = ODEFunction(inconsistent!; mass_matrix = Diagonal([1.0, 0.0]))
    for (t0, t1) in ((0.0, 1.0), (1000.0, 1001.0), (5.0, 4.0))
        sol = solve(
            ODEProblem(f, [1.0, 0.0], (t0, t1)), FBDF();
            abstol = 1.0e-10, reltol = 1.0e-10, initializealg = SciMLBase.NoInit()
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end][1] ≈ exp(2 * (sol.t[end] - t0)) rtol = 1.0e-8
        @test sol.u[end][2] ≈ 2 * sol.u[end][1] rtol = 1.0e-8
    end
end

@testset "FBDF first-step estimate sees algebraic curvature" begin
    # x′ = 1, 0 = s (z - x²) and x′ = 0, 0 = s (z - t²): backward Euler meets z exactly at both
    # ends of a step, but the linear interpolant does not inside it. The first accepted step
    # must keep the saved z(0.25) accurate, however the constraint is scaled, also with a
    # Krylov linear solver.
    tol = 1.0e-8
    z_of_x = (x, t) -> x^2
    z_of_t = (x, t) -> t^2
    krylov = LinearSolve.KrylovJL_GMRES()
    for (v, g, s, linsolve) in (
            (1, z_of_x, 1.0, nothing), (1, z_of_x, 1.0e3, nothing), (0, z_of_t, 1.0, nothing),
            (1, z_of_x, 1.0, krylov),
        )
        dae!(du, u, p, t) = (du[1] = v; du[2] = s * (u[2] - g(u[1], t)); nothing)
        prob = ODEProblem(ODEFunction(dae!; mass_matrix = Diagonal([1.0, 0.0])), [0.0, 0.0], (0.0, 1.0))
        sol = solve(prob, FBDF(; linsolve); dt = 0.5, saveat = [0.25, 0.5, 1.0], abstol = tol, reltol = tol)
        @test SciMLBase.successful_retcode(sol)
        @test abs(sol.u[1][2] - 0.0625) <= 10 * tol * (1 + 0.0625)
    end
end

@testset "FBDF first-step estimate sees curvature carried by the differential state" begin
    # x′ = -k (z - t/2), 0 = z - x - t²: the differential right-hand side vanishes at the
    # start, middle and end of the chord, and the curvature correction falls mostly on x.
    k = 1000.0
    dae!(du, u, p, t) = (du[1] = -k * (u[2] - t / 2); du[2] = u[2] - u[1] - t^2; nothing)
    x_exact(t) = -t^2 + (0.5 + 2 / k) * t - (0.5 / k + 2 / k^2) * (1 - exp(-k * t))
    prob = ODEProblem(ODEFunction(dae!; mass_matrix = Diagonal([1.0, 0.0])), [0.0, 0.0], (0.0, 1.0))
    for tol in (1.0e-3, 1.0e-6)
        sol = solve(prob, FBDF(); dt = 0.5, saveat = [0.25, 0.5, 1.0], abstol = tol, reltol = tol)
        @test SciMLBase.successful_retcode(sol)
        for (t, u) in zip(sol.t, sol.u)
            x = x_exact(t)
            @test abs(u[1] - x) <= 10 * tol * (1 + abs(x))
            @test abs(u[2] - (x + t^2)) <= 10 * tol * (1 + abs(x + t^2))
        end
    end
end

@testset "FBDF algebraic correction with a reused Newton matrix" begin
    # Newton keeps W after a small step change, so the factorization's step differs from dt.
    # The correction must still put a linear constraint 0 = z - x - t² exactly on g = 0.
    dae!(du, u, p, t) = (du[1] = -u[1]; du[2] = u[2] - u[1] - t^2; nothing)
    prob = ODEProblem(ODEFunction(dae!; mass_matrix = Diagonal([1.0, 0.0])), [1.0, 1.0], (0.0, 1.0))
    integ = init(prob, FBDF(); dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-8)
    step!(integ)
    cache, nlsolver = integ.cache, integ.cache.nlsolver
    alg_eqs = cache.alg_masks[2]
    for ratio in (1.0, 1.1, 0.9)
        integ.dt = ratio * OrdinaryDiffEqNonlinearSolve.get_W_γdt(nlsolver) / nlsolver.γ
        fval = [0.7, 0.3]   # g = 0.3 on the constraint row
        c = similar(fval)
        @test OrdinaryDiffEqBDF._fbdf_algebraic_correction!(c, fval, alg_eqs, integ, nlsolver)
        @test c[2] - c[1] ≈ 0.3 rtol = 1.0e-12   # J_alg c = g with J_alg = [-1 1]
    end
end

@testset "FBDF first-step sample on a coarse clock" begin
    # Three clock ticks at t0 = 1.7e9: t + dt/2 rounds to the second tick, so the sample must
    # be taken there (θ = 2/3), not at the chord's midpoint, or an exactly linear algebraic
    # trajectory shows a spurious half-tick residual. One tick has no interior sample (the
    # integrator itself refuses a step of eps(t), so only the sample is checked there).
    dae!(du, u, t0, t) = (du[1] = 0; du[2] = u[2] - (t - t0); nothing)
    f = ODEFunction(dae!; mass_matrix = Diagonal([1.0, 0.0]))
    t0 = 1.7e9
    @test OrdinaryDiffEqBDF._fbdf_interior_sample(t0, eps(t0)) === nothing
    @test OrdinaryDiffEqBDF._fbdf_interior_sample(t0, 3eps(t0)) == (t0 + 2eps(t0), 2 / 3)
    @test OrdinaryDiffEqBDF._fbdf_interior_sample(0.0, 0.5) == (0.25, 0.5)
    for ticks in (2, 3, 5)
        h = ticks * eps(t0)
        sol = solve(ODEProblem(f, zeros(2), (t0, t0 + h), t0), FBDF(); dt = h, abstol = 1.0e-8, reltol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test sol.stats.naccept == 1
        @test sol.stats.nreject == 0
        @test sol.u[end][2] == h
    end
    # Out of place, M = I: u′ = c s (1 - s), s = (t - t0) / h, vanishes at both ends of the
    # three-tick step, so r₁ = 0 and r₂ = -h f(t0 + θh) / (1 - θ) = -2hc/3 at θ = 2/3.
    h, c = 3eps(t0), 1.0e6
    bump(u, p, t) = c * ((t - t0) / h) * (1 - (t - t0) / h)
    integ = init(ODEProblem(bump, 0.0, (t0, t0 + 1.0)), FBDF(); dt = h)
    @test OrdinaryDiffEqBDF._fbdf_first_step_terkp1(integ, integ.uprev) ≈ -2h * c / 3
    # Out of place with Float32 state and Float64 clock: the sample time can sit off the
    # midpoint (θ ≠ 1/2), and the chord passed to the RHS must stay Float32.
    f32_scalar(u::Float32, p, t) = 1.0f0
    f32_vector(u::Vector{Float32}, p, t) = Float32[1.0f0]
    for (t_start, h) in ((0.0, 41943 * eps(t0)), (t0, 41943 * eps(t0)), (t0, 3eps(t0)))
        for (rhs, u0) in ((f32_scalar, 0.0f0), (f32_vector, Float32[0.0f0]))
            sol = solve(
                ODEProblem(rhs, u0, (t_start, t_start + h)),
                FBDF(; autodiff = AutoFiniteDiff());
                dt = h, abstol = 1.0e-8, reltol = 1.0e-8
            )
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == t_start + h
            @test sol.u[end] isa typeof(u0)
            @test all(abs.(sol.u[end] .- oftype.(u0, h)) .<= 1.0e-8 .+ 1.0e-8 .* abs.(oftype.(u0, h)))
        end
    end
    # The chord between nearly overflowing states stays finite off θ = 1/2.
    big = floatmax(Float64)
    for (a, b) in ((big, big), (big, prevfloat(big)), (-big, big))
        @test isfinite(OrdinaryDiffEqBDF._fbdf_chord(a, b, 2 / 3))
    end
end

@testset "FBDF steps short of a nearby time stop" begin
    # Four clock ticks of decay with time constant 100 ticks, the stop 50 ticks away.
    t0 = 1.5 * 2.0^40
    tick = eps(t0)
    tol = 1.0e-3
    for direction in (-1, 1), iip in (false, true)
        f = iip ? (du, u, p, t) -> (du[1] = -p * u[1]; nothing) : (u, p, t) -> -p .* u
        prob = ODEProblem(f, [1.0], (t0, t0 + direction * 50tick), direction / (100tick))
        integ = init(prob, FBDF(); dt = direction * 4tick, abstol = tol, reltol = tol, maxiters = 20)
        step!(integ)
        @test integ.stats.naccept == 1
        @test integ.stats.nreject == 0
        @test integ.t == t0 + direction * 4tick
        @test abs(integ.u[1] - exp(-0.04)) <= tol * (1 + 1.0)   # abstol + reltol * |uprev|
    end
end

@testset "FBDF with a scalar mass matrix matches its diagonal form" begin
    f!(du, u, p, t) = (du .= -2 .* u; nothing)
    function scalar_mass_solve(mass_matrix, adaptive)
        prob = ODEProblem(ODEFunction(f!; mass_matrix), [1.0, 2.0], (0.0, 1.0))
        return solve(
            prob, FBDF(); dt = 1.0e-3, adaptive, abstol = 1.0e-6, reltol = 1.0e-6,
            initializealg = SciMLBase.NoInit()
        )
    end
    for adaptive in (true, false)
        diagonal = scalar_mass_solve(Diagonal([2.0, 2.0]), adaptive)
        for M in (ScalarOperator(2.0), 2I)
            sol = scalar_mass_solve(M, adaptive)
            @test SciMLBase.successful_retcode(sol)
            @test sol.t[2] ≈ diagonal.t[2] rtol = 1.0e-14
            @test sol.u[2] ≈ diagonal.u[2] rtol = 1.0e-14
            @test sol.u[end] ≈ diagonal.u[end] rtol = 1.0e-12
        end
    end
end

@testset "FBDF with a nonseparated mass matrix starts from an inconsistent state" begin
    # The second row is a constraint 0 = u2 - 2u1, and no column of M is zero, so the
    # start is not projected. The differential part u1 + u2/4 is 1 at the start, and
    # the consistent state is (2/3, 4/3) with u1 + u2/4 = 1, so the exact endpoint is below.
    M = [1.0 0.25; 0.0 0.0]
    f!(du, u, p, t) = (du[1] = u[2]; du[2] = u[2] - 2u[1]; nothing)
    f(u, p, t) = [u[2], u[2] - 2u[1]]
    exact = (2 / 3) * exp(4 / 3) .* [1.0, 2.0]
    for prob in (
            ODEProblem(ODEFunction(f!; mass_matrix = M), [1.0, 0.0], (1000.0, 1001.0)),
            ODEProblem(ODEFunction(f; mass_matrix = M), [1.0, 0.0], (1000.0, 1001.0)),
        )
        sol = solve(
            prob, FBDF(); initializealg = SciMLBase.NoInit(),
            abstol = 1.0e-10, reltol = 1.0e-10
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 1001.0
        @test sol.u[end] ≈ exact rtol = 1.0e-6
    end
end
