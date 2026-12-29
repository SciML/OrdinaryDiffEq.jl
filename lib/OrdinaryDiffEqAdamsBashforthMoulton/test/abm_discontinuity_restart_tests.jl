using OrdinaryDiffEqAdamsBashforthMoulton, DiffEqBase, Test

# A callback that jumps `u` invalidates the multistep history: the stored `k`
# values describe the pre-jump trajectory, so continuing the Adams formula across
# the jump extrapolates through the discontinuity and excites the parasitic roots.
# The caches guard against this by resetting their step counter whenever
# `integrator.derivative_discontinuity` is set, which restarts the low-order
# startup procedure from the post-jump state.

f_iip(du, u, p, t) = (du[1] = -u[1])
f_oop(u, p, t) = -u

const u0_iip = [10.0]
const u0_oop = 10.0
const tjump = 4.0

reset_iip!(integrator) = (integrator.u[1] = u0_iip[1])
reset_oop!(integrator) = (integrator.u = u0_oop)

# u' = -u restarted from u0 at tjump repeats the initial value problem verbatim, so
# a correctly restarted multistep method must reproduce its own opening segment
# step for step. Any surviving pre-jump history shows up as a mismatch here.
@testset "fixed-step restart: $(nameof(typeof(alg)))" for alg in (
        AB3(), AB4(), AB5(), ABM32(), ABM43(), ABM54(),
    )
    @testset "$name" for (name, f, u0, affect!) in (
            ("in-place", f_iip, u0_iip, reset_iip!),
            ("out-of-place", f_oop, u0_oop, reset_oop!),
        )
        dt = 0.5
        cb = DiscreteCallback((u, t, integrator) -> t == tjump, affect!)
        reference = solve(
            ODEProblem(f, u0, (0.0, tjump)), alg; adaptive = false, dt
        )
        sol = solve(
            ODEProblem(f, u0, (0.0, 2tjump)), alg;
            callback = cb, tstops = [tjump], adaptive = false, dt
        )

        # `save_positions` stores the jump twice; the later save holds the reset state.
        jump = findlast(==(tjump), sol.t)
        @test sol.u[jump] == u0
        for k in 1:(length(reference.t) - 1)
            @test sol.t[jump + k] ≈ tjump + reference.t[1 + k]
            @test sol.u[jump + k] == reference.u[1 + k]
        end
    end
end

@testset "reinit! restart: $(nameof(typeof(alg)))" for alg in (
        AB3(), AB4(), AB5(), ABM32(), ABM43(), ABM54(),
    )
    for (f, u0) in ((f_iip, u0_iip), (f_oop, u0_oop))
        prob = ODEProblem(f, u0, (0.0, tjump))
        restarted = init(prob, alg; adaptive = false, dt = 0.5)
        fresh = init(prob, alg; adaptive = false, dt = 0.5)
        for _ in 1:6
            step!(restarted)
        end
        reinit!(restarted, copy(u0))
        for _ in 1:6
            step!(restarted)
            step!(fresh)
            @test restarted.u == fresh.u
        end
    end
end

# The adaptive variable-coefficient methods carry a variable-order divided-difference
# history rather than a step counter, so check the user-visible consequence instead:
# after the jump the solution must track the exact decay to the requested tolerance.
@testset "adaptive restart: $(nameof(typeof(alg)))" for alg in (
        VCAB3(), VCAB4(), VCAB5(), VCABM3(), VCABM4(), VCABM5(), VCABM(),
    )
    cb = DiscreteCallback((u, t, integrator) -> t == tjump, reset_iip!)
    sol = solve(
        ODEProblem(f_iip, u0_iip, (0.0, 2tjump)), alg;
        callback = cb, tstops = [tjump], abstol = 1.0e-8, reltol = 1.0e-8
    )
    exact(t) = u0_iip[1] * exp(-(t < tjump ? t : t - tjump))
    @test all(
        isapprox(sol.u[i][1], exact(sol.t[i]); atol = 1.0e-5)
            for i in eachindex(sol.t) if sol.t[i] != tjump
    )
end

@testset "d_discontinuities restart the history as a callback does" begin
    sw = [0.5, 1.0, 1.5, 2.0, 2.5]
    c(t) = isodd(count(<(t), sw))
    f!(du, u, p, t) = (du[1] = -3 * u[1] + c(t); nothing)
    prob = ODEProblem(f!, [0.0], (0.0, 3.0))
    # On each interval u relaxes exponentially towards c / 3.
    function exact(t)
        u, s = 0.0, 0.0
        for b in [filter(<(t), sw); t]
            ci = c((s + b) / 2)
            u = ci / 3 + (u - ci / 3) * exp(-3 * (b - s))
            s = b
        end
        return u
    end
    err(sol) = maximum(abs(u[1] - exact(t)) for (t, u) in zip(sol.t, sol.u))
    cb = DiscreteCallback(
        (u, t, integrator) -> t in sw, integrator -> nothing; save_positions = (false, false)
    )
    for alg in (VCAB3(), VCAB4(), VCAB5(), VCABM3(), VCABM4(), VCABM5())
        kw = (; reltol = 1.0e-8, abstol = 1.0e-11, d_discontinuities = sw)
        sol = solve(prob, alg; kw...)
        restarted = solve(prob, alg; kw..., callback = cb)
        @test sol.t == restarted.t
        @test sol.u == restarted.u
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 3.0
        @test err(sol) < 1.0e-6
    end
    for alg in (VCAB3(), VCAB4(), VCAB5(), VCABM3(), VCABM4(), VCABM5())
        sol = solve(prob, alg; reltol = 1.0e-8, abstol = 1.0e-11, tstops = sw, callback = cb)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 3.0
        @test err(sol) < 1.0e-6
    end
end

@testset "Rejected first trial after a declared discontinuity" begin
    T = 0.5
    f!(du, u, p, t) = (du[1] = t > T ? 1.0 : 0.0; nothing)
    prob = ODEProblem(f!, [0.0], (0.0, 1.0), Ref(true))
    isoutofdomain(u, p, t) = p[] && u[1] > 0.1
    integ = init(
        prob, VCABM4(); d_discontinuities = [T], dt = 0.125, dtmax = 0.125,
        reltol = 1.0e-8, abstol = 1.0e-10, isoutofdomain
    )
    step!(integ, T, true)
    nreject = integ.stats.nreject
    step!(integ)
    @test integ.stats.nreject > nreject
    @test integ.cache.step == 2
    @test only(integ.sol(integ.t, Val{1})) ≈ 1.0
    integ.p[] = false
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test only(integ.u) ≈ 0.5 atol = 1.0e-8
end
