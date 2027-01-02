using StochasticDiffEqMilstein
using StochasticDiffEqMilstein.SciMLBase: init, step!, SDEProblem, solve, successful_retcode, DiscreteCallback
using DiffEqNoiseProcess: NoiseGrid
using OrdinaryDiffEqCore: get_EEst
using LinearAlgebra: norm
using Test

f_const(u, p, t) = one(u)
g_zero(u, p, t) = zero(u)
f_zero(u, p, t) = zero(u)
g_time(u, p, t) = 1 + t
f_ou(u, p, t) = -u
g_ou(u, p, t) = one(u)
f_gbm(u, p, t) = p.mu .* u
g_gbm(u, p, t) = p.sigma .* u
f_gbm!(du, u, p, t) = (du .= p.mu .* u)
g_gbm!(du, u, p, t) = (du .= p.sigma .* u)
f_sqrt(u, p, t) = sqrt(u)
f_sqrt!(du, u, p, t) = (du .= sqrt.(u))
g_lin(u, p, t) = -3u
g_lin!(du, u, p, t) = (du .= -3 .* u)
rms(v, t) = norm(v) / sqrt(length(v))

@testset "RKMilGeneral adaptive scalar and diagonal error estimates" begin
    @testset "zero diffusion and constant drift" begin
        for w in (-1.0, 1.0)
            noise = NoiseGrid([0.0, 1.0], [0.0, w], [0.0, 0.0])
            prob = SDEProblem(f_const, g_zero, 1.0, (0.0, 1.0); noise)
            sol = solve(prob, RKMilGeneral(); dt = 1.0, abstol = 0.01, reltol = 0.0)
            @test successful_retcode(sol)
            @test sol.u[end] == 2.0
            @test sol.stats.nreject == 0
            @test sol.stats.naccept == 1
        end
    end

    @testset "mixed time/noise terms with additive diffusion" begin
        # The respective trial defects are ∫₀ʰ s dWₛ and -∫₀ʰ Wₛ ds.
        # Both have variance h³/3.
        h = 1 / 4
        for (f, g) in ((f_zero, g_time), (f_ou, g_ou))
            noise = NoiseGrid([0.0, h], [0.0, 0.0], [0.0, 0.0])
            prob = SDEProblem(f, g, 0.0, (0.0, h); noise)
            integ = init(prob, RKMilGeneral(); dt = h, abstol = 1.0, reltol = 0.0)
            step!(integ)
            @test integ.t == h
            @test get_EEst(integ) ≈ sqrt(h^3 / 3)
        end
    end

    @testset "component tolerances and adaptive cache parity" begin
        # Component 1 has only constant drift zero. Its tiny tolerance
        # must not restrict the step for the noisy second component.
        u0 = [1.0, 2.0]
        p = (mu = [0.0, 0.0], sigma = [0.0, 0.5])
        abstol = [1.0e-9, 1.0]
        reltol = [1.0e-10, 0.25]
        for h in (1 / 4, 1 / 16)
            # With W^2 = 4h, J = 3h/2 and the correction coefficient is sigma^2*u0.
            # The error estimator should use the centered J's RMS, h/sqrt(2).
            expected = rms([0.0, 0.5 * h / sqrt(2) / 1.5], 0.0)
            for sign in (-1.0, 1.0)
                dW = [0.0, 2 * sign * sqrt(h)]
                noise_oop = NoiseGrid([0.0, h], [zero(u0), dW], [zero(u0), zero(u0)])
                noise_iip = NoiseGrid([0.0, h], [zero(u0), dW], [zero(u0), zero(u0)])
                oop = SDEProblem(f_gbm, g_gbm, u0, (0.0, h), p; noise = noise_oop)
                iip = SDEProblem(f_gbm!, g_gbm!, copy(u0), (0.0, h), p; noise = noise_iip)
                args = (; dt = h, abstol, reltol, internalnorm = rms)
                integrator_oop = init(oop, RKMilGeneral(); args...)
                integrator_iip = init(iip, RKMilGeneral(); args...)
                step!(integrator_oop)
                step!(integrator_iip)
                @test integrator_oop.t == integrator_iip.t == h
                @test integrator_oop.u ≈ integrator_iip.u
                @test get_EEst(integrator_oop) ≈ expected
                @test get_EEst(integrator_iip) ≈ expected
            end
        end
    end

    @testset "adaptive probe leaving the drift domain" begin
        # The drift probe K + sqrt(dt) * g(u0) = -0.25 leaves the domain of
        # sqrt at dt = 0.25, so the trial step must be rejected and retried
        # with a smaller step instead of throwing.
        noise_oop = NoiseGrid([0.0, 0.25], [0.0, -0.5], [0.0, 0.0])
        noise_iip = NoiseGrid([0.0, 0.25], [[0.0], [-0.5]], [[0.0], [0.0]])
        prob_oop = SDEProblem(f_sqrt, g_lin, 1.0, (0.0, 0.25); noise = noise_oop)
        prob_iip = SDEProblem(f_sqrt!, g_lin!, [1.0], (0.0, 0.25); noise = noise_iip)
        for prob in (prob_oop, prob_iip)
            sol = solve(prob, RKMilGeneral(); dt = 0.25, abstol = 10.0, reltol = 0.0)
            @test successful_retcode(sol)
            @test sol.t[end] == 0.25
            accepted = Iterators.flatten(u isa AbstractArray ? u : [u] for u in sol.u)
            @test all(x -> isfinite(x) && x > 0, accepted)

            times = Float64[]
            callback = DiscreteCallback(
                (u, t, integrator) -> true, integrator -> push!(times, integrator.t);
                save_positions = (false, false)
            )
            forced = solve(
                prob, RKMilGeneral(); dt = 0.25, dtmin = 0.25, force_dtmin = true,
                abstol = 10.0, reltol = 0.0, maxiters = 25, callback
            )
            @test successful_retcode(forced)
            @test forced.t[end] == 0.25
            @test forced.u[end] == 2.75 .* oneunit.(prob.u0)
            @test forced.stats.naccept == 1
            @test times == [0.25]
        end
    end
end
