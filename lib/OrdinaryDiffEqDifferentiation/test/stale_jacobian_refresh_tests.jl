using OrdinaryDiffEqSDIRK, OrdinaryDiffEqDifferentiation, OrdinaryDiffEqCore
using OrdinaryDiffEqCore: TryAgain, Convergence
using SciMLBase, Test

@testset "do_newJW refreshes stale Jacobians" begin
    function rober!(du, u, p, t)
        k1, k2, k3 = p
        du[1] = -k1 * u[1] + k3 * u[2] * u[3]
        du[2] = k1 * u[1] - k2 * u[2]^2 - k3 * u[2] * u[3]
        du[3] = k2 * u[2]^2
        return nothing
    end
    prob = ODEProblem(rober!, [1.0, 0.0, 0.0], (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4))
    integ = init(prob, KenCarp4(); abstol = 1.0e-8, reltol = 1.0e-5)
    while integ.iter <= 1 || integ.success_iter < 1
        step!(integ)
    end
    nl = integ.cache.nlsolver

    # Force a non-small step change (!smallstepchange) and stale J_t
    nl.cache.J_t = integ.t - 1.0
    nl.cache.W_γdt = 10.0 * nl.γ * integ.dt
    nl.cache.J_iter = integ.success_iter
    nl.status = TryAgain
    # TryAgain must refresh J even when !smallstepchange
    @test OrdinaryDiffEqDifferentiation.do_newJW(integ, integ.alg, nl, false) == (true, true)

    # MSBJ = 50: rebuilding W refreshes J once >= 50 accepted steps elapsed
    nl.status = Convergence
    nl.cache.J_iter = integ.success_iter - 49
    @test OrdinaryDiffEqDifferentiation.do_newJW(integ, integ.alg, nl, false) == (false, true)
    # Rejected attempts inflate `iter` without advancing `success_iter` and must not age J
    saved_iter = integ.iter
    integ.iter = integ.success_iter + 60
    nl.cache.J_iter = integ.success_iter - 1
    @test OrdinaryDiffEqDifferentiation.do_newJW(integ, integ.alg, nl, false) == (false, true)
    integ.iter = saved_iter
    nl.cache.J_iter = integ.success_iter - 50
    @test OrdinaryDiffEqDifferentiation.do_newJW(integ, integ.alg, nl, false) == (true, true)
    nl.cache.J_iter = integ.success_iter + 1
    @test OrdinaryDiffEqDifferentiation.do_newJW(integ, integ.alg, nl, false) == (true, true)

    # Actual refresh stamps `success_iter`, and `reinit!` resets safely
    OrdinaryDiffEqDifferentiation.update_W!(nl, integ, integ.cache, nl.γ * integ.dt, false)
    @test nl.cache.J_iter == integ.success_iter
    reinit!(integ)
    step!(integ)
    @test nl.cache.J_iter == 0 || nl.cache.J_iter <= integ.success_iter
end

@testset "Stiff E5 completes with stale-J refresh" begin
    function e5!(du, u, p, t)
        prod1 = 7.89e-10 * u[1]
        prod2 = 1.1e7 * u[1] * u[3]
        prod3 = 1.13e9 * u[2] * u[3]
        prod4 = 1.13e3 * u[4]
        du[1] = -prod1 - prod2
        du[2] = prod1 - prod3
        du[4] = prod2 - prod4
        du[3] = du[2] - du[4]
        return nothing
    end
    prob = ODEProblem(e5!, [1.76e-3, 0.0, 0.0, 0.0], (0.0, 1.0e10))
    for alg in (TRBDF2(), Kvaerno5())
        sol = solve(
            prob, alg;
            abstol = 1.7e-28, reltol = 10.0^(-6.5),
            save_everystep = false, maxiters = 100_000,
        )
        @test sol.retcode == ReturnCode.Success
        @test sol.stats.njacs > 50
    end
    sol_kc = solve(
        prob, KenCarp47();
        abstol = 1.7e-28, reltol = 10.0^(-6.5),
        save_everystep = false, maxiters = 100_000,
    )
    @test sol_kc.retcode == ReturnCode.Success
    @test sol_kc.stats.naccept < 8000
end
