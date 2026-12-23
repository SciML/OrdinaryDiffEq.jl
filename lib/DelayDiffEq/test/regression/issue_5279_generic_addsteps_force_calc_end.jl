using Test, DelayDiffEq, OrdinaryDiffEqLowStorageRK, OrdinaryDiffEqSSPRK, OrdinaryDiffEqVerner
using OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: NLNewton
using SciMLBase: ReturnCode

@testset "Generic _ode_addsteps! refreshes end slope during DDE fixed-point steps" begin
    prob_oop = DDEProblem(
        (u, h, p, t) -> -h(p, t - 0.1), 1.0, (p, t) -> 1.0, (0.0, 10.0);
        constant_lags = [0.1]
    )
    prob_iip = DDEProblem(
        (du, u, h, p, t) -> (du[1] = -h(p, t - 0.1)[1]; nothing),
        [1.0], (p, t) -> [1.0], (0.0, 10.0);
        constant_lags = [0.1]
    )
    ref = solve(prob_oop, MethodOfSteps(Vern9()); abstol = 1.0e-13, reltol = 1.0e-13)

    sol_oop = solve(prob_oop, MethodOfSteps(RDPK3Sp35()))
    @test sol_oop.retcode == ReturnCode.Success
    @test maximum(abs(sol_oop(t) - ref(t)) for t in 0:0.01:10) < 1.0e-3

    sol_iip = solve(prob_iip, MethodOfSteps(RDPK3Sp35()))
    @test sol_iip.retcode == ReturnCode.Success
    @test maximum(abs(sol_iip(t)[1] - ref(t)) for t in 0:0.01:10) < 1.0e-3

    # Exact linear solution u(t) = 1 + t with dt > lag
    prob_lin_oop = DDEProblem(
        (u, h, p, t) -> h(p, t - 0.1) - (t - 0.1), 1.0, (p, t) -> 1.0 + t, (0.0, 2.0);
        constant_lags = [0.1]
    )
    prob_lin_iip = DDEProblem(
        (du, u, h, p, t) -> (du[1] = h(p, t - 0.1)[1] - (t - 0.1); nothing),
        [1.0], (p, t) -> [1.0 + t], (0.0, 2.0);
        constant_lags = [0.1]
    )
    for alg in (RDPK3Sp35(), SSPRK53(), SSPRK104())
        sol_l_oop = solve(prob_lin_oop, MethodOfSteps(alg); dt = 0.25, adaptive = false)
        @test sol_l_oop.retcode == ReturnCode.Success
        @test maximum(abs(sol_l_oop(t) - (1.0 + t)) for t in 0:0.05:2.0) < 1.0e-10

        sol_l_iip = solve(prob_lin_iip, MethodOfSteps(alg); dt = 0.25, adaptive = false)
        @test sol_l_iip.retcode == ReturnCode.Success
        @test maximum(abs(sol_l_iip(t)[1] - (1.0 + t)) for t in 0:0.05:2.0) < 1.0e-10
    end
end

@testset "SDIRK2 MethodOfSteps keeps in-place and scalar interpolants aligned" begin
    f_ip!(du, u, h, p, t) = (du[1] = -h(p, t - 1; idxs = 1); nothing)
    f_scalar(u, h, p, t) = -h(p, t - 1)
    h_ip(p, t; idxs = 1) = 0.0
    h_scalar(p, t) = 0.0
    prob_ip = DDEProblem(f_ip!, [1.0], h_ip, (0.0, 10.0); constant_lags = [1.0])
    prob_scalar = DDEProblem(f_scalar, 1.0, h_scalar, (0.0, 10.0); constant_lags = [1.0])
    alg = MethodOfSteps(SDIRK2(nlsolve = NLNewton(fast_convergence_cutoff = 0)))
    sol_ip = solve(prob_ip, alg; dt = 0.1)
    sol_scalar = solve(prob_scalar, alg; dt = 0.1)
    ts = 0:0.1:10
    @test sol_ip.retcode == ReturnCode.Success
    @test sol_scalar.retcode == ReturnCode.Success
    @test sol_ip(ts, idxs = 1) ≈ sol_scalar(ts)
    @test sol_ip.t ≈ sol_scalar.t
    @test sol_ip[1, :] ≈ sol_scalar.u
end
