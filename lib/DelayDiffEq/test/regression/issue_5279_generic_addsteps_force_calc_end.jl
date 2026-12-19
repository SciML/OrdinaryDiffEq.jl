using Test, DelayDiffEq, OrdinaryDiffEqLowStorageRK, OrdinaryDiffEqSSPRK, OrdinaryDiffEqVerner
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
