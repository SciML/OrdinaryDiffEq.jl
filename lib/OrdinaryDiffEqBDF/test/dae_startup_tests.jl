using OrdinaryDiffEqBDF, Test
using SciMLBase: CheckInit, DAEFunction, DAEProblem, ReturnCode, successful_retcode, value

@testset "DFBDF startup Newton seed" begin
    branch(du, u, p, t) = [du[1], u[2]^2 - 1]
    function branch!(out, du, u, p, t)
        out[1] = du[1]
        out[2] = u[2]^2 - 1
        return nothing
    end
    positive(du, u, p, t) = [du[1] + 100u[1] + log(u[1])]
    function positive!(out, du, u, p, t)
        out[1] = du[1] + 100u[1] + log(u[1])
        return nothing
    end
    function bounded_rate(du, t)
        du > -1 || throw(DomainError(du))
        return du - 4 * (1 - t)
    end
    bounded(du, u, p, t) = [bounded_rate(du[1], t), u[2] - u[1]]
    function bounded!(out, du, u, p, t)
        out[1] = bounded_rate(du[1], t)
        out[2] = u[2] - u[1]
        return nothing
    end

    for (iip, branch_residual, positive_residual, bounded_residual) in (
            (true, branch!, positive!, bounded!), (false, branch, positive, bounded),
        )
        for (adaptive, differential_vars) in ((true, nothing), (false, nothing), (false, [true, false]))
            @testset "Branch selection (in-place=$iip, adaptive=$adaptive, mask=$differential_vars)" begin
                prob = DAEProblem(
                    DAEFunction{iip}(branch_residual), [0.0, -2.0], [0.0, 1.0], (0.0, 1.0);
                    differential_vars
                )
                sol = solve(prob, DFBDF(); dt = 1.0, adaptive)
                @test successful_retcode(sol) && sol.t[end] == 1.0
                @test sol.u[end] == [0.0, 1.0]
            end
        end
        @testset "Residual domain (in-place=$iip)" begin
            h = 0.02
            prob = DAEProblem(
                DAEFunction{iip}(positive_residual), [-100.0], [1.0], (0.0, h);
                differential_vars = [true]
            )
            sol = solve(prob, DFBDF(); dt = h, adaptive = false, abstol = 1.0e-12, reltol = 1.0e-12)
            @test successful_retcode(sol) && sol.t[end] == h
            # The unique positive root of (u - 1)/h + 100u + log(u) = 0.
            @test only(sol.u[end]) ≈ 0.3405153 atol = 1.0e-7
        end
        @testset "Error estimate derivative domain (in-place=$iip)" begin
            prob = DAEProblem(
                DAEFunction{iip}(bounded_residual), [4.0, 4.0], [0.0, 0.0], (0.0, 1.0);
                differential_vars = [true, false]
            )
            # At h = 1 the auxiliary derivative is -2 and the fallback accepts
            # the zero BDF1 increment. At h = 0.9 the nonzero increment makes
            # the fallback reject, so the solve resolves x(1) = y(1) = 2.
            for (dt, expected) in ((1.0, 0.0), (0.9, 2.0))
                sol = solve(prob, DFBDF(); dt, abstol = 1.0e-8, reltol = 1.0e-8)
                @test successful_retcode(sol) && sol.t[end] == 1.0
                @test sol.u[end] ≈ fill(expected, 2) rtol = 1.0e-6
            end
        end
    end
end

@testset "DFBDF startup fallback" begin
    constant_rate(du, u, p, t) = [du[1] - 1, u[2] - u[1]]
    function constant_rate!(out, du, u, p, t)
        out[1] = du[1] - 1
        out[2] = u[2] - u[1]
        return nothing
    end
    decay(du, u, p, t) = [du[1] + u[1], u[2] - 1]
    function decay!(out, du, u, p, t)
        out[1] = du[1] + u[1]
        out[2] = u[2] - 1
        return nothing
    end
    function bounded_rate(du, elapsed)
        value(du) <= 1.25elapsed || throw(DomainError(du))
        return du - elapsed
    end
    bounded(du, u, t0, t) = [bounded_rate(du[1], t - t0), u[2] - u[1]]
    function bounded!(out, du, u, t0, t)
        out[1] = bounded_rate(du[1], t - t0)
        out[2] = u[2] - u[1]
        return nothing
    end

    t0 = 14400.0
    tspan = (t0, t0 + 0.01)
    kw = (; dt = 1.0e-3, abstol = 1.0e-8, reltol = 1.0e-8, initializealg = CheckInit())
    for (iip, rate, decay_residual, bounded_residual) in (
            (true, constant_rate!, decay!, bounded!), (false, constant_rate, decay, bounded),
        )
        for differential_vars in (nothing, [true, false])
            @testset "Constant rate (in-place=$iip, mask=$differential_vars)" begin
                prob = DAEProblem(
                    DAEFunction{iip}(rate), [1.0, -1.0e6], [0.0, 0.0], tspan; differential_vars
                )
                sol = solve(prob, DFBDF(); kw...)
                @test sol.retcode == ReturnCode.Success && sol.t[end] == last(tspan)
                @test sol.stats.nreject == 0
                @test sol.u[end] ≈ fill(last(tspan) - t0, 2)
            end
        end
        @testset "Decay without a mask (in-place=$iip)" begin
            prob = DAEProblem(DAEFunction{iip}(decay_residual), [-1.0, -1.0e6], [1.0, 1.0], tspan)
            sol = solve(prob, DFBDF(); kw...)
            @test sol.retcode == ReturnCode.Success && sol.t[end] == last(tspan)
            @test sol.stats.nreject == 0
            @test sol.u[end][1] ≈ exp(t0 - last(tspan)) atol = 1.0e-5
            @test sol.u[end][2] ≈ 1.0
        end
        @testset "Derivative domain scales with the step (in-place=$iip)" begin
            t_end = t0 + 0.02
            prob = DAEProblem(
                DAEFunction{iip}(bounded_residual), zeros(2), zeros(2), (t0, t_end), t0;
                differential_vars = [true, false]
            )
            sol = solve(prob, DFBDF(); kw...)
            @test sol.retcode == ReturnCode.Success && sol.t[end] == t_end
            # The auxiliary derivative is 1.5h, while the BDF1 trial uses h.
            h = (t0 + kw.dt) - t0
            @test length(sol.t) > 1 && sol.t[2] == t0 + kw.dt && sol.u[2] ≈ fill(h^2, 2)
            @test sol.u[end] ≈ fill((t_end - t0)^2 / 2, 2) atol = 1.0e-6
        end
    end
end
