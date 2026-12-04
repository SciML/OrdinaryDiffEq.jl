using OrdinaryDiffEqBDF, Test
using SciMLBase: DAEFunction, DAEProblem, successful_retcode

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
            # At h = 1 the BDF1 derivative is zero and the error solve tries -2.
            sol = solve(prob, DFBDF(); dt = 1.0, abstol = 1.0e-8, reltol = 1.0e-8)
            @test successful_retcode(sol) && sol.t[end] == 1.0
            # Integrating x′ = 4(1 - t) gives x(1) = y(1) = 2.
            @test sol.u[end] ≈ [2.0, 2.0] rtol = 1.0e-6
        end
    end
end
