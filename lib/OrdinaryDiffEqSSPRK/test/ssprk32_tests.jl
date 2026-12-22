using OrdinaryDiffEqSSPRK, Test
using OrdinaryDiffEqCore: ssp_coefficient

@testset "SSPRK32" begin
    alg = SSPRK32()
    @test ssp_coefficient(alg) == 2

    @testset "Second-order convergence and interpolation" begin
        f(u, p, t) = 2t .+ u
        f!(du, u, p, t) = (du .= 2t .+ u; nothing)
        exact(t) = 3exp(t) - 2t - 2
        for rhs in (f, f!), dense in (false, true)
            prob = ODEProblem(rhs, [1.0], (0.0, 1.0))
            coarse = solve(prob, alg; dt = 1 / 16, dense)
            fine = solve(prob, alg; dt = 1 / 32, dense)
            @test fine.retcode === ReturnCode.Success
            @test abs(only(coarse.u[end]) - exact(1)) >
                3.8 * abs(only(fine.u[end]) - exact(1))
            if dense
                t = 0.6875 + 1 / 128
                @test abs(only(coarse(t)) - exact(t)) >
                    3.8 * abs(only(fine(t)) - exact(t))
            end
        end
    end

    @testset "Periodic upwind advection at CFL = 2" begin
        function upwind!(du, u, p, t)
            du[1] = 4 * (u[end] - u[1])
            for i in 2:length(u)
                du[i] = 4 * (u[i - 1] - u[i])
            end
            return nothing
        end
        upwind(u, p, t) = (du = similar(u); upwind!(du, u, p, t); du)
        variation(u) = sum(abs, diff(u)) + abs(u[1] - u[end])
        u0 = [0.0, 0.0, 0.0, 1.0]
        for rhs in (upwind!, upwind)
            prob = ODEProblem(rhs, u0, (0.0, 1.0))
            sol = solve(prob, alg; dt = 0.5)
            @test sol.retcode === ReturnCode.Success
            # Three Euler half steps shift the pulse three cells around the grid.
            @test sol.u[2] ≈ [0.0, 0.0, 2 / 3, 1 / 3]
            @test all(u -> sum(u) ≈ sum(u0), sol.u)
            @test all(<=(8eps()), diff(variation.(sol.u)))
        end
    end

    @testset "In-place stage and step limiters" begin
        stage_times = Float64[]
        step_times = Float64[]
        stage_limiter(u, integ, p, t) = (push!(stage_times, t); nothing)
        step_limiter(u, integ, p, t) = (push!(step_times, t); nothing)
        f!(du, u, p, t) = (du .= u; nothing)
        prob = ODEProblem(f!, [1.0], (0.0, 0.5))
        sol = solve(prob, alg; dt = 0.5, stage_limiter, step_limiter)
        @test sol.retcode === ReturnCode.Success
        @test stage_times == [0.25, 0.5, 0.5]
        @test step_times == [0.5]
    end
end
