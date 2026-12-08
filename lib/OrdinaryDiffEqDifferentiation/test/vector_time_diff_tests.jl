using ADTypes: AutoFiniteDiff, AutoForwardDiff
using OrdinaryDiffEqCore: BatchTime, batch_stats
using OrdinaryDiffEqRosenbrock: Rodas4, Rodas5P, Rosenbrock23, ROS3P
using SciMLBase: ODEFunction, ODEProblem, ReturnCode, init, solve, solve!
using Test

function vdp!(du, u, p, t)
    if t isa BatchTime
        mu = transpose(p)
        tt = transpose(t.values)
        u1 = @view u[1:1, :]
        u2 = @view u[2:2, :]
        du1 = @view du[1:1, :]
        du2 = @view du[2:2, :]
        @. du1 = u2
        @. du2 = mu * ((1 - u1^2) * u2 - u1) + 0.1 * sin(tt)
    else
        du[1] = u[2]
        du[2] = p * ((1 - u[1]^2) * u[2] - u[1]) + 0.1 * sin(t)
    end
    return nothing
end

function vdp_jac!(J, u, p, t)
    if t isa BatchTime
        for b in axes(u, 2)
            mu = p[b]
            u1, u2 = u[1, b], u[2, b]
            J[1, 1, b] = 0.0
            J[1, 2, b] = 1.0
            J[2, 1, b] = -mu * (2 * u1 * u2 + 1)
            J[2, 2, b] = mu * (1 - u1^2)
        end
    else
        J[1, 1] = 0.0
        J[1, 2] = 1.0
        J[2, 1] = -p * (2 * u[1] * u[2] + 1)
        J[2, 2] = p * (1 - u[1]^2)
    end
    return nothing
end

function vdp_tgrad!(dT, u, p, t)
    if t isa BatchTime
        for b in axes(u, 2)
            dT[1, b] = 0.0
            dT[2, b] = 0.1 * cos(t.values[b])
        end
    else
        dT[1] = 0.0
        dT[2] = 0.1 * cos(t)
    end
    return nothing
end

@testset "Vector-time Rosenbrock differentiation and linear solve" begin
    u0 = [2.0 1.5 0.5 2.2; 0.0 -0.5 1.0 0.3]
    t0 = [0.0, 0.2, 0.5, 0.1]
    tf = [1.5, 1.8, 0.5, 2.0]
    mus = [1.0, 10.0, 5.0, 30.0]

    for alg in (Rodas5P(), Rosenbrock23(), Rodas4(), ROS3P(), Rodas5P(autodiff = AutoFiniteDiff()), Rodas5P(autodiff = AutoForwardDiff(; chunksize = 1)))
        prob = ODEProblem(vdp!, u0, (t0, tf), mus)
        sol = solve(prob, alg; dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
        @test sol.retcode == ReturnCode.Success
        for i in 1:4
            ssol = solve(ODEProblem(vdp!, u0[:, i], (t0[i], tf[i]), mus[i]), alg; dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
            @test maximum(abs.(sol.u[end][:, i] .- ssol.u[end])) < 1.0e-6
        end
    end

    @testset "Analytic jac and tgrad" begin
        f = ODEFunction(vdp!; jac = vdp_jac!, tgrad = vdp_tgrad!)
        prob = ODEProblem(f, u0, (t0, tf), mus)
        sol = solve(prob, Rodas5P(); dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
        @test sol.retcode == ReturnCode.Success
        for i in 1:4
            sf = ODEFunction(vdp!; jac = vdp_jac!, tgrad = vdp_tgrad!)
            ssol = solve(ODEProblem(sf, u0[:, i], (t0[i], tf[i]), mus[i]), Rodas5P(); dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
            @test maximum(abs.(sol.u[end][:, i] .- ssol.u[end])) < 1.0e-8
        end
    end

    @testset "Failure isolation in stiff Rosenbrock" begin
        function blowup!(du, u, p, t)
            if t isa BatchTime
                c = transpose(p)
                @. du = c * u^2 - (1 - abs(sign(c))) * u
            else
                du[1] = p * u[1]^2 - (1 - abs(sign(p))) * u[1]
            end
            return nothing
        end
        prob = ODEProblem(blowup!, [1.0 2.0 3.0], ([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]), [0.0, 1.0, 0.0])
        integ = init(prob, Rodas5P(); dt = [0.05, 0.05, 0.05], abstol = 1.0e-7, reltol = 1.0e-5, dtmin = 1.0e-8)
        sol = solve!(integ)
        st = batch_stats(integ)
        @test st.retcode[1] == ReturnCode.Success
        @test st.retcode[3] == ReturnCode.Success
        @test st.retcode[2] != ReturnCode.Success
        @test abs(sol.u[end][1, 1] - exp(-1.0)) < 1.0e-6
        @test abs(sol.u[end][1, 3] - 3 * exp(-1.0)) < 1.0e-6
    end

    @testset "Custom VectorTimeLinearSolve protocol" begin
        using LinearAlgebra: factorize, ldiv!
        using SciMLBase: remake

        struct MockVectorTimeLinearSolve
            counts::Dict{Symbol, Int}
        end
        function (::MockVectorTimeLinearSolve)(::Val{:init}, W)
            return similar(W, Int, (size(W, 1), size(W, 3)))
        end
        function (m::MockVectorTimeLinearSolve)(::Val{:factor}, pivots, W, active, failed)
            m.counts[:factor] += 1
            for col in axes(W, 3)
                if active[col] && !failed[col]
                    if !all(isfinite, view(W, :, :, col))
                        failed[col] = true
                    end
                end
            end
            return nothing
        end
        function (m::MockVectorTimeLinearSolve)(::Val{:solve}, pivots, dest, W, rhs, active, failed)
            m.counts[:solve] += 1
            for col in axes(W, 3)
                if active[col] && !failed[col]
                    F = factorize(view(W, :, :, col))
                    ldiv!(view(dest, :, col), F, view(rhs, :, col))
                else
                    fill!(view(dest, :, col), zero(eltype(dest)))
                end
            end
            return nothing
        end

        counts = Dict(:factor => 0, :solve => 0)
        custom_ls = MockVectorTimeLinearSolve(counts)
        alg = remake(Rodas5P(); linsolve = custom_ls)
        prob = ODEProblem(vdp!, u0, (t0, tf), mus)
        sol = solve(prob, alg; dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
        @test sol.retcode == ReturnCode.Success
        @test counts[:factor] > 0
        @test counts[:solve] > 0
        for i in 1:4
            ssol = solve(ODEProblem(vdp!, u0[:, i], (t0[i], tf[i]), mus[i]), Rodas5P(); dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
            @test maximum(abs.(sol.u[end][:, i] .- ssol.u[end])) < 1.0e-6
        end

        function inf_jac!(J, u, p, t)
            vdp_jac!(J, u, p, t)
            for b in axes(J, 3)
                p[b] < 0 && (J[1, 1, b] = Inf)
            end
            return nothing
        end
        counts2 = Dict(:factor => 0, :solve => 0)
        f_inf = ODEFunction(vdp!; jac = inf_jac!, tgrad = vdp_tgrad!)
        prob_inf = ODEProblem(f_inf, [2.0 1.5; 0.0 -0.5], ([0.0, 0.0], [0.5, 0.5]), [1.0, -1.0])
        integ_inf = init(prob_inf, remake(Rodas5P(); linsolve = MockVectorTimeLinearSolve(counts2)); dt = 0.05, abstol = 1.0e-7, reltol = 1.0e-5, dtmin = 1.0e-4)
        sol_inf = solve!(integ_inf)
        st_inf = batch_stats(integ_inf)
        @test st_inf.retcode[1] == ReturnCode.Success
        @test st_inf.retcode[2] != ReturnCode.Success
    end
end
