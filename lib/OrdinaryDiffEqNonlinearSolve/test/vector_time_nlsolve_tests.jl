using OrdinaryDiffEqCore: BatchTime, batch_stats
using OrdinaryDiffEqSDIRK: ImplicitEuler, KenCarp4, Kvaerno4, SDIRK2, TRBDF2
using SciMLBase: ODEProblem, ReturnCode, init, solve, solve!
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

@testset "Vector-time masked NLNewton for SDIRK/ESDIRK" begin
    u0 = [2.0 1.5 0.5 2.2; 0.0 -0.5 1.0 0.3]
    t0 = [0.0, 0.2, 0.5, 0.1]
    tf = [1.5, 1.8, 0.5, 2.0]
    mus = [1.0, 10.0, 5.0, 30.0]

    for alg in (TRBDF2(), KenCarp4(), Kvaerno4(), SDIRK2())
        prob = ODEProblem(vdp!, u0, (t0, tf), mus)
        sol = solve(prob, alg; dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
        @test sol.retcode == ReturnCode.Success
        for i in 1:4
            ssol = solve(ODEProblem(vdp!, u0[:, i], (t0[i], tf[i]), mus[i]), alg; dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
            @test maximum(abs.(sol.u[end][:, i] .- ssol.u[end])) < 5.0e-4
        end
    end

    # ImplicitEuler (first-order) at tight tolerance
    prob_ie = ODEProblem(vdp!, u0, (t0, tf), mus)
    sol_ie = solve(prob_ie, ImplicitEuler(); dt = 0.01, abstol = 1.0e-10, reltol = 1.0e-8)
    @test sol_ie.retcode == ReturnCode.Success

    @testset "Failure isolation in masked Newton" begin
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
        integ = init(prob, Kvaerno4(); dt = [0.05, 0.05, 0.05], abstol = 1.0e-7, reltol = 1.0e-5, dtmin = 1.0e-8)
        sol = solve!(integ)
        st = batch_stats(integ)
        @test st.retcode[1] == ReturnCode.Success
        @test st.retcode[3] == ReturnCode.Success
        @test st.retcode[2] != ReturnCode.Success
        @test abs(sol.u[end][1, 1] - exp(-1.0)) < 1.0e-5
        @test abs(sol.u[end][1, 3] - 3 * exp(-1.0)) < 1.0e-5
    end

    @testset "Custom VectorTimeLinearSolve protocol" begin
        using LinearAlgebra: factorize, ldiv!
        using SciMLBase: remake

        struct MockNLVectorTimeLinearSolve
            counts::Dict{Symbol, Int}
        end
        function (::MockNLVectorTimeLinearSolve)(::Val{:init}, W)
            return similar(W, Int, (size(W, 1), size(W, 3)))
        end
        function (m::MockNLVectorTimeLinearSolve)(::Val{:factor}, pivots, W, active, failed)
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
        function (m::MockNLVectorTimeLinearSolve)(::Val{:solve}, pivots, dest, W, rhs, active, failed)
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
        custom_ls = MockNLVectorTimeLinearSolve(counts)
        alg = remake(TRBDF2(); linsolve = custom_ls)
        prob = ODEProblem(vdp!, u0, (t0, tf), mus)
        sol = solve(prob, alg; dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
        @test sol.retcode == ReturnCode.Success
        @test counts[:factor] > 0
        @test counts[:solve] > 0
        for i in 1:4
            ssol = solve(ODEProblem(vdp!, u0[:, i], (t0[i], tf[i]), mus[i]), TRBDF2(); dt = 0.01, abstol = 1.0e-8, reltol = 1.0e-6)
            @test maximum(abs.(sol.u[end][:, i] .- ssol.u[end])) < 5.0e-4
        end
    end
end
