using OrdinaryDiffEqStabilizedIRK
using OrdinaryDiffEqCore
using SciMLBase: FullSpecialize, SplitFunction, ODEFunction
using AllocCheck
using LinearAlgebra
using LinearSolve: KrylovJL_GMRES
using JLArrays: JLArray, allowscalar
using Test

@testset "IRKC with a dense device-backed identity mass matrix" begin
    function measure_step(u0, mass_matrix)
        f1!(du, u, p, t) = (du .= -2 .* u; nothing)
        f2!(du, u, p, t) = (fill!(du, 0); nothing)
        f = SplitFunction(f1!, f2!; mass_matrix)
        prob = SplitODEProblem(f, u0, (0.0, 0.03))
        alg = IRKC(
            linsolve = KrylovJL_GMRES(), concrete_jac = false,
            eigen_est = integrator -> (integrator.eigen_est = 1.0)
        )
        integrator = init(prob, alg; dt = 0.01, save_everystep = false)
        step!(integrator)
        SciMLBase.set_proposed_dt!(integrator, 0.01)
        bytes = @allocated step!(integrator)
        sol = solve!(integrator)
        @test SciMLBase.successful_retcode(sol)
        @test maximum(abs, sol.u[end] .- exp(-0.06)) < 1.0e-5
        return bytes
    end

    fetch(
        @async begin
            allowscalar(false)
            n = 128
            u0 = JLArray(ones(n))
            dense_identity = JLArray(Matrix{Float64}(I, n, n))
            uniform_bytes = measure_step(u0, I)
            dense_bytes = measure_step(u0, dense_identity)
            @test dense_bytes - uniform_bytes < sizeof(Float64) * n^2
        end
    )
end

@testset "StabilizedIRK Allocation Tests" begin
    A = [-10.0 0.5; 0.0 -2.0]
    function f1!(du, u, p, t)
        mul!(du, A, u)
    end
    function f2!(du, u, p, t)
        du[1] = 0.0
        du[2] = 0.0
    end

    ff = SplitFunction{true}(
        ODEFunction{true, FullSpecialize}(f1!),
        ODEFunction{true, FullSpecialize}(f2!)
    )
    prob = SplitODEProblem(ff, [1.0, 1.0], (0.0, 1.0))

    @testset "IRKC perform_step! Static Analysis" begin
        integrator = init(
            prob, IRKC(), dt = 0.1, save_everystep = false,
            abstol = 1.0e-6, reltol = 1.0e-6
        )
        step!(integrator)

        cache = integrator.cache
        allocs = check_allocs(
            OrdinaryDiffEqCore.perform_step!,
            (typeof(integrator), typeof(cache))
        )

        @test length(allocs) == 0 broken = true

        if length(allocs) > 0
            println(
                "AllocCheck found $(length(allocs)) allocation sites in IRKC perform_step!"
            )
        else
            println("IRKC perform_step! appears allocation-free with AllocCheck")
        end
    end
end
