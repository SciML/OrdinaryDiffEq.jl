using OrdinaryDiffEq, JLArrays, LinearAlgebra, Test, ADTypes
using OrdinaryDiffEqSDIRK

# Skip if another test file in this session already defined these methods.
which(lu!, (JLMatrix{Float64}, RowMaximum)).module === LinearAlgebra &&
    include("jlarray_factorizations.jl")

@testset "GPU AutoDiff with JLArrays" begin
    # The matrix lives on the same device as `u`
    neg_ones(u) = fill!(similar(u, Float64, 3, 3), -1)
    f(u, p, t) = neg_ones(u) * u
    f!(du, u, p, t) = mul!(du, neg_ones(u), u)

    # Different initial states, so that a mixed-up problem gives a wrong answer
    u0 = [1.0; 0.0; 0.0]
    u02 = [0.0; 2.0; 0.0]
    tspan = (0.0f0, 100.0f0)
    prob = ODEProblem{false}(f, jl(u0), tspan)
    prob2 = ODEProblem(f!, jl(u02), tspan)

    @testset "$name, $(nameof(typeof(alg)))" for (name, prob_d, u0_cpu) in (
                ("out-of-place", prob, u0), ("in-place", prob2, u02),
            ), alg in (TRBDF2(), Rodas5P())
        sol_d = solve(prob_d, alg)
        sol_cpu = solve(remake(prob_d; u0 = u0_cpu), alg)
        @test sol_d.retcode == SciMLBase.ReturnCode.Success
        @test Array(sol_d.u[end]) ≈ sol_cpu.u[end]
    end
end
