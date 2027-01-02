using OrdinaryDiffEq, JLArrays, LinearAlgebra, Test, ADTypes
using OrdinaryDiffEqFIRK, OrdinaryDiffEqSDIRK
using LinearSolve: LinearSolveFunction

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

@testset "GaussLegendre without scalar indexing" begin
    JLArrays.allowscalar(false)
    # The Jacobian stays on the host, so the linear solve copies the residual there
    host_solve(A, b, u, args...; kwargs...) = copyto!(u, A \ Array(b))
    f!(du, u, p, t) = (du .= p.λ .* (u .- p.center) .+ p.drift; nothing)
    jac!(J, u, p, t) = copyto!(J, p.λ * I(size(J, 1)))
    fun = ODEFunction(f!; jac = jac!, jac_prototype = zeros(2, 2))

    decay = (λ = -1.0, center = 0.0, drift = 0.0)
    stiff = (λ = -100.0, center = 1.0, drift = 0.0)
    drift = (λ = 0.0, center = 0.0, drift = 1.0)
    # Near equilibrium and far from it relative to the increment, the residual of a
    # converged stage is roundoff, which the solver has to recognize on the device too
    @testset "$name $T" for (name, p, u0, tend, dt, num_stages) in (
                ("decay", decay, [1.0, 2.0], 0.5, 0.125, 1),
                ("stiff near equilibrium", stiff, [1.01, 0.99], 1.0, 0.01, 3),
                ("drift", drift, [-5.0e11, 1.0e12], 1.0, 0.01, 3),
            ), T in (Float32, Float64)
        pT = map(T, p)
        alg = GaussLegendre(
            num_stages = num_stages, extrapolant = :constant, concrete_jac = true,
            linsolve = LinearSolveFunction(host_solve)
        )
        sol_cpu, sol_d = map((T.(u0), jl(T.(u0)))) do u
            solve(
                ODEProblem(fun, u, (zero(T), T(tend)), pT), alg;
                dt = T(dt), adaptive = false
            )
        end
        @test sol_d.retcode == SciMLBase.ReturnCode.Success
        @test sol_d.t[end] == T(tend)
        @test Array(sol_d.u[end]) ≈ sol_cpu.u[end]
        @test sol_d.stats.nsolve == sol_cpu.stats.nsolve
        if name == "decay"
            @test Array(sol_d.u[end]) ≈ T.(u0) .* T(15 // 17)^4
        end
    end
end
