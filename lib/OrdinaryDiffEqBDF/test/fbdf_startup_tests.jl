using OrdinaryDiffEqBDF, SciMLSensitivity, ADTypes, SparseArrays, LinearSolve, LinearAlgebra, Test

function decay!(du, u, p, t)
    du .= -p .* u
    return nothing
end

const startup_kw = (; abstol = 1.0e-8, reltol = 1.0e-6)

@testset "FBDF accepts the Hairer initial step" begin
    params = [4.0, 5.5, 3.0]
    u0 = ones(3)
    tspan = (0.0, 1.0)
    probs = (
        ODEProblem(decay!, u0, tspan, params),
        ODEProblem((u, p, t) -> -p .* u, u0, tspan, params),
        ODEProblem((u, p, t) -> -p * u, 1.0, tspan, 4.0),
    )
    for prob in probs
        alg = FBDF(autodiff = AutoFiniteDiff())
        dt0 = init(prob, alg; startup_kw...).dt
        sol = solve(prob, alg; startup_kw...)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[2] > dt0 / 2
    end
end

# Sparse and dense forward sensitivities of this decay disagree when the first
# FBDF step is rejected and the controller then takes a several-hundred-fold step.
@testset "FBDF forward sensitivity sparse and dense agree" begin
    params = [4.0, 5.5, 3.0]
    u0 = ones(3)
    jac0 = spzeros(3, 3)
    jac0[1:3, 1:3] .= 1
    fun_sparse = ODEFunction(decay!; jac_prototype = jac0)
    sense = ForwardSensitivity(autodiff = true, autojacvec = true)
    sprob = ODEForwardSensitivityProblem(fun_sparse, u0, (0.0, 10.0), params; sensealg = sense)
    dprob = ODEForwardSensitivityProblem(decay!, u0, (0.0, 10.0), params; sensealg = sense)
    alg_s = FBDF(autodiff = AutoFiniteDiff(), linsolve = UMFPACKFactorization())
    alg_d = FBDF(autodiff = AutoFiniteDiff())
    kw = (; abstol = 1.0e-8, reltol = 1.0e-6, saveat = 1.0)
    sol_s = solve(sprob, alg_s; kw...)
    sol_d = solve(dprob, alg_d; kw...)
    @test sol_s.retcode == ReturnCode.Success
    @test sol_d.retcode == ReturnCode.Success
    grad_s = zeros(3)
    grad_d = zeros(3)
    for (u_s, u_d) in zip(sol_s.u, sol_d.u)
        for j in 1:3
            grad_s[j] += sum(@view u_s[(3 * j + 1):(3 * j + 3)])
            grad_d[j] += sum(@view u_d[(3 * j + 1):(3 * j + 3)])
        end
    end
    @test grad_s ≈ grad_d rtol = 1.0e-6
end
