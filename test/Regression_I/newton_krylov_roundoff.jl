using OrdinaryDiffEq
using OrdinaryDiffEqCore: get_EEst
using OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit
using LinearSolve: KrylovJL_GMRES
using SciMLBase: FullSpecialize, successful_retcode
using LinearAlgebra
using SparseArrays
using Test

#=
An implicit integrator using a Krylov linear solver must stay round-off
reproducible: the accepted step sequence may depend on `(W, b)`, but not on the
history of previous linear solves. A warm start that reuses an unpredictive
previous solution breaks that — the returned iterate is only accurate to
`reltol`, so it carries the whole history forward, and the step-size controller
then amplifies last-ulp input differences without bound. That is what
SciML/OrdinaryDiffEq.jl#4034 measured: perturbing `u0[1]` by one ulp moved the
`Hairer4` solution of this index-1 DAE by 3.7e-03.

The gate is deliberately loose relative to the values it protects. Different
BLAS kernels can perturb the nonlinear solve enough to select different step
sequences, so `Hairer4` can drift by 1.5e-04 while its direct-factorization
control also crosses 1e-05. Its 5e-04 bound remains more than sevenfold below
the 3.7e-03 regression, while the unchanged `Hairer42` bound remains more than
fiftyfold below its 5.7e-04 regression.
=#

dae!(du, u, p, t) = mul!(du, p, u)

const DAE_P = [
    -1.0 0.0 0.0 0.0
    1.0 -0.5 0.0 0.0
    1.0 1.0 -1.0 0.0
    -1.0 1.0 0.0 -1.0
]
const DAE_MM = Diagonal([1.0, 1.0, 0.0, 0.0])
const DAE_JP = sparse(map(x -> iszero(x) ? 0.0 : 1.0, DAE_P))
const DAE_TSPAN = (0.0, 5.0)

dae_prob(u0) = ODEProblem(
    ODEFunction{true, FullSpecialize}(
        dae!; mass_matrix = DAE_MM, jac_prototype = DAE_JP
    ),
    u0, DAE_TSPAN, DAE_P; initializealg = BrownFullBasicInit()
)

const U0 = [1.0, 1.0, 0.5, 0.5]
const U0_PERTURBED = let u = copy(U0)
    u[1] = nextfloat(u[1])
    u
end

@testset "Newton-Krylov round-off reproducibility ($(nameof(alg)))" for (alg, drift_limit) in (
        (Hairer4, 5.0e-4), (Hairer42, 1.0e-5),
    )
    a = solve(
        dae_prob(U0), alg(linsolve = KrylovJL_GMRES());
        reltol = 1.0e-8, abstol = 1.0e-6, maxiters = 10_000
    )
    b = solve(
        dae_prob(U0_PERTURBED), alg(linsolve = KrylovJL_GMRES());
        reltol = 1.0e-8, abstol = 1.0e-6, maxiters = 10_000
    )
    @test successful_retcode(a)
    @test successful_retcode(b)
    drift = maximum(
        maximum(abs.(a(t) .- b(t)))
            for t in DAE_TSPAN[1]:0.1:DAE_TSPAN[2]
    )
    @test drift < drift_limit
end

function scaled_dae!(du, u, time_scale, t)
    du[1] = -u[1] / time_scale
    du[2] = (u[1] - u[2]) / time_scale
    return nothing
end

@testset "Hairer42 smoothing is invariant to the time scale" begin
    f = ODEFunction(scaled_dae!; mass_matrix = Diagonal([1.0, 0.0]))
    errors = map((1.0, 100.0)) do time_scale
        prob = ODEProblem(f, [1.0, 1.0], (0.0, time_scale), time_scale)
        dt = time_scale / 20
        integrator = init(
            prob, Hairer42(linsolve = KrylovJL_GMRES());
            dt, reltol = 1.0e-5, abstol = 1.0e-8
        )
        step!(integrator)
        @test integrator.t == dt
        @test integrator.u ≈ fill(exp(-dt / time_scale), 2) rtol = 1.0e-7
        return get_EEst(integrator)
    end
    @test isapprox(errors...; rtol = 1.0e-7, atol = 0.0)
end

@testset "Hairer42 smoothing preserves stage increments" begin
    M = Diagonal([1.0, 2.0])
    u0 = [1.0, 2.0]
    prob = ODEProblem(ODEFunction(dae!; mass_matrix = M), u0, (0.0, 1.0), -I)
    integrator = init(
        prob, Hairer42(linsolve = KrylovJL_GMRES(), smooth_est = true);
        dt = 0.05, reltol = 1.0e-5, abstol = 1.0e-8
    )
    step!(integrator)
    (; tab, zs) = integrator.cache
    h = integrator.t
    @test h == 0.05
    @test zs[1] ≈ -h * ((M + h * tab.Ai[1, 1] * I) \ u0)
    @test u0 + sum(tab.bi .* zs) ≈ integrator.u
end
