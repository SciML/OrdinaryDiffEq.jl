using OrdinaryDiffEqBDF, LinearAlgebra, SciMLBase, Test
using OrdinaryDiffEqNonlinearSolve: NLFunctional, NLNewton
using OrdinaryDiffEqSDIRK: ImplicitEuler

# The algebraic states are the roots of the Laguerre polynomial L_6, defined by its
# coefficients. The problem starts at rest, so every Newton correction is round-off:
# one ulp of the largest root (about 16) is already 1e-5 of the tolerance scale.
const N = 6
const COEFFICIENTS = [binomial(N, j)^2 * factorial(j) for j in 1:N]
const ROOTS = eigvals(SymTridiagonal([2.0k - 1 for k in 1:N], [float(k) for k in 1:(N - 1)]))

function laguerre_roots!(du, u, p, t)
    s = u[N + 1]
    e = [one(eltype(u)); zeros(eltype(u), N)]
    for m in 1:N, j in m:-1:1
        e[j + 1] += u[m] * e[j]
    end
    for j in 1:N
        du[j] = e[j + 1] - COEFFICIENTS[j] * s^j
    end
    du[N + 1] = 1 - s
    return nothing
end

const FUNCTION = ODEFunction(laguerre_roots!; mass_matrix = Diagonal([zeros(N); 1.0]))

@testset "Newton at the round-off limit ($(nameof(typeof(alg))), reltol = $reltol)" for alg in (
            FBDF(), QNDF(),
        ),
        reltol in (1.0e-11, 1.0e-12)

    solutions = map(0:49) do k
        u0 = [[prevfloat(x, (k * i) % 5) for (i, x) in enumerate(ROOTS)]; 1.0]
        solve(
            ODEProblem(FUNCTION, u0, (0.0, 1.0)), alg;
            reltol, abstol = reltol / 100, initializealg = SciMLBase.NoInit()
        )
    end
    @test all(SciMLBase.successful_retcode, solutions)
    @test all(sol -> isapprox(sol.u[end][1:N], ROOTS; rtol = 1.0e-10), solutions)
end

@testset "Growing Newton corrections for $(nameof(alg))" for alg in (FBDF, QNDF)
    k = 100_000.0
    function sharp_tanh!(du, u, p, t)
        du[1] = -1 - tanh(k * (u[1] - 1)) - tanh(k)
        return nothing
    end
    function sharp_tanh_jac!(J, u, p, t)
        q = tanh(k * (u[1] - 1))
        J[1, 1] = -k * (1 - q^2)
        return nothing
    end
    prob = ODEProblem(ODEFunction(sharp_tanh!; jac = sharp_tanh_jac!), [1.0], (0.0, 1.0))
    sol = solve(
        prob, alg(nlsolve = NLNewton(always_new = true));
        adaptive = false, dt = 1.0, reltol = 2.0e-2, abstol = 2.0e-5
    )
    # QNDF's first-order coefficient scales dt by 1 / (1 - κ₁).
    γ = alg === QNDF ? 200 / 237 : 1.0
    x = sol.u[end][1]
    residual = (x - 1) / γ + 1 + tanh(k * (x - 1)) + tanh(k)
    @test sol.retcode == SciMLBase.ReturnCode.ConvergenceFailure ||
        (SciMLBase.successful_retcode(sol) && sol.t[end] == 1.0 && abs(residual) < 1.0e-8)

    a = 1.0e-6
    r(x) = (x - 2) * a * (1 - (x - 1) / a + 3 * ((x - 1) / a)^2)
    function constraint!(du, u, p, t)
        du[1] = r(u[1]) - (1 - t) * r(1.0)
        du[2] = 0.0
        return nothing
    end
    prob = ODEProblem(
        ODEFunction(constraint!; mass_matrix = Diagonal([0.0, 1.0])), ones(2), (0.0, 1.0)
    )
    sol = solve(prob, alg(); adaptive = false, dt = 1.0, reltol = 1.0e-3, abstol = 1.0e-6)
    @test sol.retcode == SciMLBase.ReturnCode.ConvergenceFailure ||
        (
        SciMLBase.successful_retcode(sol) && sol.t[end] == 1.0 &&
            isapprox(sol.u[end][1], 2.0; atol = 1.0e-3, rtol = 0)
    )

    function steep_constraint!(du, u, p, t)
        x = u[1] - 1
        du[1] = x - t + 0.6 * tanh(7.5e15 * x)
        du[2] = 0.0
        return nothing
    end
    function steep_jac!(J, u, p, t)
        q = tanh(7.5e15 * (u[1] - 1))
        J[1, 1] = 1 + 4.5e15 * (1 - q^2)
        return nothing
    end
    prob = ODEProblem(
        ODEFunction(steep_constraint!; jac = steep_jac!, mass_matrix = Diagonal([0.0, 1.0])),
        ones(2), (0.0, 1.0)
    )
    sol = solve(
        prob, alg(nlsolve = NLNewton(always_new = true));
        adaptive = false, dt = 1.0, reltol = 1.0e-12, abstol = 1.0e-14,
        initializealg = SciMLBase.NoInit()
    )
    @test sol.retcode == SciMLBase.ReturnCode.ConvergenceFailure ||
        (
        SciMLBase.successful_retcode(sol) && sol.t[end] == 1.0 &&
            isapprox(sol.u[end][1], 1.4; atol = 1.0e-8, rtol = 0)
    )
end

@testset "Growing affine fixed-point corrections" begin
    a = 1.0e-6
    affine(u, p, t) = [(1 - a) * (u[1] - 1) + a * t, 3 * (u[2] - 1) + a * t]
    prob = ODEProblem(affine, ones(2), (0.0, 1.0))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NLFunctional());
        adaptive = false, dt = 1.0, reltol = 1.0e-3, abstol = 1.0e-6
    )
    @test sol.retcode == SciMLBase.ReturnCode.ConvergenceFailure ||
        (
        SciMLBase.successful_retcode(sol) && sol.t[end] == 1.0 &&
            isapprox(sol.u[end], [2.0, 1 - a / 2]; atol = 1.0e-8, rtol = 0)
    )
end
