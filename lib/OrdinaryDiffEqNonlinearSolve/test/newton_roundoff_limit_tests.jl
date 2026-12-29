using OrdinaryDiffEqBDF, LinearAlgebra, SciMLBase, Test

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
