using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqCore, OrdinaryDiffEqRosenbrock
using ADTypes: AutoFiniteDiff
using SparseArrays, Test

# The sparse finite-difference Jacobian takes its colour count for `stats.nf` from
# the cached preparation, so `calc_J!` no longer recomputes a colouring. Julia < 1.12
# still allocates a constant 48 bytes per call in the DifferentiationInterface path
# (3 KB at N = 30 before this change, growing with N), hence the small bound.
# Forward differences count the real `f` calls exactly; central differences have
# always reported 2 * colours (FiniteDiff makes one extra base evaluation).
const N = 30
const NCALLS = Ref(0)
function diffusion!(du, u, p, t)
    NCALLS[] += 1
    for i in 1:N
        du[i] = (i > 1 ? u[i - 1] : 0.0) - 2u[i] + (i < N ? u[i + 1] : 0.0)
    end
    return nothing
end
tridiag = spdiagm(-1 => ones(N - 1), 0 => ones(N), 1 => ones(N - 1))
prob = ODEProblem(
    ODEFunction(diffusion!; jac_prototype = tridiag), [sin(pi * i / N) for i in 1:N], (0.0, 1.0)
)

@testset "fdtype = $fdtype" for (fdtype, ncalls) in
    ((Val(:forward), 4), (Val(:central), 6))
    integ = init(prob, Rodas5P(autodiff = AutoFiniteDiff(fdtype = fdtype)); save_everystep = false)
    step!(integ)
    cache = integ.cache
    OrdinaryDiffEqDifferentiation.calc_J!(cache.J, integ, cache)
    nf0, calls0 = integ.stats.nf, NCALLS[]
    OrdinaryDiffEqDifferentiation.calc_J!(cache.J, integ, cache)
    @test integ.stats.nf - nf0 == ncalls
    fdtype == Val(:forward) && @test NCALLS[] - calls0 == ncalls
    @test (@allocated OrdinaryDiffEqDifferentiation.calc_J!(cache.J, integ, cache)) <= 128
end
