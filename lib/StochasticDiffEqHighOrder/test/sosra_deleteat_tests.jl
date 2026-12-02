using StochasticDiffEqHighOrder, Test
using SciMLBase: addat!, full_cache

f(du, u, p, t) = (du .= -u)
g(du, u, p, t) = (du .= 0.1)
prob = SDEProblem(f, g, ones(2), (0.0, 1.0))

@testset "$(nameof(typeof(alg))) resize!/deleteat!/addat!" for alg in (SRA2(), SRA3(), SOSRA(), SOSRA2())
    integ = init(prob, alg; dt = 0.01, dtmax = 0.05)
    @test integ.cache.tmp !== integ.cache.k1
    step!(integ)
    resize!(integ, 3)
    integ.u[3] = 1.0
    @test all(length(c) == 3 for c in full_cache(integ.cache))
    step!(integ)
    @test length(integ.u) == 3
    @test all(isfinite, integ.u)
    deleteat!(integ, 3)
    @test all(length(c) == 2 for c in full_cache(integ.cache))
    step!(integ)
    @test length(integ.u) == 2
    @test all(isfinite, integ.u)
    addat!(integ, 3:3)
    integ.u[3] = 1.0
    @test all(length(c) == 3 for c in full_cache(integ.cache))
    step!(integ)
    @test length(integ.u) == 3
    @test all(isfinite, integ.u)
end
