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

# A first step with `dt = 0.5` is rejected, leaving increments in the rejection stacks.
stiff(du, u, p, t) = (du .= -50 .* u)
stiff_prob = SDEProblem(stiff, g, ones(3), (0.0, 1.0))

@testset "$(nameof(typeof(alg))) deleteat! after a rejected step" for alg in (SRA3(), SOSRA(), SOSRA2())
    integ = init(stiff_prob, alg; dt = 0.5, seed = UInt64(1))
    step!(integ)
    @test integ.stats.nreject > 0
    deleteat!(integ, 3)
    step!(integ)
    @test length(integ.u) == 2
    @test all(isfinite, integ.u)
end

@testset "$(nameof(typeof(alg))) resize! fills the new noise entries" for alg in (SRA3(), SOSRA(), SOSRA2())
    integ = init(stiff_prob, alg; dt = 0.5, seed = UInt64(1))
    step!(integ)
    (; W) = integ
    @test !isempty(W.S₁) || !isempty(W.S₂)
    # Shrinking and regrowing a `Vector` exposes the values left in its memory.
    resize!(integ, 5)
    foreach(x -> fill!(x, NaN), (W.dW, W.dZ, W.curW, W.curZ))
    for stack in (W.S₁, W.S₂), (_, dw, dz) in stack
        fill!(dw, NaN)
        fill!(dz, NaN)
    end
    resize!(integ, 3)
    resize!(integ, 5)
    for stack in (W.S₁, W.S₂), (_, dw, dz) in stack
        @test all(isfinite, dw[4:5])
        @test all(isfinite, dz[4:5])
    end
    @test all(x -> all(iszero, x[4:5]), (W.dW, W.dZ, W.curW, W.curZ))
end
