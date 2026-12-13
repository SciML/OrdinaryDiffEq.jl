using StochasticDiffEqHighOrder, Test
using DiffEqNoiseProcess: NoiseProcess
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

@testset "$(nameof(typeof(alg))) resize! with state-aware noise after rejection" for alg in (
        SRA3(), SOSRA(), SOSRA2(),
    )
    dist_calls = Ref(0)
    function checked_dist!(rand_vec, W, dt, u, p, t, rng)
        dist_calls[] += 1
        n = length(u)
        length(W.curW) == n ||
            throw(DimensionMismatch("state dimension $n, current Wiener dimension $(length(W.curW))"))
        length(W.dW) == n ||
            throw(DimensionMismatch("state dimension $n, pending Wiener dimension $(length(W.dW))"))
        if W.curZ !== nothing
            length(W.curZ) == n ||
                throw(DimensionMismatch("state dimension $n, current Z dimension $(length(W.curZ))"))
            length(W.dZ) == n ||
                throw(DimensionMismatch("state dimension $n, pending Z dimension $(length(W.dZ))"))
        end
        length(rand_vec) == n ||
            throw(DimensionMismatch("state dimension $n, output dimension $(length(rand_vec))"))
        for k in eachindex(rand_vec)
            rand_vec[k] = sqrt(abs(dt)) * randn(rng)
        end
        return nothing
    end
    function checked_bridge!(rand_vec, W, W0, Wh, q, h, u, p, t, rng)
        for k in eachindex(rand_vec)
            rand_vec[k] = sqrt((1 - q) * q * abs(h)) * randn(rng) + q * Wh[k]
        end
        return nothing
    end

    W = NoiseProcess{true}(0.0, zeros(3), zeros(3), checked_dist!, checked_bridge!)
    p_noise = SDEProblem(stiff, g, ones(3), (0.0, 1.0); noise = W)
    integ = init(p_noise, alg; dt = 0.5, seed = UInt64(1))
    step!(integ)
    @test integ.stats.nreject > 0
    @test !isempty(integ.W.S₁) || !isempty(integ.W.S₂)

    saved = [(copy(dw), copy(dz)) for stack in (integ.W.S₁, integ.W.S₂) for (_, dw, dz) in stack]
    calls_before = dist_calls[]
    resize!(integ, 4)
    integ.u[4] = 1.0
    @test dist_calls[] > calls_before

    idx = 0
    for stack in (integ.W.S₁, integ.W.S₂), (_, dw, dz) in stack
        idx += 1
        @test dw[1:3] == saved[idx][1]
        @test dz[1:3] == saved[idx][2]
        @test isfinite(dw[4])
        @test isfinite(dz[4])
    end

    t_before = integ.t
    step!(integ)
    @test integ.t > t_before
    @test length(integ.u) == 4
    @test all(isfinite, integ.u)
end
