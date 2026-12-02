using StochasticDiffEqWeak, Test
using SciMLBase: addat!

f(du, u, p, t) = (du .= -0.5 .* u)
g(du, u, p, t) = (du .= 0.1 .* u)
prob = SDEProblem(f, g, ones(2), (0.0, 1.0))

const STAGE_FIELDS = (:g2, :g3, :g4, :H12, :H13, :H14, :H22, :H23, :Yp, :Ym)

function check_stage_lengths(cache, n)
    for name in STAGE_FIELDS
        hasproperty(cache, name) || continue
        v = getproperty(cache, name)
        v isa AbstractVector{<:AbstractArray} || continue
        @test length(v) == n
        @test all(length.(v) .== n)
    end
    return
end

function step_and_check!(integ, n)
    check_stage_lengths(integ.cache, n)
    if hasproperty(integ.cache, :resids)
        @test length(integ.cache.resids) == n
    end
    if integ.alg isa Union{PL1WM, W2Ito1}
        nz = integ.alg isa PL1WM ? (n * (n - 1)) ÷ 2 : 2
        @test length(integ.W.dZ) == length(integ.cache._dZ) == nz
        @test all(length(z) == nz for z in (integ.W.dZtilde, integ.W.dZtmp, integ.W.curZ))
        for stack in (integ.W.S₁, integ.W.S₂)
            @test all(length(dw) == n && length(dz) == nz for (_, dw, dz) in stack.data)
        end
    end
    t = integ.t
    step!(integ)
    @test integ.t > t
    @test length(integ.u) == n
    return @test all(isfinite, integ.u)
end

@testset "$(nameof(typeof(alg))) resize!/deleteat!/addat! with diagonal noise" for alg in (
        DRI1(), RI1(), RDI2WM(), RS1(), RS2(), W2Ito1(), IRI1(), PL1WM(),
    )
    modes = alg isa StochasticDiffEqAdaptiveAlgorithm ? (false, true) : (false,)
    @testset "adaptive = $adaptive" for adaptive in modes
        opts = adaptive ? (;) : (; adaptive = false)
        integ = init(prob, alg; dt = 0.01, dtmax = 0.05, opts...)
        @test integ.opts.adaptive == adaptive
        step!(integ)

        resize!(integ, 4)
        integ.u[3:4] .= 1.0
        step_and_check!(integ, 4)
        @test integ.u[3] != 1.0

        deleteat!(integ, 1)
        step_and_check!(integ, 3)

        addat!(integ, 4:4)
        integ.u[4] = 1.0
        step_and_check!(integ, 4)

        n = alg isa PL1WM ? 1 : 2
        resize!(integ, n)
        step_and_check!(integ, n)
    end
end

@testset "PL1WM interpolation stack growth" begin
    integ = init(prob, PL1WM(); dt = 0.01, adaptive = false, seed = 456)
    W = integ.W
    for stack in (W.S₁, W.S₂)
        push!(stack, (integ.dt, copy(W.dW), copy(W.dZ)))
        push!(stack, (integ.dt, copy(W.dW), copy(W.dZ)))
        pop!(stack)
    end
    old_w, old_z = copy(W.dW), copy(W.dZ)

    resize!(integ, 4)

    for stack in (W.S₁, W.S₂)
        _, dw, dz = first(stack)
        @test dw[1:2] == old_w
        @test dz[1:1] == old_z
        @test all(isfinite, dw[3:4]) && any(!iszero, dw[3:4])
        @test all(isfinite, dz[2:6]) && any(!iszero, dz[2:6])
        _, scratch_w, scratch_z = stack.data[length(stack) + 1]
        @test length(scratch_w) == 4
        @test length(scratch_z) == 6
    end
end

@testset "PL1WM isolated mutations from $n0 components" for n0 in (2, 3)
    prob_n = remake(prob; u0 = ones(n0))
    @testset "delete last component" begin
        integ = init(prob_n, PL1WM(); dt = 0.01, adaptive = false)
        deleteat!(integ, n0)
        step_and_check!(integ, n0 - 1)
    end
    @testset "append one component" begin
        integ = init(prob_n, PL1WM(); dt = 0.01, adaptive = false)
        addat!(integ, (n0 + 1):(n0 + 1))
        integ.u[end] = integ.uprev[end] = 1.0
        step_and_check!(integ, n0 + 1)
    end
end

@testset "W2Ito1 isolated mutations from 3 components" begin
    prob_n = remake(prob; u0 = ones(3))
    @testset "delete component $i" for i in (3, 1)
        integ = init(prob_n, W2Ito1(); dt = 0.01, adaptive = false)
        deleteat!(integ, i)
        step_and_check!(integ, 2)
    end
    @testset "grow to $n components" for n in (4, 5)
        integ = init(prob_n, W2Ito1(); dt = 0.01, adaptive = false)
        if n == 4
            addat!(integ, 4:4)
        else
            resize!(integ, n)
        end
        integ.u[4:n] .= 1.0
        integ.uprev[4:n] .= 1.0
        step_and_check!(integ, n)
    end
end
