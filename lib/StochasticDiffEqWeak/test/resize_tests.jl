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
    t = integ.t
    step!(integ)
    @test integ.t > t
    @test length(integ.u) == n
    return @test all(isfinite, integ.u)
end

@testset "$(nameof(typeof(alg))) resize!/deleteat!/addat! with diagonal noise" for alg in (
        DRI1(), RI1(), RDI2WM(), RS1(), RS2(), W2Ito1(), IRI1(),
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

        resize!(integ, 3)
        step_and_check!(integ, 3)

        deleteat!(integ, 1)
        step_and_check!(integ, 2)

        addat!(integ, 3:3)
        integ.u[3] = 1.0
        step_and_check!(integ, 3)
    end
end

@testset "PL1WM diagonal-noise stage dimensions" begin
    integ = init(prob, PL1WM(); dt = 0.01, adaptive = false)
    for field in (:Yp, :Ym)
        @test length(getproperty(integ.cache, field)) == 2
    end
    check_stage_lengths(integ.cache, 2)

    resize!(integ, 4)
    integ.u[3:4] .= 1.0
    check_stage_lengths(integ.cache, 4)

    resize!(integ, 3)
    check_stage_lengths(integ.cache, 3)

    deleteat!(integ, 1)
    check_stage_lengths(integ.cache, 2)

    addat!(integ, 3:3)
    integ.u[3] = 1.0
    check_stage_lengths(integ.cache, 3)
end

@testset "$(nameof(typeof(alg))) deleteat! all then addat! repopulates stages" for alg in (
        DRI1(), RI1(), RDI2WM(), RS1(), RS2(), PL1WM(),
    )
    prob3 = SDEProblem(f, g, ones(3), (0.0, 1.0))
    integ = init(prob3, alg; dt = 0.01, adaptive = false)
    deleteat!(integ, 1:3)
    check_stage_lengths(integ.cache, 0)
    addat!(integ, 1:3)
    integ.u .= 1.0
    check_stage_lengths(integ.cache, 3)
    step!(integ)
    @test integ.t ≈ 0.01
    @test length(integ.u) == 3
    @test all(isfinite, integ.u)
end
