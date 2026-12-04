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
    step!(integ)
    @test length(integ.u) == n
    return @test all(isfinite, integ.u)
end

@testset "$(nameof(typeof(alg))) resize!/deleteat!/addat! with diagonal noise" for alg in (
        DRI1(), RI1(), RDI2WM(), RS1(), RS2(), W2Ito1(), IRI1(),
    )
    integ = init(prob, alg; dt = 0.01, adaptive = false)
    step!(integ)

    resize!(integ, 4)
    integ.u[3:4] .= 1.0
    step_and_check!(integ, 4)
    @test integ.u[3] != 1.0

    resize!(integ, 3)
    step_and_check!(integ, 3)

    # IRI1's nonlinear solver buffers are only resized by `resize!`
    alg isa IRI1 && continue

    deleteat!(integ, 1)
    step_and_check!(integ, 2)

    addat!(integ, 3:3)
    integ.u[3] = 1.0
    step_and_check!(integ, 3)
end

# PL1WM's Z process holds one entry per pair of noise dimensions, W2Ito1's always two.
@testset "$(nameof(typeof(alg))) (adaptive = $adaptive) Z process follows the state" for (alg, zlen, adaptive) in (
        (PL1WM(), m -> m * (m - 1) ÷ 2, false), (W2Ito1(), m -> 2, false), (W2Ito1(), m -> 2, true),
    )
    integ = init(prob, alg; dt = 0.01, adaptive)
    step!(integ)
    for (n, change!) in (
            (4, i -> resize!(i, 4)), (3, i -> resize!(i, 3)),
            (2, i -> deleteat!(i, 2)), (3, i -> addat!(i, 1:1)), (5, i -> resize!(i, 5)),
            (4, i -> deleteat!(i, 2)), (5, i -> addat!(i, 1:1)), (2, i -> resize!(i, 2)),
        )
        change!(integ)
        integ.u .= 1.0
        @test length(integ.W.dZ) == zlen(n)
        @test length(integ.cache._dZ) == zlen(n)
        check_stage_lengths(integ.cache, n)
        step!(integ)
        step!(integ)
        @test length(integ.u) == n
        @test all(isfinite, integ.u)
    end
    adaptive && @test all(c -> length(c[3]) == zlen(2), integ.W.S₂.data)
end

# `BigFloat` makes a truncated and regrown increment unassigned instead of stale memory.
@testset "$(nameof(typeof(alg))) keeps cached Z increments through resize!/deleteat!/addat!" for (alg, zlen) in (
        (PL1WM(), m -> m * (m - 1) ÷ 2), (W2Ito1(), m -> 2),
    )
    integ = init(remake(prob; u0 = big.(ones(4))), alg; dt = 0.01, adaptive = false)
    stacks = (integ.W.S₁, integ.W.S₂)
    # Resizing mutates the cached arrays in place, so these stay the active entries.
    sentinels = map(stacks) do S
        ΔW, ΔZ = BigFloat.(1:4), BigFloat.(1:zlen(4))
        push!(S, (0.01, ΔW, ΔZ))
        push!(S, (0.01, BigFloat.(1:4), BigFloat.(1:zlen(4))))
        pop!(S) # leaves an unused slot, which the noise process later copies into
        (ΔW, ΔZ)
    end
    kept_w, kept_z = 4, zlen(4)
    for (n, change!) in (
            (5, i -> resize!(i, 5)), (4, i -> resize!(i, 4)), (5, i -> addat!(i, 5:5)),
            (4, i -> deleteat!(i, 5)), (1, i -> resize!(i, 1)), (3, i -> resize!(i, 3)),
        )
        change!(integ)
        integ.u .= 1
        nz = zlen(n)
        kept_w, kept_z = min(kept_w, n), min(kept_z, nz)
        for (S, (ΔW, ΔZ)) in zip(stacks, sentinels)
            @test length(ΔW) == n
            @test ΔW[1:kept_w] == 1:kept_w
            @test length(ΔZ) == nz
            @test all(i -> isassigned(ΔZ, i), 1:nz)
            @test all(i -> isassigned(ΔZ, i) && ΔZ[i] == i, 1:kept_z)
            @test all(c -> length(c[2]) == n && length(c[3]) == nz, S.data)
        end
    end
end

function seeded_resize_run(alg)
    integ = init(prob, alg; dt = 0.01, adaptive = false, seed = 99)
    foreach(_ -> step!(integ), 1:3)
    resize!(integ, 5)
    integ.u[3:5] .= 1.0
    foreach(_ -> step!(integ), 1:3)
    resize!(integ, 3)
    foreach(_ -> step!(integ), 1:2)
    deleteat!(integ, 1)
    step!(integ)
    addat!(integ, 2:2)
    integ.u[2] = 1.0
    foreach(_ -> step!(integ), 1:2)
    return integ.u
end

# Reference values pin the order of the noise draws made when the state grows.
@testset "DRI1 seeded trajectory through resize!/deleteat!/addat!" begin
    @test seeded_resize_run(DRI1()) ≈
        [0.9459635381650938, 1.0072467196875334, 0.9921011934618271] rtol = 1.0e-12
end
