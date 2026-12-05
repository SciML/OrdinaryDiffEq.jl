using StochasticDiffEqWeak, Test
using DiffEqNoiseProcess: NoiseProcess, RSWM, WienerProcess, reject_step!, setup_next_step!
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
    W.dt = 3integ.dt
    setup_next_step!(W, integ.u, integ.p)
    reject_step!(W, integ.dt, integ.u, integ.p)
    stacks = (W.S₁, W.S₂)
    old_stacks = map(stacks) do stack
        width, dw, dz = first(stack)
        push!(stack, (width, copy(dw), copy(dz)))
        pop!(stack)
        return copy(dw), copy(dz)
    end
    old_w, old_z = copy(W.dW), copy(W.dZ)

    resize!(integ, 4)

    @test W.dW[1:2] == old_w
    @test W.dZ[1:1] == old_z
    @test W.dW[3:4] == first(W.S₂)[2][3:4]
    @test W.dZ[2:6] == first(W.S₂)[3][2:6]
    @test all(iszero, W.curZ[2:6])
    @test all(iszero, W.dZtilde[2:6])
    @test all(iszero, W.dZtmp[2:6])
    @test all(iszero, integ.cache._dZ[2:6])

    for (stack, (old_dw, old_dz)) in zip(stacks, old_stacks)
        _, dw, dz = first(stack)
        @test dw[1:2] == old_dw
        @test dz[1:1] == old_dz
        @test all(isfinite, dw[3:4]) && any(!iszero, dw[3:4])
        @test all(isfinite, dz[2:6]) && any(!iszero, dz[2:6])
        _, scratch_w, scratch_z = stack.data[length(stack) + 1]
        @test length(scratch_w) == 4
        @test length(scratch_z) == 6
    end
end

function grow_to_four!(integ, grow!)
    grow!(integ, grow! === resize! ? 4 : (4:4))
    integ.u[4] = integ.uprev[4] = 0.0
    return nothing
end

function channel_noise_problem(inplace, memory; distribution = nothing, nz = 2)
    zero_drift!(du, u, p, t) = fill!(du, 0.0)
    unit_diffusion!(du, u, p, t) = fill!(du, 1.0)
    function dist!(out::Vector{Float64}, W, dt, u, p, t, rng)
        fill!(out, -4sqrt(dt))
        out[1] = 4sqrt(dt)
        return nothing
    end
    dist(proto, W, dt, u, p, t, rng) = [i == 1 ? 4sqrt(dt) : -4sqrt(dt) for i in eachindex(proto)]
    bridge(out, W, W0, Wh, q, h, u, p, t, rng) = q .* Wh
    bridge!(out, W, W0, Wh, q, h, u, p, t, rng) = (out .= q .* Wh)
    rswm = RSWM(; adaptivealg = memory)
    noise = if inplace
        NoiseProcess{true}(0.0, zeros(3), zeros(nz), something(distribution, dist!), bridge!; rswm)
    else
        NoiseProcess{false}(0.0, zeros(3), zeros(nz), something(distribution, dist), bridge; rswm)
    end
    return SDEProblem(zero_drift!, unit_diffusion!, zeros(3), (0.0, 1.0); noise)
end

@testset "W2Ito1 first increment after $grow!, inplace = $inplace" for grow! in (resize!, addat!), inplace in (true, false)
    dt = 0.1
    @testset "Rejection memory = $memory" for memory in (false, true)
        sde = channel_noise_problem(inplace, memory ? :RSwM3 : :RSwM0)
        integ = init(sde, W2Ito1(); dt, adaptive = false)
        W = integ.W
        if memory
            reject_step!(W, 0.04, integ.u, integ.p)
            W.dt = dt
            setup_next_step!(W, integ.u, integ.p)
            @test length(W.S₂) == 2
        else
            @test isempty(W.S₂)
        end
        old_w = copy(W.dW)
        old_z = copy(W.dZ)

        grow_to_four!(integ, grow!)

        @test W.dW[1:3] == old_w
        @test W.dZ == old_z
        @test iszero(W.curW[4])
        @test iszero(W.dWtilde[4])
        @test iszero(W.dWtmp[4])
        if memory
            @test all(dw[4] == -4sqrt(width) for (width, dw, _) in W.S₂)
            @test W.dW[4] == sum(dw[4] for (_, dw, _) in W.S₂)
        else
            @test W.dW[4] == -4sqrt(dt)
        end
        step!(integ)
        @test integ.u[4] ≈ -sqrt(3dt)
    end
end

@testset "$alg pending noise after $grow!, inplace = $inplace" for alg in (W2Ito1(), PL1WM()), grow! in (resize!, addat!), inplace in (true, false)
    dt = 0.1
    nz = alg isa PL1WM ? 3 : 2
    function dist(out, W, h, u, p, t, rng)
        n = length(u)
        @test length(W.dW) == n
        @test length(W.dZ) == (alg isa PL1WM ? binomial(n, 2) : 2)
        if n == 4 && iszero(t)
            @test iszero(W.dW[4])
            @test all(iszero, W.dZ[(nz + 1):end])
        end
        pending = length(out) == n ? W.dW : W.dZ
        return fill(4sqrt(h), length(pending))
    end
    dist!(out, args...) = (out .= dist(out, args...))
    sde = channel_noise_problem(inplace, :RSwM3; distribution = inplace ? dist! : dist, nz)
    integ = init(sde, alg; dt, adaptive = false)
    W = integ.W
    reject_step!(W, 0.04, integ.u, integ.p)
    W.dt = dt
    setup_next_step!(W, integ.u, integ.p)
    @test sort(first.(collect(W.S₂))) ≈ [0.04, 0.06]
    old_w, old_z = copy(W.dW), copy(W.dZ)

    grow_to_four!(integ, grow!)

    @test W.dW[1:3] == old_w
    @test W.dZ[1:nz] == old_z
    increment = 4sqrt(0.04) + 4sqrt(0.06)
    @test W.dW[4] ≈ increment
    @test all(x -> x ≈ increment, W.dZ[(nz + 1):end])
    if alg isa W2Ito1
        step!(integ)
        @test integ.t == dt
        @test integ.u[4] ≈ sqrt(3dt)
    end
end

@testset "$memory shared rejection buffers after $op" for memory in (:RSwM3, :RSwM1), op in (resize!, addat!, deleteat!)
    dt = 0.1
    integ = init(channel_noise_problem(true, memory), W2Ito1(); dt, adaptive = false)
    W = integ.W
    reject_step!(W, dt / 2, integ.u, integ.p)
    if memory == :RSwM3
        _, dw, dz = only(W.S₂)
        W.dW, W.dZ = dw, dz
    else
        setup_next_step!(W, integ.u, integ.p)
        @test isempty(W.S₂)
    end
    # A popped entry retains references in the stack's reusable storage.
    push!(W.S₁.data, (W.dt, W.dW, W.dZ))
    @test last(W.S₁.data)[2] === W.dW && last(W.S₁.data)[3] === W.dZ
    old_w, old_z = copy(W.dW), copy(W.dZ)

    n = op === deleteat! ? 2 : 4
    if op === deleteat!
        deleteat!(integ, 2)
    else
        grow_to_four!(integ, op)
    end

    @test all(length(w) == n for w in (W.dW, W.dWtmp, W.dWtilde, W.curW))
    @test all(length(z) == 2 for z in (W.dZ, W.dZtmp, W.dZtilde, W.curZ))
    for stack in (W.S₁, W.S₂)
        @test all(length(dw) == n && length(dz) == 2 for (_, dw, dz) in stack.data)
    end
    @test W.dZ == old_z
    if op === deleteat!
        @test W.dW == old_w[[1, 3]]
    else
        @test W.dW[1:3] == old_w
        @test W.dW[4] == -4sqrt(W.dt)
        if memory == :RSwM3
            @test W.dW[4] == sum(dw[4] for (_, dw, _) in W.S₂)
            @test all(dw[4] == -4sqrt(width) for (width, dw, _) in W.S₁)
        end
    end
    step_and_check!(integ, n)
end

@testset "PL1WM shared primary and auxiliary increments" begin
    integ = init(remake(prob; u0 = ones(3)), PL1WM(); dt = 0.1, adaptive = false, seed = 456)
    W = integ.W
    reject_step!(W, W.dt / 2, integ.u, integ.p)
    width, dw, _ = only(W.S₂)
    original = copy(dw)
    entry = (width, dw, dw)
    W.dW = W.dZ = dw
    W.S₂.data[1] = entry
    push!(W.S₁.data, entry)

    addat!(integ, 4:4)

    @test W.dW[1:3] == W.dZ[1:3] == original
    @test W.dW == only(W.S₂)[2]
    @test W.dZ == only(W.S₂)[3]
    for stack in (W.S₁, W.S₂)
        @test all(length(w) == 4 && length(z) == 6 for (_, w, z) in stack.data)
    end
end

@testset "W2Ito1 out-of-place Wiener stacks after $grow!" for grow! in (resize!, addat!)
    dt = 0.1
    noise = WienerProcess(0.0, zeros(3), zeros(2))
    prob_n = remake(prob; u0 = ones(3), noise)
    integ = init(prob_n, W2Ito1(); dt, adaptive = false, seed = 456)
    W = integ.W
    W.dt = 3dt
    setup_next_step!(W, integ.u, integ.p)
    reject_step!(W, dt, integ.u, integ.p)
    stacks = (W.S₁, W.S₂)
    @test all(!isempty, stacks)
    old_stacks = map(stack -> [(width, copy(dw), copy(dz)) for (width, dw, dz) in stack], stacks)
    old_w, old_z = copy(W.dW), copy(W.dZ)

    grow_to_four!(integ, grow!)

    for (stack, old_stack) in zip(stacks, old_stacks)
        @test length(stack) == length(old_stack)
        for ((width, dw, dz), (old_width, old_dw, old_dz)) in zip(stack, old_stack)
            @test (width, dw[1:3], dz) == (old_width, old_dw, old_dz)
            @test length(dw) == 4
            @test isfinite(dw[4]) && !iszero(dw[4])
        end
    end
    @test length(W.dW) == length(W.dWtilde) == 4
    @test W.dW[1:3] == old_w
    @test W.dW[4] == sum(dw[4] for (_, dw, _) in W.S₂)
    @test W.dZ == old_z
    step_and_check!(integ, 4)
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

@testset "PL1WM retains surviving channel pairs" begin
    drift!(du, u, p, t) = fill!(du, 0.0)
    function diffusion!(du, u, p, t)
        fill!(du, 1.0)
        du[end - 1] = u[end]
        return nothing
    end
    make_integrator(u0) = init(
        SDEProblem(drift!, diffusion!, u0, (0.0, 1.0)), PL1WM(); dt = 0.1, adaptive = false
    )
    integ = make_integrator([0.0, 1.0, 2.0])
    control = make_integrator([1.0, 2.0])
    W = integ.W
    W.dt = 2integ.dt
    setup_next_step!(W, integ.u, integ.p)
    reject_step!(W, integ.dt, integ.u, integ.p)
    W.dZ = only(W.S₂)[3]
    for z in (W.dZ, W.curZ, W.dZtmp, W.dZtilde, integ.cache._dZ)
        z .= (1.0, 1.0, -1.0)
    end
    fill!(W.dW, 0.0)
    for stack in (W.S₁, W.S₂)
        entry = only(stack)
        entry[3] .= (1.0, 1.0, -1.0)
        push!(stack, entry)
        pop!(stack)
    end

    deleteat!(integ, 1)

    for z in (W.dZ, W.curZ, W.dZtmp, W.dZtilde, integ.cache._dZ)
        @test z == [-1.0]
    end
    for stack in (W.S₁, W.S₂)
        @test only(stack)[3] == [-1.0]
        @test all(item -> item[3] == [-1.0], stack.data)
    end
    fill!(control.W.dW, 0.0)
    fill!(control.W.dZ, -1.0)
    step!(control)
    step!(integ)
    @test control.u ≈ [0.741886117, 1.741886117]
    @test integ.u == control.u
end

@testset "W2Ito1 state-aware distribution on $grow!, inplace = $inplace" for grow! in (resize!, addat!), inplace in (true, false)
    dt = 0.1
    function current(out, W, u)
        @test length(W.curW) == length(u)
        @test length(W.curZ) == 2
        return length(out) == 2 ? W.curZ : W.curW
    end
    function dist!(out, W, h, u, p, t, rng)
        out .= (4 .+ current(out, W, u)) .* sqrt(h)
    end
    function dist(out, W, h, u, p, t, rng)
        cur = current(out, W, u)
        return [(4 + cur[i]) * sqrt(h) for i in eachindex(out)]
    end
    @testset "$memory" for memory in (:RSwM0, :RSwM3)
        sde = channel_noise_problem(inplace, memory; distribution = inplace ? dist! : dist)
        integ = init(sde, W2Ito1(); dt, adaptive = false)
        W = integ.W
        if memory == :RSwM3
            reject_step!(W, dt / 2, integ.u, integ.p)
            W.dt = dt
            setup_next_step!(W, integ.u, integ.p)
            @test !isempty(W.S₂)
        end
        W.curW .= (1.0, 2.0, 3.0)
        old_w, old_z = copy(W.dW), copy(W.dZ)
        grow_to_four!(integ, grow!)
        @test W.curW == [1.0, 2.0, 3.0, 0.0]
        @test W.dW[1:3] == old_w
        @test W.dZ == old_z
        @test all(dw[4] == 4sqrt(width) for (width, dw, _) in W.S₂)
        @test W.dW[4] == (isempty(W.S₂) ? 4sqrt(dt) : sum(item -> item[2][4], W.S₂))
        step!(integ)
        @test integ.u[4] ≈ sqrt(0.3)
    end
end
