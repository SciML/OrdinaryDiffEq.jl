using DiffEqBase: SensitivityADPassThrough
using DiffEqNoiseProcess: reject_step!
using ForwardDiff: ForwardDiff
using Random: Xoshiro
using ReverseDiff: ReverseDiff
using SciMLBase: isinplace
using StochasticDiffEq: RODEProblem, SDEProblem, RandomEM, SRIW1, init, solve
using Test
using Tracker: Tracker

function random_drift!(du, u, p, t, w)
    @. du = p[1] * u * sin(w) + p[2] * cos(w)
    return nothing
end

function drift!(du, u, p, t)
    @. du = p[1] * u
    return nothing
end

function diffusion!(du, u, p, t)
    @. du = p[2] * (1 + u)
    return nothing
end

function centered_gradient(f, x, h)
    return map(eachindex(x)) do i
        plus, minus = copy(x), copy(x)
        plus[i] += h
        minus[i] -= h
        return (f(plus) - f(minus)) / (2h)
    end
end

@testset "Tracker retains scalar Wiener draws" begin
    u0 = Tracker.param.(collect(range(1.0, 2.0; length = 128)))
    prob = SDEProblem(drift!, diffusion!, u0, (0.0, 0.5), [0.8, -0.3])
    dt = 1 / 8
    rng, reference = Xoshiro(14423), Xoshiro(14423)
    integrator = init(prob, SRIW1(); dt, adaptive = false, rng)
    dW = [sqrt(dt) * randn(reference) for _ in eachindex(u0)]
    dZ = [sqrt(dt) * randn(reference) for _ in eachindex(u0)]
    @test first(integrator.W.dW) == first(dW)
    @test first(integrator.W.dZ) == first(dZ)
    @test rand(rng, UInt64) == rand(reference, UInt64)
end

@testset "In-place default Wiener storage with ReverseDiff" begin
    u0 = collect(range(0.7, 1.2; length = 16))
    p = [0.8, -0.3]
    tspan = (0.0, 0.125)
    rode = RODEProblem(random_drift!, u0, tspan, p)
    sde = SDEProblem(drift!, diffusion!, u0, tspan, p)
    θ = [u0; p]

    for (prob, alg, auxiliary) in ((rode, RandomEM(), false), (sde, SRIW1(), true))
        @testset "$(nameof(typeof(alg)))" begin
            function solve_at(x)
                # The in-place adjoint stores tracked state scalars in a mutable vector.
                u = [x[i] for i in eachindex(u0)]
                parameters = [x[length(u0) + i] for i in eachindex(p)]
                return solve(
                    prob, alg; u0 = u, p = parameters, rng = Xoshiro(14423),
                    dt = 1 / 64, adaptive = false, save_noise = true,
                    sensealg = SensitivityADPassThrough()
                )
            end

            reference = solve_at(θ)
            @test isinplace(reference.W)
            @test reference.W.dW isa Vector{Float64}
            @test length(reference.W.t) > 1
            @test auxiliary ? reference.W.dZ isa Vector{Float64} : reference.W.dZ === nothing
            loss(sol) = sum(abs2, sol.u[end])
            whole_loss(x) = loss(solve_at(x))
            fd = centered_gradient(whole_loss, θ, 1.0e-5)
            fd_half = centered_gradient(whole_loss, θ, 5.0e-6)
            @test fd ≈ fd_half atol = 2.0e-7

            gradient = ReverseDiff.gradient(θ) do x
                sol = solve_at(x)
                @test isinplace(sol.W)
                @test sol.W.dW isa Vector{Float64}
                @test auxiliary ? sol.W.dZ isa Vector{Float64} : sol.W.dZ === nothing
                @test sol.W.t == reference.W.t
                @test sol.W.W == reference.W.W
                @test sol.W.Z == reference.W.Z
                return loss(sol)
            end
            @test gradient ≈ fd_half atol = 2.0e-7
        end
    end

    @testset "ForwardDiff retains dual increments and scalar draws" begin
        dt = 1 / 64
        seed = 14423
        for n in (16, 128)
            dual_u0 = fill(ForwardDiff.Dual(first(u0), 1.0), n)
            dual_sde = SDEProblem(drift!, diffusion!, dual_u0, tspan, p)
            rng = Xoshiro(seed)
            noise = init(dual_sde, SRIW1(); adaptive = false, dt, rng).W
            reference = Xoshiro(seed)
            @test isinplace(noise)
            for increment in (noise.dW, noise.dZ)
                @test increment isa Vector{eltype(dual_u0)}
                @test ForwardDiff.value.(increment) == [sqrt(dt) * randn(reference) for _ in 1:n]
            end
            @test rand(rng, UInt64) == rand(reference, UInt64)
        end
    end

    @testset "State-only tracking preserves the bulk Wiener stream" begin
        wide_u0 = collect(range(0.7, 1.2; length = 128))
        ReverseDiff.gradient(wide_u0) do x
            tracked_u0 = collect(x)
            for dt in (1 / 8, π)
                rng, tracked_rng = Xoshiro(14423), Xoshiro(14423)
                plain, tracked = map(((wide_u0, rng), (tracked_u0, tracked_rng))) do (state, stream)
                    prob = SDEProblem(drift!, diffusion!, state, (0.0, 4.0), p)
                    return solve(
                        prob, SRIW1(); adaptive = false, dt, rng = stream,
                        save_noise = true, sensealg = SensitivityADPassThrough()
                    ).W
                end
                @test tracked.dW isa Vector{Float64}
                @test tracked.dZ isa Vector{Float64}
                @test tracked.dW == plain.dW
                @test tracked.dZ == plain.dZ
                @test rand(tracked_rng, UInt64) == rand(rng, UInt64)
            end
            return sum(x)
        end
    end

    @testset "Adaptive rejection reuses increment storage" begin
        ReverseDiff.gradient(u0) do x
            tracked_sde = SDEProblem(drift!, diffusion!, collect(x), tspan, p)
            rng, tracked_rng = Xoshiro(14423), Xoshiro(14423)
            reference, tracked = map(((sde, rng), (tracked_sde, tracked_rng))) do (prob, stream)
                return init(prob, SRIW1(); adaptive = true, dt = 1 / 16, rng = stream)
            end
            reference_noise, noise = reference.W, tracked.W
            @test isinplace(noise)
            dW, dZ = noise.dW, noise.dZ
            @test dW == reference_noise.dW
            @test dZ == reference_noise.dZ
            proposed_W, proposed_Z = copy(dW), copy(dZ)
            dt = noise.dt / 2
            for integrator in (reference, tracked)
                reject_step!(integrator.W, dt, integrator.u, integrator.p)
            end
            @test noise.dt == dt
            @test noise.dW === dW
            @test noise.dZ === dZ
            @test noise.dW == reference_noise.dW != proposed_W
            @test noise.dZ == reference_noise.dZ != proposed_Z
            @test rand(tracked_rng, UInt64) == rand(rng, UInt64)
            return sum(x)
        end
    end
end
