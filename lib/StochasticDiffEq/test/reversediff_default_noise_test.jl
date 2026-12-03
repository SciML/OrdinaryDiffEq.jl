using DiffEqBase: SensitivityADPassThrough
using DiffEqNoiseProcess: reject_step!
using ForwardDiff: ForwardDiff
using Random: Xoshiro
using ReverseDiff: ReverseDiff
using SciMLBase: isinplace
using StochasticDiffEq: RODEProblem, SDEProblem, RandomEM, EM, SRIW1, init, solve
using Test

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
            noise = init(dual_sde, SRIW1(); adaptive = false, dt, rng = Xoshiro(seed)).W
            reference = Xoshiro(seed)
            @test isinplace(noise)
            for increment in (noise.dW, noise.dZ)
                @test increment isa Vector{eltype(dual_u0)}
                @test ForwardDiff.value.(increment) == [sqrt(dt) * randn(reference) for _ in 1:n]
            end
            @test rand(noise.rng, UInt64) == rand(reference, UInt64)
        end
    end

    @testset "Irrational step width uses primal Wiener storage" begin
        times = (0.0, 10.0)
        tracked_u0 = collect(ReverseDiff.track(u0))
        plain, tracked = map((u0, tracked_u0)) do state
            prob = SDEProblem(drift!, diffusion!, state, times, p)
            return init(prob, EM(); adaptive = false, dt = π, rng = Xoshiro(14423)).W
        end
        @test tracked.dW isa Vector{Float64}
        @test tracked.dW == plain.dW
        @test rand(tracked.rng, UInt64) == rand(plain.rng, UInt64)
    end

    @testset "Adaptive rejection reuses increment storage" begin
        tracked_u0 = [x for x in ReverseDiff.track(u0)]
        tracked_sde = SDEProblem(drift!, diffusion!, tracked_u0, tspan, p)
        reference, tracked = map((sde, tracked_sde)) do prob
            return init(prob, SRIW1(); adaptive = true, dt = 1 / 16, rng = Xoshiro(14423))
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
        @test rand(noise.rng, UInt64) == rand(reference_noise.rng, UInt64)
    end
end

function time_noise_problem(dt, tspan)
    u0 = fill!(Vector{typeof(dt)}(undef, 16), one(dt))
    f!(du, u, p, t) = (fill!(du, 0); nothing)
    g!(du, u, p, t) = (fill!(du, 1); nothing)
    return SDEProblem(f!, g!, u0, tspan)
end

@testset "Primal Wiener draws with tracked time" begin
    @testset "Fixed-step tape replay" begin
        for (alg, fixed_tspan) in ((EM(), true), (SRIW1(), false))
            @testset "$(nameof(typeof(alg)))" begin
                function loss(θ)
                    dt = only(θ) * 1.0
                    tspan = fixed_tspan ? (0.0, 0.125) : (zero(dt), 3.5dt)
                    prob = time_noise_problem(dt, tspan)
                    sol = solve(
                        prob, alg; dt, adaptive = false, rng = Xoshiro(14423),
                        sensealg = SensitivityADPassThrough()
                    )
                    return sum(abs2, sol.u[end])
                end

                θ = [0.03]
                replay = [0.029]
                tape = ReverseDiff.compile(ReverseDiff.GradientTape(loss, θ))
                replay_gradient = similar(θ)
                ReverseDiff.gradient!(replay_gradient, tape, replay)
                for (x, gradient) in ((θ, ReverseDiff.gradient(loss, θ)), (replay, replay_gradient))
                    fd = centered_gradient(loss, x, 1.0e-7)
                    fd_half = centered_gradient(loss, x, 5.0e-8)
                    @test fd ≈ fd_half atol = 2.0e-6 rtol = 2.0e-7
                    @test gradient ≈ fd_half atol = 2.0e-6 rtol = 2.0e-7
                end
            end
        end
    end

    @testset "Rejection preserves noise workspace" begin
        function prepare(θ, alg; adaptive = true)
            dt = θ[1] * 1.0
            prob = time_noise_problem(dt, (zero(dt), one(dt) / 4))
            return init(prob, alg; dt, adaptive, rng = Xoshiro(14423))
        end

        θ = [1 / 16, 3 / 128]
        reference = prepare(θ, SRIW1())
        active = ReverseDiff.track(θ)
        tracked = prepare(active, SRIW1())
        noise, reference_noise = tracked.W, reference.W
        @test isinplace(noise)
        @test noise.dW isa Vector{<:ReverseDiff.TrackedReal}
        @test noise.dZ isa Vector{<:ReverseDiff.TrackedReal}
        @test noise.cache.primary isa Vector{Float64}
        @test noise.cache.auxiliary isa Vector{Float64}
        @test copy(noise).cache.primary !== noise.cache.primary
        dW, dZ = noise.dW, noise.dZ
        draws_W, draws_Z = noise.cache.primary, noise.cache.auxiliary
        @test map(ReverseDiff.value, dW) == reference_noise.dW
        @test map(ReverseDiff.value, dZ) == reference_noise.dZ
        reject_step!(reference_noise, θ[2], reference.u, reference.p)
        reject_step!(noise, active[2], tracked.u, tracked.p)
        @test noise.dW === dW && noise.dZ === dZ
        @test noise.cache.primary === draws_W && noise.cache.auxiliary === draws_Z
        @test map(ReverseDiff.value, dW) ≈ reference_noise.dW
        @test map(ReverseDiff.value, dZ) ≈ reference_noise.dZ
        @test rand(noise.rng, UInt64) == rand(reference_noise.rng, UInt64)

        function rejected_loss(x)
            integrator = prepare(x, SRIW1())
            W = integrator.W
            reject_step!(W, x[2], integrator.u, integrator.p)
            return sum(abs2, W.dW) + sum(abs2, W.dZ)
        end
        @test ReverseDiff.gradient(rejected_loss, θ) ≈ centered_gradient(rejected_loss, θ, 1.0e-6)

        view_integrator = prepare(active, EM(); adaptive = false)
        W = view_integrator.W
        draw_scratch = W.cache.primary
        rng, scalar_rng = Xoshiro(12345), Xoshiro(12345)
        tail = W.dW[end]
        dt = active[1]
        out = view(W.dW, 2:5)
        W.dist(out, W, dt, view_integrator.u, view_integrator.p, W.curt, rng)
        @test map(ReverseDiff.value, out) == [sqrt(θ[1]) * randn(scalar_rng) for _ in out]
        @test rand(rng, UInt64) == rand(scalar_rng, UInt64)
        @test W.dW[end] === tail && W.cache.primary === draw_scratch
    end
end
