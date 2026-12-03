using DiffEqBase: SensitivityADPassThrough
using DiffEqNoiseProcess: reject_step!
using ReverseDiff: ReverseDiff
using SciMLBase: isinplace
using StochasticDiffEq: RODEProblem, SDEProblem, RandomEM, SRIW1, init, remake, solve
using Test

rode_f!(du, u, p, t, W) = (@. du = p[1] * u * sin(W) + p[2] * cos(W); nothing)
sde_f!(du, u, p, t) = (@. du = p[1] * u - 0.1 * u^2; nothing)
sde_g!(du, u, p, t) = (@. du = p[2] * sin(u) + 0.2; nothing)

u0 = collect(range(0.5, 1.5; length = 16))
p = [0.4, 0.25]
tspan = (0.0, 0.4)
opts = (;
    adaptive = false, dt = 0.02, seed = UInt64(4242), save_noise = true,
    sensealg = SensitivityADPassThrough(),
)

@testset "Default diagonal Wiener noise under ReverseDiff" begin
    for (prob, alg) in (
            (RODEProblem(rode_f!, u0, tspan, p), RandomEM()),
            (SDEProblem(sde_f!, sde_g!, u0, tspan, p), SRIW1()),
        )
        @testset "$(typeof(alg))" begin
            function solve_at(θ)
                u = [θ[i] for i in eachindex(u0)]
                return solve(remake(prob; u0 = u, p = θ[(length(u0) + 1):end]), alg; opts...)
            end
            loss(sol) = sum(abs2, sol.u[end]) / 2

            θ = [u0; p]
            reference = solve_at(θ)
            @test isinplace(reference.W)
            gradient = ReverseDiff.gradient(θ) do x
                sol = solve_at(x)
                @test !isinplace(sol.W)
                @test sol.W.W isa Vector{Vector{Float64}}
                @test sol.W.W == reference.W.W
                @test sol.W.Z == reference.W.Z
                return loss(sol)
            end
            for i in (firstindex(θ), lastindex(θ))
                direction = [j == i for j in eachindex(θ)]
                h = 1.0e-5
                fd = (loss(solve_at(θ + h * direction)) - loss(solve_at(θ - h * direction))) / (2h)
                @test gradient[i] ≈ fd rtol = 1.0e-6
            end
        end
    end

    @testset "Adaptive rejection" begin
        tracked_u0 = collect(ReverseDiff.track(copy(u0)))
        prob = SDEProblem(sde_f!, sde_g!, tracked_u0, tspan, p)
        integrator = init(prob, SRIW1(); adaptive = true, dt = 0.2, seed = opts.seed)
        noise = integrator.W
        @test !isinplace(noise)

        proposed = (noise.dW, noise.dZ)
        snapshots = copy.(proposed)
        dt = noise.dt / 2
        reject_step!(noise, dt, integrator.u, integrator.p)
        @test noise.dt == dt
        @test proposed == snapshots
        @test noise.dW !== proposed[1]
        @test noise.dZ !== proposed[2]
    end
end
