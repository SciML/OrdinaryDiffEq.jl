using StochasticDiffEqLowOrder
using DiffEqNoiseProcess: NoiseProcess, RSWM
using SciMLBase: addat!
using Test

f!(du, u, p, t) = (du .= -0.5 .* u; nothing)
g!(du, u, p, t) = (du .= 0.1 .* u; nothing)

new_integrator(u0 = [1.0, 2.0]) = init(SDEProblem(f!, g!, u0, (0.0, 1.0)), EM(); dt = 1 / 64, seed = 1)

@testset "EM steps the added component from its value" begin
    integ = new_integrator()
    addat!(integ, 3:3, [1.0])
    @test integ.u[3] == integ.uprev[3] == 1.0
    drifted = 1.0 - 0.5 * integ.dt
    expected = drifted + 0.1 * drifted * integ.W.dW[3]
    step!(integ)
    @test integ.u[3] ≈ expected
end

@testset "EM keeps a zero added component at zero" begin
    integ = new_integrator([1.0, 2.0, 3.0])
    step!(integ)
    # Shrinking keeps a Vector's contents, so without a fill the old value comes back.
    deleteat!(integ, 3)
    pending_noise = copy(integ.W.dW)
    addat!(integ, 1)
    @test integ.W.dW[1:2] == pending_noise
    @test integ.u[3] == integ.uprev[3] == 0.0
    solve!(integ)
    @test integ.u[3] == 0.0
end

zero_drift!(du, u, p, t) = (fill!(du, 0); nothing)
unit_diffusion!(du, u, p, t) = (fill!(du, 1); nothing)
noise_integrator(u0, seed) = init(
    SDEProblem(zero_drift!, unit_diffusion!, u0, (0.0, 1.0)), EM();
    dt = 1 / 64, seed
)

@testset "EM initializes pending noise for appended components" begin
    for seed in 1:4
        integ = noise_integrator([1.0, 2.0], seed)
        old_dW = copy(integ.W.dW)
        addat!(integ, 3:3, [3.0])
        @test integ.W.dW[1:2] == old_dW
        @test !iszero(integ.W.dW[3])
        step!(integ)
        reference = noise_integrator([1.0, 2.0, 3.0], seed)
        step!(reference)
        @test integ.u ≈ reference.u
    end
end

@testset "EM appends with a vector-only noise distribution" for in_callback in (false, true), with_value in (false, true)
    dt = 1 / 64
    calls = Int[]
    function dist!(out::Vector, W, dt, u, p, t, rng)
        push!(calls, length(out))
        fill!(out, dt)
        return nothing
    end
    noise = NoiseProcess(0.0, zeros(2), nothing, dist!, nothing; rswm = RSWM(adaptivealg = :RSwM0))
    prob = SDEProblem(zero_drift!, unit_diffusion!, [1.0, 2.0], (0.0, 3dt); noise)
    function grow!(integ)
        before = length(calls)
        if with_value
            addat!(integ, 3:3, 3.0)
        else
            addat!(integ, 3:3)
            integ.u[3] = integ.uprev[3] = 3.0
        end
        @test length(calls) == before
        @test integ.W.dW == [dt, dt, 0.0]
        return nothing
    end
    cb = DiscreteCallback((u, t, integ) -> t == dt, grow!; save_positions = (false, false))
    if in_callback
        integ = init(prob, EM(); dt, adaptive = false, callback = cb)
    else
        integ = init(prob, EM(); dt, adaptive = false)
        grow!(integ)
    end
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u == [1 + 3dt, 2 + 3dt, 3 + 2dt]
    @test all(==(3), calls[(findfirst(==(3), calls)):end])
end
