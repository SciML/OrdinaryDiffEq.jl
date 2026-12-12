using Random, StochasticDiffEq, DiffEqDevTools, Test
import CommonSolve, ForwardDiff

# dX = μ dt + s dW has X(T) ~ Normal(X0 + μT, s²T), so the 95% half-width of a
# sample mean over N paths is 1.96 s √T / √N.
Random.seed!(100)
s, T = [0.5, 2.0], 1.0
brownian = SDEFunction(
    (u, p, t) -> fill!(similar(u), 1.0), (u, p, t) -> s;
    analytic = (u0, p, t, W) -> u0 .+ t .+ s .* W
)
Ns = [10, 100, 500]
setup = Dict(:alg => EM(), :dts => [T / 4], :adaptive => false)

scalar_prob = SDEProblem(
    SDEFunction(
        (u, p, t) -> 1.0, (u, p, t) -> s[1];
        analytic = (u0, p, t, W) -> u0 + t + s[1] * W
    ), 0.0, (0.0, T)
)
halfwidth = 1.96 * s[1] * sqrt(T) ./ sqrt.(Ns)
se = get_sample_errors(scalar_prob, setup, numruns = Ns, solution_runs = 200)
@test all(0.8 .< se ./ halfwidth .< 1.2)
se100 = get_sample_errors(scalar_prob, setup, numruns = 100, solution_runs = 200)
@test 0.8 < se100 / halfwidth[2] < 1.2

vector_prob = SDEProblem(brownian, zeros(2), (0.0, T))
halfwidth_vec = 1.96 * sqrt(sum(abs2, s) * T) ./ sqrt.(Ns)
se_vec = get_sample_errors(vector_prob, setup, numruns = Ns, solution_runs = 200)
@test all(0.8 .< se_vec ./ halfwidth_vec .< 1.2)

@testset "Sample count containers" begin
    counts = [2, 4]
    Random.seed!(101)
    expected = get_sample_errors(scalar_prob, setup; numruns = counts, solution_runs = 8)
    for numruns in (counts, Tuple(counts), reshape(counts, 1, 2))
        Random.seed!(101)
        errors = get_sample_errors(scalar_prob, setup; numruns, solution_runs = 8)
        @test errors isa Vector
        @test errors == expected
    end
end

@testset "Empty endpoints" begin
    zero_rhs(u, p, t) = zero(u)
    @testset "u0 = $u0" for (u0, save_kwargs) in (
            (Float64[], (;)), (zeros(2), (; save_idxs = Int[])),
        )
        prob = SDEProblem(zero_rhs, zero_rhs, u0, (0.0, T))
        @test get_sample_errors(
            prob, setup, T / 4; appxsol_setup = Dict(:alg => EM()), dt = T / 4,
            numruns = 2, solution_runs = 4, save_kwargs...
        ) == 0.0
    end
end

@testset "Float32 endpoints" begin
    function float32_error(u0, noise)
        f = SDEFunction(
            (u, p, t) -> zero(u), (u, p, t) -> noise;
            analytic = (u0, p, t, W) -> u0 .+ noise .* W
        )
        Random.seed!(102)
        return get_sample_errors(
            SDEProblem(f, u0, (0.0f0, 1.0f0)),
            Dict(:alg => EM(), :dts => [0.25f0], :adaptive => false);
            numruns = 1, solution_runs = 20
        )
    end

    @testset "Constant offset" begin
        offset, noise = Float32[100000.1, 0], Float32[0, 0.001]
        @test float32_error(offset, zero(noise)) == 0
        @test float32_error(offset, noise) == float32_error(zero(offset), noise) > 0
    end

    @testset "Diffusion $scale, $(typeof(noise))" for noise in (1.0f0, Float32[1, 1]),
            scale in (1.0f-25, 1.0f20)

        scaled = float32_error(zero(noise), scale * noise)
        @test 0 < scaled < Inf
        @test scaled ≈ scale * float32_error(zero(noise), noise) rtol = sqrt(eps(Float32))
    end
end

struct SampleEndpointReplay{I}
    endpoints::I
end

function CommonSolve.solve(::SDEProblem, replay::SampleEndpointReplay; kwargs...)
    return (; u = (popfirst!(replay.endpoints),))
end

function replay_sample_error(endpoints)
    zero_rhs(u, p, t) = zero(u)
    f = SDEFunction(zero_rhs, zero_rhs; analytic = (u0, p, t, W) -> u0)
    prob = SDEProblem(f, first(endpoints), (0.0, 1.0))
    # Each run solves once to initialize and once to record the endpoint.
    replay = SampleEndpointReplay(Iterators.Stateful(Iterators.flatten(zip(endpoints, endpoints))))
    return get_sample_errors(
        prob, Dict(:alg => replay); numruns = 1, solution_runs = length(endpoints)
    )
end

@testset "Float32 replay coordinate order" begin
    v = [1.0f0; fill(2.0f0^-12, 65_535)]
    expected = 1.96 * sqrt(2 * (1 + 65_535 * 2.0^-24))
    for sample in (v, reverse(v))
        @test replay_sample_error([-sample, sample]) ≈ expected rtol = 8eps(Float32)
    end
end

@testset "Float32 replay derivative" begin
    s = 1.001f0
    n = 262_143
    slope = ForwardDiff.derivative(s) do x
        v = [x; ones(Float32, n)]
        return replay_sample_error([-v, v])
    end
    expected = 1.96 * sqrt(2) * Float64(s) / sqrt(n + Float64(s)^2)
    @test slope > 0
    @test slope ≈ expected rtol = 8eps(Float32)
end

@testset "Float16 replay" begin
    endpoints = repeat(Float16[-1, 1], 500)
    @test replay_sample_error(endpoints) ≈ 1.96 * sqrt(1000 / 999) atol = 2eps(Float16) rtol = 0
end

@testset "Float16 replay derivatives" begin
    @testset "Wide vectors" begin
        endpoints = repeat([fill(Float16(-0.25), 256), fill(Float16(0.25), 256)], 128)
        slope = ForwardDiff.derivative(s -> replay_sample_error(map(x -> s * x, endpoints)), Float16(1))
        expected = 1.96 * sqrt(256^2 / 255) / 4
        @test isfinite(slope)
        @test slope ≈ expected rtol = 4eps(Float16)
    end
    @testset "Scalars" begin
        slope = ForwardDiff.derivative(Float16(1)) do s
            a = Float16(1 / 64) + Float16(2048) * (s - Float16(1))
            b = oftype(a, 1 / 128)
            return replay_sample_error([-a, a, -b, b])
        end
        expected = 1.96 * 2048 * sqrt(2 / (3 * 1.25))
        @test isfinite(slope)
        @test slope ≈ expected rtol = 4eps(Float16)
    end
end

@testset "BigFloat replay" begin
    setprecision(BigFloat, 256) do
        expected = BigFloat(1.96) * sqrt(BigFloat(10) / 3)
        @test replay_sample_error(BigFloat[-1, 0, 2, 3]) ≈ expected rtol = 32eps(BigFloat)
    end
end

@testset "Derivative with zero residuals" begin
    endpoints = [0.0, 0.0, -1.0, 1.0]
    expected = 1.96 * sqrt(2 / 3)
    @testset "$(eltype(samples))" for samples in (endpoints, [[x, 0.0] for x in endpoints])
        slope = ForwardDiff.derivative(s -> replay_sample_error(map(x -> s * x, samples)), 1.0)
        @test isfinite(slope)
        @test slope ≈ expected atol = 8eps(Float64) rtol = 0
    end
end
