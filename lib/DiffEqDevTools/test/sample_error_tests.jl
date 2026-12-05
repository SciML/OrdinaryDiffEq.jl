using Random, StochasticDiffEq, DiffEqDevTools, Test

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
