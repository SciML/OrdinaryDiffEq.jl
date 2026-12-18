using Random, StochasticDiffEq, DiffEqDevTools, Test
using DiffEqNoiseProcess: GeometricBrownianMotionProcess, NoiseGrid, NoiseWrapper,
    WienerProcess

@testset "Estimator compatibility" begin
    calls = Ref(0)
    analytic(u0, p, t, W) = (calls[] += 1; u0 + t + W)
    prob = SDEProblem(SDEFunction((u, p, t) -> 1.0, (u, p, t) -> 1.0; analytic), 0.0, (0.0, 1.0))
    setup = Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
    Random.seed!(321)
    legacy = get_sample_errors(
        prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 3, estimator = :legacy
    )
    calls_three = calls[]
    calls[] = 0
    Random.seed!(321)
    legacy_more = get_sample_errors(
        prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 11, estimator = :legacy
    )
    @test calls[] == calls_three + 8
    @test legacy != legacy_more
    Random.seed!(321)
    @test get_sample_errors(
        prob, setup; numruns = [4], solution_runs = 8, sample_error_runs = 3, estimator = :legacy
    ) == [legacy]
    Random.seed!(321)
    default_zero = get_sample_errors(prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 0)
    Random.seed!(321)
    default_more = get_sample_errors(prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 11)
    @test isfinite(default_zero)
    @test default_zero == default_more
    @test_throws ArgumentError get_sample_errors(prob, setup; numruns = 4, solution_runs = 8, estimator = :invalid)
    centered = SDEProblem(
        SDEFunction((u, p, t) -> 0.0, (u, p, t) -> 1.0; analytic = (u0, p, t, W) -> 0.0),
        0.0, (0.0, 1.0)
    )
    Random.seed!(322)
    legacy_scale = get_sample_errors(
        centered, setup; numruns = 1, solution_runs = 200, sample_error_runs = 1, estimator = :legacy
    )
    @test 0.8 < legacy_scale / (1.96 * sqrt(1 - 2 / π)) < 1.2
end

@testset "Rectangular diffusion" begin
    diffusion = [1.0 2.0 0.0; 0.0 1.0 1.0]
    f = SDEFunction(
        (u, p, t) -> zero(u), (u, p, t) -> diffusion;
        analytic = (u0, p, t, W) -> u0 + diffusion * W
    )
    prob = SDEProblem(f, [2.0, 3.0], (0.0, 1.0); noise_rate_prototype = zero(diffusion))
    setup = Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
    Random.seed!(1124)
    @test isfinite(
        get_sample_errors(
            prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 3, estimator = :legacy
        )
    )
end

@testset "Shared scalar Wiener process" begin
    diffusion = [3.0, 4.0]
    f = SDEFunction(
        (u, p, t) -> zero(u), (u, p, t) -> diffusion;
        analytic = (u0, p, t, W::Real) -> u0 + diffusion * W
    )
    prob = SDEProblem(f, [2.0, 3.0], (0.0, 1.0); noise = WienerProcess(0.0, 0.0))
    setup = Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
    Random.seed!(1124)
    @test isfinite(
        get_sample_errors(
            prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 3, estimator = :legacy
        )
    )
end

@testset "Shifted and complex Wiener processes" begin
    setup = Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
    estimates = map((0.0, 10.0)) do W0
        f = SDEFunction(
            (u, p, t) -> 0.0, (u, p, t) -> 1.0;
            analytic = (u0, p, t, W) -> u0 + W - W0
        )
        prob = SDEProblem(f, 0.0, (0.0, 1.0); noise = WienerProcess(0.0, W0))
        Random.seed!(1124)
        get_sample_errors(
            prob, setup; numruns = 1, solution_runs = 200, sample_error_runs = 2000,
            estimator = :legacy
        )
    end
    @test estimates[1] ≈ estimates[2]
    complex_f = SDEFunction(
        (u, p, t) -> zero(u), (u, p, t) -> one(u);
        analytic = (u0, p, t, W::Complex) -> u0 + W
    )
    complex_prob = SDEProblem(
        complex_f, 0.0 + 0.0im, (0.0, 1.0); noise = WienerProcess(0.0, 0.0 + 0.0im)
    )
    Random.seed!(1124)
    @test isfinite(
        get_sample_errors(
            complex_prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 3,
            estimator = :legacy
        )
    )
end

@testset "Wrapped Wiener process continuation" begin
    Random.seed!(21)
    f = SDEFunction(
        (u, p, t) -> 0.0, (u, p, t) -> 1.0;
        analytic = (u0, p, t, W::Real) -> u0 + W
    )
    prob = SDEProblem(f, 0.0, (0.0, 1.0))
    source = solve(prob, EM(); dt = 0.25, adaptive = false, save_noise = true).W
    control = deepcopy(source)
    replay = SDEProblem(f, 0.0, (0.0, 1.0); noise = NoiseWrapper(source))
    setup = Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
    estimate = get_sample_errors(
        replay, setup; numruns = 4, solution_runs = 8, sample_error_runs = 3, estimator = :legacy
    )
    @test estimate == 0.0
    @test first(source(1.25)) == first(control(1.25))
end

@testset "Dynamical SDE with scalar velocity" begin
    zero_drift(v, u, p, t) = 0.0
    f = DynamicalSDEFunction(
        zero_drift, zero_drift, (u, p, t) -> 0.0;
        analytic = (u0, p, t, W::Real) -> u0
    )
    prob = DynamicalSDEProblem(f, 2.0, 3.0, (0.0, 1.0))
    setup = Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
    Random.seed!(1124)
    @test get_sample_errors(
        prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 3, estimator = :legacy
    ) == 0.0
end

@testset "RODE driven by more noise channels than states" begin
    t = collect(0.0:0.25:1.0)
    noise = NoiseGrid(t, [s * [1.0, 2.0, 3.0] for s in t])
    project(W) = [W[1], W[2] + W[3]]
    f = RODEFunction(
        (u, p, t, W) -> project(W);
        analytic = (u, p, t, W) -> u + (t / 2) * project(W)
    )
    prob = RODEProblem(f, zeros(2), (0.0, 1.0); noise, rand_prototype = zeros(3))
    setup = Dict(:alg => RandomEM(), :dts => [0.25])
    @test get_sample_errors(
        prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 4, estimator = :legacy
    ) == 0.0
    implicit = RODEProblem(f, zeros(2), (0.0, 1.0); rand_prototype = zeros(3))
    Random.seed!(1124)
    @test isfinite(
        get_sample_errors(
            implicit, setup; numruns = 4, solution_runs = 8, sample_error_runs = 3,
            estimator = :legacy
        )
    )
    scalar = RODEFunction((u, p, t, w::Real) -> 0.0; analytic = (u, p, t, w::Real) -> u)
    scalar_prob = RODEProblem(scalar, 2.0, (0.0, 1.0); rand_prototype = zeros(3))
    @test solve(scalar_prob, RandomEM(); dt = 0.25).u[end] == 2.0
    @test get_sample_errors(
        scalar_prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 4,
        estimator = :legacy
    ) == 0.0
end

@testset "Deterministic grid legacy reference" begin
    seen = Float64[]
    analytic = function (u0, p, t, W)
        push!(seen, W)
        W < 0 && throw(DomainError(W, "analytic is only defined for nonnegative W"))
        return u0 + W
    end
    t = collect(0.0:0.25:1.0)
    prob = SDEProblem(
        SDEFunction((u, p, t) -> 0.0, (u, p, t) -> 1.0; analytic), 0.0, (0.0, 1.0);
        noise = NoiseGrid(t, t)
    )
    setup = Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
    estimate = get_sample_errors(
        prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 3, estimator = :legacy
    )
    @test estimate == 0.0
    @test all(>=(0.0), seen)
end

@testset "Unsupported legacy noise process" begin
    prob = SDEProblem(
        SDEFunction(
            (u, p, t) -> 0.0, (u, p, t) -> 1.0; analytic = (u0, p, t, W) -> u0 + W
        ),
        0.0, (0.0, 1.0); noise = GeometricBrownianMotionProcess(0.1, 0.2, 0.0, 1.0)
    )
    setup = Dict(:alg => EM(), :dts => [0.25], :adaptive => false)
    @test_throws ArgumentError get_sample_errors(
        prob, setup; numruns = 4, solution_runs = 8, sample_error_runs = 3, estimator = :legacy
    )
end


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
