using StochasticDiffEq, DiffEqNoiseProcess, Random, Statistics, Test

const TEND = 1.0
const FINE_POINTS = 2^19
const FINE_DT = TEND / FINE_POINTS
const FINE_GRID = collect(range(0.0, TEND; length = FINE_POINTS + 1))
const STEP_COUNTS = [FINE_POINTS ÷ 2^k for k in 15:-1:9]
const PATHS = 32
const ALGORITHMS = (RandomEM(), RandomHeun(), RandomTamedEM())

function wiener_path(rng)
    W = zeros(FINE_POINTS + 1)
    W[2:end] .= cumsum(sqrt(FINE_DT) .* randn(rng, FINE_POINTS))
    return W
end

function cumulative_trapezoid(g, dt)
    I = zeros(length(g))
    acc = zero(eltype(g))
    @inbounds for k in 1:(length(g) - 1)
        acc += dt * (g[k] + g[k + 1]) / 2
        I[k + 1] = acc
    end
    return I
end

function fitted_slope(step_counts, errors)
    x = log2.(1 ./ step_counts)
    y = log2.(errors)
    n = length(x)
    return (n * sum(x .* y) - sum(x) * sum(y)) / (n * sum(x .^ 2) - sum(x)^2)
end

decay_oop(u, p, t, W) = -u .* cos(5W)
decay_iip(du, u, p, t, W) = (du .= -u .* cos(5W))

function decay_solution(alg, noise, n, u0; inplace = false)
    prob = if inplace
        RODEProblem(decay_iip, u0, (0.0, TEND), noise = noise)
    else
        RODEProblem{false}(decay_oop, u0, (0.0, TEND), noise = noise)
    end
    return solve(prob, alg, dt = TEND / n, save_everystep = true, adaptive = false)
end

function decay_study(alg; seed = 20260918)
    rng = MersenneTwister(seed)
    errors = zeros(PATHS, length(STEP_COUNTS))
    floors = zeros(PATHS)
    for m in 1:PATHS
        path = wiener_path(rng)
        g = cos.(5 .* path)
        exact = exp.(-cumulative_trapezoid(g, FINE_DT))
        floors[m] = maximum(abs, exp.(-cumulative_trapezoid(g[1:4:end], 4FINE_DT)) .- exact[1:4:end])
        noise = NoiseGrid(FINE_GRID, path)
        for (j, n) in enumerate(STEP_COUNTS)
            sol = decay_solution(alg, noise, n, 1.0)
            stride = FINE_POINTS ÷ n
            errors[m, j] = maximum(abs(sol.u[k + 1] - exact[k * stride + 1]) for k in 0:n)
        end
    end
    strong = [sqrt(mean(errors[:, j] .^ 2)) for j in eachindex(STEP_COUNTS)]
    pathwise = [fitted_slope(STEP_COUNTS, errors[m, :]) for m in 1:PATHS]
    return (
        strong = strong, strong_order = fitted_slope(STEP_COUNTS, strong),
        pathwise_order = median(pathwise), reference_floor = maximum(floors),
    )
end

@testset "classical orders are visible when the noise leaves the right-hand side" begin
    smooth(u, p, t, W) = -u
    exact = exp.(-FINE_GRID)
    noise = NoiseGrid(FINE_GRID, zeros(FINE_POINTS + 1))
    function smooth_error(alg, n)
        prob = RODEProblem{false}(smooth, 1.0, (0.0, TEND), noise = noise)
        sol = solve(prob, alg, dt = TEND / n, save_everystep = true, adaptive = false)
        stride = FINE_POINTS ÷ n
        return maximum(abs(sol.u[k + 1] - exact[k * stride + 1]) for k in 0:n)
    end
    @test abs(fitted_slope(STEP_COUNTS, [smooth_error(RandomEM(), n) for n in STEP_COUNTS]) - 1) < 0.2
    @test abs(fitted_slope(STEP_COUNTS, [smooth_error(RandomHeun(), n) for n in STEP_COUNTS]) - 2) < 0.2
end

@testset "Wiener-driven RODE order: $(nameof(typeof(alg)))" for alg in ALGORITHMS
    study = decay_study(alg)
    @test minimum(study.strong) > 20 * study.reference_floor
    @test abs(study.strong_order - 1) < 0.2
    @test abs(study.pathwise_order - 1) < 0.2
end

@testset "in-place matches out-of-place: $(nameof(typeof(alg)))" for alg in ALGORITHMS
    noise = NoiseGrid(FINE_GRID, wiener_path(MersenneTwister(20260918)))
    u0 = [1.0, 1.0]
    for n in (STEP_COUNTS[1], STEP_COUNTS[4], STEP_COUNTS[end])
        @test decay_solution(alg, noise, n, u0).u ==
            decay_solution(alg, noise, n, copy(u0); inplace = true).u
    end
end

const TAYLOR_STEP_COUNTS = STEP_COUNTS[1:5]

function taylor15_study(alg; seed = 20260921, sigma = 1.0)
    rng = MersenneTwister(seed)
    errors = zeros(PATHS, length(TAYLOR_STEP_COUNTS))
    floors = zeros(PATHS)
    for m in 1:PATHS
        path = sigma .* wiener_path(rng)
        g = cos.(5 .* path)
        exact = exp.(-cumulative_trapezoid(g, FINE_DT))
        floors[m] = maximum(abs, exp.(-cumulative_trapezoid(g[1:4:end], 4FINE_DT)) .- exact[1:4:end])
        noise = NoiseGrid(FINE_GRID, path)
        for (j, n) in enumerate(TAYLOR_STEP_COUNTS)
            sol = decay_solution(alg, noise, n, 1.0)
            stride = FINE_POINTS ÷ n
            errors[m, j] = maximum(abs(sol.u[k + 1] - exact[k * stride + 1]) for k in 0:n)
        end
    end
    strong = [sqrt(mean(errors[:, j] .^ 2)) for j in eachindex(TAYLOR_STEP_COUNTS)]
    return (
        strong = strong, strong_order = fitted_slope(TAYLOR_STEP_COUNTS, strong),
        reference_floor = maximum(floors),
    )
end

@testset "RandomTaylor15 reaches order 1.5 on a resolved path" begin
    taylor = taylor15_study(RandomTaylor15())
    euler = taylor15_study(RandomEM())
    @test minimum(taylor.strong) > 5 * taylor.reference_floor
    @test 1.5 < taylor.strong_order < 2.2
    @test taylor.strong_order > euler.strong_order + 0.5
    @test taylor.strong[end] < euler.strong[end] / 10
end

@testset "RandomTaylor15 keeps its order on a Brownian path of another amplitude" begin
    taylor = taylor15_study(RandomTaylor15(); sigma = 0.2)
    euler = taylor15_study(RandomEM(); sigma = 0.2)
    @test minimum(taylor.strong) > 3 * taylor.reference_floor
    @test 1.5 < taylor.strong_order < 2.3
    @test taylor.strong[end] < euler.strong[end] / 20
end

@testset "RandomTaylor15 is Heun in the deterministic limit" begin
    smooth(u, p, t, W) = -u
    exact = exp.(-FINE_GRID)
    noise = NoiseGrid(FINE_GRID, zeros(FINE_POINTS + 1))
    function smooth_solution(alg, n)
        prob = RODEProblem{false}(smooth, 1.0, (0.0, TEND), noise = noise)
        return solve(prob, alg, dt = TEND / n, save_everystep = true, adaptive = false)
    end
    function smooth_error(alg, n)
        sol = smooth_solution(alg, n)
        stride = FINE_POINTS ÷ n
        return maximum(abs(sol.u[k + 1] - exact[k * stride + 1]) for k in 0:n)
    end
    errors = [smooth_error(RandomTaylor15(), n) for n in STEP_COUNTS]
    @test abs(fitted_slope(STEP_COUNTS, errors) - 2) < 0.2
    taylor = smooth_solution(RandomTaylor15(), STEP_COUNTS[end]).u
    heun = smooth_solution(RandomHeun(), STEP_COUNTS[end]).u
    @test all(isapprox(a, b, rtol = 1.0e-9) for (a, b) in zip(taylor, heun))
end

@testset "RandomTaylor15 in-place matches out-of-place" begin
    noise = NoiseGrid(FINE_GRID, wiener_path(MersenneTwister(20260921)))
    u0 = [1.0, 2.0]
    for n in (TAYLOR_STEP_COUNTS[1], TAYLOR_STEP_COUNTS[end])
        outofplace = decay_solution(RandomTaylor15(), noise, n, u0).u
        inplace = decay_solution(RandomTaylor15(), noise, n, copy(u0); inplace = true).u
        @test all(isapprox(a, b, rtol = 1.0e-9) for (a, b) in zip(outofplace, inplace))
    end
end

@testset "RandomTaylor15 step integrals are exact on a misaligned grid" begin
    grid = collect(range(0.0, 1.0; length = 13))
    integrals = StochasticDiffEq.StochasticDiffEqRODE.path_integrals
    for (t, dt) in ((0.0, 0.25), (0.05, 0.25), (0.03, 0.04), (1 / 12, 1 / 12), (0.5, 0.5))
        W = (t = grid, W = copy(grid), dW = dt, curW = t)
        I1, I2 = integrals(W, t, dt, t)
        @test I1 ≈ dt^2 / 2
        @test I2 ≈ dt^3 / 3
    end
end

@testset "RandomTaylor15 integrates backwards in time" begin
    n = 64
    back_grid = collect(range(TEND, 0.0; length = FINE_POINTS + 1))
    path = reverse(wiener_path(MersenneTwister(20260921)))
    g = cos.(5 .* path)
    exact = exp.(-cumulative_trapezoid(g, -FINE_DT))
    prob = RODEProblem{false}(decay_oop, 1.0, (TEND, 0.0), noise = NoiseGrid(back_grid, path))
    sol = solve(prob, RandomTaylor15(), dt = -TEND / n, save_everystep = true, adaptive = false)
    stride = FINE_POINTS ÷ n
    @test maximum(abs(sol.u[k + 1] - exact[k * stride + 1]) for k in 0:n) < 1.0e-2
end

@testset "RandomTaylor15 rejects noise it cannot resolve" begin
    prob = RODEProblem{false}(decay_oop, 1.0, (0.0, TEND))
    @test_throws "not compatible with the chosen noise type" solve(
        prob, RandomTaylor15(), dt = TEND / 16, adaptive = false
    )
end

function exact_decay(path)
    exact = ones(length(path))
    acc = 0.0
    for k in 1:(length(path) - 1)
        a = 5 * path[k]
        b = 5 * path[k + 1]
        acc += abs(b - a) < 1.0e-8 ? FINE_DT * cos((a + b) / 2) :
            FINE_DT * (sin(b) - sin(a)) / (b - a)
        exact[k + 1] = exp(-acc)
    end
    return exact
end

function taylor25_study(alg; seed = 20261004, sigma = 1.0)
    rng = MersenneTwister(seed)
    errors = zeros(PATHS, length(STEP_COUNTS))
    for m in 1:PATHS
        path = sigma .* wiener_path(rng)
        exact = exact_decay(path)
        noise = NoiseGrid(FINE_GRID, path)
        for (j, n) in enumerate(STEP_COUNTS)
            sol = decay_solution(alg, noise, n, 1.0)
            stride = FINE_POINTS ÷ n
            errors[m, j] = maximum(abs(sol.u[k + 1] - exact[k * stride + 1]) for k in 0:n)
        end
    end
    strong = [sqrt(mean(errors[:, j] .^ 2)) for j in eachindex(STEP_COUNTS)]
    return (strong = strong, strong_order = fitted_slope(STEP_COUNTS, strong))
end

@testset "RandomTaylor25 reaches order 3 on a resolved path" begin
    taylor = taylor25_study(RandomTaylor25())
    lower = taylor25_study(RandomTaylor15())
    @test 2.5 < taylor.strong_order < 3.4
    @test taylor.strong[end] < lower.strong[end] / 50
end

@testset "RandomTaylor25 keeps its order on a Brownian path of another amplitude" begin
    taylor = taylor25_study(RandomTaylor25(); sigma = 0.2)
    @test 2.5 < taylor.strong_order < 3.4
end

@testset "RandomTaylor25 is third order in the deterministic limit" begin
    forced(u, p, t, W) = -u + cos(t)
    exact = (exp(-TEND) + sin(TEND) + cos(TEND)) / 2
    noise = NoiseGrid(FINE_GRID, zeros(FINE_POINTS + 1))
    errors = map(TAYLOR_STEP_COUNTS) do n
        prob = RODEProblem{false}(forced, 1.0, (0.0, TEND), noise = noise)
        abs(solve(prob, RandomTaylor25(), dt = TEND / n, adaptive = false).u[end] - exact)
    end
    @test abs(fitted_slope(TAYLOR_STEP_COUNTS, errors) - 3) < 0.2
end

mixed_oop(u, p, t, W) = @. -u + sin(u + W) * cos(t)
mixed_iip(du, u, p, t, W) = (@. du = -u + sin(u + W) * cos(t))

function mixed_reference(path)
    u = 1.0
    for k in 1:FINE_POINTS
        t = FINE_GRID[k]
        wm = (path[k] + path[k + 1]) / 2
        k1 = mixed_oop(u, nothing, t, path[k])
        k2 = mixed_oop(u + FINE_DT / 2 * k1, nothing, t + FINE_DT / 2, wm)
        k3 = mixed_oop(u + FINE_DT / 2 * k2, nothing, t + FINE_DT / 2, wm)
        k4 = mixed_oop(u + FINE_DT * k3, nothing, t + FINE_DT, path[k + 1])
        u += FINE_DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    end
    return u
end

@testset "RandomTaylor25 reaches order 3 on a nonlinear, time-dependent right-hand side" begin
    rng = MersenneTwister(20261004)
    errors = zeros(PATHS, length(TAYLOR_STEP_COUNTS))
    backward = zeros(PATHS)
    back_grid = reverse(FINE_GRID)
    for m in 1:PATHS
        path = wiener_path(rng)
        exact = mixed_reference(path)
        noise = NoiseGrid(FINE_GRID, path)
        for (j, n) in enumerate(TAYLOR_STEP_COUNTS)
            prob = RODEProblem{false}(mixed_oop, 1.0, (0.0, TEND), noise = noise)
            sol = solve(prob, RandomTaylor25(), dt = TEND / n, adaptive = false)
            errors[m, j] = abs(sol.u[end] - exact)
        end
        n = TAYLOR_STEP_COUNTS[3]
        prob = RODEProblem{false}(
            mixed_oop, exact, (TEND, 0.0), noise = NoiseGrid(back_grid, reverse(path))
        )
        sol = solve(prob, RandomTaylor25(), dt = -TEND / n, adaptive = false)
        backward[m] = abs(sol.u[end] - 1.0)
    end
    strong = [sqrt(mean(errors[:, j] .^ 2)) for j in eachindex(TAYLOR_STEP_COUNTS)]
    @test 2.5 < fitted_slope(TAYLOR_STEP_COUNTS, strong) < 3.4
    @test sqrt(mean(backward .^ 2)) < 5 * strong[3]
end

@testset "RandomTaylor25 in-place matches out-of-place" begin
    path = wiener_path(MersenneTwister(20261004))
    u0 = [1.0, 2.0]
    for (tspan, grid, W) in (
            ((0.0, TEND), FINE_GRID, path), ((TEND, 0.0), reverse(FINE_GRID), reverse(path)),
        )
        noise = NoiseGrid(grid, W)
        dt = (tspan[2] - tspan[1]) / STEP_COUNTS[3]
        outofplace = solve(
            RODEProblem{false}(mixed_oop, u0, tspan, noise = noise), RandomTaylor25(),
            dt = dt, save_everystep = true, adaptive = false
        ).u
        inplace = solve(
            RODEProblem(mixed_iip, copy(u0), tspan, noise = noise), RandomTaylor25(),
            dt = dt, save_everystep = true, adaptive = false
        ).u
        @test all(isapprox(a, b, rtol = 1.0e-9) for (a, b) in zip(outofplace, inplace))
    end
end

@testset "RandomTaylor25 step integrals are exact on a misaligned grid" begin
    grid = collect(range(0.0, 1.0; length = 13))
    integrals = StochasticDiffEq.StochasticDiffEqRODE.path_integrals25
    closed(dt) = (dt^2 / 2, dt^3 / 3, dt^4 / 4, dt^5 / 5, dt^3 / 3, dt^4 / 4)
    for (t, dt) in ((0.0, 0.25), (0.05, 0.25), (0.03, 0.04), (1 / 12, 1 / 12), (0.5, 0.5))
        W = (t = grid, W = copy(grid), dW = dt, curW = t)
        @test all(integrals(W, t, dt, t) .≈ closed(dt))
        back = (t = reverse(grid), W = reverse(grid), dW = -dt, curW = t + dt)
        @test all(integrals(back, t + dt, -dt, t + dt) .≈ closed(-dt))
    end
end

@testset "RandomTaylor25 integrates backwards in time" begin
    n = 128
    path = [sum(2.0^(-k / 2) * sin(2pi * 2.0^k * t + k) for k in 0:10) / 2 for t in FINE_GRID]
    exact = exact_decay(path)
    back_grid = collect(range(TEND, 0.0; length = FINE_POINTS + 1))
    prob = RODEProblem{false}(
        decay_oop, exact[end], (TEND, 0.0), noise = NoiseGrid(back_grid, reverse(path))
    )
    sol = solve(prob, RandomTaylor25(), dt = -TEND / n, save_everystep = true, adaptive = false)
    stride = FINE_POINTS ÷ n
    @test maximum(abs(sol.u[k + 1] - exact[end - k * stride]) for k in 0:n) < 1.5e-4
end

@testset "RandomTaylor25 rejects noise it cannot resolve" begin
    prob = RODEProblem{false}(decay_oop, 1.0, (0.0, TEND))
    @test_throws "not compatible with the chosen noise type" solve(
        prob, RandomTaylor25(), dt = TEND / 16, adaptive = false
    )
end

@testset "RandomTaylor25 respects the time scale of quadratic decay" begin
    f(u, λ, t, W) = -λ * u^2
    f!(du, u, λ, t, W) = (du[1] = f(u[1], λ, t, W))
    for λ in (1.0, 2.0^20), (rhs, u0) in ((f, 1.0), (f!, [1.0]))
        span = (0.0, 1 / λ)
        grid = collect(range(span...; length = 129))
        prob = RODEProblem(rhs, u0, span, λ; noise = NoiseGrid(grid, zero(grid)))
        sol = solve(prob, RandomTaylor25(); dt = last(span) / 32)
        @test abs(only(sol.u[end]) - 0.5) < 2 / 32^3
    end
end
