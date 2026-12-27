using Test
using LinearAlgebra: norm
using SciMLBase: successful_retcode

include("semilinear_fft.jl")

@testset "Periodic Fourier grid" begin
    for T in (Float32, Float64)
        n, dτ = 16, T(0.125)
        period = n * dτ
        problem = create_nlse(n, dτ, one(T), τ -> cispi(2 * τ / period))
        expected = zeros(Complex{T}, n)
        expected[2] = -n
        @test fft(problem.u0) ≈ expected
    end
end

@testset "Repeated Fourier propagation" begin
    n, steps = 64, 1024
    for T in (Float32, Float64)
        x = T.(0:(n - 1)) ./ n
        initial = @. exp(T(0.4) * cospi(2 * x) + im * sinpi(6 * x))
        frequencies = T.(fftfreq(n, n))
        λ = @. -im * frequencies^2
        dt = T(2)^-12
        propagator = exp(DiagonalFourierOperator(λ), dt)
        u, next = copy(initial), similar(initial)
        for _ in 1:steps
            propagator(next, u, nothing, nothing, nothing)
            u, next = next, u
        end
        expected = ifft(fft(ComplexF64.(initial)) .* exp.(ComplexF64.(λ) .* (steps * dt)))
        @test isapprox(u, expected; rtol = 2 * sqrt(steps) * eps(T))
    end
end

@testset "Cached signed Fourier propagators" begin
    n = 64
    for T in (Float32, Float64)
        u = zeros(Complex{T}, n)
        u[2] = 1
        frequencies = T(2π) .* fftfreq(n, inv(T(0.005)))
        λ = @. -Complex{T}(0, 0.5) * frequencies^2
        D = DiagonalFourierOperator(λ)
        dt = T(1 / 256)
        forward, backward = exp(D, dt), exp(D, -dt)
        for (propagator, h) in ((forward, dt), (backward, -dt))
            v = similar(u)
            propagator(v, u, nothing, nothing, nothing)
            expected = ifft(fft(ComplexF64.(u)) .* exp.(ComplexF64.(h .* λ)))
            @test isapprox(v, expected; rtol = 32 * eps(T))
        end

        damping = DiagonalFourierOperator(fill(Complex{T}(-40), n))
        damped = similar(u)
        exp(damping, one(T))(damped, u, nothing, nothing, nothing)
        @test damped ≈ exp(T(-40)) .* u
    end
end

@testset "Lugiato-Lefever equation test - $T" for T in (Float64, Float32)
    t_max = T(10)
    sol = lle_scan_test(T; t_max)
    @test eltype(first(sol.u)) === Complex{T}
    @test successful_retcode(sol)
    @test last(sol.t) == t_max
end

@testset "NLSE test - $T" for T in (Float64, Float32)
    propag_dist = T(10)
    sol = nlse_test(T; propag_dist)
    @test eltype(first(sol.u)) === Complex{T}
    @test successful_retcode(sol)
    @test last(sol.t) == propag_dist

    # NLSE Soliton solution, only the phase change
    p1 = abs2.(sol.u[1])
    p2 = abs2.(sol.u[end])

    @test norm(p1 .- p2) / norm(p1) < 1.0e-2 # small difference with analytical solution due to boundary periodic condition
end
