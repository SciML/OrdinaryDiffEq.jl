module TaylorBandLUTests

using LinearAlgebra, Random, Test, SciMLBase
import OrdinaryDiffEqTaylorSeriesImplicit as ODTI

@testset "Band LU with partial pivoting" begin
    rng = Random.Xoshiro(0x00027275)
    for T in (Float32, Float64, ComplexF32, ComplexF64)
        for n in (27, 49), (l, u) in ((0, 0), (0, 3), (2, 0), (3, 1), (1, 4))
            M = zeros(T, n, n)
            for j in 1:n, i in max(1, j - u):min(n, j + l)
                M[i, j] = randn(rng, T)
            end
            M += 5I
            if l > 0 && u > 0
                # Force nontrivial pivoting and fill outside the upper band.
                M[1, 1] = 0
                M[2, 1] = 2
                M[1, 2] = 1
                M[(3):(l + 1), 1] .= 0
            end
            A = similar(M)
            F = ODTI.TaylorBandLU(A)
            ODTI.prepare_factor!(F, A, M, false)
            @test ODTI.band_active(F)
            @test (F.lower, F.upper) == (l, u)
            if l > 0 && u > 0
                @test F.piv[1] == 2
            end
            for rhs in (randn(rng, T, n), randn(rng, T, n, 2))
                x = ODTI.solve_band!(A, F, copy(rhs))
                @test norm(M * x - rhs, Inf) <=
                    20eps(real(T)) * (opnorm(M, Inf) * norm(x, Inf) + norm(rhs, Inf))
            end
        end
    end
end

@testset "Reordering, changing nonzeros and failed pivots" begin
    rng = Random.Xoshiro(9)
    n = 36
    for T in (Float32, Float64, ComplexF32, ComplexF64)
        # Two disconnected periodic components, in a scrambled ordering.
        J = zeros(T, n, n)
        for i in 1:n
            J[i, i] = -3
            J[i, mod1(i + 2, n)] = 1
            J[i, mod1(i - 2, n)] = -0.5
        end
        A = similar(J)
        F = ODTI.TaylorBandLU(A)
        for scale in (one(T), T(0.125))
            ODTI.prepare_factor!(F, A, J, true, scale)
            @test ODTI.band_active(F) && F.reordered
            rhs = randn(rng, T, n, 2)
            x = ODTI.solve_band!(A, F, copy(rhs))
            @test (I + scale * J) * x ≈ rhs
        end
        # A single new off-band value, even subnormal, must cause a recheck.
        J[F.perm[end], F.perm[1]] = nextfloat(zero(real(T)))
        ODTI.prepare_factor!(F, A, J, true)
        @test !ODTI.band_active(F)
        @test A == I + J
        ODTI.reset_band!(F)
        M = Matrix{T}(I, n, n)
        M[2, 1] = 3
        M[end, end] = 0
        ODTI.prepare_factor!(F, A, M, false)
        @test !ODTI.band_active(F)
        @test A == M
        ODTI.reset_band!(F)
        M[end, end] = 1
        ODTI.prepare_factor!(F, A, M, false)
        @test ODTI.band_active(F)
        @test_throws ODTI.TaylorLinearSolveFailure ODTI.solve_band!(A, F, fill(T(Inf), n))
        ODTI.prepare_factor!(F, A, ones(T, n, n), true)
        @test !ODTI.band_active(F)
        @test A == I + ones(T, n, n)
    end
end

@testset "Real and complex band stage factors, reuse and explicit overrides" begin
    rng = Random.Xoshiro(550)
    n = 31
    J = Matrix(Tridiagonal(ones(n - 1), fill(-3.0, n), 2ones(n - 1)))
    J[1, end] = J[end, 1] = 1
    for Q in (2, 3, 4)
        b = ODTI.pade_increment_coefficients(Val(2), Val(Q))[2]
        C = zeros(Q, Q)
        C[1, :] .= b[2:end]
        for k in 2:Q
            C[k, k - 1] = -1 / k
        end
        S = ODTI.build_stage_factors(b, J, nothing, zeros(n), nothing, 0.0)
        h = 0.2
        ODTI.form_stage_factors!(S, J, h)
        @test all(ODTI.band_active, S.bandr) && all(ODTI.band_active, S.bandc)
        for fresh in (true, false)
            r = randn(rng, n * Q)
            dv = similar(r)
            ODTI.solve_stage_factors!(nothing, S, dv, r, n, fresh, Val(Q))
            @test (I + kron(C, h * J)) * dv ≈ r rtol = 1.0e-10
        end
        ODTI.reset_stage_bands!(S)
        @test !any(ODTI.band_active, S.bandc)
        explicit = ODTI.build_stage_factors(
            b, J, ODTI.LinearSolve.LUFactorization(), zeros(n), nothing, 0.0
        )
        @test explicit.bandr === explicit.bandc === nothing
    end
end
# This changes every Jacobian row via a parameter, then restores the chain.
function switching!(du, u, p, t)
    common = iszero(p[1]) ? u[1] * 0 : sum(u) / length(u)
    for i in eachindex(u)
        left = i == 1 ? u[1] : u[i - 1]
        coupling = iszero(p[1]) ? left : common
        du[i] = -u[i] + 10 * (coupling - u[i])
    end
    return nothing
end

@testset "Repeated band filters agree with independent column solves" begin
    rng = Random.Xoshiro(952)
    n = 29
    for T in (Float32, Float64)
        prob = ODEProblem(switching!, ones(T, n), (zero(T), one(T)), T[0])
        it = init(prob, ODTI.TaylorRadauLA5(stages = :reduced); dt = T(0.01))
        c = ODTI.newton_state(it.cache)
        # No identity systems should have been solved to probe the buffers.
        @test iszero(c.J) && iszero(c.W)
        F, b = c.bandW, c.linsolve_filter.u
        for reordered in (false, true)
            W = Matrix(Tridiagonal(ones(T, n - 1), fill(T(4), n), ones(T, n - 1)))
            W[1, 1], W[2, 1] = 0, 2
            if reordered
                W[1, end], W[end, 1] = T(0.5), T(-0.5)
            end
            ODTI.reset_band!(F)
            ODTI.prepare_factor!(F, c.W, W, false)
            @test ODTI.band_active(F) && F.reordered == reordered
            @test F.piv[1] == 2
            for count in (1, 3)
                expected = randn(rng, T, n, 2)
                expected[1:3:end, 1] .= -zero(T)
                r, companion = expected[:, 1], expected[:, 2]
                for _ in 1:count
                    ODTI.solve_band!(c.W, F, expected)
                end
                fill!(b, T(NaN))
                ns = it.stats.nsolve
                ODTI.apply_filter_factors!(it, c, r, count, companion)
                @test isequal(hcat(r, companion), expected)
                @test it.stats.nsolve - ns == 2count
            end
            # A single defect must not read the second workspace column.
            fill!(@view(b[:, 2]), T(NaN))
            r = randn(rng, T, n)
            expected = ODTI.solve_band!(c.W, F, copy(r))
            ODTI.apply_filter_factors!(it, c, r, 1)
            @test isequal(r, expected)
            @test all(isnan, @view(b[:, 2]))
        end

        # Overflow in either column on the second application must leave
        # both inputs intact and charge only the first pair of solves.
        W = Matrix{T}(I, n, n)
        W[1, 1], W[2, 2] = floatmin(T), 2
        ODTI.reset_band!(F)
        ODTI.prepare_factor!(F, c.W, W, false)
        for col in 1:2
            rhs = ones(T, n, 2)
            rhs[1, 3 - col] = 0
            r, companion = rhs[:, 1], rhs[:, 2]
            ns = it.stats.nsolve
            @test_throws ODTI.TaylorLinearSolveFailure ODTI.apply_filter_factors!(
                it, c, r, 3, companion
            )
            @test it.stats.nsolve - ns == 2
            @test isequal(hcat(r, companion), rhs)
        end

        # The first dense fallback has no previous LinearSolve result.
        # Check the initial factorization and reuse with distinct columns.
        J = fill(inv(T(n)), n, n) - T(2) * I
        W = I - T(0.125) * J
        for fresh in (true, false)
            rhs = randn(rng, T, n, 2)
            r, companion = rhs[:, 1], rhs[:, 2]
            nw, ns = it.stats.nw, it.stats.nsolve
            ODTI.filter_error!(it, c, r, 3, T(-3), T(0.125), J, companion)
            @test !ODTI.band_active(F)
            @test it.stats.nw - nw == fresh
            @test it.stats.nsolve - ns == 6
            @test hcat(r, companion) ≈ W \ (W \ (W \ rhs)) rtol = 100eps(T)
        end
    end
end

@testset "Structured solve and dense fallback after a parameter change" begin
    n = 29
    prob = ODEProblem(switching!, ones(n), (0.0, 1.0), [0.0])
    for mode in (:reduced, :derivative)
        alg = ODTI.TaylorRadauLA5(stages = mode)
        it = init(prob, alg; reltol = 1.0e-7, abstol = 1.0e-10, dt = 0.01)
        c = ODTI.newton_state(it.cache)
        for value in (0.0, 1.0, 0.0)
            it.p[1] = value
            SciMLBase.derivative_discontinuity!(it, true)
            step!(it)
            @test ODTI.band_active(c.bandW) == iszero(value)
            if mode == :reduced
                @test ODTI.band_active(c.bandJ) == iszero(value)
            else
                @test all(ODTI.band_active, c.stage_factors.bandc) == iszero(value)
            end
            @test it.u ≈ fill(exp(-it.t), n) rtol = 1.0e-6
        end
        reinit!(it)
        sol = solve!(it)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ fill(exp(-1.0), n) rtol = 1.0e-6
    end
    custom = ODTI.TaylorRadauLA5(linsolve = ODTI.LinearSolve.LUFactorization())
    c = ODTI.newton_state(init(prob, custom).cache)
    @test c.bandJ === c.bandW === nothing
    @test c.stage_factors.bandr === c.stage_factors.bandc === nothing
end

@testset "Pseudo-peripheral Cuthill-McKee and asymmetric bandwidth reversal" begin
    rng = Random.Xoshiro(0x5a71)
    # 6x6 2D grid with an interior node placed at index 1; naive BFS from 1
    # exceeds the band threshold, while pseudo-peripheral CM finds bandwidth 6.
    m = 6
    n = m * m
    p = [mod1(15 + 7 * (k - 1), n) for k in 1:n]
    invp = invperm(p)
    G = zeros(Float64, n, n)
    for idx in 1:n
        g = p[idx]
        column = (g - 1) % m + 1
        row = (g - 1) ÷ m + 1
        G[idx, idx] = -4.0
        column > 1 && (G[idx, invp[g - 1]] = 1.0)
        column < m && (G[idx, invp[g + 1]] = 1.0)
        row > 1 && (G[idx, invp[g - m]] = 1.0)
        row < m && (G[idx, invp[g + m]] = 1.0)
    end
    A = similar(G)
    F = ODTI.TaylorBandLU(A)
    ODTI.prepare_factor!(F, A, G, true, -0.25)
    @test ODTI.band_active(F) && F.reordered
    @test F.lower <= m && F.upper <= m
    rhs = randn(rng, n)
    x = ODTI.solve_band!(A, F, copy(rhs))
    @test (I - 0.25 * G) * x ≈ rhs rtol = 1.0e-12

    # Reversing the order moves the wide lower band above the diagonal.
    na = 29
    M = Matrix{Float64}(5.0 * I, na, na)
    for j in 1:na, i in (j + 1):min(na, j + 12)
        M[i, j] = 0.05
    end
    Aa = similar(M)
    Fa = ODTI.TaylorBandLU(Aa)
    ODTI.prepare_factor!(Fa, Aa, M, false)
    @test ODTI.band_active(Fa) && Fa.reordered
    @test Fa.lower == 0 && Fa.upper == 12
    rhsa = randn(rng, na)
    xa = ODTI.solve_band!(Aa, Fa, copy(rhsa))
    @test M * xa ≈ rhsa rtol = 1.0e-12
end

@testset "Complex band LU pivot threshold, tie-breaking, and subnormal fallback" begin
    rng = Random.Xoshiro(0x4c21)
    for RT in (Float32, Float64)
        CT = Complex{RT}
        n = 28
        # The first column has a tie. The second requires a pivot swap.
        M = Matrix{CT}(CT(4, 0) * I, n, n)
        M[2, 1] = CT(RT(1.9), RT(1.9))
        M[3, 1] = CT(RT(0), RT(4))
        M[4, 2] = CT(RT(2.9), RT(2.9))
        M[1, 2] = CT(RT(0.5), RT(-0.25))
        M[2, 3] = CT(RT(-0.25), RT(0.5))
        A = similar(M)
        F = ODTI.TaylorBandLU(A)
        ODTI.prepare_factor!(F, A, M, false)
        @test ODTI.band_active(F)
        @test F.piv[1] == 1
        @test F.piv[2] == 4
        rhs = randn(rng, CT, n)
        x = ODTI.solve_band!(A, F, copy(rhs))
        @test norm(M * x - rhs, Inf) <= 20eps(RT) * (opnorm(M, Inf) * norm(x, Inf) + norm(rhs, Inf))

        # The quotient is finite even though the reciprocal overflows.
        sub = floatmin(RT) / RT(16)
        @test !isfinite(inv(CT(sub, zero(RT))))
        Ms = Matrix{CT}(CT(1, 0) * I, n, n)
        Ms[1, 1] = CT(sub, zero(RT))
        Ms[2, 1] = CT(sub / RT(2), sub / RT(4))
        As = similar(Ms)
        Fs = ODTI.TaylorBandLU(As)
        ODTI.prepare_factor!(Fs, As, Ms, false)
        @test ODTI.band_active(Fs)
        @test As[2, 1] ≈ CT(RT(0.5), RT(0.25))
        rhs_s = CT[i == 1 ? CT(sub, zero(RT)) : CT(RT(1), RT(-1)) for i in 1:n]
        xs = ODTI.solve_band!(As, Fs, copy(rhs_s))
        @test norm(Ms * xs - rhs_s, Inf) <= 20eps(RT) * (opnorm(Ms, Inf) * norm(xs, Inf) + norm(rhs_s, Inf))
    end
end

end
