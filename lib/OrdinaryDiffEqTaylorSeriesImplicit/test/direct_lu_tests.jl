module TaylorDirectLUTests

using LinearAlgebra, Random, Test
import OrdinaryDiffEqTaylorSeriesImplicit as ODTI

# The fallback is the scalar, column-at-a-time implementation. Compare against
# it without changing precision or letting the fast method dispatch again.
scalar_solve!(A, piv, b) = invoke(ODTI.lu_solve!, Tuple{Any, Any, Any}, A, piv, b)

# Independent reference, including the full magnitude scan and the partial
# factors left behind on failure.
function reference_factor!(A, piv)
    n = size(A, 1)
    for k in 1:n
        p = k
        for i in (k + 1):n
            abs(A[i, k]) > abs(A[p, k]) && (p = i)
        end
        piv[k] = p
        m = abs(A[p, k])
        (iszero(m) || !isfinite(m)) && return false
        if p != k
            for j in 1:n
                A[k, j], A[p, j] = A[p, j], A[k, j]
            end
        end
        scale = inv(A[k, k])
        for i in (k + 1):n
            A[i, k] *= scale
        end
        for j in (k + 1):n
            iszero(A[k, j]) && continue
            for i in (k + 1):n
                A[i, j] -= A[i, k] * A[k, j]
            end
        end
    end
    return true
end

function check_factor(M)
    A, B = copy(M), copy(M)
    p, q = zeros(Int, size(M, 1)), zeros(Int, size(M, 1))
    @test ODTI.lu_factor!(A, p) == reference_factor!(B, q)
    @test isequal(p, q)
    @test isequal(A, B)
    return nothing
end

@testset "Paired LU preserves pivots, factors and singular exits" begin
    rng = MersenneTwister(0x755e)
    for T in (Float32, Float64, ComplexF32, ComplexF64)
        for n in (0:ODTI.DIRECT_LU_MAX..., 31, 32, 53)
            A = randn(rng, T, n, n)
            check_factor(A)
            A[rand(rng, n, n) .< 0.75] .= -zero(T)
            check_factor(A + I)
        end
        # The second pivot interchanges rows before updating trailing columns.
        check_factor(T[5 1 2 3; 1 0 4 5; 2 3 5 2; 1 2 3 0])
        check_factor(T[4 2 1 1; 2 1 3 1; 0 0 5 4; 0 0 3 1])
        check_factor(T[1 1 0; -1 4 2; 1 0 3])
        for bad in (Inf, NaN, 0)
            check_factor(T[1 2 3; 0 bad 4; 0 0 1])
            check_factor(T[1 2 3; 0 1 4; 0 0 bad])
        end
    end
    for T in (ComplexF32, ComplexF64)
        R = real(T)
        for scale in (nextfloat(zero(R)), floatmin(R), one(R), floatmax(R) / 8)
            check_factor(T[5scale 1; complex(3scale, 4scale) 2])
            check_factor(T[3scale 1; complex(3scale, 3scale) 2])
        end
    end
end

@testset "Newton assembly preserves per-term rounding and zero planes" begin
    rng = MersenneTwister(0xa973)
    for T in (Float32, Float64), H in (Float32, Float64), q in 1:6, n in (1, 7, 32, 49)
        weights = Tuple(randn(rng, q + 1))
        Jk = randn(rng, T, n, n, q)
        A, B = zeros(T, n, n), zeros(T, n, n)
        for h in (H(0.36), H(-0.081), floatmin(H), zero(H))
            ODTI.assemble_by_degree!(A, Jk, weights, h)
            ODTI.assemble_newton_matrix!(B, Jk, weights, h)
            @test isequal(A, B)
        end
        Jk[:, :, end] .= T(NaN)
        masked = Base.setindex(weights, -0.0, q + 1)
        ODTI.assemble_by_degree!(A, Jk, masked, one(H))
        ODTI.assemble_newton_matrix!(B, Jk, masked, one(H))
        @test all(isfinite, B) && isequal(A, B)
    end
end

@testset "Direct substitutions preserve the scalar arithmetic" begin
    rng = MersenneTwister(0x471b)
    for T in (Float32, Float64, ComplexF32, ComplexF64), n in 1:ODTI.DIRECT_LU_MAX
        # The row permutation forces nontrivial pivoting on a well-conditioned system.
        M = (randn(rng, T, n, n) + (n + 2) * I)[randperm(rng, n), :]
        A, piv = copy(M), zeros(Int, n)
        ODTI.dense_lu!(A, piv)
        for zeros_in_rhs in (false, true)
            rhs = randn(rng, T, n, 2)
            if zeros_in_rhs
                rhs[1:2:end, 1] .= zero(T)
                rhs[2:2:end, 2] .= -zero(T)
            end
            expected, actual = copy(rhs), copy(rhs)
            for step in 1:3
                for col in eachcol(expected)
                    scalar_solve!(A, piv, col)
                end
                ODTI.dense_solve!(A, piv, actual)
                @test isequal(actual, expected)
                if step == 1
                    @test M * actual ≈ rhs rtol = 100eps(real(T))
                    single = copy(rhs[:, 1])
                    @test isequal(ODTI.dense_solve!(A, piv, single), expected[:, 1])
                    strided = @view zeros(T, 2n)[1:2:end]
                    copyto!(strided, rhs[:, 2])
                    @test isequal(ODTI.dense_solve!(A, piv, strided), expected[:, 2])
                end
            end
        end
    end
end

@testset "Trailing updates and strided RHS at the small-kernel boundary" begin
    rng = MersenneTwister(0x5253)
    for T in (Float32, Float64, ComplexF32, ComplexF64), n in (1, 2, 3, 4, 5, 9, 17, 24)
        # These exact zeros exercise both one-column cases. A nonzero
        # subdiagonal also makes the second multiplier cancel exactly.
        M = Matrix{T}(I, n, n)
        if n >= 2
            M[2, 1] = T(0.5)
            for j in 3:n
                M[1, j] = isodd(j) ? T(2) : -zero(T)
                M[2, j] = one(T)
                M[j, 1] = T(1 / 16)
                M[j, 2] = -T(1 / 8)
            end
        end
        check_factor(M)
        piv = zeros(Int, n)
        ODTI.dense_lu!(M, piv)
        for first_value in (zero(T), T(2))
            storage = fill(T(7), 2n)
            rhs = @view storage[(2n):-2:2]
            randn!(rng, rhs)
            rhs[1] = first_value
            n >= 2 && (rhs[2] = one(T))
            reference = scalar_solve!(M, piv, copy(rhs))
            @test isequal(ODTI.dense_solve!(M, piv, rhs), reference)
            @test all(==(T(7)), @view storage[1:2:end])
        end
    end
end

@testset "Rotating leak buffers preserve both matrix power sequences" begin
    rng = MersenneTwister(0x20fe)
    for T in (Float32, Float64), n in (1, 7, 26), degree in 1:5
        J, Jprev, δ = randn(rng, T, n, n), randn(rng, T, n, n), randn(rng, T, n)
        weights = Tuple(randn(rng, T, degree + 1))
        h = T(0.07)
        p, q, work, expected = copy(δ), copy(δ), similar(δ), zeros(T, n)
        hk = one(h)
        for k in 1:degree
            hk *= h
            c = weights[k + 1] * hk / factorial(k)
            ODTI.matvec!(work, J, q, Jprev, zero(c))
            copyto!(q, work)
            ODTI.matvec!(work, J, p, Jprev, one(c))
            copyto!(p, work)
            @. expected += c * (p - q)
        end
        cache = (
            leak_p = similar(δ), leak_q = similar(δ), leak_w = similar(δ),
            stage_error = similar(δ),
        )
        original = copy(δ)
        ODTI.stage_leak_error!(cache, δ, J, Jprev, h, weights)
        @test isequal(cache.stage_error, expected)
        @test isequal(δ, original)
    end
end

@testset "Column-major stage_residual! preserves the scalar residual" begin
    rng = MersenneTwister(0x31ab)
    for (T, Th) in ((Float32, Float32), (Float64, Float64), (Float32, Float64)),
            n in (1, 3, 24, 25, 37), Q in (2, 3, 4)
        z = randn(rng, T, n)
        A = randn(rng, T, n)
        V = randn(rng, T, n, Q)
        Fst = randn(rng, T, n, Q)
        J = randn(rng, T, n, n)
        weights = Tuple(randn(rng, Float64, Q + 1))
        h = Th(0.125)
        for scale in (one(Th), h)
            r0_ref = similar(z)
            rb_ref = zeros(T, Q * n)
            for i in 1:n
                acc = z[i] - A[i]
                for k in 1:Q
                    acc += weights[k + 1] * V[i, k]
                end
                r0_ref[i] = acc
            end
            for k in 1:Q
                s = h / k
                b0 = (k - 1) * n
                for i in 1:n
                    acc = V[i, k] - s * Fst[i, k]
                    if k == 1
                        for j in 1:n
                            acc += (n > ODTI.DIRECT_LU_MAX && T === Th ? J[i, j] * (scale * r0_ref[j]) : scale * J[i, j] * r0_ref[j])
                        end
                    end
                    rb_ref[b0 + i] = acc
                end
            end
            r0 = similar(z)
            rb = zeros(T, Q * n)
            ODTI.stage_residual!(rb, r0, z, V, Fst, J, A, weights, h, scale)
            @test isequal(r0, r0_ref)
            @test isequal(rb, rb_ref)
        end
    end

    # Mixed-precision cancellation (Float32 state, Float64 h) above DIRECT_LU_MAX.
    w = (1.0, -0.6, 0.3, -0.1)
    for n in (24, 25, 48)
        z = ones(Float32, n)
        A = zeros(Float32, n)
        V = zeros(Float32, n, 3)
        Fst = zeros(Float32, n, 3)
        J = zeros(Float32, n, n)
        J[1, 1:3] .= (1.0f0, 2.0f0^(-25), -1.0f0)
        r0 = similar(z)
        rb = zeros(Float32, 3 * n)
        ODTI.stage_residual!(rb, r0, z, V, Fst, J, A, w, 0.125, 1.0)
        @test isequal(rb[1], Float32(2.0^(-25)))
    end
end

end
