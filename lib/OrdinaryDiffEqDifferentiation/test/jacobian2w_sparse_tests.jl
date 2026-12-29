using OrdinaryDiffEqDifferentiation
using OrdinaryDiffEqDifferentiation: jacobian2W!
using LinearAlgebra
using SparseArrays
using Test

# `jacobian2W!` forms W = J - M/dtgamma. With a scalar mass matrix it writes the
# diagonal, which a sparse GPU `W` supports neither by scalar indexing nor by
# broadcasting into a diagonal view, so that case takes the allocating path instead.
# The allocating path is only selected for GPU storage, so the equivalence of the two
# formulas is what can be checked on CPU; the GPU dispatch itself is covered by
# test/gpu/sparse_jac_prototype.jl.

J = sparse([3.0 1.0; 0.5 2.0])
dtgamma = 0.25
invdtgamma = inv(dtgamma)

for mm in (I, 2.0 * I)
    λ = -OrdinaryDiffEqDifferentiation._scalar_massmatrix_λ(mm)

    W = similar(J)
    fill!(nonzeros(W), 0)
    OrdinaryDiffEqDifferentiation.jacobian2W!(W, mm, dtgamma, J)

    # The formula the sparse-GPU branch uses must agree with the diagonal write.
    allocating = J + (λ * invdtgamma) * I
    @test Matrix(W) ≈ Matrix(allocating)
    @test Matrix(W) ≈ Matrix(J) - OrdinaryDiffEqDifferentiation._scalar_massmatrix_λ(mm) *
        invdtgamma * Matrix(I, 2, 2)
end

W = copy(J)
@test OrdinaryDiffEqDifferentiation._update_sparse_diagonal!(
    W, -1.0, invdtgamma, J
)
@test Matrix(W) ≈ Matrix(J) - invdtgamma * Matrix(I, 2, 2)

# Bitwise check: the pattern-stable fill must produce exactly the values the
# broadcast / copyto! paths produced, including a stored -0.0 in J.
function bits(A)
    return map(bitstring, Matrix(A))
end

Jzero = sparse([1, 1, 2, 2], [1, 2, 1, 2], [3.0, -0.0, 0.5, 2.0])
for mm in (I, 3.5 * I, Diagonal([1.0, 0.0]))
    local W = similar(Jzero)
    OrdinaryDiffEqDifferentiation.jacobian2W!(W, mm, dtgamma, Jzero)
    # Off-diagonal entries of -M are +0.0 for a Diagonal mass matrix.
    Wref = if mm isa UniformScaling
        R = Matrix(Jzero)
        λ = -mm.λ
        for i in 1:2
            R[i, i] = muladd(λ, invdtgamma, Jzero[i, i])
        end
        R
    else
        muladd.(Matrix(-mm), invdtgamma, Matrix(Jzero))
    end
    @test bits(W) == bits(Wref)
end

# Widening: W is grown once to `W ∪ J ∪ nz(M)`, then the pattern stays fixed.
Jmissing = sparse([1, 2], [2, 1], [2.0, 3.0], 2, 2)
Wmissing = copy(Jmissing)
OrdinaryDiffEqDifferentiation.jacobian2W!(Wmissing, I, dtgamma, Jmissing)
@test Matrix(Wmissing) ≈ Matrix(Jmissing) - invdtgamma * Matrix(I, 2, 2)
@test nnz(Wmissing) == nnz(Jmissing) + 2

# Partial diagonal: the single missing diagonal slot is inserted.
Jpartial = sparse([1, 1, 2], [1, 2, 1], [3.0, 1.0, 0.5], 2, 2)
Wpartial = copy(Jpartial)
OrdinaryDiffEqDifferentiation.jacobian2W!(Wpartial, I, dtgamma, Jpartial)
@test Matrix(Wpartial) ≈ Matrix(Jpartial) - invdtgamma * Matrix(I, 2, 2)
@test nnz(Wpartial) == nnz(Jpartial) + 1

@testset "Aliased sparse Jacobian with missing diagonal entries" begin
    for mm in (I, 3.5I, Diagonal([2.0, 1.0]))
        for (rows, cols) in (
                ([1, 1, 2], [1, 2, 1]),
                ([1, 2, 2], [2, 1, 2]),
                ([1, 2], [2, 1]),
            )
            Jalias = sparse(rows, cols, collect(1.0:length(rows)), 2, 2)
            expected = Matrix(Jalias) - mm / dtgamma
            OrdinaryDiffEqDifferentiation.jacobian2W!(Jalias, mm, dtgamma, Jalias)
            @test Matrix(Jalias) == expected

            mm isa Diagonal || continue
            Jshared = sparse(rows, cols, collect(1.0:length(rows)), 2, 2)
            original = copy(Jshared)
            Wowned = copy(Jshared)
            OrdinaryDiffEqDifferentiation.jacobian2W!(Wowned, mm, dtgamma, Jshared)
            @test Matrix(Wowned) == expected
            @test all(j -> nzrange(Jshared, j) == nzrange(original, j), 1:2)
            @test rowvals(Jshared) == rowvals(original)
            @test nonzeros(Jshared) == nonzeros(original)
            Wshared = SparseMatrixCSC(
                2, 2, [1, first(nzrange(Jshared, 2)), nnz(Jshared) + 1], copy(rowvals(Jshared)),
                nonzeros(Jshared)
            )
            expected = Matrix(Jshared) - mm / dtgamma
            OrdinaryDiffEqDifferentiation.jacobian2W!(Wshared, mm, dtgamma, Jshared)
            @test Matrix(Wshared) == expected
            @test all(j -> j in rowvals(Wshared)[nzrange(Wshared, j)], 1:2)
        end
    end
end

# A `Diagonal` mass matrix only needs its nonzero diagonal slots (nz(M)).
Jdiag = sparse([1, 2, 1, 2], [1, 1, 2, 2], [1.0, 2.0, 0.5, 0.5], 2, 2)
Wdiag = copy(Jdiag)
OrdinaryDiffEqDifferentiation.jacobian2W!(
    Wdiag, Diagonal([2.0, 0.0]), dtgamma, Jdiag
)
@test Matrix(Wdiag) ≈ Matrix(Jdiag) - invdtgamma * Diagonal([2.0, 0.0])
@test nnz(Wdiag) == nnz(Jdiag)

# A sparse mass matrix may couple different variables.
Mfull = sparse([1.0 0.1; 0.0 1.0])
Wfull = similar(J)
fill!(nonzeros(Wfull), 0)
OrdinaryDiffEqDifferentiation.jacobian2W!(Wfull, Mfull, dtgamma, J)
@test Matrix(Wfull) ≈ Matrix(J) - invdtgamma * Matrix(Mfull)

# Pattern stability: with a Jacobian entry that is exactly 0.0 in some calls,
# the broadcast path would drop the slot and `nnz(W)` would oscillate. The
# pattern-stable path keeps every stored slot.
Jvarying = sparse([1, 1, 2, 2], [1, 2, 1, 2], [1.0, 1.0, 0.5, -1.0])
Wstable = similar(Jvarying)
nnz_hist = Int[]
for val in (0.0, 1.0, 0.0, -2.0)
    Jvarying[1, 2] = val
    OrdinaryDiffEqDifferentiation.jacobian2W!(
        Wstable, Diagonal([1.0, 0.0]), dtgamma, Jvarying
    )
    push!(nnz_hist, nnz(Wstable))
end
@test allequal(nnz_hist)
@test Matrix(Wstable) ≈ Matrix(Jvarying) - invdtgamma * Diagonal([1.0, 0.0])

# CPU sparse storage is scalar-indexable, so it keeps the in-place path; a
# dense matrix is not sparse at all. Only GPU storage takes the allocating branch.
W = similar(J)
@test !OrdinaryDiffEqDifferentiation._use_allocating_sparse_W_path(W)
@test !OrdinaryDiffEqDifferentiation._use_allocating_sparse_W_path(ones(2, 2))

# The dense `Matrix` method must be unaffected by the sparse guard.
Jd = Matrix(J)
Wd = similar(Jd)
OrdinaryDiffEqDifferentiation.jacobian2W!(Wd, I, dtgamma, Jd)
@test Wd ≈ Jd - invdtgamma * Matrix(I, 2, 2)

@testset "Sparse index and value types" begin
    Jbig = sparse([1, 2], [2, 1], BigFloat[4, 5], 2, 2)
    for mm in (I, Diagonal(BigFloat[1, 0]))
        Wbig = similar(Jbig)
        OrdinaryDiffEqDifferentiation.jacobian2W!(Wbig, mm, big"0.5", Jbig)
        @test Matrix(Wbig) == Matrix(Jbig) - 2 * mm
        Wbig = copy(Jbig)
        OrdinaryDiffEqDifferentiation.jacobian2W!(Wbig, mm, big"0.5", Wbig)
        @test Matrix(Wbig) == Matrix(Jbig) - 2 * mm
    end
    Jindex = sparse(BigInt[1, 2], BigInt[2, 1], [4.0, 5.0], 2, 2)
    Windex = copy(Jindex)
    OrdinaryDiffEqDifferentiation.jacobian2W!(Windex, I, 0.5, Jindex)
    @test Matrix(Windex) == [-2.0 4.0; 5.0 -2.0]
    @test nnz(Windex) == 4
    Mboxed = Diagonal(Any[1.0, 0.0])
    Wboxed = copy(Jindex)
    OrdinaryDiffEqDifferentiation.jacobian2W!(Wboxed, Mboxed, 0.5, Jindex)
    @test Matrix(Wboxed) == [-2.0 4.0; 5.0 0.0]
end

@testset "Sparse diagonal assembly checks dimensions" begin
    W = spzeros(2, 2)
    M = Diagonal(ones(2))
    @test_throws DimensionMismatch OrdinaryDiffEqDifferentiation.jacobian2W!(
        W, M, 0.25, spzeros(3, 3)
    )
    @test_throws DimensionMismatch OrdinaryDiffEqDifferentiation.jacobian2W!(
        W, Diagonal(ones(3)), 0.25, copy(W)
    )
end

@testset "Nonfinite mass shift can populate implicit zeros" begin
    J = spdiagm([2.0, 3.0])
    M = Diagonal([0.0, 1.0])
    W = copy(J)
    OrdinaryDiffEqDifferentiation.jacobian2W!(W, M, 0.0, J)
    @test isequal(Matrix(W), muladd.(-Matrix(M), Inf, Matrix(J)))
    @test nnz(W) == 4
end

@testset "Mass diagonal shares the value buffer of W" begin
    for reversed in (false, true)
        W = sparse([1, 2], [1, 1], [1.0, 2.0], 2, 2)
        d = nonzeros(W)
        M = Diagonal(reversed ? view(d, 2:-1:1) : d)
        J = copy(W)
        expected = Matrix(J) - 4 * M
        OrdinaryDiffEqDifferentiation.jacobian2W!(W, M, 0.25, J)
        @test Matrix(W) == expected
    end
end

@testset "W retains old slots and gains stored zeros from J" begin
    W = sparse(Int32[2, 1], Int32[1, 2], [9.0, 9.0], 3, 3)
    J = sparse([1, 3], [1, 2], [4.0, 0.0], 3, 3)
    M = Diagonal([1.0, 0.0, 2.0])
    for v in (0.0, 1.0, 0.0)
        J[3, 2] = v
        OrdinaryDiffEqDifferentiation.jacobian2W!(W, M, 0.25, J)
        @test Matrix(W) == Matrix(J) - 4 * M
        @test rowvals(W) == [1, 2, 1, 3, 3]
        @test [nzrange(W, j) for j in 1:3] == [1:2, 3:4, 5:5]
    end
end

@testset "Sparse mass matrix retains the union of all three patterns" begin
    W = sparse(Int32[3, 1], Int32[1, 2], [9.0, 9.0], 3, 3)
    J = sparse([1, 3, 2], [1, 2, 3], [4.0, 0.0, 2.0], 3, 3)
    M = sparse([1, 2, 2], [1, 1, 3], [1.0, 0.0, 0.5], 3, 3)
    for v in (0.0, 1.0, -2.0, 0.0)
        M[2, 1] = v
        J[3, 2] = v
        OrdinaryDiffEqDifferentiation.jacobian2W!(W, M, 0.25, J)
        @test Matrix(W) == Matrix(J) - 4 * Matrix(M)
        @test rowvals(W) == [1, 2, 3, 1, 3, 2]
        @test [nzrange(W, j) for j in 1:3] == [1:3, 4:5, 6:6]
    end
    # Move an entry without changing the number of stored entries.
    M = sparse([1, 2, 1], [1, 1, 3], [1.0, 3.0, 0.5], 3, 3)
    OrdinaryDiffEqDifferentiation.jacobian2W!(W, M, 0.25, J)
    @test Matrix(W) == Matrix(J) - 4 * Matrix(M)
    @test rowvals(W) == [1, 2, 3, 1, 3, 1, 2]
    @test [nzrange(W, j) for j in 1:3] == [1:3, 4:5, 6:7]
end

@testset "Matched and aliased sparse mass matrices" begin
    for T in (Float32, Float64, BigFloat)
        M = sparse([1, 2], [1, 1], T[1, 2], 2, 2)
        J = 2 * M
        W = copy(J)
        OrdinaryDiffEqDifferentiation.jacobian2W!(W, M, T(0.5), J)
        @test iszero(W)
        @test nnz(W) == 2
        for dest in (:M, :J)
            A = copy(M)
            B = sparse([1, 1], [1, 2], T[3, 4], 2, 2)
            W = dest == :M ? A : B
            expected = Matrix(B) - 2 * Matrix(A)
            OrdinaryDiffEqDifferentiation.jacobian2W!(W, A, T(0.5), B)
            @test Matrix(W) == expected
            @test nnz(W) == 3
        end
    end
    M = spdiagm([1.0, 2.0])
    W = copy(M)
    @test_throws DimensionMismatch OrdinaryDiffEqDifferentiation.jacobian2W!(
        W, spzeros(3, 3), 0.25, M
    )
    OrdinaryDiffEqDifferentiation.jacobian2W!(W, M, 0.0, M)
    @test isequal(Matrix(W), muladd.(-Matrix(M), Inf, Matrix(M)))
end

@testset "Distinct sparse inputs sharing W storage" begin
    for shared in (:diagonal, :jacobian, :mass)
        buf = [1.0 2.0]
        W = SparseMatrixCSC(2, 2, [1, 2, 3], [1, 2], vec(buf))
        J = SparseMatrixCSC(
            2, 2, [1, 3, 3], [1, 2], shared === :jacobian ? vec(buf) : [1.0, 2.0]
        )
        M = if shared === :mass
            SparseMatrixCSC(2, 2, [1, 2, 3], [1, 2], vec(buf))
        else
            Diagonal(shared === :diagonal ? vec(buf) : [1.0, 2.0])
        end
        expected = Matrix(J) - 4 * Matrix(M)
        jacobian2W!(W, M, 0.25, J)
        @test Matrix(W) == expected
        b = [3.0, 6.0]
        @test expected * (W \ b) ≈ b
    end
end

@testset "Widen before converting a value that still needs a summand" begin
    for (T, x) in ((Int, 0.5), (Float64, 0.5im))
        J = sparse([3.0 2.0; 0.0 1 + x])
        M = Diagonal([1.0, x])
        for A in (M, sparse(M))
            W = spdiagm(ones(T, 2))
            jacobian2W!(W, A, 1.0, J)
            @test Matrix(W) == [2 2; 0 1]
            if A isa SparseMatrixCSC
                W = spdiagm(ones(T, 2))
                jacobian2W!(W, J, 1.0, A)
                @test Matrix(W) == [-2 -2; 0 -1]
            end
        end
    end
end

@testset "Dense W from a CSC mass matrix" begin
    for T in (Float32, Float64, BigFloat), dtgamma in (T(0.25), T(-0.25), zero(T))
        M = sparse(Int32[2, 3, 1], Int32[1, 2, 4], T[2, -zero(T), -3], 4, 4)
        J = T.(reshape(1:16, 4, 4))
        J[3, 2] = J[4, 1] = -zero(T)
        expected = muladd.(-Matrix(M), inv(dtgamma), J)
        W = similar(J)
        jacobian2W!(W, M, dtgamma, J)
        @test isequal(W, expected)
        jacobian2W!(J, M, dtgamma, J)
        @test isequal(J, expected)
    end
    @test_throws DimensionMismatch jacobian2W!(zeros(3, 3), spzeros(3, 3), 1.0, zeros(4, 4))
    @test_throws DimensionMismatch jacobian2W!(zeros(4, 4), spzeros(3, 3), 1.0, zeros(4, 4))
end
