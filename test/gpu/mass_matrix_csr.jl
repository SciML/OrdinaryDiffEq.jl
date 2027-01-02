using CUDA, CUDSS, LinearAlgebra, LinearSolve, OrdinaryDiffEqBDF,
    OrdinaryDiffEqDifferentiation, SparseArrays, Test
using OrdinaryDiffEqBDF: SciMLBase
import OrdinaryDiffEqCore
using SciMLOperators: MatrixOperator
using CUDA.cuSPARSE: CuSparseMatrixCSR
using OrdinaryDiffEqDifferentiation: jacobian2W!

CUDA.allowscalar(false)

@testset "CUDA CSR mass matrix assembly" begin
    @testset "Stored zeros and changing layouts" for T in (Float32, Float64)
        J = CuSparseMatrixCSR(sparse([1, 2, 3], [1, 3, 1], T[4, 2, 0], 3, 3))
        M = CuSparseMatrixCSR(sparse([1, 2, 2], [1, 1, 3], T[1, 0, 0.5], 3, 3))
        W = CuSparseMatrixCSR(sparse([1, 3], [2, 2], T[9, 9], 3, 3))
        for v in (0, 1, -2, 0)
            nonzeros(M) .= CuArray(T[1, v, 0.5])
            nonzeros(J) .= CuArray(T[4, 2, v])
            jacobian2W!(W, M, T(0.25), J)
            @test Array(W) == Array(J) - 4 * Array(M)
            @test Array(W.rowPtr) == [1, 3, 5, 7]
            @test Array(W.colVal) == [1, 2, 1, 3, 1, 2]
        end
        for (i, j) in ((1, 3), (3, 3))
            # Change indices while keeping the same stored count.
            M = CuSparseMatrixCSR(sparse([1, 2, i], [1, 1, j], T[1, 2, 3], 3, 3))
            jacobian2W!(W, M, T(0.25), J)
            @test Array(W) == Array(J) - 4 * Array(M)
        end
        @test nnz(W) == 8
    end

    @testset "Diagonal and uniform mass" begin
        J = CuSparseMatrixCSR(sparse([1, 2, 3], [2, 1, 3], [1.0, 3.0, 2.0], 3, 3))
        d = CuArray([1.0, 0.0, 0.5])
        W = copy(J)
        for M in (Diagonal(d), I, 2.0I, Diagonal(d))
            jacobian2W!(W, M, 0.25, J)
            ref = M isa Diagonal ? Diagonal(Array(d)) : M
            @test Array(W) == Array(J) - 4 * ref
        end
        @test nnz(W) == 5
    end

    @testset "Value updates and aliases" begin
        J = CuSparseMatrixCSR(sparse([1, 2], [1, 1], [1.0, 2.0], 2, 2))
        W = copy(J)
        jacobian2W!(W, J, 1.0, J)
        @test nnz(W) == 2
        @test iszero(Array(W))
        for dest in (:M, :J)
            M = copy(J)
            A = CuSparseMatrixCSR(sparse([1, 1], [1, 2], [3.0, 4.0], 2, 2))
            W = dest == :M ? M : A
            expected = Array(A) - 2 * Array(M)
            jacobian2W!(W, M, 0.5, A)
            @test Array(W) == expected
            @test nnz(W) == 3
        end
        @test_throws DimensionMismatch jacobian2W!(W, CuSparseMatrixCSR(spzeros(3, 3)), 0.5, J)
        jacobian2W!(W, J, 0.0, J)
        @test isequal(Array(W), Array(J) - Inf * Array(J))
    end
end

@testset "Overlapping device values" begin
    J = CuSparseMatrixCSR(sparse([1, 2], [1, 1], [1.0, 2.0], 2, 2))
    W = CuSparseMatrixCSR(spdiagm([1.0, 2.0]))
    d = view(nonzeros(W), 1:2)
    M = Diagonal(d)
    expected = Array(J) - 4 * Diagonal(Array(d))
    jacobian2W!(W, M, 0.25, J)
    @test Array(W) == expected
end

@testset "FBDF with a CUDA CSR mass matrix" begin
    function rhs!(du, u, p, t)
        mul!(du, p.A, u)
        return nothing
    end
    function jac!(J, u, p, t)
        copyto!(nonzeros(J), nonzeros(p.A))
        return nothing
    end
    # The second row enforces u₂ = u₁, so the first row gives 1.25u₁' = -u₁.
    M = CuSparseMatrixCSR(sparse([1.0 0.25; 0.0 0.0]))
    A = CuSparseMatrixCSR(sparse([1, 1, 2, 2], [1, 2, 1, 2], [-1.0, 0.0, 1.0, -1.0]))
    f = ODEFunction{true}(rhs!; mass_matrix = M, jac = jac!, jac_prototype = copy(A))
    prob = ODEProblem(f, CuArray(ones(2)), (0.0, 0.5), (; A))
    sol = solve(
        prob, FBDF(linsolve = LUFactorization()); dt = 1.0e-4,
        initializealg = SciMLBase.NoInit(), abstol = 1.0e-8, reltol = 1.0e-8,
        save_everystep = false
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.nw > 0
    @test Array(sol.u[end]) ≈ fill(exp(-0.4), 2) rtol = 1.0e-6
end

# The automatic first step solves with the mass matrix, so it is the one of `u' = M⁻¹ f(u)`
@testset "Automatic first step with a nonsingular CUDA mass matrix" begin
    function rhs!(du, u, A, t)
        mul!(du, A, u)
        return nothing
    end
    function jac!(J, u, A, t)
        copyto!(J, A)
        return nothing
    end
    M = [2.0 1.0; 0.0 4.0]
    A = [-1.0 0.0; 0.0 -2.0]
    alg = FBDF(linsolve = LUFactorization())
    kwargs = (; abstol = 1.0e-8, reltol = 1.0e-8, save_everystep = false)
    prob = ODEProblem(
        ODEFunction{true}(rhs!; mass_matrix = CuArray(M), jac = jac!),
        CuArray(ones(2)), (0.0, 0.5), CuArray(M * A)
    )
    prob_identity = ODEProblem(
        ODEFunction{true}(rhs!; jac = jac!), CuArray(ones(2)), (0.0, 0.5), CuArray(A)
    )
    @test init(prob, alg; kwargs...).dt ≈ init(prob_identity, alg; kwargs...).dt
    sol = solve(prob, alg; kwargs...)
    @test SciMLBase.successful_retcode(sol)
    @test Array(sol.u[end]) ≈ exp.([-0.5, -1.0]) rtol = 1.0e-6
end

@testset "CUDA CSR storage layouts" begin
    raw(Ti, ptr, col, val) = CuSparseMatrixCSR{Float64, Ti}(
        CuArray(Ti.(ptr)), CuArray(Ti.(col)), CuArray(Float64.(val)), (2, 2)
    )
    storage(A) = (Array(A.rowPtr), Array(A.colVal), Array(nonzeros(A)))
    @testset "Repeated diagonal in W" for M in (I, Diagonal(CUDA.ones(Float64, 2)))
        W = raw(Int32, [1, 3, 4], [1, 1, 2], [2, 3, 7])
        J = CuSparseMatrixCSR(spdiagm([5.0, 7.0]))
        before = storage(J)
        for dt in (0.5, 0.25)
            jacobian2W!(W, M, dt, J)
            expected = [5.0, 7.0] .- inv(dt)
            @test Array(W * CUDA.ones(Float64, 2)) == expected
            # CUDA 6.0 and 6.3 scalar-index diag(W). Sum the stored slots.
            ptr, col, val = storage(W)
            @test [sum(val[p] for p in ptr[i]:(ptr[i + 1] - 1) if col[p] == i) for i in 1:2] == expected
            @test storage(J) == before
        end
    end

    @testset "Unsorted inputs" for unsorted in (:J, :M, :both), empty in (false, true)
        J = unsorted == :M ? CuSparseMatrixCSR(sparse([1.0 2; 3 4])) :
            raw(Int32, [1, 3, 5], [2, 1, 2, 1], [2, 1, 4, 3])
        M = unsorted == :J ? CuSparseMatrixCSR(sparse([5.0 6; 7 8])) :
            raw(Int32, [1, 3, 5], [2, 1, 2, 1], [6, 5, 8, 7])
        W = CuSparseMatrixCSR(empty ? spzeros(2, 2) : sparse(ones(2, 2)))
        before = (storage(J), storage(M))
        jacobian2W!(W, M, 0.5, J)
        @test Array(W) == [-9.0 -10; -11 -12]
        @test (storage(J), storage(M)) == before
    end

    @testset "Mixed index widths and a retained zero" begin
        J = CuSparseMatrixCSR(spdiagm([1.0, 4.0]))
        M = CuSparseMatrixCSR(sparse([0.0 1; 0 1]))
        W = raw(Int64, [1, 1, 3], [1, 2], [8, 7])
        @test eltype(W.rowPtr) == Int64
        @test eltype(J.rowPtr) == eltype(M.rowPtr) == Int32
        jacobian2W!(W, M, 0.5, J)
        @test storage(W) == ([1, 3, 5], [1, 2, 1, 2], [1.0, -2, 0, 2])
    end

    @testset "Missing diagonal and nonfinite scale" begin
        J = CuSparseMatrixCSR(sparse([0.0 2; 3 4]))
        W = copy(J)
        jacobian2W!(W, I, 0.25, J)
        @test Array(W) == [-4.0 2; 3 0]
        d = [0.0, 2.0]
        jacobian2W!(W, Diagonal(CuArray(d)), 0.0, J)
        @test isequal(Array(W), Array(J) - Inf * Matrix(Diagonal(d)))
    end
end

@testset "Device masks and diagnostics" begin
    M = CuSparseMatrixCSR(spdiagm([1.0, 0.0]))
    y0, y1 = CUDA.zeros(Float64, 2), CUDA.ones(Float64, 2)
    for mass in (M, MatrixOperator(M))
        mask = OrdinaryDiffEqCore.get_differential_vars((; mass_matrix = mass), y0)
        @test mask isa CuVector{Bool}
        out = similar(y0)
        OrdinaryDiffEqCore.hermite_interpolant!(
            out, 0.5, 1.0, y0, y1, (y0, 2 .* y1), nothing, Val{0}, mask
        )
        @test Array(out) == [0.25, 0.5]
    end
    integrator = (; cache = (; nlsolver = (; cache = (; J = M))))
    @test isnothing(OrdinaryDiffEqCore.instability_jacobian(integrator))
end

@testset "Empty CSR destinations for mass matrix assembly" begin
    J = CuSparseMatrixCSR(spdiagm([5.0, 7.0]))
    for W in (similar(J, size(J)), CuSparseMatrixCSR(spzeros(2, 2))), c in (2.0, 4.0)
        jacobian2W!(W, I, inv(c), J)
        @test Array(W.rowPtr) == [1, 2, 3]
        @test Array(W.colVal) == [1, 2]
        @test Array(nonzeros(W)) == [5.0, 7.0] .- c
    end
end

@testset "CSR rows spanning multiple tiles" begin
    n = 129
    # Put diagonals before, on and after a tile boundary. Leave a gap that
    # forces a rebuild between two tiles of the last row.
    J = spdiagm(ones(n))
    for i in (32, 33, 34, 128)
        J[i, :] .= 2.0
    end
    J[128, 128] = 0.0
    dropzeros!(J)
    U = CuSparseMatrixCSR(J)
    W = copy(U)
    for mass in (I, Diagonal(CUDA.ones(Float64, n)))
        for dt in (0.25, 0.5)
            jacobian2W!(W, mass, dt, U)
            @test Array(W) == Matrix(J - inv(dt) * I)
        end
    end
    M = sparse([32, 33, 128], [32, 65, 128], [0.5, 1.0, 2.0], n, n)
    jacobian2W!(W, CuSparseMatrixCSR(M), 0.25, U)
    @test Array(W) == Matrix(J - 4 * M)
end
