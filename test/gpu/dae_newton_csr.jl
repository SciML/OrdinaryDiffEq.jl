using CUDA, OrdinaryDiffEqDifferentiation, SparseArrays, Test
using CUDA.cuSPARSE: CuSparseMatrixCSR
using OrdinaryDiffEqDifferentiation: dae_jacobian2W!

CUDA.allowscalar(false)

@testset "CUDA CSR DAE Newton assembly" begin
    @testset "Fixed pattern and stored cancellation" begin
        pattern = sparse([1, 2, 2], [1, 1, 2], ones(Float32, 3), 2, 2)
        J_u, J_du, W = (CuSparseMatrixCSR(pattern) for _ in 1:3)
        nonzeros(J_u) .= CuArray(Float32[1, -3, 0])
        nonzeros(J_du) .= CuArray(Float32[0, 1, 0])
        rows, columns, vals = W.rowPtr, W.colVal, nonzeros(W)
        dae_jacobian2W!(W, J_u, J_du, 3.0)
        @test (W.rowPtr, W.colVal, nonzeros(W)) === (rows, columns, vals)
        @test Array(nonzeros(W)) == Float32[1, 0, 0]
        dae_jacobian2W!(W, J_u, J_du, 1.0)
        @test Array(nonzeros(W)) == Float32[1, -2, 0]
    end

    @testset "Fused update of stored values" begin
        # The allocating path rounds the scaled entry to 1 before the subtraction.
        J_u = CuSparseMatrixCSR(sparse([1], [1], [-1.0f0], 1, 1))
        δ = eps(Float32)
        J_du = CuSparseMatrixCSR(sparse([1], [1], [1.0f0 - δ], 1, 1))
        W = copy(J_u)
        dae_jacobian2W!(W, J_u, J_du, Float64(1.0f0 + δ))
        @test only(Array(nonzeros(W))) == -δ^2
    end

    @testset "Different layouts share a union" begin
        J_u = CuSparseMatrixCSR(sparse([1], [1], [2.0], 2, 2))
        for (row, column) in ((1, 2), (2, 1))
            # Keep the stored count equal while changing columns or row pointers.
            W = copy(J_u)
            J_du = CuSparseMatrixCSR(sparse([row], [column], [3.0], 2, 2))
            dae_jacobian2W!(W, J_u, J_du, 2.0)
            @test Array(W) == Array(J_u) + 2 * Array(J_du)
        end
    end

    @testset "Nonfinite coefficients materialize the full result" begin
        J = CuSparseMatrixCSR(sparse([1], [1], [1.0], 2, 2))
        W = copy(J)
        dae_jacobian2W!(W, J, J, Inf)
        @test nnz(W) == 4
        @test isequal(Array(W), Array(J + Inf * J))
    end
end

@testset "Retain the current union through DAE cancellation and relocation" begin
    U = CuSparseMatrixCSR(sparse([1, 1, 2], [1, 2, 2], [2.0, 0.0, 1.0], 3, 3))
    D = CuSparseMatrixCSR(sparse([1, 3], [1, 3], [-1.0, 1.0], 3, 3))
    W = copy(U)
    for cj in (2.0, 0.0, -1.0)
        dae_jacobian2W!(W, U, D, cj)
        @test Array(W) == Array(U) + cj * Array(D)
        @test Array(W.rowPtr) == [1, 3, 4, 5]
        @test Array(W.colVal) == [1, 2, 2, 3]
    end
    D = CuSparseMatrixCSR(sparse([1, 2], [1, 3], [-1.0, 1.0], 3, 3))
    dae_jacobian2W!(W, U, D, 1.0)
    @test Array(W) == Array(U) + Array(D)
    @test Array(W.rowPtr) == [1, 3, 5, 5]
    @test nnz(W) == 4
    expected = Array(U) - Array(D)
    dae_jacobian2W!(U, U, D, -1.0)
    @test Array(U) == expected
end

using OrdinaryDiffEqBDF, CUDSS, LinearAlgebra, LinearSolve
using OrdinaryDiffEqBDF: SciMLBase, NLNewton

@testset "DNordsieckBDF with distinct CSR partials" begin
    # u₁' = -2u₁ + u₂, u₂' = -u₂, with an explicit zero at (2,1).
    A = CuSparseMatrixCSR(sparse([1, 1, 2, 2], [1, 2, 1, 2], [-2.0, 1.0, 0.0, -1.0]))
    D = CuSparseMatrixCSR(spdiagm([-1.0, -1.0]))
    function residual!(res, du, u, p, t)
        mul!(res, A, u)
        res .-= du
        return nothing
    end
    ju!(J, du, u, p, t) = copyto!(J, A)
    jdu!(J, du, u, p, t) = copyto!(J, D)
    f = SciMLBase.DAEFunction{true}(
        residual!; jac_u = ju!, jac_du = jdu!, jac_prototype = copy(A)
    )
    prob = SciMLBase.DAEProblem(f, CuArray([-3.0, -1.0]), CuArray([2.0, 1.0]), (0.0, 0.25))
    alg = DNordsieckBDF(linsolve = LUFactorization(), nlsolve = NLNewton(always_new = true))
    integ = init(
        prob, alg; dt = 1.0e-4, initializealg = SciMLBase.NoInit(),
        reltol = 1.0e-8, abstol = 1.0e-8
    )
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test Array(sol.u[end]) ≈ [exp(-0.25) + exp(-0.5), exp(-0.25)] rtol = 1.0e-6
    cache = integ.cache.nlsolver.cache
    @test nnz(cache.dae_jacobians.J_du) == 2
    @test nnz(cache.W) == 4 && iszero(Array(cache.W)[2, 1])
end

@testset "Empty CSR destinations for DAE assembly" begin
    J = CuSparseMatrixCSR(spdiagm([5.0, 7.0]))
    D = CuSparseMatrixCSR(spdiagm(ones(2)))
    for W in (similar(J, size(J)), CuSparseMatrixCSR(spzeros(2, 2))), c in (2.0, 4.0)
        dae_jacobian2W!(W, J, D, c)
        @test Array(W.rowPtr) == [1, 2, 3]
        @test Array(W.colVal) == [1, 2]
        @test Array(nonzeros(W)) == [5.0, 7.0] .+ c
    end
end

@testset "Combined Jacobian extraction reuses the value buffer" begin
    n = 8192
    J = CuSparseMatrixCSR(spdiagm(0 => fill(3.0, n), 1 => ones(n - 1)))
    D = copy(J)
    v = CUDA.ones(Float64, n)
    expected = Array(J * v)
    nonzeros(D) .*= 3
    dae_jacobian2W!(D, D, J, -1.0)
    bytes = CUDA.@allocated dae_jacobian2W!(D, D, J, -1.0)
    @test Array(D * v) == expected
    @test bytes < sizeof(nonzeros(D))
end

@testset "DNordsieckBDF fills a dimensioned empty Newton cache" begin
    J = CuSparseMatrixCSR(spdiagm([-2.0, -3.0]))
    D = CuSparseMatrixCSR(spdiagm([-1.0, -1.0]))
    function residual!(res, du, u, p, t)
        mul!(res, J, u)
        res .-= du
        return nothing
    end
    ju!(A, du, u, p, t) = copyto!(A, J)
    jdu!(A, du, u, p, t) = copyto!(A, D)
    f = SciMLBase.DAEFunction{true}(
        residual!; jac_u = ju!, jac_du = jdu!, jac_prototype = similar(J, size(J))
    )
    prob = SciMLBase.DAEProblem(f, CuArray([-2.0, -3.0]), CUDA.ones(Float64, 2), (0.0, 0.1))
    alg = DNordsieckBDF(linsolve = QRFactorization(), nlsolve = NLNewton(always_new = true))
    integ = init(prob, alg; dt = 0.001, initializealg = SciMLBase.NoInit())
    nl = integ.cache.nlsolver
    before = integ.stats.nw
    OrdinaryDiffEqDifferentiation.update_W!(integ, integ.cache, integ.dt, false, (true, true))
    W = nl.cache.W
    cj = OrdinaryDiffEqDifferentiation.dae_cj(nl, integ)
    @test integ.stats.nw == before + 1
    @test Array(W.rowPtr) == [1, 2, 3]
    @test Array(W.colVal) == [1, 2]
    @test Array(nonzeros(W)) == [-2.0, -3.0] .- cj
end

@testset "DNordsieckBDF refreshes a dense constraint row" begin
    n = 257
    A = spdiagm(0 => fill(-3.0, n), 1 => ones(n - 1), -1 => ones(n - 1))
    A += sparse(ones(Int, n - 2), 3:n, ones(n - 2), n, n)
    B = copy(A)
    fill!(nonzeros(B), 0.0)
    for i in 2:n
        B[i, i] = -1.0
    end
    U = CuSparseMatrixCSR(A)
    v = CUDA.ones(Float64, n)
    for partial in (B, dropzeros(B))
        D = CuSparseMatrixCSR(partial)
        calls = zeros(Int, 2)
        function res!(res, du, u, p, t)
            mul!(res, U, u)
            mul!(res, D, du, 1.0, 1.0)
            return nothing
        end
        ju!(J, du, u, p, t) = (calls[1] += 1; copyto!(J, U))
        jdu!(J, du, u, p, t) = (calls[2] += 1; copyto!(J, D))
        f = SciMLBase.DAEFunction{true}(
            res!; jac_u = ju!, jac_du = jdu!, jac_prototype = copy(U)
        )
        prob = SciMLBase.DAEProblem(f, zero(v), zero(v), (0.0, 0.1))
        alg = DNordsieckBDF(linsolve = QRFactorization())
        integ = init(prob, alg; dt = 0.001, initializealg = SciMLBase.NoInit())
        function refresh!(dt, new_jac)
            integ.dt = dt
            return OrdinaryDiffEqDifferentiation.update_W!(
                integ, integ.cache, dt, false, (new_jac, true)
            )
        end
        refresh!(0.001, true)
        cache = integ.cache.nlsolver.cache
        W = cache.W
        rows, cols, vals = W.rowPtr, W.colVal, nonzeros(W)
        nw = integ.stats.nw
        for dt in (0.002, 0.004)
            bytes = CUDA.@allocated refresh!(dt, false)
            @test bytes < sizeof(vals)
            @test (W.rowPtr, W.colVal, nonzeros(W)) === (rows, cols, vals)
            @test Array(rows) == Array(U.rowPtr) && Array(cols) == Array(U.colVal)
            @test Array(W * v) == (A + inv(dt) * B) * ones(n)
        end
        @test calls == [1, 1] && integ.stats.nw == nw + 2
        @test Array(nonzeros(cache.J)) == Array(nonzeros(U))
        @test Array(nonzeros(cache.dae_jacobians.J_du)) == Array(nonzeros(D))
    end
end

@testset "A single CSR worker cannot serialize a dense constraint row" begin
    # Launch just the first row worker. Continuations must own the rest
    # of this row, regardless of the relative speed of the GPU running CI.
    ext = Base.get_extension(OrdinaryDiffEqDifferentiation, :OrdinaryDiffEqDifferentiationCUDAExt)
    n = 257
    U = CuSparseMatrixCSR(sparse(ones(Int, n), 1:n, ones(n), n, n))
    D = CuSparseMatrixCSR(sparse([1], [1], [1.0], n, n))
    W = copy(U)
    fill!(nonzeros(W), 0.0)
    missing = CUDA.zeros(Int32, 1)
    CUDA.@cuda threads = 1 blocks = 1 ext._fill_rows!(
        missing, ext._csr_data(W), ext._csr_data(D), 1.0, ext._csr_data(U), Val(true)
    )
    @test 0 < count(!iszero, Array(nonzeros(W))) < n
end
