module PackedJacobianTests

using Test, LinearAlgebra, Random, SciMLBase
import OrdinaryDiffEqTaylorSeriesImplicit as IT

@testset "Parameter snapshots distinguish a changed stencil" begin
    order = ntuple(identity, 36)
    grid = (order, reverse(order), 0.0)
    @test IT.same_taylor_parameters(grid, (order, reverse(order), 0.0))
    @test !IT.same_taylor_parameters(grid, (order, order, 0.0))
    @test !IT.same_taylor_parameters(grid, (order, reverse(order), -0.0))
    mutable_grid = (collect(order), 0.0)
    snapshot = IT.taylor_parameter_snapshot(mutable_grid)
    reverse!(first(mutable_grid))
    @test !IT.same_taylor_parameters(mutable_grid, snapshot)
end

@testset "Packed factors include pivot fill and restore singular inputs" begin
    rng = Xoshiro(104)
    n = 39
    for T in (Float32, Float64), (l, u) in ((0, 0), (1, 0), (0, 3), (2, 1), (1, 4))
        src = IT.TaylorBandMatrix(T, n, (l, u))
        A = IT.TaylorBandMatrix(T, n, (l, u); factor = true)
        F = IT.TaylorBandLU(A)
        for j in 1:n, i in max(1, j - u):min(n, j + l)
            src[i, j] = i == j ? T(5) : randn(rng, T)
        end
        if l > 0
            src[1, 1], src[l + 1, 1] = T(0.25), T(4)
        end
        M = Matrix(src)
        for shift in (false, true)
            fill!(A.data, T(NaN))
            IT.prepare_factor!(F, A, src, shift)
            @test (F.lower, F.upper) == (l, u)
            @test iszero(l) || F.piv[1] == l + 1
            b = randn(rng, T, n, 2)
            x = IT.substitute_band_pair!(A, F, copy(b))
            op = shift ? M + I : M
            @test norm(op * x - b, Inf) <=
                30eps(T) * (opnorm(op, Inf) * norm(x, Inf) + norm(b, Inf))
        end
        src[:, end] .= 0
        IT.prepare_factor!(F, A, src, false)
        @test !IT.band_active(F)
        @test Matrix(A) == Matrix(src)
    end
end

@testset "Band solves keep the pivot envelope and RHS rounding" begin
    n = 9
    # A tridiagonal factor can fill the second superdiagonal after a swap.
    # Test a larger symbolic band, and square storage after a layout change.
    for band in ((3, 2), nothing)
        src = IT.TaylorBandMatrix(Float64, n, band)
        A = IT.TaylorBandMatrix(Float64, n, band; factor = true)
        for j in 1:n
            src[j, j] = j == 1 ? 0.125 : 3.0
            j > 1 && (src[j - 1, j] = 0.3)
            j < n && (src[j + 1, j] = -1.1)
        end
        F = IT.TaylorBandLU(A)
        IT.prepare_factor!(F, A, src, false)
        @test (F.lower, F.upper, F.piv[1]) == (1, 1, 2)
        @test !iszero(A[1, 3])
        for T in (Float32, Float64)
            rhs = reshape(T.(1:(2n)), n, 2)
            pair = @inferred IT.substitute_band_pair!(A, F, copy(rhs))
            @test Matrix(src) * pair ≈ rhs rtol = 10eps(T)
            for col in axes(rhs, 2)
                x = @inferred IT.substitute_band!(A, F, rhs[:, col])
                @test isequal(x, pair[:, col])
            end
        end
    end
    # No room for pivot fill in a source matrix with only one superdiagonal.
    small = IT.TaylorBandMatrix(Float64, n, (1, 1))
    @test_throws DimensionMismatch IT.factor_band!(small, zeros(Int, n), 1, 1)
end

function stencil!(du, u, p, t)
    for i in eachindex(u)
        left = i == 1 ? u[i] : u[i - 1]
        right = i == length(u) ? u[i] : u[i + 1]
        du[i] = left^2 + right - 3u[i] + t
    end
    return nothing
end

@testset "Symbolic band survives numerical zeros and shared endpoint scratch" begin
    n = 36
    alg = IT.TaylorRadauLA5()
    x = collect(1:n) ./ n
    p = ODEProblem(stencil!, x, (0.0, 0.2))
    iter = init(p, alg; reltol = 1.0e-6, abstol = 1.0e-9)
    c = iter.cache
    @test c.J isa IT.TaylorBandMatrix
    @test size(c.Jk) == (7, n, 3)
    @test size(c.J.data) == (10, n)
    @test Base.mightalias(c.Jcheck, c.Mtmp.data)
    # Reuse the same traced function with a user-selected dense solver.
    ref = init(p, IT.TaylorRadauLA5(linsolve = IT.LinearSolve.LUFactorization()))
    d = ref.cache
    @test d.J isa Matrix
    @test size(d.Jk) == (n, n, 3)
    weights = last(IT.pade_increment_coefficients(Val(2), Val(3)))
    for u in (zero(x), x)
        for work in (c, d)
            fill!(work.Jk, NaN)
            work.polynomial_jac(work.tmp, work.tmp_embedded, work.Jk, u, 0.1, 0.05)
            IT.assemble_newton_matrix!(work.Mtmp, work.Jk, weights, 0.05)
        end
        @test all(isfinite, c.Jk)
        @test Matrix(c.Mtmp) == d.Mtmp
        @test c.tmp == d.tmp && c.tmp_embedded == d.tmp_embedded
        for k in 1:3
            plane = IT.TaylorBandMatrix(@view(c.Jk[:, :, k]), 3)
            @test Matrix(plane) == d.Jk[:, :, k]
        end
        for work in (c, d)
            work.polynomial_check(work.tmp, work.tmp_embedded, work.Jcheck, u, 0.1, 0.05)
        end
        @test Matrix(c.Mtmp) == d.Mtmp
        @test IT.bandwidths(c.Mtmp) == (iszero(u) ? 0 : 1, 1)
        endpoint = fill(NaN, n, n, 1)
        IT.copy_endpoint_jacobian!(endpoint, c.Mtmp)
        @test endpoint[:, :, 1] == d.Mtmp
    end
    sol = solve!(iter)
    @test SciMLBase.successful_retcode(sol)
    @test c.linsolve.fallback === c.linsolve_filter.fallback === nothing
    @test (c.bandJ.lower, c.bandJ.upper) == (3, 3)
    @test (c.bandW.lower, c.bandW.upper) == (1, 1)
    for stages in (:reduced, :derivative)
        alt = solve(p, IT.TaylorRadauLA5(; stages); reltol = 1.0e-6, abstol = 1.0e-9)
        @test SciMLBase.successful_retcode(alt)
        @test alt.u[end] ≈ sol.u[end] rtol = 2.0e-6
    end
end

function changing_stencil!(du, u, p, t)
    wide = !iszero(p[1])
    mean = wide ? sum(u) / length(u) : zero(u[1])
    for i in eachindex(u)
        left = i == 1 ? u[i] : u[i - 1]
        du[i] = (wide ? mean : left) - 2u[i]
    end
    return nothing
end

@testset "Retrace a packed constant Jacobian across a dense interval" begin
    n = 33
    p = ODEProblem(changing_stencil!, ones(n), (0.0, 1.0), [0.0])
    it = init(p, IT.TaylorRadauLA5(); reltol = 1.0e-7, abstol = 1.0e-10, dt = 0.01)
    c = it.cache
    for wide in (false, true, false)
        it.p[1] = wide
        SciMLBase.derivative_discontinuity!(it, true)
        step!(it)
        @test c.constant_jacobian
        @test size(c.Jk) == (wide ? n : 4, n, 3)
        @test IT.band_active(c.bandJ) == IT.band_active(c.bandW) == !wide
        @test isnothing(c.linsolve.fallback) == isnothing(c.linsolve_filter.fallback) == !wide
        @test it.u ≈ fill(exp(-it.t), n) rtol = 1.0e-6
    end
    reinit!(it)
    sol = solve!(it)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ fill(exp(-1.0), n) rtol = 1.0e-6
end

@testset "Reusing an algorithm across different state sizes" begin
    alg = IT.TaylorRadauLA5()
    fields = ntuple(i -> getfield(alg, i), fieldcount(typeof(alg)))
    @test IT.ImplicitTaylor(fields...) === alg
    @test IT.ImplicitTaylor{2, 3, Float64, Nothing, Nothing, typeof(alg.step_limiter!)}(fields...) === alg
    for n in (24, 33, 25, 2)
        prob = ODEProblem(changing_stencil!, ones(n), (0.0, 0.1), [0.0])
        it = init(prob, alg; reltol = 1.0e-7, abstol = 1.0e-10)
        @test IT.prepared_direct(it.alg) == (n <= IT.DIRECT_LU_MAX)
        @test it.cache.direct_lu == (n <= IT.DIRECT_LU_MAX)
        @test (it.cache.J isa IT.TaylorBandMatrix) == (n > 32)
        @test SciMLBase.successful_retcode(solve!(it))
        @test it.u ≈ fill(exp(-0.1), n) rtol = 1.0e-6
        alg = it.alg
    end
end

@testset "Prepared direct solves keep the requested stage mode" begin
    for stages in (:auto, :reduced, :derivative), T in (Float32, Float64)
        prob = ODEProblem(changing_stencil!, ones(T, 2), (zero(T), T(0.1)), T[0])
        it = init(prob, IT.TaylorRadauLA5(; stages); dtmax = T(0.01))
        @test IT.prepared_mode(it.alg) === stages
        @test it.cache.direct_lu
        @test it.cache.stage_system == (stages !== :reduced)
        @test it.cache.stage_initialized == (stages === :derivative)
        @test SciMLBase.successful_retcode(solve!(it))
        @test it.u ≈ fill(exp(-T(0.1)), 2) rtol = 1.0e-5
    end
end

@testset "Default layout at both size boundaries" begin
    for n in (23, 24, 25, 31, 32, 33)
        p = ODEProblem(stencil!, collect(1.0:n) ./ n, (0.0, 0.05))
        c = init(p, IT.TaylorRadauLA5()).cache
        @test c.direct_lu == (n <= 24)
        @test (c.J isa IT.TaylorBandMatrix) == (n > 32)
        @test size(c.Jk) == (n > 32 ? 7 : n, n, 3)
    end
    p = ODEProblem(stencil!, zeros(Float32, 33), (0.0f0, 0.05f0))
    for alg in (IT.TaylorLobattoLA2(), IT.TaylorRadauLA3())
        it = init(p, alg)
        @test it.cache.J isa IT.TaylorBandMatrix{Float32}
        @test size(it.cache.Jk) == (5, 33, 2)
        @test SciMLBase.successful_retcode(solve!(it))
    end
end

@testset "Packed Newton assembly skips zero and underflowed planes" begin
    n = 33
    for T in (Float32, Float64)
        dest = IT.TaylorBandMatrix(T, n, (1, 2))
        planes = fill(T(NaN), 4, n, 3)
        planes[:, :, 1] .= T(2)
        for (weights, h) in (
                ((0.0, 0.5, 0.0, 0.0), 0.25),
                ((0.0, 0.5, 0.5, 0.5), floatmin(Float64)),
            )
            IT.assemble_newton_matrix!(dest, planes, weights, h)
            oracle = Matrix{T}(I, n, n)
            for j in 1:n, i in max(1, j - 2):min(n, j + 1)
                oracle[i, j] += T(h)
            end
            @test Matrix(dest) == oracle
        end
    end
end

end
