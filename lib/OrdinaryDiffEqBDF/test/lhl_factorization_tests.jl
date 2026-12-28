using OrdinaryDiffEqBDF, LinearSolve, LinearAlgebra, SparseArrays, Test
using SciMLOperators: WOperator, jacobian_stale, mark_jacobian_current!
import OrdinaryDiffEqDifferentiation as ODEDiff

# `LHLFactorization` needs W left split as J plus a scalar shift so that a new dtgamma
# costs O(n²).  These tests pin down that the split form is what the integrator builds,
# that it produces the same trajectory as an assembled W, and that unsupported mass
# matrices are rejected rather than silently densified.

function rober_like(n)
    # A stiff, strongly coupled system with a dense Jacobian and no sparsity to exploit.
    f = function (du, u, p, t)
        @inbounds for k in 0:(n - 1)
            i = 3k
            du[i + 1] = -0.04u[i + 1] + 1.0e4 * u[i + 2] * u[i + 3]
            du[i + 2] = 0.04u[i + 1] - 1.0e4 * u[i + 2] * u[i + 3] - 3.0e7 * u[i + 2]^2
            du[i + 3] = 3.0e7 * u[i + 2]^2
        end
        return nothing
    end
    u0 = repeat([1.0, 0.0, 0.0], n)
    return ODEProblem(ODEFunction(f), u0, (0.0, 1.0e4))
end

const PROB = rober_like(4)

@testset "W is kept split" begin
    integ = init(PROB, NordsieckBDF(linsolve = LHLFactorization()); abstol = 1.0e-8, reltol = 1.0e-8)
    W = integ.cache.nlsolver.cache.W
    @test W isa WOperator
    @test W.J === integ.cache.nlsolver.cache.J
    integ2 = init(PROB, NordsieckBDF(linsolve = LUFactorization()); abstol = 1.0e-8, reltol = 1.0e-8)
    @test integ2.cache.nlsolver.cache.W isa Matrix
end

@testset "same trajectory as an assembled W" begin
    for alg in (NordsieckBDF, FBDF, QNDF)
        lu = solve(PROB, alg(linsolve = LUFactorization()); abstol = 1.0e-10, reltol = 1.0e-10)
        lhl = solve(PROB, alg(linsolve = LHLFactorization()); abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(lhl)
        @test lhl.u[end] ≈ lu.u[end] rtol = 1.0e-6
    end
end

@testset "the reduction is reused across dtgamma changes" begin
    integ = init(PROB, NordsieckBDF(linsolve = LHLFactorization()); abstol = 1.0e-8, reltol = 1.0e-8)
    solve!(integ)
    # More W rebuilds than Jacobians is the whole point; each extra one is O(n²).
    @test integ.stats.nw > integ.stats.njacs
    lc = integ.cache.nlsolver.cache.linsolve.cacheval
    @test lc isa LinearSolve.LHLCache
    # The linear solve reduced and claimed the operator, so nothing is left outstanding,
    # and the reduction is stamped with the Jacobian it was actually taken of.
    @test lc.ws.reduced
    @test lc.jac === integ.cache.nlsolver.cache.J
    @test !jacobian_stale(integ.cache.nlsolver.cache.W)
end

@testset "sparse Jacobian is kept split" begin
    A = sparse([1, 2, 3, 2, 3, 1], [1, 2, 3, 1, 2, 3], [-4.0, -5.0, -6.0, 1.0, 1.0, 1.0], 3, 3)
    f! = (du, u, p, t) -> mul!(du, A, u)
    jac! = (J, u, p, t) -> copyto!(J, A)
    prob = ODEProblem(ODEFunction(f!; jac = jac!, jac_prototype = copy(A)), ones(3), (0.0, 0.1))
    integ = init(prob, FBDF(linsolve = LHLFactorization()); abstol = 1.0e-10, reltol = 1.0e-10)

    @test integ.cache.nlsolver.cache.W isa WOperator
    @test integ.cache.nlsolver.cache.W.J isa SparseMatrixCSC
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ exp(0.1 * Matrix(A)) * ones(3) rtol = 1.0e-7
end

@testset "unsupported mass matrix is rejected" begin
    fm = ODEFunction((du, u, p, t) -> (du .= -u); mass_matrix = [1.0 0.1 0.0; 0.0 2.0 0.0; 0.0 0.0 3.0])
    mprob = ODEProblem(fm, ones(3), (0.0, 1.0))
    alg = NordsieckBDF(linsolve = LHLFactorization())
    @test_throws ArgumentError solve(mprob, alg)
    @test_throws "Matrix{Float64}" solve(mprob, alg)
end

@testset "DAE Wfact_t gets a writable Newton matrix" begin
    calls = Ref(0)
    f! = (r, du, u, p, t) -> (r .= du .+ u)
    function wf!(W, u, p, h, t)
        calls[] += 1
        W[1, 1] = 1 + inv(h)
    end
    prob = DAEProblem(
        DAEFunction(f!; Wfact_t = wf!), [-1.0], [1.0],
        (0.0, 1.0); differential_vars = [true]
    )
    alg = DNordsieckBDF(linsolve = LHLFactorization(), max_order = Val(1))
    sol = solve(prob, alg; dt = 1.0, adaptive = false)
    @test calls[] == 1
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ [0.5]
end

@testset "DNordsieckBDF updates the scalar shift without reducing J_u again" begin
    A = [-4.0 0.0 1.0; 1.0 -5.0 0.0; 0.0 1.0 -6.0]
    u0 = [1.0, 0.5, 0.75]
    for (λ, J) in ((2.0, A), (-1.0, sparse(A)))
        f! = (r, du, u, p, t) -> (r .= λ .* (du .- A * u))
        jac! = (out, du, u, p, cj, t) -> copyto!(out, λ * (cj * I - J))
        f = DAEFunction(f!; jac = jac!, jac_prototype = copy(J))
        prob = DAEProblem(f, A * u0, u0, (0.0, 1.0); differential_vars = trues(3))
        alg = DNordsieckBDF(linsolve = LHLFactorization())
        integ = init(prob, alg; dt = 1.0e-5, abstol = 1.0e-10, reltol = 1.0e-10)
        c = integ.cache.nlsolver.cache
        @test c.W isa WOperator
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ exp(A) * u0 atol = 1.0e-7
        @test integ.stats.nw > integ.stats.njacs
        @test c.W.J === c.J
        @test c.linsolve.cacheval.jac === c.J
        @test !jacobian_stale(c.W)
        @test c.W * u0 ≈ λ * (c.W_γdt * u0 - A * u0)
        if issparse(J)
            @test c.W.J isa SparseMatrixCSC
        end
    end
end

@testset "DNordsieckBDF with a singular derivative partial from AD" begin
    # The second row is algebraic. Treating the first diagonal entry as
    # representative of the whole derivative would give the wrong W.
    f! = function (r, du, u, p, t)
        r[1] = -u[1] - du[1]
        r[2] = u[1] - u[2]
        return nothing
    end
    prob = DAEProblem(f!, -ones(2), ones(2), (0.0, 1.0); differential_vars = [true, false])
    alg = DNordsieckBDF(linsolve = LHLFactorization())
    integ = init(prob, alg; dt = 1.0e-5, abstol = 1.0e-9, reltol = 1.0e-9)
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ fill(exp(-1.0), 2) atol = 1.0e-6
    c = integ.cache.nlsolver.cache
    @test (c.W.J === c.J) == ODEDiff._lhl_diagonal_mass()
    @test c.J == [-1.0 0.0; 1.0 -1.0]
    @test c.W * ones(2) ≈ [-1 - c.W_γdt, 0.0]
end

@testset "DAE LHL refreshes, shifts and changes of derivative structure" begin
    proto = sparse([1.0 1.0; 1.0 1.0])
    J = copy(proto)
    W = ODEDiff._dae_lhl_operator(J, zeros(2))
    @test iszero(J)
    # User callbacks can supply a compact subset of the declared pattern.
    copyto!(J, spdiagm([-1.0, -2.0]))
    D = spdiagm([-2.0, -2.0])
    ODEDiff._update_dae_lhl!(W, J, D, 3.0, true, proto)
    @test nnz(W.J) == nnz(proto)
    @test W.J === J
    @test jacobian_stale(W)
    mark_jacobian_current!(W)
    ODEDiff._update_dae_lhl!(W, J, D, 4.0, false, proto)
    @test !jacobian_stale(W)
    @test W * ones(2) == [-9.0, -10.0]

    D[1, 2] = 0.25
    for (cj, refresh) in ((1.0, true), (2.0, false))
        ODEDiff._update_dae_lhl!(W, J, D, cj, refresh, proto)
        @test W.J !== J
        @test W * ones(2) == (J + cj * D) * ones(2)
        @test jacobian_stale(W)
        mark_jacobian_current!(W)
    end
    D[1, 2] = 0.0
    ODEDiff._update_dae_lhl!(W, J, D, 4.0, true, proto)
    @test W.J === J
    @test jacobian_stale(W)
    @test W * ones(2) == [-9.0, -10.0]
    @test_throws DimensionMismatch ODEDiff._restore_lhl_pattern!(
        sparse([1.0 0.0; 1.0 1.0]), sparse([1.0 1.0; 0.0 1.0])
    )
end

@testset "DNordsieckBDF initializes dense LHL prototypes with reference entries" begin
    f! = (r, du, u, p, t) -> (r .= du .+ u)
    function jac!(J, du, u, p, cj, t)
        fill!(J, 0)
        J[diagind(J)] .= 1 + cj
        return nothing
    end
    proto = Matrix{BigFloat}(undef, 2, 2)
    f = DAEFunction(f!; jac = jac!, jac_prototype = proto)
    prob = DAEProblem(
        f, -ones(BigFloat, 2), ones(BigFloat, 2), (0.0, 0.05);
        differential_vars = trues(2)
    )
    sol = solve(
        prob, DNordsieckBDF(linsolve = LHLFactorization());
        dt = 1.0e-4, abstol = 1.0e-6, reltol = 1.0e-6
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ fill(exp(-0.05), 2) atol = 2.0e-6
    @test !isassigned(proto, 1)
end

@testset "diagonal and index-1 mass matrices with LHL" begin
    supports_diagonal = isdefined(LinearSolve, :supports_diagonal_mass_matrix) &&
        LinearSolve.supports_diagonal_mass_matrix(LHLFactorization())
    for m in (2.0, 0.0)
        M = Diagonal([3.0, m])
        A = [-3.0 0.0; 1.0 -1.0 - m]
        f! = (du, u, p, t) -> mul!(du, A, u)
        prob = ODEProblem(ODEFunction(f!; mass_matrix = M), ones(2), (0.0, 1.0))
        alg = FBDF(linsolve = LHLFactorization())
        if supports_diagonal
            sol = solve(prob, alg; dt = 1.0e-5, abstol = 1.0e-9, reltol = 1.0e-9)
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] ≈ fill(exp(-1.0), 2) atol = 1.0e-6
        else
            @test_throws ArgumentError init(prob, alg)
        end
        for J in (A, sparse(A))
            residual! = (r, du, u, p, t) -> (r .= A * u - M * du)
            jac! = (out, du, u, p, cj, t) -> copyto!(out, J - cj * M)
            f = DAEFunction(residual!; jac = jac!, jac_prototype = copy(J))
            pr = DAEProblem(
                f, -ones(2), ones(2), (0.0, 1.0); differential_vars = [true, !iszero(m)]
            )
            it = init(
                pr, DNordsieckBDF(linsolve = LHLFactorization());
                dt = 1.0e-5, abstol = 1.0e-9, reltol = 1.0e-9
            )
            sol = solve!(it)
            c = it.cache.nlsolver.cache
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] ≈ fill(exp(-1.0), 2) atol = 1.0e-6
            @test (c.W.J === c.J) == supports_diagonal
            @test c.W * ones(2) ≈ (J - c.W_γdt * M) * ones(2)
            @test it.stats.nw > it.stats.njacs
        end
    end
end


@testset "coupled sparse algebraic blocks stay assembled for LHL" begin
    for coupled in (true, false)
        n = 32
        E = spdiagm(ones(n))
        B = coupled ? spdiagm(0 => [1.0; fill(1.5, n - 1)], -1 => fill(-0.5, n - 1)) : E
        A = [-E spzeros(n, n); E -B]
        M = spdiagm([ones(n); zeros(n)])
        function f!(r, du, u, p, t)
            mul!(r, A, u)
            @views r[1:n] .-= du[1:n]
            return nothing
        end
        jac!(J, du, u, p, cj, t) = copyto!(J, A - cj * M)
        f = DAEFunction(f!; jac = jac!, jac_prototype = copy(A))
        pr = DAEProblem(
            f, -ones(2n), ones(2n), (0.0, 0.2);
            differential_vars = [trues(n); falses(n)]
        )
        it = init(
            pr, DNordsieckBDF(max_order = Val(1), linsolve = LHLFactorization());
            dt = 0.1, adaptive = false, initializealg = SciMLBase.NoInit(),
            save_everystep = false
        )
        sol = solve!(it)
        c = it.cache.nlsolver.cache
        @test SciMLBase.successful_retcode(sol)
        @test maximum(abs, sol.u[end] .- (1 / 1.1)^2) < 1.0e-10
        @test c.J == A
        if coupled
            @test c.W.J !== c.J
            @test issparse(c.W.J)
        else
            @test (c.W.J === c.J) == ODEDiff._lhl_diagonal_mass()
        end
    end
end
