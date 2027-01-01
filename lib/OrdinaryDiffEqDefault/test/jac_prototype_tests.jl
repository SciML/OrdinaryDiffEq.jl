using OrdinaryDiffEqDefault, ADTypes, ForwardDiff, LinearAlgebra, LinearSolve,
    SparseArrays, Test

function make_heat3d_prob(N; tf = 0.05)
    dx = 1.0 / (N + 1)
    invdx2 = 1.0 / dx^2
    function heat3d!(du, u, p, t)
        U = reshape(u, N, N, N)
        dU = reshape(du, N, N, N)
        @inbounds for k in 1:N, j in 1:N, i in 1:N
            c = U[i, j, k]
            s = (i > 1 ? U[i - 1, j, k] : 0.0) + (i < N ? U[i + 1, j, k] : 0.0) +
                (j > 1 ? U[i, j - 1, k] : 0.0) + (j < N ? U[i, j + 1, k] : 0.0) +
                (k > 1 ? U[i, j, k - 1] : 0.0) + (k < N ? U[i, j, k + 1] : 0.0)
            dU[i, j, k] = (s - 6c) * invdx2
        end
        return nothing
    end
    I1 = spdiagm(-1 => ones(N - 1), 0 => fill(-2.0, N), 1 => ones(N - 1))
    In = sparse(I, N, N)
    jp = kron(In, kron(In, I1)) + kron(In, kron(I1, In)) + kron(I1, kron(In, In))
    u0 = vec([sinpi(i * dx) * sinpi(j * dx) * sinpi(k * dx) for i in 1:N, j in 1:N, k in 1:N])
    λ = -12.0 * invdx2 * sinpi(dx / 2)^2
    exact = u0 .* exp(λ * tf)
    return ODEProblem(ODEFunction(heat3d!; jac_prototype = jp), u0, (0.0, tf)), exact
end

function decay_rhs!(du, u, p, t)
    @. du = -50.0 * u
    return nothing
end

function decay_jac!(J, u, p, t)
    fill!(nonzeros(J), 0.0)
    @inbounds for j in axes(J, 2)
        J[j, j] = -50.0
    end
    return nothing
end

@testset "Single FBDF slot delegates to LinearSolve" begin
    n = 600
    tf = 0.04
    exact = exp(-2.0)

    for (cname, alg, check_all) in (
            ("DefaultODEAlgorithm", DefaultODEAlgorithm(; autodiff = AutoFiniteDiff(), stiffalgfirst = true), false),
            ("DefaultImplicitODEAlgorithm", DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff()), true),
        )
        @testset "$cname: no prototype is matrix-free" begin
            prob = ODEProblem(ODEFunction(decay_rhs!), ones(n), (0.0, tf))
            integ = init(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
            @test length(integ.alg.algs) == 5
            @test integ.alg.algs[5].linsolve === nothing
            sol = solve!(integ)
            ls = integ.cache.cache5.nlsolver.cache.linsolve
            @test hasproperty(ls.A, :J)
            @test ls.alg isa LinearSolve.DefaultLinearSolver
            @test ls.alg.alg == LinearSolve.DefaultAlgorithmChoice.KrylovJL_GMRES
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test first(sol.alg_choice) == 5
            check_all && @test all(==(5), sol.alg_choice)
            @test sol.stats.njacs == 0
            @test maximum(abs, sol.u[end] .- exact) < 1.0e-5
        end

        for (label, jac) in (("generated", nothing), ("explicit jac", decay_jac!))
            @testset "$cname: sparse CSC ($label)" begin
                prob = ODEProblem(
                    ODEFunction(decay_rhs!; jac_prototype = spdiagm(0 => ones(n)), jac),
                    ones(n), (0.0, tf)
                )
                integ = init(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
                @test length(integ.alg.algs) == 5
                @test integ.alg.algs[5].linsolve === nothing
                sol = solve!(integ)
                ls = integ.cache.cache5.nlsolver.cache.linsolve
                @test ls.A isa SparseMatrixCSC
                @test ls.alg isa LinearSolve.DefaultLinearSolver
                @test sol.retcode == ReturnCode.Success
                @test sol.t[end] == tf
                @test first(sol.alg_choice) == 5
                check_all && @test all(==(5), sol.alg_choice)
                @test sol.stats.njacs > 0
                @test maximum(abs, sol.u[end] .- exact) < 1.0e-5
            end
        end
    end

    @testset "concrete_jac = true overrides default matrix-free" begin
        prob = ODEProblem(ODEFunction(decay_rhs!), ones(n), (0.0, tf))
        alg = DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff(), concrete_jac = true)
        integ = init(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
        sol = solve!(integ)
        ls = integ.cache.cache5.nlsolver.cache.linsolve
        @test ls.A isa Matrix || (hasproperty(ls.A, :J) && ls.A.J isa Matrix)
        @test sol.retcode == ReturnCode.Success
        @test all(==(5), sol.alg_choice)
        @test sol.stats.njacs > 0
        @test maximum(abs, sol.u[end] .- exact) < 1.0e-5
    end

    @testset "Explicit linsolve forwards to slot 5" begin
        prob = ODEProblem(
            ODEFunction(decay_rhs!; jac_prototype = spdiagm(0 => ones(n))),
            ones(n), (0.0, tf)
        )
        for ls in (KLUFactorization(), KrylovJL_GMRES())
            integ = init(
                prob, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff(), linsolve = ls);
                reltol = 1.0e-7, abstol = 1.0e-9
            )
            @test integ.alg.algs[5].linsolve === ls
            sol = solve!(integ)
            @test sol.retcode == ReturnCode.Success
            @test all(==(5), sol.alg_choice)
        end
    end
end

@testset "3D 12^3 heat delegates to LinearSolve" begin
    prob, exact = make_heat3d_prob(12)
    integ = init(
        prob, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff());
        reltol = 1.0e-7, abstol = 1.0e-9
    )
    @test integ.alg.algs[5].linsolve === nothing
    sol = solve!(integ)
    ls = integ.cache.cache5.nlsolver.cache.linsolve
    @test ls.A isa SparseMatrixCSC
    @test ls.alg isa LinearSolve.DefaultLinearSolver
    if isdefined(LinearSolve.DefaultAlgorithmChoice, :KrylovJL_GMRES_ILU0)
        @test ls.alg.alg == LinearSolve.DefaultAlgorithmChoice.KrylovJL_GMRES_ILU0
    end
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == 0.05
    @test all(==(5), sol.alg_choice)
    @test sol.stats.njacs > 0
    @test maximum(abs, sol.u[end] .- exact) < 1.0e-5
end

@testset "Tight tolerance 3D 10^3 heat" begin
    prob, exact = make_heat3d_prob(10)
    integ = init(
        prob, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff());
        reltol = 1.0e-8, abstol = 1.0e-10
    )
    @test integ.alg.algs[5].linsolve === nothing
    sol = solve!(integ)
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == 0.05
    @test all(==(5), sol.alg_choice)
    @test sol.stats.njacs > 0
    @test maximum(abs, sol.u[end] .- exact) < 1.0e-7
end

@testset "Large CSC ODE with zero-diagonal nonsingular W delegates cleanly" begin
    n = 600
    rows = Int[]
    cols = Int[]
    vals = Float64[]
    for b in 1:2:n
        for r in b:(b + 1), c in b:(b + 1)
            push!(rows, r)
            push!(cols, c)
            push!(vals, 10.0)
        end
    end
    A = sparse(rows, cols, vals, n, n)
    rhs!(du, u, p, t) = (mul!(du, A, u); nothing)
    jac!(J, u, p, t) = (copyto!(nonzeros(J), nonzeros(A)); nothing)
    u0 = Float64[isodd(i) ? 1.0 : 2.0 for i in 1:n]
    prob = ODEProblem(
        ODEFunction(rhs!; jac = jac!, jac_prototype = copy(A)), u0, (0.0, 0.1)
    )
    integ = init(
        prob, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff());
        adaptive = false, dt = 0.1, reltol = 1.0e-8, abstol = 1.0e-10
    )
    @test integ.alg.algs[5].linsolve === nothing
    sol = solve!(integ)
    @test sol.retcode == ReturnCode.Success
    @test all(isfinite, sol.u[end])
    @test all(==(5), sol.alg_choice)
    expected = Float64[isodd(i) ? -2.0 : -1.0 for i in 1:n]
    @test maximum(abs, sol.u[end] .- expected) < 1.0e-7
end

@testset "ForwardDiff.Dual delegates to LinearSolve" begin
    n = 600
    jp = spdiagm(0 => ones(n))
    f_dual = ODEFunction(decay_rhs!; jac = decay_jac!, jac_prototype = jp)
    alg = DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff())
    d = ForwardDiff.derivative(1.0) do a
        sol = solve(
            ODEProblem(f_dual, fill(a, n), (0.0, 0.04)), alg;
            reltol = 1.0e-7, abstol = 1.0e-9
        )
        @test all(==(5), sol.alg_choice)
        sol.u[end][1]
    end
    @test abs(d - exp(-2.0)) < 1.0e-5
end

@testset "Reusing default algorithm across sparse and no-prototype problems" begin
    n = 600
    tol = (; reltol = 1.0e-7, abstol = 1.0e-9)
    alg = DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff())
    prob_sparse = ODEProblem(
        ODEFunction(decay_rhs!; jac_prototype = spdiagm(0 => ones(n))),
        ones(n), (0.0, 0.04)
    )
    prob_dense = ODEProblem(ODEFunction(decay_rhs!), ones(n), (0.0, 0.04))
    sol_sparse = solve(prob_sparse, alg; tol...)
    @test all(==(5), sol_sparse.alg_choice)
    @test sol_sparse.stats.njacs > 0

    sol_dense = solve(prob_dense, alg; tol...)
    @test all(==(5), sol_dense.alg_choice)
    @test sol_dense.stats.njacs == 0

    integ_sparse = init(prob_sparse, alg; tol...)
    solve!(integ_sparse)
    reinit!(integ_sparse)
    solve!(integ_sparse)
    @test all(==(5), integ_sparse.sol.alg_choice)
    @test integ_sparse.sol.u == sol_sparse.u
end
