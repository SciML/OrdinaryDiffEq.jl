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

@testset "Large system routing by jac_prototype" begin
    n = 600
    tf = 0.04
    exact = exp(-2.0)
    cases = (
        ("sparse generated", spdiagm(0 => ones(n)), nothing, 5),
        ("sparse explicit jac", spdiagm(0 => ones(n)), decay_jac!, 5),
        ("no prototype", nothing, nothing, 6),
        ("dense prototype", ones(n, n), nothing, 6),
    )
    for (name, jp, jac, expected_slot) in cases,
            (cname, alg) in (
                ("DefaultODEAlgorithm", DefaultODEAlgorithm(; autodiff = AutoFiniteDiff(), stiffalgfirst = true)),
                ("DefaultImplicitODEAlgorithm", DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff())),
            )
        @testset "$cname: $name" begin
            f = ODEFunction(decay_rhs!; jac_prototype = jp === nothing ? nothing : copy(jp), jac)
            prob = ODEProblem(f, ones(n), (0.0, tf))
            integ = init(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
            @test integ.alg.algs[5].linsolve === nothing
            @test integ.alg.algs[6].linsolve isa KrylovJL
            sol = solve!(integ)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test first(sol.alg_choice) == expected_slot
            if cname == "DefaultImplicitODEAlgorithm"
                @test all(==(expected_slot), sol.alg_choice)
            end
            if expected_slot == 5
                @test sol.stats.njacs > 0
                @test integ.cache.cache5.nlsolver.cache.linsolve.A isa SparseMatrixCSC
            else
                @test sol.stats.njacs == 0
            end
            @test maximum(abs, sol.u[end] .- exact) < 1.0e-5
        end
    end
end

@testset "Explicit matrix-free opt-out with a CSC prototype" begin
    n = 501
    prob = ODEProblem(
        ODEFunction(decay_rhs!; jac_prototype = spdiagm(0 => ones(n)), mass_matrix = 2I),
        ones(n), (0.0, 0.04)
    )
    for constructor in (DefaultODEAlgorithm, DefaultImplicitODEAlgorithm)
        @testset "$constructor" begin
            alg = constructor(; autodiff = AutoFiniteDiff(), concrete_jac = false)
            sol = solve(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
            @test sol.retcode == ReturnCode.Success
            @test all(==(6), sol.alg_choice)
            @test sol.alg.algs[6].linsolve isa KrylovJL
            @test sol.stats.njacs == 0
            @test maximum(abs, sol.u[end] .- exp(-1.0)) < 1.0e-7
        end
    end
end

@testset "Large CSC with a supplied Jacobian-vector product" begin
    n = 501
    typed_rhs!(du::Vector{Float64}, u::Vector{Float64}, p, t) =
        decay_rhs!(du, u, p, t)
    function decay_jvp!(jv, v, u, p, t)
        @. jv = -50.0 * v
        return nothing
    end

    for (jac, slot) in ((nothing, 6), (decay_jac!, 5))
        @testset "slot $slot" begin
            f = ODEFunction(
                typed_rhs!; jac, jvp = decay_jvp!, jac_prototype = spdiagm(0 => ones(n)),
                mass_matrix = 2I
            )
            prob = ODEProblem(f, ones(n), (0.0, 0.04))
            sol = solve(prob, DefaultImplicitODEAlgorithm(); reltol = 1.0e-7, abstol = 1.0e-9)
            @test sol.retcode == ReturnCode.Success
            @test all(==(slot), sol.alg_choice)
            @test (sol.stats.njacs > 0) == (jac !== nothing)
            @test maximum(abs, sol.u[end] .- exp(-1.0)) < 1.0e-7
        end
    end
end

@testset "Explicit linsolve overrides both large-system slots" begin
    n = 600
    prob = ODEProblem(
        ODEFunction(decay_rhs!; jac_prototype = spdiagm(0 => ones(n))),
        ones(n), (0.0, 0.04)
    )
    for ls in (KLUFactorization(), KrylovJL_GMRES(), nothing),
            (cname, make_alg) in (
                ("DefaultODEAlgorithm", l -> DefaultODEAlgorithm(; autodiff = AutoFiniteDiff(), stiffalgfirst = true, linsolve = l)),
                ("DefaultImplicitODEAlgorithm", l -> DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff(), linsolve = l)),
            )
        @testset "$cname: $(typeof(ls))" begin
            integ = init(prob, make_alg(ls); reltol = 1.0e-7, abstol = 1.0e-9)
            @test integ.alg.algs[5].linsolve === ls
            @test integ.alg.algs[6].linsolve === ls
            sol = solve!(integ)
            @test sol.retcode == ReturnCode.Success
            @test first(sol.alg_choice) == 5
            if cname == "DefaultImplicitODEAlgorithm"
                @test all(==(5), sol.alg_choice)
            end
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

@testset "Reusing default algorithm across sparse and dense problems" begin
    n = 501
    tol = (; reltol = 1.0e-7, abstol = 1.0e-9)
    alg = DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff())
    prob_sparse = ODEProblem(
        ODEFunction(decay_rhs!; jac_prototype = spdiagm(0 => ones(n))),
        ones(n), (0.0, 0.04)
    )
    prob_dense = ODEProblem(
        ODEFunction(decay_rhs!; jac_prototype = ones(n, n)),
        ones(n), (0.0, 0.04)
    )
    prob_small = ODEProblem(decay_rhs!, ones(100), (0.0, 0.04))
    sol_sparse = solve(prob_sparse, alg; tol...)
    @test all(==(5), sol_sparse.alg_choice)

    for (target, slot) in ((prob_small, 5), (prob_dense, 6))
        sol = solve(target, sol_sparse.alg; tol...)
        @test sol.retcode == ReturnCode.Success
        @test all(==(slot), sol.alg_choice)
        @test maximum(abs, sol.u[end] .- exp(-2.0)) < 1.0e-7
    end
    @test sol_sparse.alg.choice_function.current == 5

    integ_sparse = init(prob_sparse, alg; tol...)
    solve!(integ_sparse)
    reinit!(integ_sparse)
    solve!(integ_sparse)
    @test all(==(5), integ_sparse.sol.alg_choice)
    @test integ_sparse.sol.u == sol_sparse.u
end
