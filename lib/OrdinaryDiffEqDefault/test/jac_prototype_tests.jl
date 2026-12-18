using OrdinaryDiffEqDefault, Test, LinearAlgebra, SparseArrays
using ADTypes: AutoFiniteDiff, AutoSparse, KnownJacobianSparsityDetector
using DiffEqBase: prepare_alg
using ForwardDiff: derivative
using LinearSolve: KrylovJL_GMRES, LUFactorization, SupernodalLUFactorization
import LinearSolve
import SciMLBase
using SciMLOperators: MatrixOperator
using SparseMatrixColorings: ConstantColoringAlgorithm

@testset "Large linear operators with a CSC Jacobian prototype" begin
    n = 501
    tf = 0.04
    jac_prototype = spdiagm(0 => ones(n))
    sparse_operator = -50.0 * jac_prototype
    alg = DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff())
    for A in (Matrix(sparse_operator), sparse_operator), args in ((), (alg,))
        @testset "$(typeof(A)), implicit default = $(!isempty(args))" begin
            f = ODEFunction(MatrixOperator(A); jac_prototype, mass_matrix = 2I)
            prob = ODEProblem(f, ones(n), (0.0, tf))
            sol = solve(prob, args...; reltol = 1.0e-7, abstol = 1.0e-9)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test all(==(6), sol.alg_choice)
            @test maximum(abs, sol.u[end] .- exp(-1)) < 1.0e-6
        end
    end
end

@testset "Reusing a solution's default algorithm on another problem" begin
    tf = 0.04
    tol = (; reltol = 1.0e-7, abstol = 1.0e-9)
    decay!(du, u, p, t) = (@. du = -50 * u; nothing)
    decay_problem(n, jac_prototype) = ODEProblem(
        ODEFunction(decay!; jac_prototype, mass_matrix = 2I), ones(n), (0.0, tf)
    )
    problems = (
        large_sparse = (decay_problem(501, spdiagm(0 => ones(501))), 5),
        large_dense = (decay_problem(501, ones(501, 501)), 6),
        medium_dense = (decay_problem(100, nothing), 5),
    )
    entry_points = (
        "solve(prob)" => (),
        "DefaultODEAlgorithm" => (DefaultODEAlgorithm(; stiffalgfirst = true, autodiff = AutoFiniteDiff()),),
        "DefaultImplicitODEAlgorithm" => (DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff()),),
    )
    for (name, args) in entry_points, source in keys(problems)
        source_alg = solve(problems[source][1], args...; tol...).alg
        for target in keys(problems)
            @testset "$name, $source then $target" begin
                prob, slot = problems[target]
                integrator = init(prob, source_alg; tol...)
                @test (integrator.alg.algs[5].linsolve isa SupernodalLUFactorization) ==
                    (target == :large_sparse)
                sol = solve!(integrator)
                @test sol.retcode == ReturnCode.Success
                @test sol.t[end] == tf
                @test all(==(slot), sol.alg_choice)
                @test maximum(abs, sol.u[end] .- exp(-1)) < 1.0e-6
                resolved = solve(prob, source_alg; tol...)
                @test resolved.u[end] == sol.u[end]
            end
        end
    end

    sparse_prob = problems.large_sparse[1]
    for linsolve in (nothing, LUFactorization())
        alg = DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff(), linsolve)
        reused = init(sparse_prob, solve(sparse_prob, alg; tol...).alg; tol...)
        @test all(member -> member.linsolve === linsolve, reused.alg.algs[3:end])
    end
end

@testset "Explicit automatic linear solver for large FBDF" begin
    n = 501
    tf = 0.04
    decay!(du, u, p, t) = (@. du = -50 * u; nothing)
    function jac!(J, u, p, t)
        fill!(J, 0)
        for i in axes(J, 1)
            J[i, i] = -50
        end
        return nothing
    end
    f = ODEFunction(decay!; jac = jac!, mass_matrix = 2I)
    sparse_f = ODEFunction(decay!; jac = jac!, mass_matrix = 2I, jac_prototype = spdiagm(0 => ones(n)))
    sparse_prob = ODEProblem(sparse_f, ones(n), (0.0, tf))
    for (constructor, options) in (
            (DefaultODEAlgorithm, (; stiffalgfirst = true)),
            (DefaultImplicitODEAlgorithm, (;)),
        )
        @testset "$constructor" begin
            alg = constructor(; options..., autodiff = AutoFiniteDiff(), linsolve = nothing)
            prepared = prepare_alg(alg, sparse_prob.u0, sparse_prob.p, sparse_prob)
            @test all(member -> member.linsolve === nothing, prepared.algs[3:end])
            function endpoint(a)
                prob = ODEProblem(f, fill(a, n), (0.0, tf))
                sol = solve(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
                @test sol.retcode == ReturnCode.Success
                @test sol.t[end] == tf
                return sol.u[end][1]
            end
            @test abs(derivative(endpoint, 1.0) - exp(-1)) < 1.0e-6
        end
    end
end

@testset "Default stiff Jacobian storage" begin
    for n in (500, 501)
        rates = collect(range(1.0, 1000.0; length = n))
        decay!(du, u, p, t) = (@. du = -p * u)
        prototypes = (
            (sparse(Diagonal(ones(n))), 5),
            (ones(n, n), n > 500 ? 6 : 5),
            (nothing, n > 500 ? 6 : 5),
        )
        if n > 500
            prototypes = (
                prototypes...,
                (Diagonal(ones(n)), 6),
                (Bidiagonal(ones(n), ones(n - 1), :U), 6),
                (Tridiagonal(ones(n - 1), ones(n), ones(n - 1)), 6),
                (Symmetric(sparse(Diagonal(ones(n)))), 6),
            )
        end
        for (jac_prototype, slot) in prototypes
            @testset "n=$n, $(typeof(jac_prototype))" begin
                prob = ODEProblem(
                    ODEFunction(decay!; jac_prototype), ones(n), (0.0, 0.01), rates
                )
                sol = solve(
                    prob, DefaultImplicitODEAlgorithm(); abstol = 1.0e-9, reltol = 1.0e-7
                )
                @test successful_retcode(sol)
                @test all(==(slot), sol.alg_choice)
                @test maximum(abs, sol.u[end] .- exp.(-rates .* 0.01)) < 1.0e-5
            end
        end
    end

    n = 501
    rates = collect(range(1.0, 1000.0; length = n))
    decay_mass!(du, u, p, t) = (@. du = -p * u)
    prob = ODEProblem(
        ODEFunction(decay_mass!; jac_prototype = sparse(Diagonal(ones(n))), mass_matrix = 2I),
        ones(n), (0.0, 0.01), rates
    )
    integrator = init(prob; abstol = 1.0e-9, reltol = 1.0e-7)
    @test integrator.alg.algs[5].linsolve isa SupernodalLUFactorization
    sol = solve!(integrator)
    @test successful_retcode(sol)
    @test sol.t[end] == 0.01
    @test all(==(5), sol.alg_choice)
    @test maximum(abs, sol.u[end] .- exp.(-rates .* 0.01 ./ 2)) < 1.0e-5
end

@testset "Large sparse Jacobian with separated time scales" begin
    n = 501
    function rhs!(du, u, rate, t)
        @. du = -rate * u
        du[end] = 1 + t - u[end]
        return nothing
    end
    function jac!(J, u, rate, t)
        fill!(nonzeros(J), -rate)
        nonzeros(J)[end] = -1
        return nothing
    end
    f = ODEFunction(rhs!; jac = jac!, jac_prototype = spdiagm(0 => ones(n)))
    prob = ODEProblem(f, zeros(n), (0.0, 1.0), 1.0e10)
    linsolve = init(prob, DefaultImplicitODEAlgorithm()).alg.algs[5].linsolve
    @test linsolve isa SupernodalLUFactorization
    @test linsolve.reuse_symbolic == (pkgversion(LinearSolve) >= v"5.17.6")
    for options in ((adaptive = false, dt = 0.25), (adaptive = true, maxiters = 30))
        @testset "adaptive = $(options.adaptive)" begin
            sol = solve(
                prob, DefaultImplicitODEAlgorithm();
                options..., reltol = 1.0e-7, abstol = 1.0e-9
            )
            endpoint_error = maximum(abs, sol.u[end] .- [zeros(n - 1); 1.0])
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == 1.0
            @test endpoint_error < 1.0e-7
        end
    end
end

@testset "Globally coupled sparse Jacobian uses matrix-free FBDF" begin
    n = 2000
    tf = 0.04
    function coupled!(du, u, p, t)
        du .= -50 .* u
        du[1] += 25 * sum(u) / length(u)
        return nothing
    end
    jac_prototype = spdiagm(0 => ones(n))
    jac_prototype[1, :] .= 1
    prob = ODEProblem(
        ODEFunction(coupled!; jac_prototype, mass_matrix = 2I), ones(n), (0.0, tf)
    )
    integrator = init(prob, DefaultImplicitODEAlgorithm(); reltol = 1.0e-7, abstol = 1.0e-9)
    @test integrator.alg.algs[5].linsolve === nothing
    @test integrator.alg.algs[6].linsolve isa typeof(KrylovJL_GMRES())
    sol = solve!(integrator)
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == tf
    @test all(==(6), sol.alg_choice)
    decay = exp(-25 * tf)
    mean_exact = exp((-25 + 12.5 / n) * tf)
    exact = fill(decay, n)
    exact[1] = decay * (1 + n * (mean_exact / decay - 1))
    @test maximum(abs, sol.u[end] .- exact) < 2.0e-7
    @test sol.stats.nf < n
end

@testset "Large CSC with mixed factorization and state types" begin
    n = 501
    tf = 0.004
    decay!(du, u, p, t) = (@. du = -500u; nothing)
    zero!(du, u, p, t) = (fill!(du, 0); nothing)
    jac_prototype = spdiagm(0 => ones(Float32, n))
    f = SplitFunction(decay!, zero!; jac_prototype, mass_matrix = 2I)
    prob = SplitODEProblem(f, ones(n), (0.0, tf))
    sol = solve(prob; abstol = 1.0e-9, reltol = 1.0e-7)
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == tf
    @test sol.stats.njacs == 0
    @test maximum(abs, sol.u[end] .- exp(-1)) < 1.0e-6
end

@testset "Precomputed coloring of a sparse Jacobian" begin
    n = 501
    tf = 0.004
    cols = [2:n; 1]
    function cyclic!(du, u, p, t)
        for i in eachindex(u)
            du[i] = -500 * u[p[i]]
        end
        return nothing
    end
    alg = DefaultImplicitODEAlgorithm()
    for mass_matrix in (I, 2I)
        reference = exp(-500 * tf / mass_matrix.λ)
        @testset "mass_matrix = $(Int(mass_matrix.λ))I" begin
            for (colorvec, stiff_slot) in ((ones(Int, n), 6), (nothing, 5))
                for (algs, slot) in (((alg,), stiff_slot), ((), mass_matrix == I ? 2 : stiff_slot))
                    @testset "precomputed coloring = $(colorvec !== nothing), implicit default = $(!isempty(algs))" begin
                        jac_prototype = sparse(1:n, cols, ones(n))
                        f = ODEFunction(cyclic!; jac_prototype, mass_matrix, colorvec)
                        prob = ODEProblem(f, ones(n), (0.0, tf), cols)
                        sol = solve(prob, algs...; abstol = 1.0e-9, reltol = 1.0e-7)
                        @test sol.retcode == ReturnCode.Success
                        @test sol.t[end] == tf
                        @test maximum(abs, sol.u[end] .- reference) < 1.0e-6
                        @test unique(sol.alg_choice) == [slot]
                        @test (slot == 5 ? sol.stats.njacs > 0 : sol.stats.njacs == 0)
                    end
                end
            end
        end
    end
    @testset "Precomputed coloring supplied through AutoSparse" begin
        for constructor in (DefaultODEAlgorithm, DefaultImplicitODEAlgorithm)
            jac_prototype = sparse(1:n, cols, ones(n))
            autodiff = AutoSparse(
                AutoFiniteDiff();
                sparsity_detector = KnownJacobianSparsityDetector(copy(jac_prototype)),
                coloring_algorithm = ConstantColoringAlgorithm(copy(jac_prototype), ones(Int, n))
            )
            f = ODEFunction(cyclic!; jac_prototype, mass_matrix = 2I)
            prob = ODEProblem(f, ones(n), (0.0, tf), cols)
            sol = solve(prob, constructor(; autodiff); abstol = 1.0e-9, reltol = 1.0e-7)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test sol.stats.njacs == 0
            @test maximum(abs, sol.u[end] .- exp(-1)) < 1.0e-6
        end
    end
end

@testset "Matrix-free FBDF with a sparse Jacobian prototype" begin
    n = 501
    tf = 0.002
    decay!(du, u, p, t) = (@. du = -500u; nothing)
    function decay_jac!(J, u, p, t)
        fill!(nonzeros(J), -500)
        return nothing
    end
    jac_prototype = spdiagm(0 => ones(n))
    algs = (
        DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff(), concrete_jac = false),
        DefaultODEAlgorithm(; stiffalgfirst = true, autodiff = AutoFiniteDiff(), concrete_jac = false),
    )
    for jac in (nothing, decay_jac!)
        prob = ODEProblem(ODEFunction(decay!; jac, jac_prototype), ones(n), (0.0, tf))
        for (constructor, alg) in zip((DefaultImplicitODEAlgorithm, DefaultODEAlgorithm), algs)
            @testset "$constructor with Jacobian callback $(jac !== nothing)" begin
                sol = solve(prob, alg; abstol = 1.0e-7, reltol = 1.0e-5)
                @test sol.retcode == ReturnCode.Success
                @test sol.t[end] == tf
                @test maximum(abs, sol.u[end] .- exp(-1)) < 1.0e-5
                @test sol.stats.njacs == 0
            end
        end
    end
end

@testset "Large sparse Jacobian prototype with a supplied JVP" begin
    n = 501
    rhs!(du::Vector{Float64}, u::Vector{Float64}, p, t) = (du .= -60 .* u; nothing)
    jvp!(Jv, v, u, p, t) = (Jv .= -60 .* v; nothing)
    jac!(J, u, p, t) = (fill!(nonzeros(J), -60); nothing)
    for (jac, slot) in ((nothing, 6), (jac!, 5))
        f = ODEFunction{true, SciMLBase.FullSpecialize}(
            rhs!; jvp = jvp!, jac, jac_prototype = spdiagm(0 => ones(n))
        )
        prob = ODEProblem(f, ones(n), (0.0, 0.02))
        for (constructor, alg) in (
                (DefaultODEAlgorithm, DefaultODEAlgorithm(; stiffalgfirst = true)),
                (DefaultImplicitODEAlgorithm, DefaultImplicitODEAlgorithm()),
            )
            @testset "$constructor with Jacobian callback $(jac !== nothing)" begin
                sol = solve(prob, alg; reltol = 1.0e-7, abstol = 1.0e-9)
                @test sol.retcode == ReturnCode.Success
                @test sol.t[end] == 0.02
                @test first(sol.alg_choice) == slot
                @test maximum(abs, sol.u[end] .- exp(-1.2)) < 1.0e-6
            end
        end
    end
end

@testset "Mass matrix and Jacobian storage" begin
    n = 501
    tf = 0.02
    u0 = sinpi.((1:n) ./ (n + 1))
    decay!(du, u, p, t) = (@. du = -500 * u)
    tridiagonal = SymTridiagonal(fill(2.0, n), fill(-0.2, n - 1))
    pentadiagonal = sparse(tridiagonal) + spdiagm(-2 => fill(-0.1, n - 2), 2 => fill(-0.1, n - 2))
    tridiagonal_ref = u0 .* exp(-500 * tf / (2 - 0.4 * cospi(1 / (n + 1))))
    pentadiagonal_ref = exp(-500 * tf * inv(Matrix(pentadiagonal))) * u0
    tridiagonal_jac = Tridiagonal(ones(n - 1), ones(n), ones(n - 1))
    sparse_jac = sparse(tridiagonal_jac)

    for (jac_prototype, mass_matrix, reference, slot) in (
            (Diagonal(ones(n)), tridiagonal, tridiagonal_ref, 6),
            (tridiagonal_jac, pentadiagonal, pentadiagonal_ref, 6),
            (sparse_jac, tridiagonal, tridiagonal_ref, 6),
            (sparse_jac, pentadiagonal, pentadiagonal_ref, 6),
            (sparse_jac, Matrix(tridiagonal), tridiagonal_ref, 6),
        )
        @testset "$(typeof(jac_prototype)) with $(typeof(mass_matrix))" begin
            f = ODEFunction(decay!; jac_prototype, mass_matrix)
            prob = ODEProblem(f, u0, (0.0, tf))
            sol = solve(prob; abstol = 1.0e-10, reltol = 1.0e-8)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test unique(sol.alg_choice) == [slot]
            @test maximum(abs, sol.u[end] .- reference) < 1.0e-7
        end
    end
end

@testset "Explicit linsolve on both large-system paths" begin
    n = 501
    rates = collect(range(1.0, 1000.0; length = n))
    decay!(du, u, p, t) = (@. du = -p * u)
    direct = LUFactorization()
    for (prototype, slot) in (
            (sparse(Diagonal(ones(n))), 5),
            (ones(n, n), 6),
        )
        f = ODEFunction(decay!; jac_prototype = prototype, mass_matrix = 2I)
        prob = ODEProblem(f, ones(n), (0.0, 0.01), rates)
        for linsolve in (direct, KrylovJL_GMRES()), alg in (
                    DefaultODEAlgorithm(; linsolve, stiffalgfirst = true),
                    DefaultImplicitODEAlgorithm(; linsolve),
                )
            integrator = init(prob, alg; abstol = 1.0e-9, reltol = 1.0e-7)
            @test all(member -> member.linsolve === linsolve, integrator.alg.algs[3:end])
            sol = solve!(integrator)
            @test successful_retcode(sol)
            @test all(==(slot), sol.alg_choice)
            @test (sol.stats.njacs > 0) == (linsolve === direct)
            @test maximum(abs, sol.u[end] .- exp.(-rates .* 0.01 ./ 2)) < 1.0e-5
        end
    end
end
