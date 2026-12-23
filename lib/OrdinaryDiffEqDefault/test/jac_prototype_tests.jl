using OrdinaryDiffEqDefault, Test, LinearAlgebra, SparseArrays
using ADTypes: AutoFiniteDiff, AutoSparse, KnownJacobianSparsityDetector
using DiffEqBase: prepare_alg
using ForwardDiff: derivative
using ForwardDiff: ForwardDiff
using LinearSolve: KrylovJL_GMRES, LUFactorization, SupernodalLUFactorization
import LinearSolve
using Random: MersenneTwister
import SciMLBase
using SciMLOperators: MatrixOperator, WOperator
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

@testset "Complex CSC Jacobians: generated vs explicit jac" begin
    n = 600
    tf = 0.04
    function complex_rhs!(du, u, p, t)
        @inbounds for i in eachindex(u)
            l = i > 1 ? u[i - 1] : zero(eltype(u))
            r = i < length(u) ? u[i + 1] : zero(eltype(u))
            du[i] = (-50.0 + 10.0im) * u[i] + 5.0im * (l + r)
        end
        return nothing
    end
    function complex_jac!(J, u, p, t)
        @inbounds for j in axes(J, 2), k in nzrange(J, j)
            i = rowvals(J)[k]
            nonzeros(J)[k] = i == j ? (-50.0 + 10.0im) : 5.0im
        end
        return nothing
    end
    u0 = ComplexF64[sinpi(i / (n + 1)) for i in 1:n]
    λ1 = -50.0 + 10.0im + 10.0im * cospi(1 / (n + 1))
    exact = u0 .* exp(λ1 * tf / 2)
    jp_gen = spdiagm(-1 => ones(ComplexF64, n - 1), 0 => ones(ComplexF64, n), 1 => ones(ComplexF64, n - 1))
    jp_jac = copy(jp_gen)

    # Generated Complex CSC Jacobian stays on matrix-free GMRES (slot 6)
    prob_gen = ODEProblem(
        ODEFunction(complex_rhs!; jac_prototype = jp_gen, mass_matrix = 2I), u0, (0.0, tf)
    )
    for (name, alg) in (
            ("solve(prob)", nothing),
            ("DefaultODEAlgorithm", DefaultODEAlgorithm(; stiffalgfirst = true, autodiff = AutoFiniteDiff())),
            ("DefaultImplicitODEAlgorithm", DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff())),
        )
        @testset "generated: $name" begin
            integ = alg === nothing ?
                init(prob_gen; reltol = 1.0e-7, abstol = 1.0e-9) :
                init(prob_gen, alg; reltol = 1.0e-7, abstol = 1.0e-9)
            @test integ.alg.algs[5].linsolve === nothing
            @test integ.alg.algs[6].linsolve isa typeof(KrylovJL_GMRES())
            sol = solve!(integ)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == tf
            @test all(==(6), sol.alg_choice)
            @test sol.stats.njacs == 0
            @test sol.stats.nf < n
            @test maximum(abs, sol.u[end] .- exact) < 1.0e-5
        end
    end

    # Explicit jac on mid-large Complex CSC keeps sparse LU (Tier 1, slot 5)
    prob_jac = ODEProblem(
        ODEFunction(complex_rhs!; jac = complex_jac!, jac_prototype = jp_jac, mass_matrix = 2I),
        u0, (0.0, tf)
    )
    integ_jac = init(
        prob_jac, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff());
        reltol = 1.0e-7, abstol = 1.0e-9
    )
    @test integ_jac.alg.algs[5].linsolve isa SupernodalLUFactorization
    sol_jac = solve!(integ_jac)
    @test sol_jac.retcode == ReturnCode.Success
    @test sol_jac.t[end] == tf
    @test all(==(5), sol_jac.alg_choice)
    @test sol_jac.stats.njacs > 0
    @test maximum(abs, sol_jac.u[end] .- exact) < 1.0e-5

    # Explicit jac on Tier 2 Complex CSC (3D 10^3) selects ILU(0)-GMRES (slot 5)
    N = 10
    n3 = N^3
    dx = 1.0 / (N + 1)
    I1 = spdiagm(-1 => ones(ComplexF64, N - 1), 0 => fill(-2.0 + 0.0im, N), 1 => ones(ComplexF64, N - 1))
    In = sparse(ComplexF64(1) * I, N, N)
    L3 = kron(In, kron(In, I1)) + kron(In, kron(I1, In)) + kron(I1, kron(In, In))
    A3 = (-50.0 + 10.0im) * sparse(ComplexF64(1) * I, n3, n3) + 2.0im * L3
    rhs3!(du, u, p, t) = (mul!(du, A3, u); nothing)
    jac3!(J, u, p, t) = (copyto!(nonzeros(J), nonzeros(A3)); nothing)
    u0_3 = vec(ComplexF64[sinpi(i * dx) * sinpi(j * dx) * sinpi(k * dx) for i in 1:N, j in 1:N, k in 1:N])
    λ3 = -50.0 + 10.0im + 2.0im * (-12.0 * sinpi(dx / 2)^2)
    tf3 = 0.04
    exact3 = u0_3 .* exp(λ3 * tf3 / 2)
    prob3 = ODEProblem(
        ODEFunction(rhs3!; jac = jac3!, jac_prototype = copy(A3), mass_matrix = 2I),
        u0_3, (0.0, tf3)
    )
    integ3 = init(
        prob3, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff());
        reltol = 1.0e-7, abstol = 1.0e-9
    )
    @test integ3.alg.algs[5].linsolve isa LinearSolve.KrylovJL
    @test integ3.alg.algs[5].linsolve.precs isa OrdinaryDiffEqDefault.ILU0Precs{ComplexF64, Int}
    @test integ3.alg.algs[5].concrete_jac === true
    sol3 = solve!(integ3)
    @test sol3.retcode == ReturnCode.Success
    @test sol3.t[end] == tf3
    @test all(==(5), sol3.alg_choice)
    @test sol3.stats.njacs > 0
    @test maximum(abs, sol3.u[end] .- exact3) < 1.0e-5
end

@testset "Higher-tier ILU(0)-GMRES selection, opt-outs, and reuse" begin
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

    # Size cutoff: n = 5001 diagonal CSC ODE selects ILU(0)-GMRES
    @testset "Size cutoff n=5001" begin
        n = 5001
        tf = 0.04
        decay!(du, u, p, t) = (@. du = -50.0 * u; nothing)
        prob = ODEProblem(
            ODEFunction(decay!; jac_prototype = spdiagm(0 => ones(n)), mass_matrix = 2I),
            ones(n), (0.0, tf)
        )
        integ = init(
            prob, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff());
            reltol = 1.0e-7, abstol = 1.0e-9
        )
        @test integ.alg.algs[5].linsolve isa LinearSolve.KrylovJL
        @test integ.alg.algs[5].linsolve.precs isa OrdinaryDiffEqDefault.ILU0Precs{Float64, Int}
        @test integ.alg.algs[5].concrete_jac === true
        sol = solve!(integ)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == tf
        @test all(==(5), sol.alg_choice)
        @test sol.stats.njacs > 0
        @test maximum(abs, sol.u[end] .- exp(-1)) < 1.0e-6
    end

    # Fill-in cutoff: 3D 10^3 heat (n=1000, avg_nnz=6.4, profile_area=100_000) selects ILU(0)-GMRES
    @testset "Fill-in cutoff 3D 10^3 heat" begin
        prob, exact = make_heat3d_prob(10)
        integ = init(
            prob, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff());
            reltol = 1.0e-7, abstol = 1.0e-9
        )
        @test integ.alg.algs[5].linsolve isa LinearSolve.KrylovJL
        @test integ.alg.algs[5].linsolve.precs isa OrdinaryDiffEqDefault.ILU0Precs{Float64, Int}
        @test integ.alg.algs[5].concrete_jac === true
        sol = solve!(integ)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 0.05
        @test all(==(5), sol.alg_choice)
        @test sol.stats.njacs > 0
        @test maximum(abs, sol.u[end] .- exact) < 1.0e-5
    end

    # Lower fill-in mid-large: 2D 25x25 (n=625, profile_area=15_625) stays on SupernodalLU
    @testset "Mid-large 2D 25x25 stays on SupernodalLU" begin
        N = 25
        I1 = spdiagm(-1 => ones(N - 1), 0 => fill(-2.0, N), 1 => ones(N - 1))
        In = sparse(I, N, N)
        jp = kron(In, I1) + kron(I1, In)
        rhs2d!(du, u, p, t) = (@. du = -10.0 * u; nothing)
        prob = ODEProblem(ODEFunction(rhs2d!; jac_prototype = jp), ones(N * N), (0.0, 0.05))
        integ = init(
            prob, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff());
            reltol = 1.0e-7, abstol = 1.0e-9
        )
        @test integ.alg.algs[5].linsolve isa SupernodalLUFactorization
    end

    # All opt-outs on a Tier-2-qualifying 3D 10^3 problem
    @testset "Tier 2 opt-outs" begin
        prob, _ = make_heat3d_prob(10)
        jp_base = copy(prob.f.jac_prototype)
        f_base = prob.f.f
        n = length(prob.u0)

        # concrete_jac = false
        alg_no_cj = DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff(), concrete_jac = false)
        integ = init(prob, alg_no_cj; reltol = 1.0e-6, abstol = 1.0e-8)
        @test integ.alg.algs[5].linsolve === nothing
        @test all(==(6), solve!(integ).alg_choice)

        # jvp without jac
        jvp!(Jv, v, u, p, t) = (mul!(Jv, jp_base, v); nothing)
        prob_jvp = ODEProblem(
            ODEFunction{true, SciMLBase.FullSpecialize}(f_base; jvp = jvp!, jac_prototype = copy(jp_base)),
            copy(prob.u0), prob.tspan
        )
        integ_jvp = init(prob_jvp, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff()))
        @test integ_jvp.alg.algs[5].linsolve === nothing
        @test first(solve!(integ_jvp).alg_choice) == 6

        # supplied colorvec
        prob_cv = ODEProblem(
            ODEFunction(f_base; jac_prototype = copy(jp_base), colorvec = collect(1:n)),
            copy(prob.u0), prob.tspan
        )
        integ_cv = init(prob_cv, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff()))
        @test integ_cv.alg.algs[5].linsolve === nothing
        @test first(solve!(integ_cv).alg_choice) == 6

        # explicit AutoSparse
        as_ad = AutoSparse(
            AutoFiniteDiff();
            sparsity_detector = KnownJacobianSparsityDetector(copy(jp_base)),
            coloring_algorithm = ConstantColoringAlgorithm(copy(jp_base), collect(1:n))
        )
        integ_as = init(prob, DefaultImplicitODEAlgorithm(; autodiff = as_ad))
        @test first(solve!(integ_as).alg_choice) == 6

        # MatrixOperator RHS
        prob_lin = ODEProblem(
            ODEFunction(MatrixOperator(-50.0 * spdiagm(0 => ones(n))); jac_prototype = copy(jp_base), mass_matrix = 2I),
            ones(n), (0.0, 0.04)
        )
        integ_lin = init(prob_lin, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff()))
        @test integ_lin.alg.algs[5].linsolve === nothing
        @test all(==(6), solve!(integ_lin).alg_choice)

        # non-UniformScaling mass matrix
        prob_mm = ODEProblem(
            ODEFunction(f_base; jac_prototype = copy(jp_base), mass_matrix = Diagonal(fill(2.0, n))),
            copy(prob.u0), prob.tspan
        )
        integ_mm = init(prob_mm, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff()))
        @test all(==(6), solve!(integ_mm).alg_choice)

        # linsolve = nothing
        prep_nothing = prepare_alg(
            DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff(), linsolve = nothing),
            prob.u0, prob.p, prob
        )
        @test prep_nothing.algs[5].linsolve === nothing

        # explicit linsolve
        explicit_lu = LUFactorization()
        prep_lu = prepare_alg(
            DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff(), linsolve = explicit_lu),
            prob.u0, prob.p, prob
        )
        @test all(member -> member.linsolve === explicit_lu, prep_lu.algs[3:end])

        # fully coupled row
        jp_coupled = copy(jp_base)
        jp_coupled[1, :] .= 1.0
        prob_coupled = ODEProblem(
            ODEFunction(f_base; jac_prototype = jp_coupled), copy(prob.u0), prob.tspan
        )
        integ_coupled = init(prob_coupled, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff()))
        @test integ_coupled.alg.algs[5].linsolve === nothing
        @test all(==(6), solve!(integ_coupled).alg_choice)
    end

    # ForwardDiff.Dual state falls through Tier 2 to SupernodalLU (Tier 1)
    @testset "ForwardDiff.Dual falls through to Tier 1" begin
        prob, _ = make_heat3d_prob(10; tf = 0.01)
        jp = copy(prob.f.jac_prototype)
        decay!(du, u, p, t) = (@. du = -10.0 * u; nothing)
        jac!(J, u, p, t) = (
            fill!(nonzeros(J), 0.0); @inbounds for j in axes(J, 2)
                J[j, j] = -10.0
            end; nothing
        )
        f_dual = ODEFunction(decay!; jac = jac!, jac_prototype = jp)
        alg = DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff())
        u_dual = fill(ForwardDiff.Dual(1.0, 1.0), length(prob.u0))
        prob_dual = ODEProblem(f_dual, u_dual, (0.0, 0.05))
        prep = prepare_alg(alg, u_dual, prob_dual.p, prob_dual)
        @test prep.algs[5].linsolve isa SupernodalLUFactorization
        d = derivative(
            a -> solve(ODEProblem(f_dual, fill(a, length(prob.u0)), (0.0, 0.05)), alg; reltol = 1.0e-7, abstol = 1.0e-9).u[end][1],
            1.0
        )
        @test abs(d - exp(-0.5)) < 1.0e-6
    end

    # sol.alg reuse across Tier 2, Tier 1, dense, and small problems + fresh precs per prepare_alg
    @testset "sol.alg reuse and reinit! on Tier 2" begin
        prob_t2, exact_t2 = make_heat3d_prob(10)
        tol = (; reltol = 1.0e-7, abstol = 1.0e-9)
        sol_t2 = solve(prob_t2, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff()); tol...)
        @test all(==(5), sol_t2.alg_choice)
        reused_alg = sol_t2.alg

        integ_a = init(prob_t2, reused_alg; tol...)
        integ_b = init(prob_t2, reused_alg; tol...)
        @test integ_a.alg.algs[5].linsolve.precs isa OrdinaryDiffEqDefault.ILU0Precs{Float64, Int}
        @test integ_b.alg.algs[5].linsolve.precs isa OrdinaryDiffEqDefault.ILU0Precs{Float64, Int}
        @test integ_a.alg.algs[5].linsolve.precs !== integ_b.alg.algs[5].linsolve.precs

        # reinit! matches fresh solve
        solve!(integ_a)
        reinit!(integ_a)
        solve!(integ_a)
        @test integ_a.sol.t == sol_t2.t
        @test integ_a.sol.u == sol_t2.u
        @test integ_a.sol.alg_choice == sol_t2.alg_choice
        @test maximum(abs, integ_a.sol.u[end] .- exact_t2) < 1.0e-5

        # Reuse onto Tier 1, large dense, and small
        decay!(du, u, p, t) = (@. du = -50.0 * u; nothing)
        prob_t1 = ODEProblem(
            ODEFunction(decay!; jac_prototype = spdiagm(0 => ones(501)), mass_matrix = 2I),
            ones(501), (0.0, 0.04)
        )
        prob_dense = ODEProblem(
            ODEFunction(decay!; jac_prototype = ones(501, 501), mass_matrix = 2I),
            ones(501), (0.0, 0.04)
        )
        prob_small = ODEProblem(ODEFunction(decay!; mass_matrix = 2I), ones(100), (0.0, 0.04))

        integ_t1 = init(prob_t1, reused_alg; tol...)
        @test integ_t1.alg.algs[5].linsolve isa SupernodalLUFactorization
        @test all(==(5), solve!(integ_t1).alg_choice)

        integ_dense = init(prob_dense, reused_alg; tol...)
        @test integ_dense.alg.algs[5].linsolve === nothing
        @test all(==(6), solve!(integ_dense).alg_choice)

        integ_small = init(prob_small, reused_alg; tol...)
        @test integ_small.alg.algs[5].linsolve === nothing
        @test all(==(5), solve!(integ_small).alg_choice)
    end
end

@testset "ILU0Preconditioner and ILU0Precs safety" begin
    function check_ilu0_pattern(A, P)
        n = size(A, 1)
        L = Matrix{eltype(P)}(I, n, n)
        U = zeros(eltype(P), n, n)
        for j in 1:n, p in P.colptr[j]:(P.colptr[j + 1] - 1)
            r = Int(P.rowval[p])
            if r > j
                L[r, j] = P.nzval[p]
            else
                U[r, j] = P.nzval[p]
            end
        end
        LUmat = L * U
        maxerr = 0.0
        for j in 1:n, p in nzrange(A, j)
            r = Int(rowvals(A)[p])
            maxerr = max(maxerr, abs(LUmat[r, j] - nonzeros(A)[p]))
        end
        return maxerr, LUmat
    end

    # Pattern exactness and ldiv! accuracy (Float64, ComplexF64, Int32 indices, aliased ldiv!)
    rng = MersenneTwister(42)
    A = sprand(rng, 25, 25, 0.25) + 6.0 * I
    precs = OrdinaryDiffEqDefault.ILU0Precs{Float64, Int}()
    P, Pr = precs(A, nothing)
    @test P.valid
    @test Pr === I
    maxerr, LUmat = check_ilu0_pattern(A, P)
    @test maxerr < 1.0e-12
    b = randn(rng, 25)
    y = similar(b)
    ldiv!(y, P, b)
    @test maximum(abs, LUmat * y - b) < 1.0e-12
    x = copy(b)
    ldiv!(x, P, x)
    @test x == y

    # ComplexF64 and Int32 indices
    Ac = sprand(rng, ComplexF64, 20, 20, 0.25) + (6.0 + 1.0im) * I
    precs_c = OrdinaryDiffEqDefault.ILU0Precs{ComplexF64, Int}()
    Pc, _ = precs_c(Ac, nothing)
    @test Pc.valid
    maxerr_c, LUmat_c = check_ilu0_pattern(Ac, Pc)
    @test maxerr_c < 1.0e-12
    bc = randn(rng, ComplexF64, 20)
    yc = similar(bc)
    ldiv!(yc, Pc, bc)
    @test maximum(abs, LUmat_c * yc - bc) < 1.0e-12

    A32 = SparseMatrixCSC{Float64, Int32}(A)
    precs32 = OrdinaryDiffEqDefault.ILU0Precs{Float64, Int32}()
    P32, _ = precs32(A32, nothing)
    @test P32.valid
    maxerr32, _ = check_ilu0_pattern(A32, P32)
    @test maxerr32 < 1.0e-12

    # Zero-allocation reuse on unchanged pattern: direct CSC, WOperator full diag, WOperator missing diag + shift
    precs(A, nothing)
    alloc_csc = @allocated precs(A, nothing)
    @test alloc_csc == 0

    W_full = WOperator{true}(2I, 0.5, copy(A), zeros(25))
    precs_wf = OrdinaryDiffEqDefault.ILU0Precs{Float64, Int}()
    Pwf, _ = precs_wf(W_full, nothing)
    @test Pwf.valid
    precs_wf(W_full, nothing)
    @test (@allocated precs_wf(W_full, nothing)) == 0
    W_full_mat = copy(A) - (2.0 / 0.5) * I
    @test first(check_ilu0_pattern(W_full_mat, Pwf)) < 1.0e-12

    J_nodiag = spdiagm(-1 => ones(24), 1 => ones(24))
    W_nodiag = WOperator{true}(2I, 0.25, J_nodiag, zeros(25))
    precs_wn = OrdinaryDiffEqDefault.ILU0Precs{Float64, Int}()
    Pwn, _ = precs_wn(W_nodiag, nothing)
    @test Pwn.valid
    precs_wn(W_nodiag, nothing)
    @test (@allocated precs_wn(W_nodiag, nothing)) == 0
    W_nodiag_mat = J_nodiag - (2.0 / 0.25) * I
    @test first(check_ilu0_pattern(W_nodiag_mat, Pwn)) < 1.0e-12

    # Missing diagonal entry -> identity fallback (same concrete Pl type)
    P_miss, _ = precs_wn(J_nodiag, nothing)
    @test typeof(P_miss) === typeof(Pwn)
    @test !P_miss.valid
    v = collect(1.0:25.0)
    out = zeros(25)
    ldiv!(out, P_miss, v)
    @test out == v

    # Explicit zero diagonal entry -> identity fallback
    A_zero = sparse([1, 2, 1, 2], [1, 1, 2, 2], [0.0, 1.0, 1.0, 1.0], 2, 2)
    precs_fb = OrdinaryDiffEqDefault.ILU0Precs{Float64, Int}()
    P_zero, _ = precs_fb(A_zero, nothing)
    @test !P_zero.valid
    out2 = zeros(2)
    ldiv!(out2, P_zero, [3.0, 4.0])
    @test out2 == [3.0, 4.0]

    # Cancellation-induced zero pivot: U[2, 2] == 0
    A_cancel = sparse([1, 2, 1, 2, 3, 2, 3], [1, 1, 2, 2, 2, 3, 3], [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0], 3, 3)
    P_cancel, _ = precs_fb(A_cancel, nothing)
    @test typeof(P_cancel) === typeof(P_zero)
    @test !P_cancel.valid
    out3 = zeros(3)
    ldiv!(out3, P_cancel, [1.0, 2.0, 3.0])
    @test out3 == [1.0, 2.0, 3.0]

    # Subsequent valid matrix on same ILU0Precs succeeds (verifies row_to_pos cleanup)
    A_ok = sparse(Diagonal([2.0, 3.0, 4.0]))
    P_ok, _ = precs_fb(A_ok, nothing)
    @test P_ok.valid
    ldiv!(out3, P_ok, [2.0, 6.0, 12.0])
    @test out3 ≈ [1.0, 2.0, 3.0]

    # Non-finite entry / overflow pivot -> identity fallback
    A_inf = sparse([1, 2, 3], [1, 2, 3], [1.0, Inf, 1.0], 3, 3)
    P_inf, _ = precs_fb(A_inf, nothing)
    @test !P_inf.valid
    ldiv!(out3, P_inf, [5.0, 6.0, 7.0])
    @test out3 == [5.0, 6.0, 7.0]

    A_nan = sparse([1, 2, 3], [1, 2, 3], [1.0, NaN, 1.0], 3, 3)
    P_nan, _ = precs_fb(A_nan, nothing)
    @test !P_nan.valid
    ldiv!(out3, P_nan, [5.0, 6.0, 7.0])
    @test out3 == [5.0, 6.0, 7.0]

    # Non-finite gamma = 0.0 in WOperator -> identity fallback
    W_bad = WOperator{true}(I, 0.0, copy(A_ok), zeros(3))
    P_bad, _ = precs_fb(W_bad, nothing)
    @test !P_bad.valid
    ldiv!(out3, P_bad, [5.0, 6.0, 7.0])
    @test out3 == [5.0, 6.0, 7.0]

    # End-to-end Tier 2 ODE solve where W has zero diagonal entries but is nonsingular
    # via 2x2 off-diagonal coupling: J_block = [10 10; 10 10], dt = 0.1, Backward Euler (max_order=Val(1))
    # => W_block = J_block - 10I = [0 10; 10 0], exact step u1 = [-u0[2]; -u0[1]]
    n_bd = 5002
    rows_bd = Int[]
    cols_bd = Int[]
    vals_bd = Float64[]
    for b in 1:2:n_bd
        for r in b:(b + 1), c in b:(b + 1)
            push!(rows_bd, r)
            push!(cols_bd, c)
            push!(vals_bd, 10.0)
        end
    end
    A_bd = sparse(rows_bd, cols_bd, vals_bd, n_bd, n_bd)
    rhs_bd!(du, u, p, t) = (mul!(du, A_bd, u); nothing)
    jac_bd!(J, u, p, t) = (copyto!(nonzeros(J), nonzeros(A_bd)); nothing)
    u0_bd = Float64[isodd(i) ? 1.0 : 2.0 for i in 1:n_bd]
    prob_bd = ODEProblem(
        ODEFunction(rhs_bd!; jac = jac_bd!, jac_prototype = copy(A_bd)), u0_bd, (0.0, 0.1)
    )
    integ_bd = init(
        prob_bd, DefaultImplicitODEAlgorithm(; autodiff = AutoFiniteDiff());
        adaptive = false, dt = 0.1, reltol = 1.0e-8, abstol = 1.0e-10
    )
    @test integ_bd.alg.algs[5].linsolve isa LinearSolve.KrylovJL
    @test integ_bd.alg.algs[5].linsolve.precs isa OrdinaryDiffEqDefault.ILU0Precs{Float64, Int}
    sol_bd = solve!(integ_bd)
    @test sol_bd.retcode == ReturnCode.Success
    @test all(isfinite, sol_bd.u[end])
    @test all(==(5), sol_bd.alg_choice)
    expected_bd = Float64[isodd(i) ? -2.0 : -1.0 for i in 1:n_bd]
    @test maximum(abs, sol_bd.u[end] .- expected_bd) < 1.0e-7
end
