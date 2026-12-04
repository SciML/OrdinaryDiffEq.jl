using OrdinaryDiffEqSDIRK, Test, SparseArrays, LinearAlgebra
using OrdinaryDiffEqBDF: FBDF
import OrdinaryDiffEqDefault
using OrdinaryDiffEqTsit5: AutoTsit5
using OrdinaryDiffEqCore: CompositeAlgorithm
using ForwardDiff, ReverseDiff
using ArrayInterface: aos_to_soa
using DiffEqBase: SensitivityADPassThrough

f_oop(u, p, t) = -1000 * u
prob = ODEProblem(f_oop, 1.0, (0.0, 1.0))

sol = solve(prob, TRBDF2(); adaptive = true)
@test sol.retcode == ReturnCode.Success
@test sol.t[end] == 1.0
@test abs(sol.u[end]) < 1.0e-6
@test 0 < sol.stats.njacs < sol.stats.nw

using StaticArrays
f_oop_sa(u, p, t) = SA[-1000.0 * u[1], -500.0 * u[2]]
prob_sa = ODEProblem(f_oop_sa, SA[1.0, 1.0], (0.0, 1.0))

sol_sa = solve(prob_sa, TRBDF2(); adaptive = true)
@test sol_sa.retcode == ReturnCode.Success
@test sol_sa.t[end] == 1.0
@test 0 < sol_sa.stats.njacs < sol_sa.stats.nw

function f_iip!(du, u, p, t)
    du[1] = -1000.0 * u[1]
    du[2] = -500.0 * u[2]
    return nothing
end
prob_iip = ODEProblem(f_iip!, [1.0, 1.0], (0.0, 1.0))
sol_iip = solve(prob_iip, TRBDF2(); adaptive = true)
@test 0 < sol_iip.stats.njacs < sol_iip.stats.nw

A = spdiagm(0 => [-1000.0, -1.0])
M = Diagonal([2.0, 1.0])
f_sparse(u, p, t) = A * u
jac_sparse(u, p, t) = copy(A)
prob_sparse = ODEProblem(
    ODEFunction(f_sparse; jac = jac_sparse, jac_prototype = A, mass_matrix = M),
    [1.0, 1.0], (0.0, 1.0)
)
sol_sparse = solve(prob_sparse, TRBDF2(); reltol = 1.0e-7, abstol = 1.0e-9)
@test sol_sparse.retcode == ReturnCode.Success
@test 0 < sol_sparse.stats.njacs < sol_sparse.stats.nw
@test abs(sol_sparse.u[end][2] - exp(-1)) < 5.0e-5

@testset "OOP Jacobian reuse with constant mass matrices" begin
    n = 128
    rates = range(0.5, 1.5; length = n)
    diagonal_mass = Diagonal(collect(range(1.5, 2.5; length = n)))
    tridiagonal_mass = SymTridiagonal(fill(2.0, n), fill(0.25, n - 1))
    dense_mass = Matrix(tridiagonal_mass)
    exact = exp.(-2 .* rates)
    rhs(u, A, t) = A * u
    jac(u, A, t) = copy(A)

    for (name, mass_matrix, alg, sparse_jac) in (
            ("TRBDF2 with diagonal mass", diagonal_mass, TRBDF2(), false),
            ("KenCarp4 with diagonal mass", diagonal_mass, KenCarp4(), false),
            ("FBDF with dense mass", dense_mass, FBDF(), false),
            ("Default with dense mass", dense_mass, nothing, false),
            ("Default with symmetric mass", Symmetric(dense_mass), nothing, false),
            ("Default with tridiagonal mass", tridiagonal_mass, nothing, false),
            ("FBDF with sparse mass", sparse(tridiagonal_mass), FBDF(), true),
            ("TRBDF2 with sparse Jacobian", diagonal_mass, TRBDF2(), true),
        )
        @testset "$name" begin
            A = -(mass_matrix * Diagonal(rates))
            if sparse_jac
                A = sparse(A)
            end
            f = if sparse_jac
                ODEFunction(rhs; mass_matrix, jac, jac_prototype = A)
            else
                ODEFunction(rhs; mass_matrix)
            end
            prob = ODEProblem(f, ones(n), (0.0, 2.0), A)
            opts = (; dt = 1 / 128, dtmax = 1 / 128, reltol = 1.0e-6, abstol = 1.0e-8, save_everystep = false)
            sol = alg === nothing ? OrdinaryDiffEqDefault.solve(prob; opts...) : solve(prob, alg; opts...)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == 2.0
            @test maximum(abs, sol.u[end] - exact) < 1.0e-5
            @test 0 < sol.stats.njacs < sol.stats.naccept / 10
            @test 0 < sol.stats.nw < sol.stats.naccept / 10
        end
    end
end

@testset "OOP Jacobian reuse with triangular and dual sparse masses" begin
    n = 128
    rates = range(0.5, 1.5; length = n)
    diagonal = fill(2.0, n)
    off_diagonal = fill(0.25, n - 1)
    upper = Bidiagonal(diagonal, off_diagonal, :U)
    lower = Bidiagonal(diagonal, off_diagonal, :L)
    opts = (; dt = 1 / 128, dtmax = 1 / 128, reltol = 1.0e-6, abstol = 1.0e-8, save_everystep = false)
    endpoint = exp.(-2 .* rates)

    rhs(u, A, t) = A * u
    jac(u, A, t) = copy(A)
    for mass_matrix in (upper, UpperTriangular(Matrix(upper)), lower, LowerTriangular(Matrix(lower)))
        @testset "$(nameof(typeof(mass_matrix)))" begin
            A = -Matrix(mass_matrix * Diagonal(rates))
            f = ODEFunction(rhs; mass_matrix, jac)
            prob = ODEProblem(f, ones(n), (0.0, 2.0), A)
            sol = OrdinaryDiffEqDefault.solve(prob; opts...)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == 2.0
            @test maximum(abs, sol.u[end] - endpoint) < 1.0e-5
            @test 0 < sol.stats.nw < sol.stats.naccept / 10
        end
    end

    @testset "FBDF sparse mass sensitivity" begin
        mass_matrix = sparse(SymTridiagonal(diagonal, off_diagonal))
        A = -Matrix(mass_matrix * Diagonal(rates))
        forcing = mass_matrix * rates
        sensitivity_rhs(u, p, t) = A * u + p * forcing
        sensitivity_jac(u, p, t) = copy(A)
        f = ODEFunction(sensitivity_rhs; mass_matrix, jac = sensitivity_jac)
        gradient = ForwardDiff.derivative(0.0) do p
            prob = ODEProblem(f, ones(n), (0.0, 2.0), p)
            sol = solve(prob, FBDF(); opts...)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == 2.0
            @test 0 < sol.stats.nw < sol.stats.naccept / 10
            return sum(sol.u[end])
        end
        @test abs(gradient - sum(1 .- endpoint)) < 1.0e-5
    end
end

vdp_oop(u, μ, t) = [μ * ((1 - u[2]^2) * u[1] - u[2]), u[1]]
vdp_iip!(du, u, μ, t) = (du .= vdp_oop(u, μ, t); nothing)
vdp_u0 = [sqrt(3.0), 0.0]
vdp_oop_sol = solve(
    ODEProblem(vdp_oop, vdp_u0, (0.0, 1.0), 1.0e6), ImplicitEuler();
    reltol = 1.0e-6, abstol = 1.0e-8
)
vdp_iip_sol = solve(
    ODEProblem(vdp_iip!, copy(vdp_u0), (0.0, 1.0), 1.0e6), ImplicitEuler();
    reltol = 1.0e-6, abstol = 1.0e-8
)
@test vdp_oop_sol.retcode == vdp_iip_sol.retcode == ReturnCode.Success
@test vdp_oop_sol.stats.njacs == vdp_iip_sol.stats.njacs
@test vdp_oop_sol.stats.nw == vdp_iip_sol.stats.nw
@test vdp_oop_sol.stats.naccept == vdp_iip_sol.stats.naccept
@test vdp_oop_sol.stats.nreject == vdp_iip_sol.stats.nreject

function bertolazzi_rhs(u, p, t)
    f1 = 5 * u[2] * u[3] / (1.0e-2 + (u[2] * u[3])^2) +
        u[2] * u[3] / (1.0e-16 + u[2] * u[3] * (1.0e-8 + u[2] * u[3]))
    f2 = 10 * u[1] * u[3]^2
    f3 = 0.1 * (u[3] - u[2] - 2.5)^2 * u[1] * u[2]
    return SA[2 * f1 - f2 - f3, -f1 + 2 * f2 - f3, -f1 - f2 + 2 * f3]
end

bertolazzi_vec(u, p, t) = Vector(bertolazzi_rhs(SVector{3}(u), p, t))
bertolazzi_iip!(du, u, p, t) = (du .= bertolazzi_rhs(SVector{3}(u), p, t); nothing)

@testset "OOP conservation with Jacobian reuse" begin
    u0 = [0.0, 1.0, 2.0]
    svprob = ODEProblem(bertolazzi_rhs, SVector{3}(u0), (0.0, 1.0))
    vecprob = ODEProblem(bertolazzi_vec, u0, (0.0, 1.0))
    iipprob = ODEProblem(bertolazzi_iip!, copy(u0), (0.0, 1.0))
    for prob in (svprob, vecprob, iipprob)
        sol = solve(prob, TRBDF2(); dt = 1.0e-3)
        @test sol.retcode == ReturnCode.Success
        @test abs(sum(sol.u[end]) - 3.0) < 1.0e-6
    end
    sol = solve(svprob, ImplicitEuler(); dt = 1.0e-3)
    @test sol.retcode == ReturnCode.Success
    @test abs(sum(sol.u[end]) - 3.0) < 1.0e-6
end

@testset "OOP conservation with dual-valued time" begin
    for (f, u0) in ((bertolazzi_rhs, SA[0.0, 1.0, 2.0]), (bertolazzi_vec, [0.0, 1.0, 2.0]))
        mass_derivative = ForwardDiff.derivative(1.0) do endpoint
            prob = ODEProblem(f, u0, (zero(endpoint), endpoint))
            sol = solve(prob, TRBDF2(); dt = 1.0e-3, maxiters = 100000)
            @test sol.retcode == ReturnCode.Success
            @test sol.t[end] == endpoint
            @test abs(sum(sol.u[end]) - 3.0) < 1.0e-6
            return sum(sol.u[end])
        end
        @test abs(mass_derivative) < 1.0e-6
    end
end

@testset "OOP Jacobian reuse with tape-tracked state" begin
    decay(u, p, t) = aos_to_soa([-p[1] * u[1], -p[2] * u[2]])
    p = [1.0, 2.0]
    for alg in (TRBDF2(), KenCarp4())
        grad = ReverseDiff.gradient(p) do p
            prob = ODEProblem{false}(decay, p ./ p, (0.0, 1.0), p)
            sol = solve(
                prob, alg; sensealg = SensitivityADPassThrough(),
                abstol = 1.0e-10, reltol = 1.0e-10
            )
            @test sol.retcode == ReturnCode.Success
            @test 0 < sol.stats.njacs < sol.stats.nw
            return sum(sol.u[end])
        end
        @test grad ≈ -exp.(-p) rtol = 1.0e-5
    end
end

@testset "OOP conservation through algorithm wrappers" begin
    u0 = [0.0, 1.0, 2.0]
    wrapped_algs = (
        CompositeAlgorithm((TRBDF2(), TRBDF2()), i -> 1),
        AutoTsit5(TRBDF2(); stiffalgfirst = true, maxnonstiffstep = typemax(Int)),
    )
    for prob in (
                ODEProblem(bertolazzi_rhs, SVector{3}(u0), (0.0, 1.0)),
                ODEProblem(bertolazzi_vec, u0, (0.0, 1.0)),
            ), alg in wrapped_algs
        sol = solve(prob, alg; dt = 1.0e-3)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test abs(sum(sol.u[end]) - 3.0) < 1.0e-6
    end
end

function long_rober!(du, u, p, t)
    du[1] = -0.04u[1] + 1.0e4u[2] * u[3]
    du[2] = 0.04u[1] - 1.0e4u[2] * u[3] - 3.0e7u[2]^2
    du[3] = 3.0e7u[2]^2
    return nothing
end

@testset "in-place long-horizon Jacobian reuse" begin
    prob = ODEProblem(long_rober!, [1.0, 0.0, 0.0], (0.0, 1.0e11))
    for alg in (TRBDF2(), KenCarp4())
        sol = solve(prob, alg; reltol = 1.0e-6, abstol = 1.0e-10)
        @test sol.retcode == ReturnCode.Success
        @test 0 < sol.stats.njacs <= 20
    end
end

@testset "out-of-place long-horizon Jacobian reuse" begin
    f(u, p, t) = (du = similar(u); long_rober!(du, u, p, t); du)
    prob = ODEProblem(f, [1.0, 0.0, 0.0], (0.0, 1.0e11))
    for alg in (TRBDF2(), KenCarp4())
        sol = solve(prob, alg; reltol = 1.0e-6, abstol = 1.0e-10)
        @test sol.retcode == ReturnCode.Success
        @test 0 < sol.stats.njacs < 100
        @test sol.stats.njacs < sol.stats.nw
    end
end

@testset "OOP Jacobian regression cases" begin
    @testset "OOP stiffness drop" begin
        g(t) = max(t - 0.1, 0.0)^2
        a(t) = 1 + 1.0e9 * exp(-1000 * t)
        f(u, p, t) = 2 * max(t - 0.1, 0.0) - a(t) * (u - g(t))
        jac(u, p, t) = -a(t)
        prob = ODEProblem(ODEFunction(f; jac), 0.0, (0.0, 1.0))
        opts = (; dt = 1 / 4096, dtmax = 1 / 16, tstops = [0.1], reltol = 1.0e-6, abstol = 1.0e-8)
        for alg in (TRBDF2(), KenCarp4(), FBDF())
            sol = solve(prob, alg; opts...)
            @test sol.retcode == ReturnCode.Success
            @test abs(sol.u[end] - g(1.0)) < 1.0e-5
        end

        mass_f(u, λ, t) = λ .* f.(u, Ref(λ), t)
        mass_jac(u, λ, t) = Diagonal(fill(λ * jac(0.0, λ, t), length(u)))
        for alg in (TRBDF2(), KenCarp4(), FBDF(), nothing)
            name = alg === nothing ? "default solver" : nameof(typeof(alg))
            small_scale = alg === nothing ? 1.0e-7 : 1.0e-8
            for λ in (2.0, small_scale)
                @testset "$name with mass scale $λ" begin
                    mass_prob = ODEProblem(
                        ODEFunction(mass_f; jac = mass_jac, mass_matrix = λ * I),
                        zeros(64), (0.0, 1.0), λ
                    )
                    sol = if alg === nothing
                        OrdinaryDiffEqDefault.solve(mass_prob; opts..., dtmax = 1 / 256)
                    else
                        solve(mass_prob, alg; opts...)
                    end
                    @test sol.retcode == ReturnCode.Success
                    @test sol.t[end] == 1.0
                    @test maximum(abs.(sol.u[end] .- g(1.0))) < 1.0e-5
                end
            end
        end
    end

    @testset "OOP changing Jacobian representation" begin
        f(u, p, t) = [-u[1] + t * u[2], -u[2]]
        jac(u, p, t) = iszero(t) ? Diagonal([-1.0, -1.0]) : [-1.0 t; 0.0 -1.0]
        scalar_f(u, p, t) = (t - 1) * u
        scalar_jac(u, p, t) = iszero(t) ? -1 : t - 1
        problems = (
            (ODEProblem(ODEFunction(f; jac, mass_matrix = Matrix{Float64}(I, 2, 2)), [1.0, 1.0], (0.0, 1.0)), [1.5, 1.0] * exp(-1)),
            (ODEProblem(ODEFunction(scalar_f; jac = scalar_jac), 1.0, (0.0, 1.0)), exp(-0.5)),
        )
        for (prob, exact) in problems
            @testset "$(typeof(prob.u0))" begin
                errors = Float64[]
                for dt in (1 / 128, 1 / 256)
                    sol = solve(prob, TRBDF2(); adaptive = false, dt)
                    @test sol.retcode == ReturnCode.Success
                    push!(errors, norm(sol.u[end] - exact))
                end
                @test errors[1] / errors[2] > 3.5
            end
        end
    end

    @testset "OOP translated time W reuse" begin
        f(u, p, t) = -u
        jac(u, p, t) = -Matrix{Float64}(I, length(u), length(u))
        for alg in (TRBDF2(), KenCarp4())
            solutions = map((0.0, 1.7e9)) do t0
                prob = ODEProblem(ODEFunction(f; jac), ones(8), (t0, t0 + 3))
                solve(prob, alg; dt = 1 / 128, dtmax = 1 / 128, reltol = 1.0e-5, abstol = 1.0e-8)
            end
            for sol in solutions
                @test sol.retcode == ReturnCode.Success
                @test maximum(abs.(sol.u[end] .- exp(-3))) < 1.0e-5
                @test sol.stats.nw < sol.stats.naccept ÷ 10
            end
            @test solutions[1].stats.nw == solutions[2].stats.nw
        end
    end

end
