using OrdinaryDiffEqSDIRK, LinearAlgebra, Test
using SciMLBase: alg_order, MatrixOperator, NoInit, SplitFunction, SplitODEProblem
using RecursiveArrayTools: ArrayPartition
using StaticArrays: SMatrix, SVector
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit, ShampineCollocationInit
using ADTypes: AutoForwardDiff, AutoFiniteDiff
import DifferentiationInterface as DI

afd_cs3 = AutoForwardDiff(chunksize = 3)
function rober(du, u, p, t)
    y₁, y₂, y₃ = u
    k₁, k₂, k₃ = p
    du[1] = -k₁ * y₁ + k₃ * y₂ * y₃
    du[2] = k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2
    du[3] = y₁ + y₂ + y₃ - 1
    return nothing
end
function rober(u, p, t)
    y₁, y₂, y₃ = u
    k₁, k₂, k₃ = p
    return [
        -k₁ * y₁ + k₃ * y₂ * y₃,
        k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2,
        y₁ + y₂ + y₃ - 1,
    ]
end
M = Diagonal([1.0, 1.0, 0.0])
roberf = ODEFunction{true, SciMLBase.AutoSpecialize}(rober, mass_matrix = M)
roberf_oop = ODEFunction{false, SciMLBase.AutoSpecialize}(rober, mass_matrix = M)
prob_mm = ODEProblem(roberf, [1.0, 0.0, 0.2], (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4))
prob_mm_oop = ODEProblem(roberf_oop, [1.0, 0.0, 0.2], (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4))
# Both should be inferable so long as AutoSpecialize is used...
sol = @inferred solve(
    prob_mm, KenCarp47(), reltol = 1.0e-8, abstol = 1.0e-8,
    initializealg = BrownFullBasicInit()
)
sol = @inferred solve(
    prob_mm_oop, KenCarp47(), reltol = 1.0e-8, abstol = 1.0e-8,
    initializealg = BrownFullBasicInit()
)

# These tests flex differentiation of the solver and through the initialization
# To only test the solver part and isolate potential issues, set the initialization to consistent
@testset "Inplace: $(isinplace(_prob)), BrownBasic: $(initalg isa BrownFullBasicInit), Autodiff: $autodiff" for _prob in [
            prob_mm, prob_mm_oop,
        ],
        initalg in [BrownFullBasicInit(), ShampineCollocationInit()],
        autodiff in [AutoForwardDiff(chunksize = 3), AutoFiniteDiff()]

    alg = KenCarp47(; autodiff)
    function f(p)
        sol = @inferred solve(
            remake(_prob; p), alg, abstol = 1.0e-14,
            reltol = 1.0e-14, initializealg = initalg
        )
        sum(sol)
    end
    @test DI.gradient(f, AutoForwardDiff(), [0.04, 3.0e7, 1.0e4]) ≈ [0, 0, 0] atol = 1.0e-8
end

# The rober mass matrix above is `Diagonal([1, 1, 0])`, where plain `f` and `M⁻¹f`
# happen to agree: the differential rows have `Mᵢᵢ = 1`, and the algebraic row has
# `f = 0` at a consistent point. That hides a wrong FSAL <-> stage-variable
# conversion, which costs an `O(dt)` blunder on the first step and pins the global
# order at 1. A non-unit diagonal `M` separates the two conventions on every row.
const SDIRK = OrdinaryDiffEqSDIRK

# `f = M * (A * u)` makes `M u' = f` exactly equivalent to `u' = A * u`, so the
# mass-matrix handling is the only thing under test and the reference is exact.
const A_lin = [-0.5 0.1; 0.2 -0.3]
const u0_lin = [1.0, -0.5]
const T_lin = 1.0
const exact_lin = exp(A_lin * T_lin) * u0_lin

function lin_mm_prob(M; inplace = true)
    f = if inplace
        (du, u, p, t) -> (mul!(du, A_lin, u); du .= M * du; nothing)
    else
        (u, p, t) -> M * (A_lin * u)
    end
    return ODEProblem(ODEFunction{inplace}(f; mass_matrix = M), u0_lin, (0.0, T_lin))
end

function observed_order(prob, alg)
    errs = [
        norm(solve(prob, alg; dt = 1 / 2^k, adaptive = false).u[end] - exact_lin)
            for k in 5:8
    ]
    return maximum(log2(errs[i] / errs[i + 1]) for i in 1:(length(errs) - 1))
end

# Explicit-first-stage methods recover z₁ from the FSAL vector — the path that
# needs the conversion.
esdirk_algs = [Kvaerno3(), KenCarp3(), Kvaerno4(), KenCarp4(), TRBDF2(), ESDIRK325L2SA()]

@testset "Non-unit diagonal mass matrix keeps full order" begin
    M = Diagonal([2.0, 3.0])
    @testset "$(nameof(typeof(alg))), inplace=$ip" for alg in esdirk_algs, ip in (true, false)
        @test observed_order(lin_mm_prob(M; inplace = ip), alg) ≥ alg_order(alg) - 0.35
    end
end

@testset "Identity mass matrix is unaffected" begin
    @testset "$(nameof(typeof(alg)))" for alg in esdirk_algs
        @test observed_order(lin_mm_prob(Diagonal([1.0, 1.0])), alg) ≥ alg_order(alg) - 0.35
    end
end

@testset "Non-diagonal mass matrix" begin
    prob = lin_mm_prob([2.0 1.0; 1.0 3.0])
    # Restricted: the elementwise M⁻¹ in the explicit first stage cannot represent it.
    for alg in esdirk_algs
        @test_throws ArgumentError solve(prob, alg; dt = 0.01, adaptive = false)
    end
    # Implicit-first-stage SDIRKs solve for z₁ and Trapezoid folds `M * uprev` into its
    # stage, so both keep general mass-matrix support.
    for alg in (Cash4(), Hairer4(), SDIRK2(), Trapezoid())
        @test !SDIRK.only_diagonal_mass_matrix(alg)
        @test observed_order(prob, alg) ≥ alg_order(alg) - 0.35
    end
end

@testset "only_diagonal_mass_matrix matches explicit_first_stage" begin
    # The trait is hand-listed so it stays constant-foldable in the hot path; this
    # keeps it from drifting away from the tableau flag that motivates it.
    all_algs = [
        ImplicitEuler(), ImplicitMidpoint(), Trapezoid(), TRBDF2(), SDIRK2(),
        Kvaerno3(), KenCarp3(), Cash4(), Hairer4(), Hairer42(), SSPSDIRK2(),
        Kvaerno4(), Kvaerno5(), KenCarp4(), KenCarp47(), KenCarp5(), KenCarp58(),
        ESDIRK54I8L2SA(), SFSDIRK4(), SFSDIRK5(), SFSDIRK6(), SFSDIRK7(), SFSDIRK8(),
        ESDIRK325L2SA(), ESDIRK436L2SA2(), ESDIRK437L2SA(), ESDIRK547L2SA2(),
        ESDIRK659L2SA(), CFNLIRK3(), ARS343(), ARS222(), ARS232(), ARS443(),
        IMEXSSP222(), IMEXSSP2322(), IMEXSSP3332(), IMEXSSP3433(), BHR553(),
    ]
    for alg in all_algs
        tab = SDIRK.ESDIRKIMEXTableau(alg, Float64, Float64)
        @testset "$(nameof(typeof(alg)))" begin
            generic_step = !(tab isa SDIRK.ESDIRKIMEXTableau{<:Any, <:Any, :trap_dd3})
            @test SDIRK.only_diagonal_mass_matrix(alg) == (tab.explicit_first_stage && generic_step)
        end
    end
end

# TRBDF2's embedded error estimate is third order, so the number of steps grows as
# `tol^(-1/3)`. A second-order contribution from the algebraic variable gives `tol^(-1/2)`.
@testset "Step sizes with a singular diagonal mass matrix" begin
    function oscillator!(du, u, p, t)
        du[1] = -u[2]
        du[2] = u[3]
        du[3] = u[3] - u[1] * (1 + sin(5t) / 10)
        return nothing
    end
    oscillator(u, p, t) = (du = similar(u); oscillator!(du, u, p, t); du)
    mass_matrix = Diagonal([1.0, 3.0, 0.0])
    @testset "in-place=$(f === oscillator!)" for f in (oscillator!, oscillator)
        prob = ODEProblem(ODEFunction(f; mass_matrix), [1.0, 0.0, 1.0], (0.0, 5.0))
        reference = solve(prob, Kvaerno5(); reltol = 1.0e-11, abstol = 1.0e-12)
        steps = map((1.0e-4, 1.0e-7)) do reltol
            sol = solve(prob, TRBDF2(); reltol, abstol = reltol / 100, maxiters = 3000)
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] ≈ reference.u[end] atol = 100 * reltol
            sol.stats.naccept
        end
        @test log10(steps[2] / steps[1]) / 3 < 0.4
    end
end

@testset "Algebraic variable of a solve with a singular diagonal mass matrix" begin
    function parabola!(du, u, p, t)
        du[1] = 1
        du[2] = u[1]^2 - u[2]
        return nothing
    end
    prob = ODEProblem(
        ODEFunction(parabola!; mass_matrix = Diagonal([2.0, 0.0])), [1.0, 1.0], (0.0, 2.0)
    )
    for alg in (TRBDF2(), KenCarp3(), KenCarp4(), KenCarp5(), Kvaerno3(), Kvaerno4(), Kvaerno5())
        sol = solve(prob, alg; reltol = 1.0e-5, abstol = 1.0e-7)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ [2.0, 4.0] atol = 1.0e-5
    end
end

# Split IMEX with a diagonal mass matrix. `M u' = M (-4u) + M (-u)` is
# `u' = -5u` for any invertible `M`, so the endpoint is `exp(-5) u0`.
# The same matrix on `f1` covers the form whose residual already saw `M`.
@testset "KenCarp split solve keeps a diagonal mass matrix" begin
    M = Diagonal([2.0, 3.0])
    u0 = [1.0, 2.0]
    exact = exp(-5) .* u0
    f1!(du, u, p, t) = (du .= M * (-4 .* u); nothing)
    f2!(du, u, p, t) = (du .= M * (-1 .* u); nothing)
    f1(u, p, t) = M * (-4 .* u)
    f2(u, p, t) = M * (-1 .* u)

    @testset "inplace=$inplace, matrix on f1=$on_f1" for inplace in (true, false),
            on_f1 in (false, true)
        f1f = inplace ? f1! : f1
        f2f = inplace ? f2! : f2
        f1wrap = on_f1 ? ODEFunction{inplace}(f1f; mass_matrix = M) : f1f
        prob = SplitODEProblem(SplitFunction{inplace}(f1wrap, f2f; mass_matrix = M), u0, (0.0, 1.0))
        sol = solve(prob, KenCarp4(); reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ exact atol = 1.0e-6
    end

    # Zero explicit part isolates the residual: `0.25 u' = -u`.
    f1z!(du, u, p, t) = (du .= -u; nothing)
    f2z!(du, u, p, t) = (du .= zero(u); nothing)
    f1z(u, p, t) = -u
    f2z(u, p, t) = zero(u)
    Mz = Diagonal([0.25])
    @testset "zero explicit part, inplace=$inplace" for inplace in (true, false)
        f1f = inplace ? f1z! : f1z
        f2f = inplace ? f2z! : f2z
        prob = SplitODEProblem(
            SplitFunction{inplace}(f1f, f2f; mass_matrix = Mz), [1.0], (0.0, 1.0)
        )
        sol = solve(prob, KenCarp4(); reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end][1] ≈ exp(-4) atol = 1.0e-6
    end

    # `M u' = -5u` with `f` not multiplied by `M`.
    M2 = Diagonal([2.0, 1.25])
    exact2 = exp.(-5 ./ diag(M2))
    f1a!(du, u, p, t) = (du .= -4 .* u; nothing)
    f2a!(du, u, p, t) = (du .= -1 .* u; nothing)
    f1a(u, p, t) = -4 .* u
    f2a(u, p, t) = -1 .* u
    @testset "unscaled RHS, inplace=$inplace" for inplace in (true, false)
        f1f = inplace ? ODEFunction{true}(f1a!; mass_matrix = M2) :
            ODEFunction{false}(f1a; mass_matrix = M2)
        f2f = inplace ? f2a! : f2a
        prob = SplitODEProblem(
            SplitFunction{inplace}(f1f, f2f; mass_matrix = M2), ones(2), (0.0, 1.0)
        )
        sol = solve(prob, KenCarp4(); adaptive = false, dt = 0.005, reltol = 1.0e-9, abstol = 1.0e-11)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ exact2 atol = 1.0e-6
    end
end

@testset "IMEX-SSP solve with a non-diagonal mass matrix" begin
    M = [2.0 1.0; 1.0 3.0]
    for inplace in (true, false)
        prob = lin_mm_prob(M; inplace)
        @testset "$(nameof(typeof(alg))), inplace=$inplace" for alg in
            (IMEXSSP222(), IMEXSSP2322(), IMEXSSP3332(), IMEXSSP3433())
            @test observed_order(prob, alg) ≥ alg_order(alg) - 0.35
        end
    end
end

@testset "IMEX-SSP split solve with concrete and wrapped mass matrices" begin
    u0 = [1.0, -1.0]
    @testset "mass=$matrix, wrapped=$wrapped, inplace=$inplace" for
        matrix in (Diagonal(ones(2)), [2.0 1.0; 1.0 2.0], [3.0 1.0; 1.0 3.0]),
            wrapped in (false, true), inplace in (true, false)
        M = copy(matrix)
        f1(u, p, t) = -4 * (M * u)
        f2(u, p, t) = -((u[1] - u[2]) / 2) * u0
        f1!(du, u, p, t) = (du .= f1(u, p, t); nothing)
        f2!(du, u, p, t) = (du .= f2(u, p, t); nothing)
        mass_matrix = wrapped ? MatrixOperator(M) : M
        f1f, f2f = inplace ? (f1!, f2!) : (f1, f2)
        f = SplitFunction{inplace}(ODEFunction{inplace}(f1f; mass_matrix), f2f)
        prob = SplitODEProblem(f, u0, (0.0, 1.0))
        integrator = init(prob, IMEXSSP222(); dt = 1.0e-4, adaptive = false, save_everystep = false)
        sol = solve!(integrator)
        exact = exp(-4 - inv(M[1, 1] - M[1, 2])) * u0
        @test SciMLBase.successful_retcode(sol)
        @test norm(sol.u[end] - exact, Inf) < 1.0e-7
        @test M == matrix

        if matrix[1, 1] == 3
            M[1, 1] = M[2, 2] = 4
            reinit!(integrator)
            sol = solve!(integrator)
            fresh = solve(prob, IMEXSSP222(); dt = 1.0e-4, adaptive = false, save_everystep = false)
            @test SciMLBase.successful_retcode(sol)
            @test SciMLBase.successful_retcode(fresh)
            @test norm(sol.u[end] - exp(-4 - 1 / 3) * u0, Inf) < 1.0e-7
            @test sol.u[end] ≈ fresh.u[end] atol = 1.0e-12
            @test M == [4.0 1.0; 1.0 4.0]
        end
    end
end

@testset "IMEX-SSP preserves an in-place matrix state with diagonal mass" begin
    M = Diagonal([2.0, 3.0, 4.0, 5.0])
    u0 = ones(2, 2)
    f1!(du, u, p, t) = (vec(du) .= -(M * vec(u)); nothing)
    f2!(du, u, p, t) = (fill!(du, 0); nothing)
    f = SplitFunction{true}(ODEFunction{true}(f1!; mass_matrix = M), f2!; mass_matrix = M)
    sol = solve(SplitODEProblem(f, u0, (0.0, 1.0)), IMEXSSP222(); dt = 0.001, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] isa typeof(u0)
    @test axes(sol.u[end]) == axes(u0)
    @test norm(sol.u[end] - exp(-1) * u0, Inf) < 1.0e-6
end

@testset "IMEX-SSP preserves an out-of-place partition with diagonal mass" begin
    M = Diagonal(ones(2))
    u0 = ArrayPartition([1.0], [2.0])
    f1(u, p, t) = -4 * u
    f2(u, p, t) = -u
    f = SplitFunction{false}(ODEFunction{false}(f1; mass_matrix = M), f2; mass_matrix = M)
    sol = solve(SplitODEProblem(f, u0, (0.0, 1.0)), IMEXSSP222(); dt = 1.0e-4, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] isa typeof(u0)
    @test norm(sol.u[end] - exp(-5) * u0, Inf) < 1.0e-6
end

@testset "IMEX-SSP preserves static states with a coupled mass matrix" begin
    M = SMatrix{2, 2}(2.0, 1.0, 1.0, 2.0)
    u0 = SVector(1.0, -1.0)
    f1(u, p, t) = -4 * (M * u)
    f2(u, p, t) = -((u[1] - u[2]) / 2) * u0
    @testset "explicit rate=$rate" for (explicit, rate) in ((f2, 1), ((u, p, t) -> zero(u), 0))
        f = SplitFunction{false}(f1, explicit; mass_matrix = M)
        sol = solve(
            SplitODEProblem(f, u0, (0.0, 1.0)), IMEXSSP222();
            dt = 1.0e-4, adaptive = false
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] isa typeof(u0)
        @test sol.u[end] ≈ exp(-4 - rate) * u0 atol = 1.0e-6
    end
end

@testset "IMEX-SSP preserves consistent coupled singular mass solves" begin
    M = [1.0 0 0; 0 1 1; 0 1 1]
    u0 = ones(3)
    f1(u, p, t) = -(M * u) + [0, u[3] - u[2], u[2] - u[3]]
    f2(u, p, t) = [-u[1], 0, 0]
    f1!(du, u, p, t) = (du .= f1(u, p, t); nothing)
    f2!(du, u, p, t) = (du .= f2(u, p, t); nothing)
    @testset "inplace=$inplace" for inplace in (true, false)
        implicit, explicit = inplace ? (f1!, f2!) : (f1, f2)
        f = SplitFunction{inplace}(ODEFunction{inplace}(implicit; mass_matrix = M), explicit)
        sol = solve(
            SplitODEProblem(f, u0, (0.0, 1.0)), IMEXSSP222();
            dt = 0.001, adaptive = false, initializealg = NoInit()
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ exp.([-2, -1, -1]) atol = 1.0e-6
        @test sol.u[end][2] ≈ sol.u[end][3] atol = 1.0e-10
    end
end

@testset "Fixed-step IMEX-SSP reuses FSAL" begin
    f1(u, p, t) = -4 * u
    rhs_calls = Ref(0)
    function f2(u, p, t)
        rhs_calls[] += 1
        return -u
    end
    prob = SplitODEProblem(f1, f2, ones(2), (0.0, 1.0))
    integrator = init(prob, IMEXSSP222(); dt = 0.01)
    step!(integrator)
    rhs_calls[] = 0
    step!(integrator)
    @test rhs_calls[] == 3 # Two explicit stages and the endpoint.
end
