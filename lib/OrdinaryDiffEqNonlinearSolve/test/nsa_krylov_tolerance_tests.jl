using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, _inner_lintol, set_inner_linear_reltol!
using NonlinearSolve, NonlinearSolveBase
using NonlinearSolveBase: get_fu
using LinearSolve, LinearAlgebra, ADTypes, JLArrays, SciMLBase
using SciMLBase.SciMLOperators: MatrixOperator
using Test

# 1D Allen-Cahn: stiff enough that the Newton path takes several Krylov iterations, and
# small enough to build a dense reference from.
const N = 24
const DX = 1 / (N + 1)
function allencahn!(du, u, p, t)
    for i in 1:N
        um = i == 1 ? -one(eltype(u)) : u[i - 1]
        up = i == N ? one(eltype(u)) : u[i + 1]
        du[i] = 1.0e-3 * (um - 2u[i] + up) / DX^2 + u[i] - u[i]^3
    end
    return nothing
end
u0 = [tanh((i * DX - 0.5) / 0.1) for i in 1:N]
prob = ODEProblem(allencahn!, u0, (0.0, 0.5))

nsa() = NonlinearSolveAlg(NewtonRaphson(; autodiff = AutoFiniteDiff()))
inner_lincache(integ) = NonlinearSolveBase.get_linear_cache(integ.cache.nlsolver.cache.cache)

function reltol_after(alg, tol; nsteps = 5, kwargs...)
    integ = init(prob, alg; reltol = tol, abstol = tol, kwargs...)
    for _ in 1:nsteps
        step!(integ)
    end
    return tightest_reltol(integ)
end

# The last solve may have run looser, so ask for the tolerance far from the root as well.
function tightest_reltol(integ)
    last_reltol = inner_lincache(integ).reltol
    nlcache = integ.cache.nlsolver.cache.cache
    fill!(get_fu(nlcache), 1.0)
    set_inner_linear_reltol!(nlcache, integ)
    @test inner_lincache(integ).reltol <= last_reltol <= max(0.1, inner_lincache(integ).reltol)
    return inner_lincache(integ).reltol
end

@testset "the integrator tolerance reaches NonlinearSolveAlg's Krylov descent" begin
    # `build_nlsolver` zeroes the inner nonlinear tolerances and restores a fixed
    # `_inner_lintol` for the linear solve alone, so without the per-step update every
    # Krylov descent runs to ~1e-13 however loose the integrator is.
    for tol in (1.0e-3, 1.0e-6, 1.0e-9)
        @test reltol_after(FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()), tol) == tol
    end
    @test reltol_after(KenCarp4(linsolve = KrylovJL_GMRES(), nlsolve = nsa()), 1.0e-7) == 1.0e-7

    # LinearSolve's default is a Krylov solver too when `W` is an operator.
    linear = ODEProblem(ODEFunction(MatrixOperator([-2.0 1.0; 1.0 -2.0])), ones(2), (0.0, 1.0))
    integ = init(linear, FBDF(nlsolve = nsa()); reltol = 1.0e-5)
    step!(integ)
    @test tightest_reltol(integ) == 1.0e-5
    @test iszero(inner_lincache(integ).abstol)

    # A fixed-step run has no `reltol` to inherit, and GMRES cannot reach `eps`.
    @test reltol_after(
        FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()), 1.0e-6;
        adaptive = false, dt = 0.01
    ) == _inner_lintol(Float64)

    # `resize!` builds a new inner solver.
    decay = ODEProblem((du, u, p, t) -> (du .= .-u; nothing), ones(2), (0.0, 1.0))
    integ = init(
        decay, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()); adaptive = false, dt = 0.01
    )
    step!(integ)
    resize!(integ, 3)
    integ.u[3] = 1.0
    step!(integ)
    @test tightest_reltol(integ) == _inner_lintol(Float64)
end

@testset "direct inner solves keep the fixed tolerance" begin
    # A factorization has no tolerance to set, and `update_tolerances!` throws for one.
    alg = FBDF(linsolve = LUFactorization(), nlsolve = nsa())
    @test reltol_after(alg, 1.0e-3) == _inner_lintol(Float64)
end

@testset "loosening the Krylov tolerance costs no accuracy" begin
    ref = solve(prob, Rodas5P(); reltol = 1.0e-13, abstol = 1.0e-15)
    for tol in (1.0e-6, 1.0e-9)
        sol = solve(
            prob, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa());
            reltol = tol, abstol = tol
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.nnonlinconvfail == 0
        @test norm(sol.u[end] .- ref.u[end]) / norm(ref.u[end]) < 100tol
    end
end

@testset "a Krylov descent has no absolute tolerance, $(iip ? "in-place" : "out-of-place")" for iip in (true, false)
    f(u, p, t) = -u
    f(du, u, p, t) = (du .= .-u; nothing)
    sol = solve(
        ODEProblem{iip}(f, fill(1.0e-15, 2), (0.0, 1.0)),
        FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa());
        dt = 0.05, abstol = 1.0e-23, reltol = 1.0e-5, maxiters = 500
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ./ 1.0e-15 ≈ fill(exp(-1), 2) rtol = 1.0e-4
end

@testset "a Krylov descent does not oversolve near the root" begin
    calls = Ref(0)
    A = Tridiagonal(fill(100.0, 31), fill(-200.0, 32), fill(100.0, 31))
    f(u, p, t) = (calls[] += 1; A * u .- u .^ 3)
    prob = ODEProblem(f, [1.0 + sin(i) for i in 1:32], (0.0, 1.0))
    alg = KenCarp4(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg(NewtonRaphson()))
    solve(prob, alg; adaptive = false, dt = 0.02)
    # 9277 when every solve goes to the full tolerance.
    @test calls[] < 6000
end

# One large state must not hide the residual of the small stiff ones.
@testset "a Krylov descent resolves small states next to a large one" begin
    function f!(du, u, p, t)
        du[1] = -0.04u[1] + 1.0e4 * u[2] * u[3]
        du[2] = 0.04u[1] - 1.0e4 * u[2] * u[3] - 3.0e7 * u[2]^2
        du[3] = 3.0e7 * u[2]^2
        du[4] = 0
        return nothing
    end
    prob = ODEProblem(f!, [1.0, 0.0, 0.0, 1.0e6], (0.0, 1.0e3))
    abstol = [1.0e-12, 1.0e-12, 1.0e-12, 1.0e-2]
    ref = solve(prob, Rodas5P(); reltol = 1.0e-11, abstol = 1.0e-3 * abstol)
    alg = KenCarp4(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg())
    sol = solve(prob, alg; reltol = 1.0e-8, abstol)
    # With shared `W` reuse, step 20 can take one retry before converging.
    @test sol.stats.nnonlinconvfail <= 1
    @test sol.u[end][1:3] ≈ ref.u[end][1:3] rtol = 1.0e-7
end

@testset "per-component Krylov floor keeps Robertson accurate at tight tolerance" begin
    function rober!(du, u, p, t)
        du[1] = -0.04u[1] + 1.0e4 * u[2] * u[3]
        du[2] = 0.04u[1] - 1.0e4 * u[2] * u[3] - 3.0e7 * u[2]^2
        du[3] = 3.0e7 * u[2]^2
        du[4] = p[1] * u[1]
        return nothing
    end
    for drive in (0.0, -4.0e-5)
        rprob = ODEProblem(rober!, [1.0, 0.0, 0.0, 1.0e6], (0.0, 1.0e3), [drive])
        ref = solve(
            rprob, FBDF();
            reltol = 1.0e-12, abstol = [1.0e-16, 1.0e-16, 1.0e-16, 1.0e-6]
        )
        sol = solve(
            rprob, KenCarp4(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg());
            reltol = 1.0e-8, abstol = [1.0e-12, 1.0e-12, 1.0e-12, 1.0e-2]
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.nnonlinconvfail <= 1
        @test maximum(abs.(sol.u[end][1:3] ./ ref.u[end][1:3] .- 1)) < 2.0e-8
    end
end

@testset "per-component Krylov floor handles zero, nonfinite, mass-matrix, DAE, GPU, and mismatched axes" begin
    using OrdinaryDiffEqNonlinearSolve: _krylov_comp_tol, roundoff_level
    r = roundoff_level(Float64)

    # Zero residual component does not produce NaN; zero state with nonzero residual stays tight.
    @test _krylov_comp_tol([0.0, 0.0], [0.0, 1.0], 1.0, r, Float64) == typemax(Float64)
    @test _krylov_comp_tol([1.0, 0.0], [0.0, 1.0e6], 1.0, r, Float64) == 0.0
    @test _krylov_comp_tol([1.0, 1.0], [1.0, 1.0], 0.0, r, Float64) == typemax(Float64)
    # Nonfinite values fall back to 0 (keep tight tolerance), never NaN.
    @test _krylov_comp_tol([NaN, 0.0], [1.0, 1.0], 1.0, r, Float64) == 0.0
    @test _krylov_comp_tol([1.0, 0.0], [Inf, 1.0], 1.0, r, Float64) == 0.0
    # Scalar input works.
    @test _krylov_comp_tol(0.0, 1.0, 1.0, r, Float64) == typemax(Float64)
    @test _krylov_comp_tol(1.0e-12, 1.0, 1.0, r, Float64) ≈ r / 1.0e-12

    # JLArray path runs without scalar indexing.
    JLArrays.allowscalar(false)
    try
        fu_j = JLArray([0.0, 1.0e-12, 0.0])
        u_j = JLArray([0.0, 1.0, 1.0e6])
        @test _krylov_comp_tol(fu_j, u_j, 1.0, r, Float64) ≈ r / 1.0e-12
    finally
        JLArrays.allowscalar(true)
    end

    # Non-identity mass matrix leaves reltol untouched instead of using an unscaled norm floor.
    mm_prob = ODEProblem(
        ODEFunction((du, u, p, t) -> (du .= .-u; nothing); mass_matrix = Diagonal([2.0, 1.0])),
        [1.0, 1.0e6], (0.0, 1.0)
    )
    mm_integ = init(mm_prob, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()); reltol = 1.0e-6)
    step!(mm_integ)
    mm_nl = mm_integ.cache.nlsolver.cache.cache
    fill!(get_fu(mm_nl), 1.0e-15)
    set_inner_linear_reltol!(mm_nl, mm_integ, 0.1, false)
    @test inner_lincache(mm_integ).reltol == 1.0e-6

    # Nonfinite residuals with state_units == false do not poison reltol with NaN.
    fill!(get_fu(mm_nl), NaN)
    set_inner_linear_reltol!(mm_nl, mm_integ, 0.1, false)
    @test inner_lincache(mm_integ).reltol == 1.0e-6

    # Mass-matrix Robertson preserves tight-tolerance accuracy with Krylov.
    function rober4!(du, u, p, t)
        du[1] = -0.04u[1] + 1.0e4 * u[2] * u[3]
        du[2] = 0.04u[1] - 1.0e4 * u[2] * u[3] - 3.0e7 * u[2]^2
        du[3] = 3.0e7 * u[2]^2
        du[4] = p[1] * u[1]
        return nothing
    end
    for mm in (Diagonal(ones(4)), Diagonal([2.0, 1.0, 1.0, 1.0]))
        rprob = ODEProblem(
            ODEFunction(rober4!; mass_matrix = mm), [1.0, 0.0, 0.0, 1.0e6], (0.0, 1.0e3), [0.0]
        )
        rref = solve(rprob, FBDF(); reltol = 1.0e-12, abstol = [1.0e-16, 1.0e-16, 1.0e-16, 1.0e-6])
        rsol = solve(
            rprob, KenCarp4(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg());
            reltol = 1.0e-8, abstol = [1.0e-12, 1.0e-12, 1.0e-12, 1.0e-2]
        )
        @test maximum(abs.(rsol.u[end][1:3] ./ rref.u[end][1:3] .- 1)) < 2.0e-8
    end

    # DAEFunction leaves reltol untouched safely (via inner Krylov since outer DAE+GMRES hits mass_matrix).
    dae_f!(out, du, u, p, t) = (out[1] = du[1] + u[1]; out[2] = u[1] + u[2] - 1.0; nothing)
    dae_prob = DAEProblem(
        dae_f!, [-1.0, 1.0], [1.0, 0.0], (0.0, 1.0); differential_vars = [true, false]
    )
    dae_alg = DFBDF(nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = KrylovJL_GMRES())))
    dae_integ = init(dae_prob, dae_alg; reltol = 1.0e-6)
    dae_nl = dae_integ.cache.nlsolver.cache.cache
    fill!(get_fu(dae_nl), 1.0e-15)
    set_inner_linear_reltol!(dae_nl, dae_integ, 0.1, false)
    @test inner_lincache(dae_integ).reltol == 1.0e-6

    # Mismatched axes (as with nlstep_data) leave reltol untouched instead of throwing.
    ode_integ = init(prob, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()); reltol = 1.0e-6)
    step!(ode_integ)
    ode_nl = ode_integ.cache.nlsolver.cache.cache
    big_uprev = fill(1.0, length(ode_integ.uprev) + 2)
    @test axes(get_fu(ode_nl)) != axes(big_uprev)
    fill!(get_fu(ode_nl), 0.0)
    set_inner_linear_reltol!(ode_nl, (; opts = ode_integ.opts, uprev = big_uprev), 0.1, true)
    @test inner_lincache(ode_integ).reltol == 1.0e-6
end
