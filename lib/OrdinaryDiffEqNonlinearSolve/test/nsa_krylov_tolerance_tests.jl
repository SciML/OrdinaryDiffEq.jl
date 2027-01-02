using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, _inner_lintol, set_inner_linear_reltol!
using NonlinearSolve, NonlinearSolveBase
using NonlinearSolveBase: get_fu
using LinearSolve, LinearAlgebra, ADTypes, SciMLBase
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

    # DefaultLinearSolver has no weight preconditioner on NonlinearSolveAlg, so it keeps
    # `_inner_lintol`; an explicit Krylov solver gets `wrapprecs` and inherits `reltol`.
    linear = ODEProblem(ODEFunction(MatrixOperator([-2.0 1.0; 1.0 -2.0])), ones(2), (0.0, 1.0))
    integ = init(linear, FBDF(nlsolve = nsa()); reltol = 1.0e-5)
    step!(integ)
    @test inner_lincache(integ).reltol == _inner_lintol(Float64)
    @test iszero(inner_lincache(integ).abstol)

    integ_k = init(linear, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()); reltol = 1.0e-5)
    step!(integ_k)
    @test inner_lincache(integ_k).reltol == 1.0e-5
    @test iszero(inner_lincache(integ_k).abstol)

    # A uniform-scale fixed-step run scales `reltol` purely from tolerances and residual
    # while keeping `abstol` at zero; a multi-scale run tightens to `eps(T)`.
    integ_fx = init(
        prob, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa());
        reltol = 1.0e-6, abstol = 1.0e-6, adaptive = false, dt = 0.01
    )
    for _ in 1:5
        step!(integ_fx)
    end
    @test eps(Float64) < inner_lincache(integ_fx).reltol <= 1.0e-6
    @test iszero(inner_lincache(integ_fx).abstol)

    ms_prob = ODEProblem((du, u, p, t) -> (du .= .-u; nothing), [1.0e16, 1.0], (0.0, 1.0))
    integ_ms = init(
        ms_prob, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa());
        reltol = 1.0e-3, abstol = 1.0e-6, adaptive = false, dt = 0.01
    )
    step!(integ_ms)
    @test inner_lincache(integ_ms).reltol == eps(Float64)
    @test iszero(inner_lincache(integ_ms).abstol)

    # `resize!` builds a new inner solver.
    decay = ODEProblem((du, u, p, t) -> (du .= .-u; nothing), ones(2), (0.0, 1.0))
    integ = init(
        decay, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()); adaptive = false, dt = 0.01
    )
    step!(integ)
    resize!(integ, 3)
    integ.u[3] = 1.0
    step!(integ)
    @test eps(Float64) < inner_lincache(integ).reltol <= integ.opts.reltol
    @test iszero(inner_lincache(integ).abstol)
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

function rober_driven!(du, u, p, t)
    du[1] = -0.04u[1] + 1.0e4 * u[2] * u[3]
    du[2] = 0.04u[1] - 1.0e4 * u[2] * u[3] - 3.0e7 * u[2]^2
    du[3] = 3.0e7 * u[2]^2
    du[4] = p[1] * u[1]
    return nothing
end

@testset "Krylov roundoff floor keeps Robertson accurate at tight tolerance" begin
    for drive in (0.0, -4.0e-5)
        rprob = ODEProblem(rober_driven!, [1.0, 0.0, 0.0, 1.0e6], (0.0, 1.0e3), [drive])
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

@testset "Krylov reltol leaves mass-matrix, DAE, and mismatched axes untouched" begin
    # Non-identity mass matrix leaves reltol untouched instead of using an unscaled norm floor.
    mm_prob = ODEProblem(
        ODEFunction((du, u, p, t) -> (du .= .-u; nothing); mass_matrix = Diagonal([2.0, 1.0])),
        [1.0, 1.0e6], (0.0, 1.0)
    )
    mm_integ = init(mm_prob, FBDF(linsolve = KrylovJL_GMRES(), nlsolve = nsa()); reltol = 1.0e-6)
    step!(mm_integ)
    mm_nl = mm_integ.cache.nlsolver.cache.cache
    fill!(get_fu(mm_nl), 1.0e-15)
    set_inner_linear_reltol!(mm_nl, mm_integ)
    @test inner_lincache(mm_integ).reltol == 1.0e-6

    # Mass-matrix Robertson preserves tight-tolerance accuracy with Krylov.
    for mm in (Diagonal(ones(4)), Diagonal([2.0, 1.0, 1.0, 1.0]))
        rprob = ODEProblem(
            ODEFunction(rober_driven!; mass_matrix = mm), [1.0, 0.0, 0.0, 1.0e6], (0.0, 1.0e3), [0.0]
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
    set_inner_linear_reltol!(dae_nl, dae_integ)
    @test inner_lincache(dae_integ).reltol == 1.0e-6
end

mutable struct NLStepKrylovParams
    γ₁::Float64
    γ₂::Float64
    γ₃::Float64
    c::Float64
    inner::Vector{Float64}
    outer::Vector{Float64}
end

@testset "nlstep_data keeps Krylov reltol unscaled" begin
    set_γ_c!(p_prob, γc) = ((p_prob.p.γ₁, p_prob.p.γ₂, p_prob.p.γ₃, p_prob.p.c) = γc; nothing)
    set_outer!(p_prob, tmp) = (copyto!(p_prob.p.outer, tmp); nothing)
    set_inner!(p_prob, tmp) = (copyto!(p_prob.p.inner, tmp); nothing)

    # Full-size unpermuted nlstep_data: residual is already in state units, so _krylov_comp_tol
    # must not multiply by γΔt a second time.
    n = 16
    A = Tridiagonal(fill(100.0, n - 1), fill(-200.0, n), fill(100.0, n - 1))
    stiff!(du, u, p, t) = (mul!(du, A, u); @. du -= u^3; nothing)
    function stiff_stage!(res, z, p)
        u = p.γ₂ .* z .+ p.inner
        k = similar(u)
        stiff!(k, u, nothing, p.c)
        @. res = p.outer + p.γ₁ * k - p.γ₃ * z
        return nothing
    end
    su0 = [1.0 + 0.1 * sin(i) for i in 1:n]
    nlstep = SciMLBase.ODENLStepData(
        NonlinearProblem(
            NonlinearFunction{true}(stiff_stage!), zeros(n),
            NLStepKrylovParams(1.0, 1.0, 1.0, 0.0, zeros(n), zeros(n))
        ),
        1:n, set_γ_c!, set_outer!, set_inner!, (ztmp, sol) -> (ztmp .= sol.u)
    )
    sprob = ODEProblem(ODEFunction(stiff!; nlstep_data = nlstep), su0, (0.0, 1.0))
    salg = FBDF(
        linsolve = KrylovJL_GMRES(),
        nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff()))
    )
    integ = init(sprob, salg; reltol = 1.0e-10, abstol = 1.0e-12, dt = 1.0e-6)
    step!(integ)
    @test inner_lincache(integ).reltol == 1.0e-10

    # Permuted nlstep_data with disparate scales must stay accurate and return Success.
    perm = [2, 1]
    invp = invperm(perm)
    function f2!(du, u, p, t)
        du[1] = -0.001 * u[1]
        du[2] = -1000.0 * (u[2] - 1.0e-3 * exp(-t))
        return nothing
    end
    function stage2!(res, z, p)
        u_orig = p.γ₂ .* z[invp] .+ p.inner
        k_orig = similar(u_orig)
        f2!(k_orig, u_orig, nothing, p.c)
        res_orig = @. p.outer + p.γ₁ * k_orig - p.γ₃ * z[invp]
        res .= res_orig[perm]
        return nothing
    end
    u0_2 = [1.0e6, 1.0e-3]
    nlstep2 = SciMLBase.ODENLStepData(
        NonlinearProblem(
            NonlinearFunction{true}(stage2!), zeros(2),
            NLStepKrylovParams(1.0, 1.0, 1.0, 0.0, zeros(2), zeros(2))
        ),
        perm, set_γ_c!, set_outer!, set_inner!, (ztmp, sol) -> (ztmp[perm] .= sol.u)
    )
    prob2 = ODEProblem(ODEFunction(f2!; nlstep_data = nlstep2), u0_2, (0.0, 1.0))
    ref2 = solve(ODEProblem(f2!, u0_2, (0.0, 1.0)), FBDF(); reltol = 1.0e-12, abstol = 1.0e-15)
    sol2 = solve(prob2, salg; reltol = 1.0e-10, abstol = 1.0e-13)
    @test sol2.retcode == ReturnCode.Success
    @test abs(sol2.u[end][2] - ref2.u[end][2]) / abs(ref2.u[end][2]) < 1.0e-8
end


@testset "Krylov roundoff floor does not ignore coupled zero or tiny residual components" begin
    ls = KrylovJL_GMRES()
    inner = NewtonRaphson(linsolve = ls, autodiff = AutoForwardDiff())
    alg = ImplicitEuler(linsolve = ls, nlsolve = NonlinearSolveAlg(inner))
    for iip in (false, true), eps2 in (0.0, 1.0e-15)
        prob_c = if iip
            ODEProblem{true}(
                (du, u, p, t) -> (du[1] = 20.0; du[2] = 1.0e-3 * (u[1] - 1.0e16) + eps2; nothing),
                [1.0e16, 1.0], (0.0, 1.0)
            )
        else
            ODEProblem{false}(
                (u, p, t) -> [20.0, 1.0e-3 * (u[1] - 1.0e16) + eps2],
                [1.0e16, 1.0], (0.0, 1.0)
            )
        end
        sol_c = solve!(init(prob_c, alg; adaptive = false, dt = 1.0))
        @test sol_c.retcode == SciMLBase.ReturnCode.Success
        @test sol_c.u[end][2] ≈ 1.02 atol = 1.0e-10
        @test sol_c.stats.nnonliniter >= 2
    end
end


@testset "Fixed-step GMRES keeps small components and BigFloat LU skips lintol" begin
    using LinearSolve: WarmStart
    function f_small!(du, u, p, t)
        du[1] = 20.0 - 1.0e9 * (u[1] - 1000.0)
        du[2] = 1.0e-12 - u[2]
        return nothing
    end
    ls = KrylovJL_GMRES(warm_start = WarmStart.None)
    alg_s = ImplicitEuler(
        linsolve = ls, nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls))
    )
    sol_s = solve(
        ODEProblem(f_small!, [1000.0, 0.0], (0.0, 1.0)), alg_s;
        dt = 1.0, adaptive = false, abstol = 1.0e-15
    )
    @test sol_s.retcode == SciMLBase.ReturnCode.Success
    @test sol_s.u[end][2] ≈ 5.0e-13 rtol = 1.0e-6
    @test sol_s.stats.nnonliniter >= 2


end


@testset "Krylov descent does not discard a step amplified by inv(W)" begin
    function f_amp!(du, u, c, t)
        du[1] = 32.0 - 1023.0 * (u[1] - 2.0^50) + c * (u[2] - 2.0^50)
        du[2] = 0.5 - (u[2] - 2.0^50)
        return nothing
    end
    ls = KrylovJL_GMRES(warm_start = WarmStart.None, precs = Returns((I, I)))
    prob_amp = ODEProblem(f_amp!, fill(2.0^50, 2), (0.0, 1.0), 2.0^30)
    alg_amp = ImplicitEuler(linsolve = ls, nlsolve = NonlinearSolveAlg())
    sol_amp = solve(prob_amp, alg_amp; dt = 1.0, adaptive = false, reltol = 1.0e-11, abstol = 1.0e-12)
    @test sol_amp.retcode == SciMLBase.ReturnCode.Success
    @test sol_amp.u[end] .- prob_amp.u0 ≈ [262144.0, 0.25] rtol = 1.0e-12
    @test sol_amp.stats.nnonliniter >= 2
end


@testset "DefaultLinearSolver on MatrixOperator preserves small coupled components" begin
    A = [-1.0e-7 0.0 0.0; 0.005 -100.0 -0.005; 0.0 0.0 0.0]
    prob_m = ODEProblem(ODEFunction(MatrixOperator(A)), [1.0e6, 0.0, 1.0e6], (0.0, 0.1))
    sol_m = solve(
        prob_m, ImplicitEuler(nlsolve = NonlinearSolveAlg());
        dt = 0.1, adaptive = true, reltol = 1.0e-3,
        abstol = 1.0e6 .* [1.0e-10, 1.0e-16, 1.0e-10]
    )
    @test SciMLBase.successful_retcode(sol_m)
    @test isapprox(sol_m.u[end][2], -4.5e-7; rtol = 5.0e-2)
end

@testset "analytic jvp is not charged to stats.nf (unsplit and split)" begin
    rhs = Ref(0)
    jvps = Ref(0)
    function f_jvp!(du, u, p, t)
        rhs[] += 1
        du[1] = -u[1] - 0.5 * u[2]^2
        du[2] = -20.0 * u[2] + 0.1 * u[1]
        return nothing
    end
    function jvp!(jv, v, u, p, t)
        jvps[] += 1
        jv[1] = -v[1] - u[2] * v[2]
        jv[2] = 0.1 * v[1] - 20.0 * v[2]
        return nothing
    end
    g_sp!(du, u, p, t) = fill!(du, 0)
    cases = (
        (
            ODEProblem(ODEFunction(f_jvp!; jvp = jvp!), [1.0, 0.5], (0.0, 1.0)),
            ImplicitEuler(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg()),
            (; reltol = 1.0e-6, abstol = 1.0e-8),
        ),
        (
            SplitODEProblem(SplitFunction(f_jvp!, g_sp!; jvp = jvp!), [1.0, 0.5], (0.0, 1.0)),
            KenCarp4(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg()),
            (; dt = 0.01, adaptive = false, reltol = 1.0e-6, abstol = 1.0e-8),
        ),
    )
    for (prob_jvp, alg_jvp, kw) in cases
        rhs[] = 0
        jvps[] = 0
        sol_jvp = solve(prob_jvp, alg_jvp; kw...)
        @test SciMLBase.successful_retcode(sol_jvp)
        @test jvps[] > 0
        @test sol_jvp.stats.nf <= rhs[]
    end
end

@testset "Krylov reltol floor prevents GMRES happy-breakdown failures on tiny RHS" begin
    alg = ImplicitEuler(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg())
    for s in (1.0e-50, 1.0e-305)
        sol_iip = solve(
            ODEProblem((du, u, p, t) -> (fill!(du, s); nothing), ones(2), (0.0, 0.2)),
            alg; adaptive = false, dt = 0.1, maxiters = 30
        )
        @test SciMLBase.successful_retcode(sol_iip)
        @test sol_iip.t[end] == 0.2

        sol_oop = solve(
            ODEProblem((u, p, t) -> fill(s, length(u)), ones(2), (0.0, 0.2)),
            alg; adaptive = false, dt = 0.1, maxiters = 30
        )
        @test SciMLBase.successful_retcode(sol_oop)
        @test sol_oop.t[end] == 0.2
    end

    sol_f32 = solve(
        ODEProblem((du, u, p, t) -> (fill!(du, 1.0f-35); nothing), ones(Float32, 2), (0.0f0, 0.2f0)),
        alg; adaptive = false, dt = 0.1f0, maxiters = 30
    )
    @test SciMLBase.successful_retcode(sol_f32)
    @test sol_f32.t[end] == 0.2f0

    sol_ad = solve(
        ODEProblem((du, u, p, t) -> (fill!(du, 1.0e-305); nothing), ones(2), (0.0, 0.2)),
        alg; reltol = 1.0e-16, abstol = 1.0e-16
    )
    @test SciMLBase.successful_retcode(sol_ad)
    @test sol_ad.t[end] == 0.2
end

@testset "fixed-step GMRES keeps U=2^56 coupled component, BigFloat allocs 0, unsolved tiny state" begin
    using LinearSolve: WarmStart
    h, U, c = 2.0^-12, 2.0^56, 2.0^-37
    function f_coupled!(du, u, p, t)
        du[1] = iszero(t) ? 0.0 : 2.0^38
        du[2] = c * (u[1] - U) - u[2] / h
        return nothing
    end
    ls = KrylovJL_GMRES(warm_start = WarmStart.None)
    inner = NewtonRaphson(linsolve = ls, autodiff = AutoForwardDiff())
    alg_c = ImplicitEuler(linsolve = ls, nlsolve = NonlinearSolveAlg(inner))
    sol_c = solve(
        ODEProblem(f_coupled!, [U, 0.0], (0.0, h)), alg_c;
        dt = h, adaptive = false, abstol = [1.0, 1.0e-12], reltol = 1.0e-3
    )
    @test SciMLBase.successful_retcode(sol_c)
    @test sol_c.u[end][2] ≈ 2.0^-24 rtol = 1.0e-6
    @test sol_c.stats.nnonliniter == 2

    prob_bf = ODEProblem(
        (du, u, p, t) -> (du .= .-u; nothing), BigFloat[1, 2], (big"0.0", big"1.0")
    )
    function tol_allocs(integ)
        nlc = integ.cache.nlsolver.cache.cache
        set_inner_linear_reltol!(nlc, integ)
        return @allocated for _ in 1:100
            set_inner_linear_reltol!(nlc, integ)
        end
    end
    for ls in (LUFactorization(), KrylovJL_GMRES())
        integ_bf = init(
            prob_bf, ImplicitEuler(linsolve = ls, nlsolve = NonlinearSolveAlg());
            reltol = big"1e-6"
        )
        @test tol_allocs(integ_bf) == 0
    end

    sol_tiny = solve(
        ODEProblem((du, u, p, t) -> (fill!(du, 1.0e-50); nothing), fill(1.0e-50, 2), (0.0, 0.2)),
        ImplicitEuler(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg());
        adaptive = false, dt = 0.1
    )
    @test SciMLBase.successful_retcode(sol_tiny)
    @test sol_tiny.u[end] ≈ fill(1.2e-50, 2) rtol = 1.0e-6
end


@testset "Tiny-W GMRES breakdown checks roundoff and drains retry JVPs" begin
    a = ImplicitEuler(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg())
    f_ok!(du, u, p, t) = (
        du[1] = -1.0e-14 * (u[1] - 1) + 1.0e-40;
        du[2] = -4.0e-14 * (u[2] - 1) + 1.0e-40;
        nothing
    )
    f_ok(u, p, t) = [-1.0e-14 * (u[1] - 1) + 1.0e-40, -4.0e-14 * (u[2] - 1) + 1.0e-40]
    for prob_ok in (
            ODEProblem(f_ok!, ones(2), (0.0, 1.0e14)),
            ODEProblem(f_ok, ones(2), (0.0, 1.0e14)),
        )
        sol_ok = solve(prob_ok, a; dt = 1.0e14, adaptive = false, maxiters = 20)
        @test sol_ok.retcode == SciMLBase.ReturnCode.Success
        @test sol_ok.t[end] == 1.0e14
        @test sol_ok.u[end] ≈ [1.0, 1.0]
    end

    f_bad!(du, u, p, t) = (
        du[1] = -1.0e-14 * (u[1] - 2);
        du[2] = -4.0e-14 * (u[2] - 2);
        nothing
    )
    sol_bad = solve(
        ODEProblem(f_bad!, ones(2), (0.0, 1.0e14)), a;
        dt = 1.0e14, adaptive = false, maxiters = 20
    )
    @test !SciMLBase.successful_retcode(sol_bad)

    calls = Ref(0)
    f_count!(du, u, p, t) = (calls[] += 1; fill!(du, 1.0e-50); nothing)
    integ_c = init(
        ODEProblem(f_count!, ones(2), (0.0, 0.1)), a;
        dt = 0.1, adaptive = false, reltol = [1.0e-3, 1.0e-3]
    )
    sol_c = solve!(integ_c)
    @test sol_c.retcode == SciMLBase.ReturnCode.Success
    @test integ_c.cache.nlsolver.cache.W.J.njvps == 0
    @test sol_c.stats.nf >= 6
end


@testset "GMRES happy breakdown with usable residual reduction retries cleanly" begin
    function f_bd!(du, u, p, t)
        du[1] = (iszero(t) ? 0.0 : 1.0e-8) - (u[1] - 1)
        du[2] = 2.0e-13 * (u[1] - 1) - (u[2] - 1)
        return nothing
    end
    f_bd(u, p, t) = [
        (iszero(t) ? 0.0 : 1.0e-8) - (u[1] - 1),
        2.0e-13 * (u[1] - 1) - (u[2] - 1),
    ]
    ref = [1.000000005, 1.0]
    ls_nowarm = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None, precs = Returns((I, I)))
    for prob in (
            ODEProblem(f_bd!, ones(2), (0.0, 1.0)),
            ODEProblem(f_bd, ones(2), (0.0, 1.0)),
        )
        alg = ImplicitEuler(
            linsolve = ls_nowarm, nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls_nowarm))
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false, reltol = 1.0e-3, abstol = 1.0e-6, maxiters = 40)
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end] ≈ ref
    end

    prob_iip = ODEProblem(f_bd!, ones(2), (0.0, 1.0))
    alg_def = ImplicitEuler(
        linsolve = KrylovJL_GMRES(),
        nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = KrylovJL_GMRES()))
    )
    sol_def = solve(
        prob_iip, alg_def; dt = 1.0, adaptive = false, reltol = 1.0e-3, abstol = 1.0e-6, maxiters = 40
    )
    @test sol_def.retcode == SciMLBase.ReturnCode.Success
    @test sol_def.t[end] == 1.0
    @test sol_def.u[end] ≈ ref

    sol_ad = solve(prob_iip, alg_def; adaptive = true, reltol = [1.0e-3, 1.0e-3], abstol = 1.0e-6)
    @test sol_ad.retcode == SciMLBase.ReturnCode.Success
    @test sol_ad.t[end] == 1.0
    @test sol_ad.u[end] ≈ ref
end


@testset "Singular LU and near-singular GMRES failures are not accepted" begin
    f_sing(u, p, t) = u .- 1024.0 .+ 2.0^-41
    f_sing!(du, u, p, t) = (du .= u .- 1024.0 .+ 2.0^-41; nothing)
    alg_lu = ImplicitEuler(
        nlsolve = NonlinearSolveAlg(
            NewtonRaphson(linsolve = LUFactorization(), autodiff = AutoForwardDiff())
        )
    )
    for prob in (
            ODEProblem(f_sing, fill(1024.0, 2), (0.0, 1.0)),
            ODEProblem(f_sing!, fill(1024.0, 2), (0.0, 1.0)),
        )
        sol = solve(prob, alg_lu; dt = 1.0, adaptive = false)
        @test !SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 0.0
    end

    function g_nearsing(u, p, t)
        s = 1.0 - eps()
        b = 2.0^-40
        return [s * (u[1] - 1024.0) + b, (2s - 1) * (u[2] - 1024.0) + b]
    end
    alg_gm = ImplicitEuler(
        nlsolve = NonlinearSolveAlg(
            NewtonRaphson(
                linsolve = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None),
                autodiff = AutoForwardDiff()
            )
        )
    )
    sol_gm = solve(
        ODEProblem(g_nearsing, fill(1024.0, 2), (0.0, 1.0)), alg_gm;
        dt = 1.0, adaptive = false
    )
    @test !SciMLBase.successful_retcode(sol_gm)
    @test sol_gm.t[end] == 0.0
end

@testset "Anisotropic tiny-W GMRES breakdown does not accept a zero increment" begin
    h, U = 2.0^46, 2.0^66
    function rhs!(du, u, p, t)
        du[1] = -(u[1] - U) / h + (iszero(t) ? 0.0 : 2.0^-34)
        du[2] = (1 - 2.0^-35) * (u[2] - U) / h + (iszero(t) ? 0.0 : 2.0^-37)
        return nothing
    end
    function rhs(u, p, t)
        return [
            -(u[1] - U) / h + (iszero(t) ? 0.0 : 2.0^-34),
            (1 - 2.0^-35) * (u[2] - U) / h + (iszero(t) ? 0.0 : 2.0^-37),
        ]
    end
    ls = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None, precs = Returns((I, I)))
    alg_gm = ImplicitEuler(
        linsolve = ls,
        nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls))
    )
    alg_lu = ImplicitEuler(
        linsolve = LUFactorization(),
        nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = LUFactorization()))
    )
    for f in (rhs!, rhs)
        prob = ODEProblem(f, fill(U, 2), (0.0, h))
        sol_gm = solve(
            prob, alg_gm;
            dt = h, adaptive = false, reltol = 1.0e-12, abstol = 1.0e-8, maxiters = 8
        )
        @test !SciMLBase.successful_retcode(sol_gm)
        @test sol_gm.t[end] == 0.0
        sol_lu = solve(
            prob, alg_lu;
            dt = h, adaptive = false, reltol = 1.0e-12, abstol = 1.0e-8, maxiters = 8
        )
        @test SciMLBase.successful_retcode(sol_lu)
        @test sol_lu.u[end] - prob.u0 ≈ [0.0, 2.0^44]
    end
end

@testset "GMRES breakdown recovery preserves Float32 RHS and cancellation-small W" begin
    function f32!(du, u, p, t)
        du[1] = -1.0f-8 * (u[1] - 1) + 1.0f-25
        du[2] = -4.0f-8 * (u[2] - 1) + 1.0f-25
        return nothing
    end
    sol32 = solve(
        ODEProblem(f32!, ones(Float32, 2), (0.0, 1.0e8)),
        ImplicitEuler(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg());
        dt = 1.0e8, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol32)
    @test sol32.t[end] == 1.0e8
    @test sol32.u[end] ≈ Float32[1, 1]

    function f_cancel!(du, u, p, t)
        d1, d2 = 2.0^-40, 2.0^-39
        du[1] = (1 - d1) * (u[1] - 1) + d1 * 2.0^-57
        du[2] = (1 - d2) * (u[2] - 1) + d2 * 2.0^-56
        return nothing
    end
    ls = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None, precs = Returns((I, I)))
    sol_c = solve(
        ODEProblem(f_cancel!, ones(2), (0.0, 1.0)),
        ImplicitEuler(linsolve = ls, nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls)));
        dt = 1.0, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol_c)
    @test sol_c.t[end] == 1.0
    @test sol_c.u[end] ≈ [1.0, 1.0]
end

@testset "GMRES recovery checks linres.stats, nlstep_data u0perm, and DefaultLinearSolver" begin
    # Finding #1: rescaled solve returns Success with stats.inconsistent = true and cache = nothing
    h, U = 2.0^46, 2.0^100
    f_inc(u, p, t) = [
        -(u[1] - U) / h + (iszero(t) ? 0.0 : 2.0^-2),
        (1 - 2.0^-49) * (u[2] - U) / h + (iszero(t) ? 0.0 : 2.0^-4),
    ]
    function f_inc!(du, u, p, t)
        du[1] = -(u[1] - U) / h + (iszero(t) ? 0.0 : 2.0^-2)
        du[2] = (1 - 2.0^-49) * (u[2] - U) / h + (iszero(t) ? 0.0 : 2.0^-4)
        return nothing
    end
    ls_inc = KrylovJL_GMRES(
        warm_start = LinearSolve.WarmStart.None,
        precs = Returns((I, I)),
        reorthogonalization = true
    )
    alg_inc = ImplicitEuler(
        linsolve = ls_inc, nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls_inc))
    )
    alg_lu = ImplicitEuler(
        linsolve = LUFactorization(),
        nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = LUFactorization()))
    )
    for f in (f_inc, f_inc!)
        prob_inc = ODEProblem(f, fill(U, 2), (0.0, h))
        sol_inc = solve(
            prob_inc, alg_inc;
            dt = h, adaptive = false, reltol = 1.0e-9, abstol = 1.0e-9, maxiters = 8
        )
        @test !SciMLBase.successful_retcode(sol_inc)
        @test sol_inc.t[end] == 0.0
        sol_lu = solve(
            prob_inc, alg_lu;
            dt = h, adaptive = false, reltol = 1.0e-9, abstol = 1.0e-9, maxiters = 8
        )
        @test SciMLBase.successful_retcode(sol_lu)
        @test sol_lu.u[end] - prob_inc.u0 ≈ [0.0, 2.0^91]
    end

    # Finding #2: reduced nlstep_data uses u0perm views
    f_nl!(du, u, p, t) = (du .= iszero(t) ? (0.0, 0.0, 0.0) : (1.0e-10, 1.0e-10, 0.0); nothing)
    r_nl!(r, z, p) = (r .= (1.0e-14, 3.0e-14) .* (z .- p[]); nothing)
    stage = NonlinearProblem(NonlinearFunction{true}(r_nl!), zeros(2), Ref(0.0))
    noop = (prob, tmp) -> nothing
    data = SciMLBase.ODENLStepData(
        stage, [1, 2],
        (prob, c) -> (prob.p[] = 1.0e-10 * c[1]), noop, noop,
        (z, sol) -> (z[1:2] .= sol.u; z[3] = 0.0)
    )
    prob_nl = ODEProblem(ODEFunction(f_nl!; nlstep_data = data), ones(3), (0.0, 1.0))
    ls_nl = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None)
    alg_nl = ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls_nl)))
    sol_nl = solve(prob_nl, alg_nl; dt = 1.0, adaptive = false, maxiters = 8)
    @test SciMLBase.successful_retcode(sol_nl)
    @test sol_nl.t[end] == 1.0
    @test sol_nl.u[end] ≈ [1.0, 1.0, 1.0]
    sol_nl_tight = solve(
        prob_nl, alg_nl;
        dt = 1.0, adaptive = false, reltol = 1.0e-12, abstol = 1.0e-12, maxiters = 8
    )
    @test !SciMLBase.successful_retcode(sol_nl_tight)

    # Finding #3: DefaultLinearSolver choosing KrylovJL_GMRES recovers cleanly
    A_def = [-1.0e-14 1.0e-14 1.0e-40; 4.0e-14 -4.0e-14 2.0e-40; 0.0 0.0 0.0]
    prob_def = ODEProblem(ODEFunction(MatrixOperator(A_def)), ones(3), (0.0, 1.0e14))
    sol_def = solve(
        prob_def, ImplicitEuler(nlsolve = NonlinearSolveAlg());
        dt = 1.0e14, adaptive = false, maxiters = 8
    )
    @test SciMLBase.successful_retcode(sol_def)
    @test sol_def.t[end] == 1.0e14
    @test sol_def.u[end] ≈ [1.0, 1.0, 1.0]
end

@testset "GMRES recovery accepts sub-tolerance multi-pivot step and counts nsolve" begin
    δ = 2.0^-40
    ls = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None, precs = Returns((I, I)))
    alg = ImplicitEuler(linsolve = ls, nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls)))
    for iip in (true, false), correction in (2 * eps(), 4 * eps())
        f(u, p, t) = [
            (1 - δ) * (u[1] - 1) + (iszero(t) ? 0.0 : δ * correction),
            (1 - δ / 2) * (u[2] - 1) + (iszero(t) ? 0.0 : δ * correction),
        ]
        f(du, u, p, t) = (du .= f(u, p, t); nothing)
        sol = solve(
            ODEProblem{iip}(f, ones(2), (0.0, 1.0)), alg;
            dt = 1.0, adaptive = false, maxiters = 8, reltol = 1.0e-8, abstol = 1.0e-12
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 1.0
        @test sol.u[end] ≈ [1.0, 1.0] atol = 1.0e-12
    end

    function f_work!(du, u, p, t)
        du[1] = -1.0e-14 * (u[1] - 1) + 1.0e-40
        du[2] = -4.0e-14 * (u[2] - 1) + 1.0e-40
        return nothing
    end
    sol_w = solve(
        ODEProblem(f_work!, ones(2), (0.0, 2.0e14)),
        ImplicitEuler(
            linsolve = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None),
            nlsolve = NonlinearSolveAlg()
        );
        dt = 1.0e14, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol_w)
    @test sol_w.stats.nsolve >= 3
end

@testset "GMRES breakdown cap and inconsistent-Success rejection" begin
    h = 2.0^42
    A1 = Diagonal([1 / h - 2.0^-38, 1 / h - 2.0^-94])
    b1 = [2.0^-74, 2.0^-78]
    A2 = [1 / h - 2.0^-37 0.0; -2.0^-37 1 / h - 2.0^-94]
    b2 = [2.0^-74, 0.0]
    alg_gmres = ImplicitEuler(linsolve = KrylovJL_GMRES(), nlsolve = NonlinearSolveAlg())
    alg_lu = ImplicitEuler(linsolve = LUFactorization(), nlsolve = NonlinearSolveAlg())
    for (A, b, expected) in (
                (A1, b1, [2.0^-36, 65536.0]),
                (A2, b2, [2.0^-37, -1048576.0]),
            ),
            iip in (true, false)
        f(u, p, t) = A * u .+ (iszero(t) ? zeros(2) : b)
        f(du, u, p, t) = (mul!(du, A, u); iszero(t) || (du .+= b); nothing)
        prob = ODEProblem{iip}(f, zeros(2), (0.0, h))
        sol = solve(prob, alg_gmres; dt = h, adaptive = false, abstol = 1.0e-4)
        @test !SciMLBase.successful_retcode(sol)
        @test sol.t[end] == 0.0
        sol_lu = solve(prob, alg_lu; dt = h, adaptive = false, abstol = 1.0e-4)
        @test SciMLBase.successful_retcode(sol_lu)
        @test sol_lu.u[end] ≈ expected
    end

    h_ok = 2.0^46
    ls_ok = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None, precs = Returns((I, I)))
    alg_ok = ImplicitEuler(
        linsolve = ls_ok, nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls_ok))
    )
    rhs_ok(u, p, t) = [2.0^-100, 0.0]
    rhs_ok(du, u, p, t) = (du .= (2.0^-100, 0.0); nothing)
    for iip in (true, false)
        sol_ok = solve(
            ODEProblem{iip}(rhs_ok, ones(2), (0.0, h_ok)), alg_ok;
            dt = h_ok, adaptive = false, maxiters = 6
        )
        @test sol_ok.retcode == SciMLBase.ReturnCode.Success
        @test sol_ok.t[end] == h_ok
        @test sol_ok.u[end] == ones(2)
    end
end

@testset "MINRES inconsistent-Success and GMRES happy-breakdown parity" begin
    precs = Returns((I, I))
    ls_minres = KrylovJL_MINRES(; precs, warm_start = LinearSolve.WarmStart.None, rtol = 1.0e-3)
    alg_minres = ImplicitEuler(linsolve = ls_minres, nlsolve = NonlinearSolveAlg())
    decay(u, p, t) = [-u[1], -1.01 * u[2]]
    decay(du, u, p, t) = (du .= (-u[1], -1.01 * u[2]); nothing)
    for iip in (true, false)
        sol_fx = solve(
            ODEProblem{iip}(decay, ones(2), (0.0, 0.1)), alg_minres;
            dt = 0.1, adaptive = false, reltol = 1.0e-3, abstol = 1.0e-6, maxiters = 100
        )
        @test SciMLBase.successful_retcode(sol_fx)
        @test sol_fx.t[end] == 0.1
        sol_ad = solve(
            ODEProblem{iip}(decay, ones(2), (0.0, 1.0)), alg_minres;
            reltol = 1.0e-3, abstol = 1.0e-6, maxiters = 100
        )
        @test SciMLBase.successful_retcode(sol_ad)
        @test sol_ad.t[end] == 1.0
    end

    ls_gmres = KrylovJL_GMRES(; precs, warm_start = LinearSolve.WarmStart.None)
    alg_gmres = ImplicitEuler(linsolve = ls_gmres, nlsolve = NonlinearSolveAlg())
    triangular(u, p, t) = [iszero(t) ? 0.0 : 2.0^-6, 2.0^-40 * (u[1] - 1)]
    triangular(du, u, p, t) = (du .= (iszero(t) ? 0.0 : 2.0^-6, 2.0^-40 * (u[1] - 1)); nothing)
    for iip in (true, false)
        sol_tri = solve(
            ODEProblem{iip}(triangular, [1.0, 16.0], (0.0, 1.0)), alg_gmres;
            dt = 1.0, adaptive = false, reltol = 1.0e-6, abstol = 1.0e-9, maxiters = 20
        )
        @test SciMLBase.successful_retcode(sol_tri)
        @test sol_tri.t[end] == 1.0
        @test sol_tri.u[end] ≈ [1.0 + 2.0^-6, 16.0] atol = 1.0e-12
    end
end

@testset "GMRES minimum-pivot recovery on anisotropic tiny-W systems" begin
    ls = KrylovJL_GMRES(warm_start = LinearSolve.WarmStart.None, precs = Returns((I, I)))
    alg = ImplicitEuler(linsolve = ls, nlsolve = NonlinearSolveAlg(NewtonRaphson(linsolve = ls)))
    for (T, h, b) in (
                (Float32, 2.0f0^20, 2.0f0^-50),
                (Float64, 2.0^48, 2.0^-110),
            ),
            iip in (true, false)
        f(u, p, t) = [one(T) - u[1] + b, b]
        f(du, u, p, t) = (du[1] = one(T) - u[1] + b; du[2] = b; nothing)
        sol = solve(
            ODEProblem{iip}(f, ones(T, 2), (zero(T), h)), alg;
            dt = h, adaptive = false, maxiters = 12
        )
        @test sol.retcode == SciMLBase.ReturnCode.Success
        @test sol.t[end] == h
        @test sol.u[end] == ones(T, 2)
    end
end
@testset "Fixed-step GMRES keeps RHS budget at matched accuracy" begin
    function run_fixed(amp, linsolve)
        n = 128
        calls = Ref(0)
        function f!(du, u, p, t)
            p[] += 1
            @inbounds for i in 1:n
                ul = i == 1 ? 0.0 : u[i - 1]
                ur = i == n ? 0.0 : u[i + 1]
                du[i] = 900.0 * (ul - 2 * u[i] + ur) - 12.0 * u[i]^3
            end
            return nothing
        end
        u0 = [amp * (sinpi(i / 129) + 0.12 * sinpi(37 * i / 129)) for i in 1:n]
        prob = ODEProblem(f!, u0, (0.0, 0.5), calls)
        alg = KenCarp4(; linsolve, nlsolve = NonlinearSolveAlg(), autodiff = AutoForwardDiff())
        sol = solve(prob, alg; dt = 0.01, adaptive = false, reltol = 1.0e-6, abstol = 1.0e-9)
        return sol, calls[]
    end
    for (amp, max_calls) in ((1.0e-8, 6_000), (1.0e-4, 12_000))
        sol_lu, _ = run_fixed(amp, LUFactorization())
        sol_gm, c_gm = run_fixed(amp, KrylovJL_GMRES())
        @test SciMLBase.successful_retcode(sol_gm)
        @test maximum(abs, sol_gm.u[end] .- sol_lu.u[end]) < 1.0e-12
        @test c_gm <= max_calls
    end
end
