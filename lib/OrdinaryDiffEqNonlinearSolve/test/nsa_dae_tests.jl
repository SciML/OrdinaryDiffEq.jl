using OrdinaryDiffEqBDF
using OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NLNewton, NonlinearSolveAlg
using NonlinearSolve: DFSane, KrylovJL_GMRES, NewtonRaphson, SimpleBroyden, SimpleNewtonRaphson
using ADTypes, LinearAlgebra, SciMLBase, SparseArrays
using Test

# Robertson in fully implicit residual form, third equation algebraic. The stage residual of
# a `DAEProblem` goes through `daenlf`/`oopdaenlf`, which are the only callers of the
# `DAEFunction` methods of `_compute_rhs!`/`_compute_rhs` — a signature the adapters used to
# disagree with, so every `NonlinearSolveAlg` call on a true DAE raised a `MethodError`.
function rober_dae!(out, du, u, p, t)
    k₁, k₂, k₃ = p
    out[1] = -k₁ * u[1] + k₃ * u[2] * u[3] - du[1]
    out[2] = k₁ * u[1] - k₂ * u[2]^2 - k₃ * u[2] * u[3] - du[2]
    out[3] = u[1] + u[2] + u[3] - 1.0
    return nothing
end

function rober_dae(du, u, p, t)
    k₁, k₂, k₃ = p
    return [
        -k₁ * u[1] + k₃ * u[2] * u[3] - du[1],
        k₁ * u[1] - k₂ * u[2]^2 - k₃ * u[2] * u[3] - du[2],
        u[1] + u[2] + u[3] - 1.0,
    ]
end

# Equivalent singular-mass-matrix ODE, for a reference independent of the DAE solvers.
function rober_mm!(du, u, p, t)
    k₁, k₂, k₃ = p
    du[1] = -k₁ * u[1] + k₃ * u[2] * u[3]
    du[2] = k₁ * u[1] - k₂ * u[2]^2 - k₃ * u[2] * u[3]
    du[3] = u[1] + u[2] + u[3] - 1.0
    return nothing
end

const P = [0.04, 3.0e7, 1.0e4]
const U0 = [1.0, 0.0, 0.0]
const DU0 = [-0.04, 0.04, 0.0]
const TSPAN = (0.0, 1.0e4)
const DVARS = [true, true, false]

prob_iip = DAEProblem(rober_dae!, DU0, U0, TSPAN, P; differential_vars = DVARS)
prob_oop = DAEProblem(
    DAEFunction{false}(rober_dae), DU0, U0, TSPAN, P; differential_vars = DVARS
)
prob_mm = ODEProblem(
    ODEFunction(rober_mm!; mass_matrix = [1.0 0 0; 0 1.0 0; 0 0 0]), U0, TSPAN, P
)
uref = solve(prob_mm, Rodas5P(); reltol = 1.0e-12, abstol = 1.0e-12).u[end]

nsa(ad) = NonlinearSolveAlg(NewtonRaphson(; autodiff = ad))

@testset "NonlinearSolveAlg solves a true DAEProblem" begin
    @testset "$pname / $aname / $adname" for (pname, prob) in
            (("in-place", prob_iip), ("out-of-place", prob_oop)),
            (aname, ALG) in (("DFBDF", DFBDF), ("DImplicitEuler", DImplicitEuler)),
            (adname, ad) in
            (("AutoFiniteDiff", AutoFiniteDiff()), ("AutoForwardDiff", AutoForwardDiff()))

        sol = solve(prob, ALG(nlsolve = nsa(ad)); reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)

        ref = solve(prob, ALG(); reltol = 1.0e-8, abstol = 1.0e-8)
        @test SciMLBase.successful_retcode(ref)

        # Right answer, not merely a successful retcode: within the accuracy `NLNewton`
        # itself reaches on this problem at this tolerance.
        tol = 4 * maximum(abs, (ref.u[end] .- uref) ./ max.(abs.(uref), 1.0e-8)) + 1.0e-6
        @test maximum(abs, (sol.u[end] .- uref) ./ max.(abs.(uref), 1.0e-8)) < tol

        # And it must get there by taking a comparable number of steps: a stage that never
        # converges still integrates the problem, just with `dt` driven to nothing.
        @test 0.25 < sol.stats.naccept / ref.stats.naccept < 4
    end
end

# An inner solver without an iterator interface solves each stage of the out-of-place residual.
@testset "SimpleNonlinearSolve inner solver on a DAE, $pname" for (pname, prob) in (
        ("in-place", prob_iip), ("out-of-place", prob_oop),
    )

    inner = SimpleNewtonRaphson(autodiff = AutoFiniteDiff())
    sol = solve(prob, DFBDF(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-6, abstol = 1.0e-9)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ uref rtol = 1.0e-3
end

# The stored Jacobians use the inner solver's backend: this residual cannot take dual numbers.
@testset "DAE residual for finite differences only, $(iip ? "in-place" : "out-of-place"), $(nameof(ALG))" for iip in (true, false),
        ALG in (DFBDF, DImplicitEuler)

    f(du::Vector{Float64}, u::Vector{Float64}, p, t) = [du[1] + u[1], u[2] - 2u[1]]
    f(r, du::Vector{Float64}, u::Vector{Float64}, p, t) = (r .= f(du, u, p, t); nothing)
    prob = DAEProblem{iip}(f, [-1.0, -2.0], [1.0, 2.0], (0.0, 1.0); differential_vars = [true, false])
    ref = solve(prob, ALG(autodiff = AutoFiniteDiff()); reltol = 1.0e-6, abstol = 1.0e-8)
    sol = solve(prob, ALG(nlsolve = NonlinearSolveAlg()); reltol = 1.0e-6, abstol = 1.0e-8)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ exp(-1) * [1.0, 2.0] rtol = 1.0e-2
    @test sol.stats.naccept ≈ ref.stats.naccept rtol = 0.1
    @test sol.stats.njacs ≈ ref.stats.njacs atol = 1

    integ = init(prob, ALG(nlsolve = NonlinearSolveAlg(DFSane())))
    @test integ.cache.nlsolver.cache.W === nothing
end

# These inner solvers have no `init`, so each iteration builds its own stage problem. The exact
# solution is `[exp(-t / 2), exp(-t / 2) / 2]`.
@testset "Inner solvers without `init` solve a DAEProblem" begin
    linear(du, u, p, t) = [du[1] + u[1] - u[2], u[2] - u[1] / 2]
    linear!(out, du, u, p, t) = (out .= linear(du, u, p, t); nothing)
    exact = [exp(-0.5), exp(-0.5) / 2]
    @testset "iip = $iip, $(nameof(typeof(inner))), $(nameof(ALG))" for iip in (true, false),
            inner in (SimpleNewtonRaphson(autodiff = AutoForwardDiff()), SimpleBroyden()),
            (ALG, tol) in ((DFBDF, 1.0e-6), (DABDF2, 1.0e-3), (DImplicitEuler, 1.0e-3))

        prob = DAEProblem{iip}(
            iip ? linear! : linear, [-0.5, -0.25], [1.0, 0.5], (0.0, 1.0);
            differential_vars = [true, false]
        )
        kwargs = ALG === DImplicitEuler ? (; dt = 1.0e-3, adaptive = false) :
            (; reltol = 1.0e-8, abstol = 1.0e-8)
        sol = solve(prob, ALG(nlsolve = NonlinearSolveAlg(inner)); kwargs...)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ exact rtol = tol
        ref = solve(prob, ALG(); kwargs...)
        @test sol.stats.naccept < 2 * ref.stats.naccept
    end
end

@testset "In-place ComplexF64 DAEProblem falls back from ForwardDiff" begin
    f!(r, du, u, p, t) = (r[1] = du[1] + 2u[1] - 0.5u[2]; r[2] = u[2] - 0.5u[1]; nothing)
    prob = DAEProblem{true}(
        f!, ComplexF64[-1.75 - 0.875im, -0.875 - 0.4375im],
        ComplexF64[1.0 + 0.5im, 0.5 + 0.25im], (0.0, 1.0);
        differential_vars = [true, false]
    )
    for ALG in (DFBDF, DImplicitEuler, DABDF2),
            inner in (NewtonRaphson(), NewtonRaphson(autodiff = AutoForwardDiff()))

        sol = solve(prob, ALG(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-4, abstol = 1.0e-6)
        @test SciMLBase.successful_retcode(sol)
        ref = solve(prob, ALG(); reltol = 1.0e-4, abstol = 1.0e-6)
        @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-3
    end
end

@testset "with_inner_autodiff keeps same-backend inner options" begin
    outer_fd = AutoFiniteDiff(fdtype = Val(:forward))
    inner_fd = AutoFiniteDiff(fdtype = Val(:central))
    alg_fd = OrdinaryDiffEqNonlinearSolve.with_inner_autodiff(
        DFBDF(autodiff = outer_fd), NonlinearSolveAlg(NewtonRaphson(autodiff = inner_fd))
    )
    @test OrdinaryDiffEqNonlinearSolve.alg_autodiff(alg_fd).fdtype == Val(:central)

    outer_fw = AutoForwardDiff(chunksize = 1)
    inner_fw = AutoForwardDiff(chunksize = 3)
    alg_fw = OrdinaryDiffEqNonlinearSolve.with_inner_autodiff(
        DFBDF(autodiff = outer_fw), NonlinearSolveAlg(NewtonRaphson(autodiff = inner_fw))
    )
    @test OrdinaryDiffEqNonlinearSolve.alg_autodiff(alg_fw) == inner_fw
end

@testset "DAE W reuse stage time, split AD/FD, analytic cj, and matrix-free Krylov" begin
    # 1. Stage-time evaluation with always_new = true
    f_st(du, u, p, t) = exp(-160t) * (du + u)
    f_st(r, du, u, p, t) = (r .= exp(-160t) .* (du .+ u); nothing)
    for iip in (true, false)
        sol_st = solve(
            DAEProblem{iip}(f_st, [-1.0], [1.0], (0.0, 0.1)),
            DImplicitEuler(nlsolve = NonlinearSolveAlg(always_new = true));
            dt = 0.1, adaptive = false
        )
        @test SciMLBase.successful_retcode(sol_st)
        @test sol_st.u[end] ≈ [1 / 1.1] rtol = 1.0e-6
    end

    # 2. Split ForwardDiff matching element types
    f_dual(du::Vector{T}, u::Vector{T}, p, t) where {T} = du + u
    f_dual(r, du::Vector{T}, u::Vector{T}, p, t) where {T} = (r .= du .+ u; nothing)
    for iip in (true, false)
        sol_dual = solve(
            DAEProblem{iip}(f_dual, [-1.0], [1.0], (0.0, 1.0)),
            DImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())));
            dt = 0.05, adaptive = false
        )
        @test SciMLBase.successful_retcode(sol_dual)
    end

    # 3. Scaled finite-difference differentiation of du
    f_fd(du, u, p, t) = du .- 1.0e12
    f_fd(r, du, u, p, t) = (r .= du .- 1.0e12; nothing)
    for iip in (true, false)
        sol_fd = solve(
            DAEProblem{iip}(f_fd, [1.0e12], [0.0], (0.0, 1.0e-6)),
            DImplicitEuler(nlsolve = NonlinearSolveAlg());
            dt = 1.0e-6, adaptive = false, maxiters = 50
        )
        @test SciMLBase.successful_retcode(sol_fd)
        @test sol_fd.u[end] ≈ [1.0e6] rtol = 1.0e-5
    end

    # 4. Analytic combined Jacobian extracted at cj instead of cj = 1
    f_an(du, u, p, t) = u + 1.0e-18 * du .- 1
    f_an(r, du, u, p, t) = (r .= u .+ 1.0e-18 .* du .- 1; nothing)
    jac_an(du, u, p, cj, t) = reshape([1 + 1.0e-18 * cj], 1, 1)
    jac_an(J, du, u, p, cj, t) = (J[1, 1] = 1 + 1.0e-18 * cj; nothing)
    for iip in (true, false)
        sol_an = solve(
            DAEProblem{iip}(DAEFunction{iip}(f_an; jac = jac_an), [1.0e18], [0.0], (0.0, 1.0e-18)),
            DImplicitEuler(nlsolve = NonlinearSolveAlg());
            dt = 1.0e-18, adaptive = false, maxiters = 50
        )
        @test SciMLBase.successful_retcode(sol_an)
        @test sol_an.u[end] ≈ [0.5] rtol = 1.0e-5
    end

    # 5. IIP DAE with KrylovJL_GMRES stays matrix-free
    calls = Ref(0)
    f_kr!(r, du, u, c, t) = (c[] += 1; r .= du .+ u; nothing)
    n = 128
    prob_kr = DAEProblem(f_kr!, fill(-1.0, n), ones(n), (0.0, 0.1), calls)
    inner_kr = NewtonRaphson(autodiff = AutoFiniteDiff(), linsolve = KrylovJL_GMRES())
    integ_kr = init(
        prob_kr, DImplicitEuler(nlsolve = NonlinearSolveAlg(inner_kr));
        dt = 0.1, adaptive = false, maxiters = 50
    )
    calls[] = 0
    sol_kr = solve!(integ_kr)
    @test SciMLBase.successful_retcode(sol_kr)
    @test integ_kr.cache.nlsolver.cache.W === nothing
    @test calls[] <= 30
end
@testset "DAE W reuse stage retry, mixed precision, and resize!" begin
    # 1. Stage-point retry when default Jacobian at t=0 is singular (W=0) while stage tstep=0.5 is nonsingular (W=4)
    f_sing(du, u, p, t) = du + (8t - 2) * u
    f_sing(r, du, u, p, t) = (r .= du .+ (8t - 2) .* u; nothing)
    jac_sing(du, u, p, cj, t) = reshape([cj + 8t - 2], 1, 1)
    jac_sing(J, du, u, p, cj, t) = (J[1, 1] = cj + 8t - 2; nothing)
    for iip in (true, false)
        sol_sing = solve(
            DAEProblem{iip}(DAEFunction{iip}(f_sing; jac = jac_sing), [2.0], [1.0], (0.0, 0.5)),
            DImplicitEuler(nlsolve = NonlinearSolveAlg());
            dt = 0.5, adaptive = false, maxiters = 10
        )
        @test sol_sing.retcode == ReturnCode.Success
        @test sol_sing.u[end] ≈ [0.5] rtol = 1.0e-6
    end

    # 2. Mixed-precision Float32 state + Float64 time preserves Vector{Float32} residual arguments (IIP;
    #    OOP `_compute_rhs` already widens `dustep` on base)
    f_mp_fd!(r, du::Vector{Float32}, u::Vector{Float32}, p, t) = (r .= du .+ u; nothing)
    for nlalg in (NLNewton(), NonlinearSolveAlg(NewtonRaphson(autodiff = AutoFiniteDiff())))
        alg = nlalg isa NLNewton ? DImplicitEuler(nlsolve = nlalg, autodiff = AutoFiniteDiff()) :
            DImplicitEuler(nlsolve = nlalg)
        sol_mp = solve(
            DAEProblem(f_mp_fd!, Float32[-1], Float32[1], (0.0, 0.25)),
            alg; dt = 0.25, adaptive = false, maxiters = 10
        )
        @test sol_mp.retcode == ReturnCode.Success
        @test sol_mp.u[end] ≈ Float32[0.8] rtol = 1.0e-5
    end
    f_mp_ad(du, u, p, t) = du .+ u
    f_mp_ad(r, du, u, p, t) = (r .= du .+ u; nothing)
    for iip in (true, false),
            nlalg in (NLNewton(), NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())))
        alg = nlalg isa NLNewton ? DImplicitEuler(nlsolve = nlalg, autodiff = AutoForwardDiff()) :
            DImplicitEuler(nlsolve = nlalg)
        sol_mp = solve(
            DAEProblem{iip}(f_mp_ad, Float32[-1], Float32[1], (0.0, 0.25)),
            alg; dt = 0.25, adaptive = false, maxiters = 10
        )
        @test sol_mp.retcode == ReturnCode.Success
        @test eltype(sol_mp.u[end]) === Float32
        @test sol_mp.u[end] ≈ Float32[0.8] rtol = 1.0e-5
    end

    # 3. resize! resizes separated DAE Jacobian wrappers and configs (both shrink 3 -> 2 and grow 3 -> 5)
    f_rs!(r, du, u, p, t) = (r .= du .+ u; nothing)
    for ad in (AutoForwardDiff(), AutoFiniteDiff()),
            nlalg in (NLNewton(), NonlinearSolveAlg(NewtonRaphson(autodiff = ad))),
            newlen in (2, 5)
        alg = nlalg isa NLNewton ? DImplicitEuler(nlsolve = nlalg, autodiff = ad) :
            DImplicitEuler(nlsolve = nlalg)
        prob_rs = DAEProblem(f_rs!, [-1.0, -2.0, -3.0], [1.0, 2.0, 3.0], (0.0, 0.2))
        integ_rs = init(
            prob_rs, alg; dt = 0.1, adaptive = false, dense = false, save_everystep = false
        )
        step!(integ_rs)
        resize!(integ_rs, newlen)
        resize!(integ_rs.du, newlen)
        if newlen > 3
            resize!(integ_rs.duprev, newlen)
            for k in 4:newlen
                integ_rs.u[k] = float(k)
                integ_rs.du[k] = -float(k)
                integ_rs.duprev[k] = -float(k)
            end
        end
        step!(integ_rs)
        @test integ_rs.t ≈ 0.2
        @test length(integ_rs.u) == newlen
        @test all(isfinite, integ_rs.u)
    end
end
@testset "DAE W reuse stage scale, analytic cancellation, and widening" begin
    # 1. Rapidly varying residual scale and finite divergence on fixed-step DImplicitEuler
    f_scale!(r, du, u, p, t) = (r .= exp(-300t) .* (du .+ u); nothing)
    sol_scale = solve(
        DAEProblem(f_scale!, [-1.0], [1.0], (0.0, 0.1)),
        DImplicitEuler(nlsolve = NonlinearSolveAlg()); dt = 0.1, adaptive = false
    )
    @test sol_scale.retcode == ReturnCode.Success
    @test sol_scale.u[end] ≈ [10 / 11] rtol = 1.0e-6

    f_fdiv!(r, du, u, p, t) = (r .= du .+ 3t .* u; nothing)
    sol_fdiv = solve(
        DAEProblem(f_fdiv!, [0.0], [1.0], (0.0, 1.0)),
        DImplicitEuler(nlsolve = NonlinearSolveAlg()); dt = 1.0, adaptive = false
    )
    @test sol_fdiv.retcode == ReturnCode.Success
    @test sol_fdiv.u[end] ≈ [0.25] rtol = 1.0e-6

    # 2. Combined analytic Jacobian at cj = 2 with 2^55 cancellation
    f_can!(r, du, u, p, t) = (r .= 2.0^55 .* (du .- 2 .* u) .+ u .- 2t; nothing)
    jac_can!(J, du, u, p, cj, t) = (J[1, 1] = 2.0^55 * (cj - 2) + 1; nothing)
    sol_can_iip = solve(
        DAEProblem(DAEFunction(f_can!; jac = jac_can!), [0.0], [0.0], (0.0, 0.5)),
        DImplicitEuler(nlsolve = NonlinearSolveAlg()); dt = 0.5, adaptive = false
    )
    @test sol_can_iip.retcode == ReturnCode.Success
    @test sol_can_iip.u[end] ≈ [1.0] rtol = 1.0e-6

    f_can(du, u, p, t) = 2.0^55 .* (du .- 2 .* u) .+ u .- 2t
    jac_can(du, u, p, cj, t) = reshape([2.0^55 * (cj - 2) + 1], 1, 1)
    sol_can_oop = solve(
        DAEProblem(DAEFunction{false}(f_can; jac = jac_can), [0.0], [0.0], (0.0, 0.5)),
        DImplicitEuler(nlsolve = NonlinearSolveAlg()); dt = 0.5, adaptive = false
    )
    @test sol_can_oop.retcode == ReturnCode.Success
    @test sol_can_oop.u[end] ≈ [1.0] rtol = 1.0e-6

    # 3. OOP analytic Jacobian widening from Diagonal at t = 0 to dense Matrix at t > 0
    f_wide(du, u, p, t) = [du[1] + u[1] - t * u[2], du[2] + 2u[2]]
    jac_wide(du, u, p, cj, t) =
        iszero(t) ? Diagonal([cj + 1, cj + 2]) : [cj + 1 -t; 0 cj + 2]
    sol_wide = solve(
        DAEProblem(DAEFunction(f_wide; jac = jac_wide), [-1.0, -2.0], [1.0, 1.0], (0.0, 0.2)),
        DImplicitEuler(nlsolve = NonlinearSolveAlg()); dt = 0.1, adaptive = false
    )
    @test sol_wide.retcode == ReturnCode.Success
    @test sol_wide.u[end] ≈ [0.8459595959595959, 0.6944444444444444] rtol = 1.0e-6
end


@testset "Analytic DAE Jacobian evaluates at stage derivative" begin
    g(x) = x + 2.0^50 * min(x + 0.5, 0.0)^3
    target(t) = (1 - t) * g(-1.0) + t * 0.25
    fa(du, u, p, t) = [g(du[1]) - target(t)]
    fa!(r, du, u, p, t) = (r[1] = g(du[1]) - target(t); nothing)
    ja(du, u, p, cj, t) = reshape([cj * (1 + 3 * 2.0^50 * min(du[1] + 0.5, 0.0)^2)], 1, 1)
    ja!(J, du, u, p, cj, t) = (J .= ja(du, u, p, cj, t); nothing)
    for dae in (DAEFunction(fa; jac = ja), DAEFunction(fa!; jac = ja!))
        prob = DAEProblem(dae, [-1.0], [1.0], (0.0, 1.0))
        sol = solve(prob, DImplicitEuler(nlsolve = NonlinearSolveAlg()); dt = 1.0, adaptive = false)
        u = only(sol.u[end])
        @test sol.retcode == ReturnCode.Success
        @test u ≈ 1.25 atol = 1.0e-10
        @test abs(g(u - 1) - target(1.0)) < 1.0e-10
    end
end

@testset "Sparse DAE resize re-pins union pattern for separated configs" begin
    using SparseConnectivityTracer: TracerLocalSparsityDetector
    using LinearSolve: LUFactorization
    function residual_rs!(r, du, u, p, t)
        r[1] = du[1] + u[1]
        for i in 2:length(u)
            r[i] = du[i] + u[i] + u[i - 1]
        end
        return nothing
    end
    dt = 1.0
    ad = AutoSparse(
        AutoForwardDiff();
        sparsity_detector = TracerLocalSparsityDetector(),
    )
    prob = DAEProblem(residual_rs!, [-1.0, -3.0, -5.0], [1.0, 2.0, 3.0], (0.0, 2dt))
    alg = DImplicitEuler(
        autodiff = ad, linsolve = LUFactorization(),
        nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoFiniteDiff())),
    )
    integ = init(prob, alg; dt, adaptive = false, dense = false, save_everystep = false)
    step!(integ)
    resize!(integ, 2)
    resize!(integ.du, 2)
    resize!(integ.duprev, 2)
    step!(integ)
    @test integ.t == 2.0
    @test integ.u ≈ [0.25, 0.25] rtol = 1.0e-6
end

@testset "NLNewton preserves duprev analytic evaluation and structured OOP Jacobians" begin
    using LinearAlgebra: Diagonal, Tridiagonal

    f_an(du, u, p, t) = @. 2du^2 - du^3 - 1
    f_an!(r, du, u, p, t) = (r .= f_an(du, u, p, t); nothing)
    jac_an(du, u, p, cj, t) = reshape([cj * (4du[1] - 3du[1]^2)], 1, 1)
    jac_an!(J, du, u, p, cj, t) = (J .= jac_an(du, u, p, cj, t); nothing)

    for iip in (false, true)
        fun = DAEFunction{iip}(iip ? f_an! : f_an; jac = iip ? jac_an! : jac_an)
        prob = DAEProblem(fun, [1.0], [1.0], (0.0, 0.5))
        sol = solve(prob, DImplicitEuler(nlsolve = NLNewton()); dt = 0.5, adaptive = false, maxiters = 20)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 0.5
        @test sol.u[end] ≈ [1.5]
    end

    f_lin(du, u, p, t) = du + u
    for Jfn in (
            (du, u, p, cj, t) -> Diagonal(fill(cj + 1, length(u))),
            (du, u, p, cj, t) -> Tridiagonal(zeros(length(u) - 1), fill(cj + 1, length(u)), zeros(length(u) - 1)),
        )
        prob = DAEProblem(DAEFunction(f_lin; jac = Jfn), [-1.0, -2.0], [1.0, 2.0], (0.0, 0.1))
        sol = solve(prob, DImplicitEuler(nlsolve = NLNewton()); dt = 0.1, adaptive = false, maxiters = 20)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] ≈ [10 / 11, 20 / 11]
    end
end

@testset "Combined DAE Jacobian avoids cancellation between partials" begin
    f_cancel(du, u, p, t) = @. 2.0^55 * (du - 2u) + u - 2t
    f_cancel!(r, du, u, p, t) = (r .= f_cancel(du, u, p, t); nothing)
    for iip in (false, true), ad in (AutoFiniteDiff(), AutoForwardDiff())
        prob = DAEProblem{iip}(iip ? f_cancel! : f_cancel, [0.0], [0.0], (0.0, 0.5))
        alg = DImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = ad)))
        sol = solve(prob, alg; dt = 0.5, adaptive = false, maxiters = 20)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 0.5
        @test sol.u[end] ≈ [1.0]
    end
end


@testset "DAE Jacobian edge cases (zero shift, predictor base, mixed precision)" begin
    # 1. Sparse zero-shift fast-path avoids 0.0 * Inf = NaN
    f_ovf!(r, du, u, p, t) = (r[1] = 1.0e308 * (du[1] - 2u[1]) + u[1] - 2t; nothing)
    j_ovf!(J, du, u, p, cj, t) = (J[1, 1] = 1.0e308 * (cj - 2) + 1; nothing)
    prob_ovf = DAEProblem(
        DAEFunction(f_ovf!; jac = j_ovf!, jac_prototype = sparse([1], [1], [1.0])),
        [0.0], [0.0], (0.0, 0.5),
    )
    alg_fd = DImplicitEuler(
        linsolve = LUFactorization(),
        nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())),
    )
    sol_ovf = solve(prob_ovf, alg_fd; dt = 0.5, adaptive = false)
    @test sol_ovf.retcode == ReturnCode.Success
    @test sol_ovf.t[end] == 0.5
    @test sol_ovf.u[end] ≈ [1.0]

    f_fin!(r, du, u, p, t) = (r[1] = 2.0^1023 * (du[1] - u[1] - t); nothing)
    j_fin!(J, du, u, p, cj, t) = (J[1, 1] = 2.0^1023 * (cj - 1); nothing)
    prob_fin = DAEProblem(
        DAEFunction(f_fin!; jac = j_fin!, jac_prototype = sparse([1], [1], [1.0])),
        [0.0], [0.0], (0.0, 0.5),
    )
    sol_fin = solve(prob_fin, alg_fd; dt = 0.5, adaptive = false)
    @test sol_fin.retcode == ReturnCode.Success
    @test sol_fin.t[end] == 0.5
    @test sol_fin.u[end] ≈ [0.5]

    # 2. NLNewton analytic Jacobian stays at integrator.t
    r_at(du, u, p, t) = @. sqrt(du + 1.5 - 2t) - sqrt(0.5)
    r_at!(o, du, u, p, t) = (o .= r_at(du, u, p, t); nothing)
    j_at(du, u, p, cj, t) = reshape([cj / (2 * sqrt(du[1] + 1.5 - 2t))], 1, 1)
    j_at!(J, du, u, p, cj, t) = (J[1, 1] = j_at(du, u, p, cj, t)[1]; nothing)
    for iip in (true, false)
        fun = DAEFunction{iip}(iip ? r_at! : r_at; jac = iip ? j_at! : j_at)
        prob = DAEProblem(fun, [-1.0], [1.0], (0.0, 0.5))
        sol = solve(prob, DImplicitEuler(nlsolve = NLNewton()); dt = 0.5, adaptive = false)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] ≈ [1.0]
    end

    # 3. Adaptive DFBDF uses predictor base u₀ in DAE Jacobian wrappers
    function r_log(du, u, p, t)
        shift = 0.1 - max(0.0, 1.5 * (t - 0.5))
        return @. du - 1 + 0.1 * (log(u + shift) - log(t + shift))
    end
    r_log!(o, du, u, p, t) = (o .= r_log(du, u, p, t); nothing)
    for iip in (true, false)
        prob = DAEProblem{iip}(iip ? r_log! : r_log, [1.0], [0.0], (0.0, 1.0))
        alg = DFBDF(nlsolve = NonlinearSolveAlg(always_new = true))
        sol = solve(prob, alg; dt = 0.5, dtmax = 0.5, abstol = 1.0, reltol = 0.0)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end] ≈ [1.0] atol = 1.0e-4
    end

    # 4. IIP domain-sensitive residual with custom predictor
    log_res!(r, du, u, p, t) = (r[1] = log(du[1] + 0.25 - t) - log(1.25 - t); nothing)
    pred!(out, uprev, p, t, dt) = (out[1] = uprev[1] + dt; nothing)
    prob_pred = DAEProblem(log_res!, [1.0], [0.0], (0.0, 0.5))
    sol_pred = solve(
        prob_pred, DImplicitEuler(nlsolve = NonlinearSolveAlg(predictor = pred!));
        dt = 0.5, adaptive = false,
    )
    @test sol_pred.retcode == ReturnCode.Success
    @test sol_pred.u[end] ≈ [0.5]

    # 5. Mixed-precision Float32 state with Float64 tspan/dt
    mp_f!(r, du, u, p, t) = (r .= du .+ u; nothing)
    jac_typed!(J::Matrix{T}, du, u, p, cj::T, t) where {T} = (J[1, 1] = 1 + cj; nothing)
    for nlalg in (NLNewton(), NonlinearSolveAlg())
        prob_mp = DAEProblem(
            DAEFunction(mp_f!; jac = jac_typed!), Float32[-1], Float32[1], (0.0, 0.25),
        )
        sol_mp = solve(prob_mp, DImplicitEuler(nlsolve = nlalg); dt = 0.25, adaptive = false)
        @test sol_mp.retcode == ReturnCode.Success
        @test sol_mp.u[end] ≈ Float32[0.8]
    end

    # OOP mixed-precision Float32 state + Float64 dt preserves precision in DAEResidualDerivativeWrapper
    # (IIP `DAEJacobianCombinedWrapper` matches `eltype(out)` and already fails on base).
    dt_mp = 0.3
    f_mp_c(du, u, dt, t) = @. 2.0^45 * (du - inv(dt) * u) + u - t / dt
    prob_c = DAEProblem(f_mp_c, Float32[0], Float32[0], (0.0, dt_mp), dt_mp)
    alg_c = DImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())))
    sol_c = solve(prob_c, alg_c; dt = dt_mp, adaptive = false)
    @test sol_c.retcode == ReturnCode.Success
    @test sol_c.u[end] ≈ Float32[1.0]
end
