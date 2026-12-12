# NonlinearSolveAlg with inner algorithms that have no `init` (every SimpleNonlinearSolve
# algorithm): these land in `NonlinearSolveBase.NonlinearSolveNoInitCache`, a fallback with
# no iteration state, so `step!`, `get_fu`, `.stats` and `not_terminated` are all
# unavailable and the cache can only be driven by complete `solve!` calls. A
# SimpleNewtonRaphson solve ends on the integrator's own κ/η test; the others end on their
# own default criterion.
using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using NonlinearSolve: NewtonRaphson
using SimpleNonlinearSolve
using NonlinearSolveBase
using SciMLBase, LinearAlgebra
using StaticArrays: SMatrix, SVector
using Test

@testset "ForwardDiff Newton correction shapes" begin
    f(x, p) = p .* x .^ 2 .- 1
    correction = OrdinaryDiffEqNonlinearSolve.ForwardDiffCorrection(f, 3.0)
    for x in (2.0, [2.0, 3.0], [2.0 3.0; 4.0 5.0])
        fu = f(x, 3.0)
        δ = correction(fu, x)
        @test size(δ) == size(x)
        @test δ ≈ fu ./ (6 .* x)
    end
end

@testset "agreeing no-init solves certify the stage" begin
    settled_ndz = OrdinaryDiffEqNonlinearSolve.settled_ndz
    @test settled_ndz(0.5, (; iter = 2), true) == 0
    @test settled_ndz(2.0, (; iter = 2), true) == 2
    @test settled_ndz(0.5, (; iter = 1), true) == 0.5
    @test settled_ndz(0.5, (; iter = 2), false) == 0.5
end

prob_scalar = ODEProblem((u, p, t) -> -u, 1.0, (0.0, 1.0))

@testset "no-init Newton state types" begin
    f(u, p, t) = -u
    jac(u, p, t) = -one(SMatrix{4, 4, Float64})
    f!(du, u, p, t) = (du .= -u; nothing)
    jac!(J, u, p, t) = (J[1, 1] = -1; nothing)
    static_jac(u, p, t) = SMatrix{1, 1}(-1.0 + 0.0im)
    for (rhs, u0) in (
            (ODEFunction(f!; jac = jac!), ComplexF64[1 + 2im]),
            (ODEFunction(f; jac = static_jac), SVector(1.0 + 2.0im)),
            (f, 1.0 + 1.0im),
            (f, [1.0 + 1.0im]),
            (ODEFunction(f; jac), SMatrix{2, 2}(1.0, 2.0, 3.0, 4.0)),
        )
        @testset "$(typeof(u0))" begin
            prob = ODEProblem(rhs, u0, (0.0, 1.0))
            sol = solve(
                prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson()));
                dt = 1.0, adaptive = false
            )
            @test SciMLBase.successful_retcode(sol.retcode)
            @test sol.t[end] == 1.0
            @test sol.u[end] == u0 / 2
        end
    end
end

@testset "resolved Newton cycle" begin
    function residual(u)
        q = 256u
        a = (128^2 - 128 + 1) / (128^2 * 127^2)
        return 1 - q + q^2 - a * q^2 * (q - 1)^2
    end
    sol = solve(
        ODEProblem((u, p, t) -> u - residual(u), 0.0, (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson()));
        dt = 1.0, adaptive = false, abstol = 1 / 128, reltol = 1.0e-6
    )
    @test sol.retcode == ReturnCode.ConvergenceFailure ||
        (sol.retcode == ReturnCode.Success && sol.t[end] == 1 && abs(residual(sol.u[end])) ≤ 1 / 128)
end

# The same cycle in Float32 about `c`: updates of a few ulps (`h`) are still resolved
# corrections. The two-component case adds a component at its rounding limit.
@testset "resolved Float32 Newton cycle ($(typeof(u0)), c = $c)" for (u0, c, h) in (
        (1.0f0, 1.0f0, 4eps(1.0f0)),
        (Float32[1], 1.0f0, 4eps(1.0f0)),
        (Float32[1, 1], -0.125f0, 4eps(-1.125f0)),
    )
    a = Float32((128^2 - 128 + 1) / (128^2 * 127^2))
    r(q) = 1 - q + q^2 - a * q^2 * (q - 1)^2
    cycle(u) = u - 1.0f0 - h * r((u - c) / h)
    mixed = length(u0) == 2
    f(u, p, t) = mixed ? [1.001f0 - u[1], cycle(u[2])] : cycle.(u)
    predictor = mixed ? (uprev, p, t, dt) -> Float32[1, c] : nothing
    abstol, reltol = 1.0f-8, 1.0f-6
    sol = solve(
        ODEProblem(f, u0, (0.0f0, 1.0f0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson(); predictor));
        dt = 1.0f0, adaptive = false, abstol, reltol
    )
    function bracket(lo, hi)
        for _ in 1:200
            mid = (lo + hi) / 2
            sign(r(big(mid))) == sign(r(big(lo))) ? (lo = mid) : (hi = mid)
        end
        return c + h * (lo + hi) / 2
    end
    roots = (bracket(-1000.0, 0.0), bracket(1.0, 1000.0))
    u = last(sol.u[end])
    @test sol.retcode == ReturnCode.ConvergenceFailure ||
        sol.retcode == ReturnCode.Success && sol.t[end] == 1 &&
        minimum(abs(u - root) / (abstol + reltol * max(1, abs(u))) for root in roots) ≤ 1
end

@testset "Float32 rounding ($iip, $reltol)" for iip in (true, false), reltol in (1.0f-6, 1.0f-5)
    f(u, p, t) = @. 1 - u^2
    f!(du, u, p, t) = (@. du = 1 - u^2; nothing)
    abstol = 1.0f-8
    sol = solve(
        ODEProblem(iip ? f! : f, Float32[0.25], (0.0f0, 1.0f0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson()));
        dt = 1.0f0, adaptive = false, abstol, reltol
    )
    root = (sqrt(6) - 1) / 2
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == 1
    @test abs(only(sol.u[end]) - root) ≤ abstol + reltol * abs(root)
end

# `u' = b - λu`, so the stage from `u₀ = 1` is `(1 + h⋅b)/(1 + h⋅λ)`, reached only up to the
# rounding error of the residual.
λ8 = 1 .+ (0:7) ./ 8.0f0
b8 = λ8 .* (0.99f0 .+ 0.02f0 .* mod.((1:8) .* 0.618f0, 1))
@testset "near-equilibrium Float32 rounding ($(length(b)) components, h = $h, $iip)" for
    (b, λ, h) in (
            ([1.001f0], [1.0f0], 1.0f0), ([1.001f0, -1.1f0], [1.0f0, 0.5f0], 1.0f0),
            ([1.49f0], [1.5f0], 2.0f0), (b8, λ8, 2.0f0),
        ), iip in (true, false)
    f(u, p, t) = b .- λ .* u
    f!(du, u, p, t) = (@. du = b - λ * u; nothing)
    jac(u, p, t) = Matrix(Diagonal(-λ))
    jac!(J, u, p, t) = (J .= Diagonal(-λ); nothing)
    rhs = iip ? ODEFunction(f!; jac = jac!) : ODEFunction(f; jac)
    abstol, reltol = 1.0f-8, 1.0f-6
    u0 = ones(Float32, length(b))
    sol = solve(
        ODEProblem(rhs, u0, (0.0f0, h)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson()));
        dt = h, adaptive = false, abstol, reltol
    )
    root = (1 .+ h .* Float64.(b)) ./ (1 .+ h .* Float64.(λ))
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == h
    @test all(abs.(sol.u[end] .- root) .≤ abstol .+ reltol .* max.(abs.(u0), abs.(root)))
end

@testset "relative scale of the candidate stage ($iip)" for iip in (true, false)
    f(u, p, t) = @. 1 - 0.5u
    f!(du, u, p, t) = (@. du = 1 - 0.5u; nothing)
    sol = solve(
        ODEProblem(iip ? f! : f, [0.0], (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson()));
        dt = 1.0, adaptive = false, abstol = 1.0e-18, reltol = 1.0e-6
    )
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == 1
    @test abs(only(sol.u[end]) - 2 / 3) ≤ eps(2 / 3)
end

function vdp!(du, u, p, t)
    du[1] = u[2]
    du[2] = p * ((1 - u[1]^2) * u[2]) - u[1]
    return nothing
end
prob_vdp = ODEProblem(vdp!, [2.0, 0.0], (0.0, 1.0), 10.0)

function rober_mm!(du, u, p, t)
    y₁, y₂, y₃ = u
    du[1] = -0.04y₁ + 1.0e4 * y₂ * y₃
    du[2] = 0.04y₁ - 1.0e4 * y₂ * y₃ - 3.0e7 * y₂^2
    du[3] = y₁ + y₂ + y₃ - 1
    return nothing
end
prob_mm = ODEProblem(
    ODEFunction(rober_mm!, mass_matrix = Diagonal([1.0, 1.0, 0.0])),
    [1.0, 0.0, 0.0], (0.0, 0.1)
)

noinit_cache(integrator) = integrator.cache.nlsolver.cache

@testset "cache-type identification" begin
    integ = init(prob_vdp, TRBDF2(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson())))
    nlc = noinit_cache(integ)
    @test nlc.cache isa NonlinearSolveBase.NonlinearSolveNoInitCache
    # W reuse stays enabled for no-init caches in place: the reused W is handed to the
    # inner solver as `prob.f.jac`, which SimpleNonlinearSolve honours, and the residual
    # writes through preallocated Float64 buffers that AD cannot go through.
    @test nlc.W !== nothing
    integ_oop = init(prob_scalar, TRBDF2(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson())))
    nlc_oop = noinit_cache(integ_oop)
    @test nlc_oop.cache isa NonlinearSolveBase.NonlinearSolveNoInitCache
    @test nlc_oop.W === nothing
    integ_tr = init(prob_vdp, TRBDF2(nlsolve = NonlinearSolveAlg(SimpleTrustRegion())))
    @test noinit_cache(integ_tr).cache isa NonlinearSolveBase.NonlinearSolveNoInitCache
    integ_nr = init(prob_vdp, TRBDF2(nlsolve = NonlinearSolveAlg(NewtonRaphson())))
    @test !(noinit_cache(integ_nr).cache isa NonlinearSolveBase.NonlinearSolveNoInitCache)
end

inner_algs = [
    ("SimpleNewtonRaphson", SimpleNewtonRaphson()),
    ("SimpleTrustRegion", SimpleTrustRegion()),
    ("SimpleKlement", SimpleKlement()),
    ("SimpleBroyden", SimpleBroyden()),
]

@testset "functional matrix: $pname" for (pname, prob, reltol) in [
        ("scalar oop", prob_scalar, 1.0e-5),
        ("vdp iip", prob_vdp, 1.0e-6),
        ("rober-mm iip", prob_mm, 1.0e-7),
    ]
    ref = solve(prob, Rodas5P(); reltol = 1.0e-12, abstol = 1.0e-12)
    for method in (Trapezoid, TRBDF2, FBDF), (iname, ialg) in inner_algs
        # SimpleBroyden diverges on this one cell (a clear failure, not a wrong answer):
        # its secant update cannot hold the algebraic row of the singular mass matrix.
        pname == "rober-mm iip" && method === Trapezoid && iname == "SimpleBroyden" &&
            continue
        sol = solve(
            prob, method(nlsolve = NonlinearSolveAlg(ialg));
            reltol = 1.0e-8, abstol = 1.0e-10
        )
        @test SciMLBase.successful_retcode(sol.retcode)
        refu = ref(sol.t[end])
        @test norm(sol.u[end] .- refu) / max(norm(refu), 1.0e-16) < reltol
    end
end

@testset "tolerances" begin
    # The build paths zero the inner tolerances so the integrator owns convergence on the
    # `step!`-driven path — but a no-init cache is `solve!`-driven, so zeroed tolerances
    # would leave every complete inner solve returning `MaxIters` (except when the residual
    # lands on exactly 0.0, which is why easy problems cannot see the bug). The rebuilt
    # cache must carry neither the zeroed tolerances nor the stepped-path-only kwargs that
    # would be splatted into `solve`.
    for integ in (
            init(prob_vdp, TRBDF2(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson()))),
            init(prob_scalar, TRBDF2(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson()))),
        )
        nlcache = noinit_cache(integ).cache
        @test !iszero(NonlinearSolveBase.get_abstol(nlcache))
        @test !iszero(NonlinearSolveBase.get_reltol(nlcache))
        @test !haskey(nlcache.kwargs, :termination_condition)
        @test !haskey(nlcache.kwargs, :linsolve_kwargs)
    end
end

@testset "resize" begin
    condition(u, t, integrator) = t == 0.5
    function affect!(integrator)
        resize!(integrator, 2)
        integrator.u[2] = 1.0
        return nothing
    end
    cb = DiscreteCallback(condition, affect!)
    decay!(du, u, p, t) = (@. du = -u; nothing)
    prob_grow = ODEProblem(decay!, [1.0], (0.0, 1.0))
    for (iname, ialg) in [
            ("SimpleNewtonRaphson", SimpleNewtonRaphson()),
            ("SimpleTrustRegion", SimpleTrustRegion()),
        ]
        integ = init(
            prob_grow, TRBDF2(nlsolve = NonlinearSolveAlg(ialg));
            callback = cb, tstops = [0.5], reltol = 1.0e-8, abstol = 1.0e-10
        )
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol.retcode)
        # The second component decays from 1.0 at t = 0.5; a stale 1x1 `WReuseJac` left
        # aliased across the resize surfaces as a `SingularException` here (and would be
        # a silently wrong Jacobian at other sizes).
        @test isapprox(sol.u[end][1], exp(-1); atol = 1.0e-5)
        @test isapprox(sol.u[end][2], exp(-0.5); atol = 1.0e-5)
        nlcache = noinit_cache(integ).cache
        @test nlcache isa NonlinearSolveBase.NonlinearSolveNoInitCache
        # The post-resize rebuild must preserve the no-init tolerances exactly as the
        # build path does; the only termination criterion is the per-solve one.
        @test !iszero(NonlinearSolveBase.get_abstol(nlcache))
        if ialg isa SimpleNewtonRaphson
            @test nlcache.kwargs[:termination_condition] isa
                OrdinaryDiffEqNonlinearSolve.StageConvergenceMode
        else
            @test !haskey(nlcache.kwargs, :termination_condition)
        end
    end
end

@testset "rejected trial step" begin
    integ = init(
        prob_vdp, TRBDF2(nlsolve = NonlinearSolveAlg(SimpleTrustRegion()));
        reltol = 1.0e-8, abstol = 1.0e-10
    )
    step!(integ)
    nls = integ.cache.nlsolver
    @test nls.cache.cache isa NonlinearSolveBase.NonlinearSolveNoInitCache
    # A no-init cache has no trial-step state to reject: a zero displacement after a
    # complete `solve!` is genuine convergence, and `not_terminated` has nothing to read.
    @test !OrdinaryDiffEqNonlinearSolve._uninformative_step(nls, 0.0)
    @test !OrdinaryDiffEqNonlinearSolve._uninformative_step(nls, 1.0)
    # The stepped path keeps its #3817 discrimination untouched.
    integ_nr = init(
        prob_vdp, TRBDF2(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
        reltol = 1.0e-8, abstol = 1.0e-10
    )
    step!(integ_nr)
    nls_nr = integ_nr.cache.nlsolver
    @test OrdinaryDiffEqNonlinearSolve._uninformative_step(nls_nr, 0.0) ==
        (NonlinearSolveBase.not_terminated(nls_nr.cache.cache) || nls_nr.cache.stalled)
    @test !OrdinaryDiffEqNonlinearSolve._uninformative_step(nls_nr, 1.0)
    sol = solve(
        prob_vdp, TRBDF2(nlsolve = NonlinearSolveAlg(SimpleTrustRegion()));
        reltol = 1.0e-8, abstol = 1.0e-10
    )
    @test SciMLBase.successful_retcode(sol.retcode)
end

# ROBER in units scaled by `s` (`y = s⋅Y`): identical dynamics, so tolerances scaled with it
# must give the same steps and the same weighted stage accuracy at every `s`.
function rober_scaled(u, s)
    y₁, y₂, y₃ = u ./ s
    return s .* [
        -0.04y₁ + 1.0e4 * y₂ * y₃,
        0.04y₁ - 1.0e4 * y₂ * y₃ - 3.0e7 * y₂^2,
        3.0e7 * y₂^2,
    ]
end
rober_scaled!(du, u, s, t) = (du .= rober_scaled(u, s); nothing)
rober_scaled_oop(u, s, t) = rober_scaled(u, s)

# Weighted distance from the nonnegative ImplicitEuler stage, in the integrator's own norm.
function implicit_euler_stage_error(integ, s)
    uprev, u, h = collect(integ.uprev), collect(integ.u), integ.t - integ.tprev
    xprev, yprev, zprev = uprev ./ s
    mass = xprev + yprev + zprev
    function concentrations(y)
        z = zprev + 3.0e7 * h * y^2
        x = (xprev + 1.0e4 * h * y * z) / (1 + 0.04 * h)
        return x, y, z
    end
    lo, hi = zero(mass), mass
    for _ in 1:80
        mid = (lo + hi) / 2
        if sum(concentrations(mid)) < mass
            lo = mid
        else
            hi = mid
        end
    end
    reference = s .* concentrations((lo + hi) / 2)
    w = integ.opts.abstol .+ integ.opts.reltol .* max.(abs.(uprev), abs.(u))
    return sqrt(sum(abs2, (u .- reference) ./ w) / length(u))
end

@testset "scaled ROBER oracle rejects the negative root (s = $s)" for s in (1.0e-10, 1.0e6)
    uprev = [s, 0.0, 0.0]
    u = s .* [0.9999599465471081, -5.682750423480492e-5, 9.688095712670314e-5]
    h = 1.0e-3
    abstol, reltol = 1.0e-8 * s, 1.0e-4
    integ = (; uprev, u, t = h, tprev = 0.0, opts = (; abstol, reltol))
    @test norm((u .- uprev .- h .* rober_scaled(u, s)) ./ s, Inf) ≤ eps(Float64)
    @test implicit_euler_stage_error(integ, s) > 1
end

# The integrator's κ/η test accepts a stage once its estimated weighted error is below
# κ = 1/100 (NLNewton stays under 0.04 here), so an accepted stage a whole tolerance unit off
# the root was accepted by some other criterion.
@testset "inner termination follows the integrator's tolerances (s = $s)" for s in
    (1.0e-10, 1.0e6)
    tspan = (0.0, 1.0e3)
    reltol, abstol = 1.0e-4, 1.0e-8 * s
    ref_steps = length(
        solve(
            ODEProblem(rober_scaled!, [s, 0.0, 0.0], tspan, s), ImplicitEuler();
            reltol, abstol
        ).t
    )
    for iip in (true, false)
        prob = iip ? ODEProblem(rober_scaled!, [s, 0.0, 0.0], tspan, s) :
            ODEProblem(rober_scaled_oop, [s, 0.0, 0.0], tspan, s)
        integ = init(
            prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson()));
            reltol, abstol, maxiters = 3 * ref_steps
        )
        worst = 0.0
        for _ in integ
            # The iterator also yields the state a `MaxIters` abort leaves behind, whose `u` is
            # a rejected trial value rather than a stage the nonlinear solver accepted.
            integ.accept_step || continue
            worst = max(worst, implicit_euler_stage_error(integ, s))
        end
        @testset "$(iip ? "iip" : "oop")" begin
            @test worst < 1
            @test SciMLBase.successful_retcode(integ.sol.retcode)
        end
    end
end

# Weighted RMS distance of one fixed ImplicitEuler step from the stage root.
function one_step_stage_error(f, f!, u0, root, iip, inner; abstol, reltol)
    prob = ODEProblem(iip ? f! : f, u0, (0.0, 1.0))
    integ = init(
        prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(inner));
        dt = 1.0, adaptive = false, abstol, reltol
    )
    step!(integ)
    w = abstol .+ reltol .* max.(abs.(integ.uprev), abs.(integ.u))
    return integ.sol.retcode, sqrt(sum(abs2, (integ.u .- root) ./ w) / length(root))
end

# One large component must not set the convergence floor for a small one: the stage root of
# `u' = [-u₁, -u₂²]`, `u₀ = [1e16, 1]`, `h = 1` is `[5e15, (√5 - 1)/2]`, and the Jacobian is
# well conditioned.
@testset "mixed-scale stage ($(nameof(typeof(inner))) $(iip ? "iip" : "oop"))" for inner in
        (SimpleNewtonRaphson(), SimpleTrustRegion()), iip in (true, false)
    f(u, p, t) = [-u[1], -u[2]^2]
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    retcode, err = one_step_stage_error(
        f, f!, [1.0e16, 1.0], [5.0e15, (sqrt(5.0) - 1) / 2], iip, inner;
        abstol = 1.0e-8, reltol = 1.0e-6
    )
    @test SciMLBase.successful_retcode(retcode)
    @test err < 1
end

# A residual at the roundoff floor says nothing when `W` is ill-conditioned: the stage of
# `u' = [(1 - δ)u₁ + 2δ, 1]` from `u₀ = 0` with `h = 1` is linear, `W = diag(δ, 1)`, and its root
# is exactly `[2, 1]`.
@testset "ill-conditioned stage (δ = $δ, $(iip ? "iip" : "oop"))" for δ in
        (1.0e-12, eps(1.0)), iip in (true, false)
    f(u, p, t) = [(1 - δ) * u[1] + 2δ, 1.0]
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    root = [2δ / (1 - (1 - δ)), 1.0]
    retcode, err = one_step_stage_error(
        f, f!, [0.0, 0.0], root, iip, SimpleNewtonRaphson();
        abstol = 1.0e-10, reltol = 1.0e-8
    )
    @test SciMLBase.successful_retcode(retcode)
    @test err < 1
end

# A stage whose Newton correction rounds to zero is converged, not stuck: warm-started at the
# previous inner solve's root, the stage of `u' = -u²` from `u₀ = 1`, `h = 1`
# (root `(√5 - 1)/2`) must be accepted down to `tol = eps`.
@testset "zero first correction ($(iip ? "iip" : "oop"), tol = $tol)" for iip in (true, false),
        tol in (1.0e-12, eps(1.0))
    f(u, p, t) = -u .^ 2
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    integ = init(
        ODEProblem(iip ? f! : f, [1.0], (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson()));
        dt = 1.0, adaptive = false, abstol = tol, reltol = tol
    )
    step!(integ)
    @test SciMLBase.successful_retcode(integ.sol.retcode)
    @test integ.t == 1.0
    @test integ.u[1] ≈ (sqrt(5.0) - 1) / 2 rtol = 1.0e-12
end

# `sin(x) = 0` from floating-point π: the Newton correction is stationary at rounding level,
# so only a first-iteration certificate can end the solve.
mutable struct ZeroCorrectionOwner
    inner_ndzprev::Float64
    inner_roundoff::Bool
    inner_fusign::Vector{Float64}
    inner_rounding_run::Bool
end
@testset "stationary roundoff" begin
    owner = ZeroCorrectionOwner(-1.0, false, [0.0], false)
    norm_w = OrdinaryDiffEqNonlinearSolve.StageDisplacementNorm(
        identity, true, [3.0], 1.0e-12, 1.0e-12, (x, t) -> norm(x), 0.0
    )
    newton_step(fu, x) = fu ./ cos.(x)
    mode = OrdinaryDiffEqNonlinearSolve.StageConvergenceMode(norm_w, 0.01, owner, newton_step)
    sol = solve(
        NonlinearProblem((x, p) -> sin.(x), [Float64(pi)]), SimpleNewtonRaphson();
        termination_condition = mode
    )
    @test SciMLBase.successful_retcode(sol.retcode)
    @test abs(sol.u[1] - Float64(pi)) <= eps(Float64(pi))
end

# A correction that rounds away is not a converged one. The stage of
# `u' = (u - 10¹⁶) - (u - 2) - 10⁻⁸(u - 2)²` from `u₀ = 10¹⁶`, `h = 1`, has the exact root 2, but
# the predictor 4 sits where the in-place reused-`W` correction is below half an ulp of the
# increment `z ≈ -10¹⁶`: the stored iterate does not move. The stage must not be accepted at 4.
@testset "rounded-away correction ($(iip ? "iip" : "oop"))" for iip in (true, false)
    function f(u, p, t)
        x = u[1] - 2.0
        return [(u[1] - 1.0e16) - (x + 1.0e-8 * x * x)]
    end
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    predictor = iip ? ((u, uprev, p, t, dt) -> (u[1] = 4.0; nothing)) :
        ((uprev, p, t, dt) -> [4.0])
    integ = init(
        ODEProblem(iip ? f! : f, [1.0e16], (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(SimpleNewtonRaphson(); predictor));
        dt = 1.0, adaptive = false, abstol = 1.0e-12, reltol = 0.0
    )
    step!(integ)
    @test !SciMLBase.successful_retcode(integ.sol.retcode) ||
        abs(integ.u[1] - 2.0) <= 1.0e-12
end
