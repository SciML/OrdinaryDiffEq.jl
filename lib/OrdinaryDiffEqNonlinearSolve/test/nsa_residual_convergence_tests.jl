using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NLNewton, NonlinearSolveAlg
using NonlinearSolve: DFSane, NewtonRaphson, Broyden, TrustRegion
using LineSearch: BackTracking
using LinearSolve: KrylovJL_GMRES
using ADTypes, JLArrays, LinearAlgebra, SciMLBase, SparseArrays, StaticArrays
using Test

# The outer convergence test used to infer "close to the root" from the displacement the inner
# solver produced, and never from the residual. That inference is only sound for a step that
# solves the Newton system, where the displacement is `W⁻¹F`. An inner solver whose line search
# collapses leaves the iterate unmoved — either stopping the cache with a failure retcode that
# `compute_step!` only looked for on *entry*, or returning a step orders of magnitude below
# roundoff with the residual bit-for-bit unchanged. Either way `ndz` is tiny for a reason that
# has nothing to do with the distance to the root, `iter == 1 && ndz < 1e-5` fires, and the
# stage is accepted unconverged.
#
# `DFSane` and a back-tracking `Broyden` genuinely cannot solve these stages. The property
# under test is only that the failure reaches the step controller instead of being dressed up
# as a converged solve: on unfixed code ROBER + FBDF + DFSane runs 21 accepted steps and
# returns the initial condition with `ReturnCode.Success`.

function rober!(du, u, p, t)
    y1, y2, y3 = u
    k1, k2, k3 = p
    du[1] = -k1 * y1 + k3 * y2 * y3
    du[2] = k1 * y1 - k2 * y2^2 - k3 * y2 * y3
    du[3] = k2 * y2^2
    return nothing
end
const rober_prob = ODEProblem(
    rober!, [1.0, 0.0, 0.0], (0.0, 1.0e5), (0.04, 3.0e7, 1.0e4)
)

function hires!(du, u, p, t)
    y1, y2, y3, y4, y5, y6, y7, y8 = u
    du[1] = -1.71y1 + 0.43y2 + 8.32y3 + 0.0007
    du[2] = 1.71y1 - 8.75y2
    du[3] = -10.03y3 + 0.43y4 + 0.035y5
    du[4] = 8.32y2 + 1.71y3 - 1.12y4
    du[5] = -1.745y5 + 0.43y6 + 0.43y7
    du[6] = -280.0y6 * y8 + 0.69y4 + 1.71y5 - 0.43y6 + 0.69y7
    du[7] = 280.0y6 * y8 - 1.81y7
    du[8] = -280.0y6 * y8 + 1.81y7
    return nothing
end
const hires_prob = ODEProblem(
    hires!, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0057], (0.0, 321.8122)
)

reference(prob) = solve(prob, Rodas5P(); reltol = 1.0e-13, abstol = 1.0e-15).u[end]
relerr(sol, ref) = norm(sol.u[end] .- ref) / norm(ref)

@testset "an unconverged stage is never reported as a successful solve" begin
    for (prob, ODEAlg, inner) in (
            (rober_prob, FBDF, () -> DFSane()),
            (rober_prob, KenCarp4, () -> DFSane()),
            (hires_prob, FBDF, () -> DFSane()),
            (hires_prob, FBDF, () -> Broyden(; linesearch = BackTracking())),
            (hires_prob, KenCarp4, () -> Broyden(; linesearch = BackTracking())),
        )
        ref = reference(prob)
        sol = solve(
            prob, ODEAlg(nlsolve = NonlinearSolveAlg(inner()));
            reltol = 1.0e-6, abstol = 1.0e-9, maxiters = 10^5
        )
        @test !SciMLBase.successful_retcode(sol) || relerr(sol, ref) < 1.0e-3
    end
end

# A solved stage cannot move: its Newton correction is below the last place of the iterate.
@testset "an unmoved iterate at the root is converged" begin
    function f!(du, u, p, t)
        du .= 50 .* (circshift(u, 1) .+ circshift(u, -1) .- 2 .* u) .+
            100 .* u .* (1 .- u) .* (u .- 0.3)
        return nothing
    end
    sol = solve(
        ODEProblem(f!, ones(256), (0.0, 0.2)),
        QNDF(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
        reltol = 1.0e-6, abstol = 1.0e-8
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.nnonlinconvfail == 0
end

# The residual check has to work without indexing single components, as on a GPU. `JLArray`s use
# GMRES because not every version of them has a dense LU.
@testset "a solved stage of a $name" for (name, iip, array, conditioner) in (
        ("static array", false, SVector{2}, (;)), ("JLArray", false, JLArray, (;)),
        ("JLArray in place", true, JLArray, (;)),
        ("JLArray with a preconditioner", false, JLArray, (; precondition = (fu, u, p) -> fu)),
    )

    JLArrays.allowscalar(false)
    linsolve = array === JLArray ? KrylovJL_GMRES() : nothing
    f(u, p, t) = 1 .- u
    f(du, u, p, t) = (du .= 1 .- u; nothing)
    u0 = array(ones(2))
    sol = solve(
        ODEProblem{iip}(f, u0, (0.0, 1.0)),
        ImplicitEuler(;
            linsolve, nlsolve = NonlinearSolveAlg(NewtonRaphson(); max_iter = 1, conditioner...)
        );
        dt = 0.25, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1 && sol.u[end] == u0
    @test sol.stats.nnonliniter == 4
end

# The predictor is far from the start of the step, where the second equation is so steep that the
# Newton increment is lost to rounding. The large first component must not hide that.
@testset "an unsolved stage of a $name" for (name, iip, array) in (
        ("static array", false, SVector{2}), ("JLArray in place", true, JLArray),
    )

    JLArrays.allowscalar(false)
    linsolve = array === JLArray ? KrylovJL_GMRES() : nothing
    c = 2.0f0^-10
    rate, slope = array(Float32[2048, 1 + c]), array(Float32[0, -192c / 125])
    f(u, p, t) = rate .+ slope .* (u ./ c) .^ 3
    f(du, u, p, t) = (du .= rate .+ slope .* (u ./ c) .^ 3; nothing)
    predictor = iip ? (out, u, p, t, dt) -> (out .= 0; nothing) : (u, p, t, dt) -> zero(u)
    sol = solve(
        ODEProblem{iip}(f, array(Float32[0, -1]), (0.0f0, 1.0f0)),
        ImplicitEuler(; linsolve, nlsolve = NonlinearSolveAlg(NewtonRaphson(); predictor));
        dt = 1.0f0, adaptive = false, abstol = 1.0f-8, reltol = 1.0f-5
    )
    @test !SciMLBase.successful_retcode(sol) ||
        isapprox(Array(sol.u[end])[2] / c, 5 / 8; rtol = 1.0e-3)
end

# With a mass matrix, postcondition or precondition, the deferred residual must be refreshed
# before checking whether the inner solver has already terminated.
@testset "an unmoved equilibrium stage finishes in one iteration" begin
    f_oop(u, p, t) = 1 .- u
    f_iip!(du, u, p, t) = (du .= 1 .- u; nothing)
    newton = NewtonRaphson(autodiff = AutoFiniteDiff())
    for f in (f_oop, f_iip!), (mass_matrix, conditioner) in (
                (Diagonal([2.0]), (;)),
                (I, (; postcondition = (u, prev, p, cache) -> u)),
                (I, (; precondition = (fu, u, p) -> fu)),
            )
        prob = ODEProblem(ODEFunction(f; mass_matrix), [1.0], (0.0, 1.0))
        nl = NonlinearSolveAlg(newton; max_iter = 1, conditioner...)
        sol = solve(prob, ImplicitEuler(nlsolve = nl); dt = 1.0, adaptive = false)
        @test sol.retcode === ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end] == [1.0]
        @test sol.stats.nnonliniter == 1
    end
end

# At the equilibrium every stage starts out solved.
@testset "$name near an equilibrium" for (name, u0) in (
        ("Vector", [0.0]), ("SVector", SVector(0.0)), ("MVector", MVector(0.0)),
        ("SizedVector", SizedVector{1}([0.0])),
    )
    prob = ODEProblem((u, p, t) -> 1 .- u, u0, (0.0, 100.0))
    sol = solve(prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson())))
    @test sol.retcode === ReturnCode.Success
    @test sol.u[end][1] ≈ 1 rtol = 1.0e-3
    @test sol.stats.nnonlinconvfail == 0
end

@testset "a stiff component at rest next to a slow one" begin
    f!(du, u, p, t) = (du[1] = -1.0e4 * (u[1] - 0.3); du[2] = -(u[2] - 0.7); nothing)
    prob = ODEProblem(f!, [0.3, 1.0], (0.0, 10.0))
    sol = solve(
        prob, FBDF(nlsolve = NonlinearSolveAlg(NewtonRaphson())); reltol = 1.0e-9, abstol = 1.0e-9
    )
    @test sol.retcode === ReturnCode.Success
    # Coupled internal `jac_cache` probe was removed to stay on public APIs (observed: 32).
    @test sol.stats.nnonlinconvfail <= 40
    @test sol.u[end] ≈ [0.3, 0.7 + 0.3exp(-10)] rtol = 1.0e-7
end

# A rejected trust-region step leaves the iterate unmoved away from the root (#3817).
@testset "a rejected trust-region step is not converged" begin
    function orego!(du, u, p, t)
        du[1] = 77.27 * (u[2] + u[1] * (1 - 8.375e-6 * u[1] - u[2]))
        du[2] = (u[3] - (1 + u[1]) * u[2]) / 77.27
        du[3] = 0.161 * (u[1] - u[3])
        return nothing
    end
    prob = ODEProblem(orego!, [1.0, 2.0, 3.0], (0.0, 360.0))
    sol = solve(
        prob, FBDF(nlsolve = NonlinearSolveAlg(TrustRegion()));
        reltol = 1.0e-6, abstol = 1.0e-9
    )
    @test SciMLBase.successful_retcode(sol)
    @test relerr(sol, reference(prob)) < 1.0e-4
end

# The large first component must not hide the unsolved second one.
@testset "a rejected step with components of different scales" begin
    # One implicit Euler step solves `w + (192 / 125) * w^3 = 1`, `w = u[2] / b`: `w = 5 / 8`.
    function f!(du, u, p, t)
        a, b = p
        du[1] = a
        du[2] = b * ((u[1] / a)^2 - (192.0f0 / 125) * (u[2] / b)^3)
        return nothing
    end
    b = 2.0f0^-21
    for a in (0.125f0, 1.0f0)
        sol = solve(
            ODEProblem(f!, zeros(Float32, 2), (0.0f0, 1.0f0), (a, b)),
            ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion()));
            dt = 1.0f0, adaptive = false, abstol = 1.0f-10, reltol = 1.0f-4
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end][2] / b ≈ 5 / 8 rtol = 1.0e-3
    end

    # A trust region that gives up on a rejected trial has not solved the small equation.
    f(u, p, t) = (du = similar(u); f!(du, u, p, t); du)
    for iip in (true, false), max_shrink_times in (1, 2)
        sol = solve(
            ODEProblem{iip}(iip ? f! : f, zeros(Float32, 2), (0.0f0, 1.0f0), (1.0f0, b)),
            ImplicitEuler(
                nlsolve = NonlinearSolveAlg(
                    TrustRegion(; max_shrink_times, autodiff = AutoForwardDiff())
                )
            );
            dt = 1.0f0, adaptive = false, abstol = 1.0f-10, reltol = 1.0f-4
        )
        solved = isapprox(sol.u[end][2] / b, 5 / 8; rtol = 1.0e-3)
        @test solved == SciMLBase.successful_retcode(sol)
        @test solved || max_shrink_times == 1
    end

    # Scaling the second equation, here by its mass, does not move the root.
    c = 2.0f0^-10
    h(u, s, t) = [1.0f0, s * (1 + c * (u[1]^2 - (192.0f0 / 125) * (u[2] / c)^3))]
    for s in (1.0f0, 2.0f0^-12)
        sol = solve(
            ODEProblem(
                ODEFunction(h; mass_matrix = Diagonal(Float32[1, s])),
                Float32[0, -1], (0.0f0, 1.0f0), s
            ),
            ImplicitEuler(
                nlsolve = NonlinearSolveAlg(
                    TrustRegion(autodiff = AutoForwardDiff());
                    predictor = (u, p, t, dt) -> zeros(Float32, 2)
                )
            );
            dt = 1.0f0, adaptive = false, abstol = 1.0f-8, reltol = 1.0f-5
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end][2] / c ≈ 5 / 8 rtol = 1.0e-3
    end

    # The predictor is far from the start of the step, where the second equation is 5e6 times
    # steeper, so the Newton increment is lost to rounding there. The step must not succeed.
    h!(du, u, s, t) = (du .= h(u, s, t); nothing)
    for s in (1.0f0, 2.0f0^-12, 2.0f0^12)
        sol = solve(
            ODEProblem(
                ODEFunction(h!; mass_matrix = Diagonal(Float32[1, s])),
                Float32[0, -1], (0.0f0, 1.0f0), s
            ),
            ImplicitEuler(
                nlsolve = NonlinearSolveAlg(
                    NewtonRaphson(); predictor = (out, u, p, t, dt) -> (out .= 0; nothing)
                )
            );
            dt = 1.0f0, adaptive = false, abstol = 1.0f-8, reltol = 1.0f-5
        )
        @test !SciMLBase.successful_retcode(sol)
    end

    # The same with a first component whose size puts the second one below roundoff.
    a = 2048.0f0
    k(u, p, t) = [a, 1 + c * ((u[1] / a)^2 - (192.0f0 / 125) * (u[2] / c)^3)]
    k!(du, u, p, t) = (du .= k(u, p, t); nothing)
    for iip in (true, false), M in (I, Diagonal(ones(Float32, 2)))
        predictor = iip ? (out, u, p, t, dt) -> (out .= 0; nothing) :
            (u, p, t, dt) -> zeros(Float32, 2)
        sol = solve(
            ODEProblem(
                ODEFunction{iip}(iip ? k! : k; mass_matrix = M), Float32[0, -1], (0.0f0, 1.0f0)
            ),
            ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(); predictor));
            dt = 1.0f0, adaptive = false, abstol = 1.0f-8, reltol = 1.0f-5
        )
        @test !SciMLBase.successful_retcode(sol) || isapprox(sol.u[end][2] / c, 5 / 8; rtol = 1.0e-3)
    end

    # `sinh(10 * u[2] / p)` decays at rate 100.
    function g!(du, u, p, t)
        du[1] = 0
        du[2] = -10 * p * tanh(10 * u[2] / p)
        return nothing
    end
    p = 1.0f-3
    sol = solve(
        ODEProblem(g!, Float32[10000, p], (0.0f0, 0.5f0), p),
        FBDF(nlsolve = NonlinearSolveAlg(TrustRegion()));
        dt = 0.5f0, reltol = 1.0f-4, abstol = 1.0f-9, maxiters = 1000
    )
    @test SciMLBase.successful_retcode(sol)
    @test abs(sol.u[end][2] - p * asinh(sinh(10.0) * exp(-50)) / 10) < 1.0e-9

    # Out-of-place: the root is not found, so the step must fail.
    q(u, a, t) = [one(eltype(u)), a * t - 3 * u[2]^2 / a]
    sol = solve(
        ODEProblem(q, zeros(Float32, 2), (0.0f0, 1.0f0), 5.0f-7),
        ImplicitEuler(
            predictor = OrdinaryDiffEqSDIRK.Predictor.Linear,
            nlsolve = NonlinearSolveAlg(TrustRegion(autodiff = AutoForwardDiff()))
        );
        dt = 1.0f0, adaptive = false, abstol = 5.0f-10, reltol = 1.0f-5
    )
    y = sol.u[end][2]
    @test !SciMLBase.successful_retcode(sol) || abs(y + 3y^2 / 5.0f-7 - 5.0f-7) < 5.0f-10
end

@testset "a solvable stage still converges" begin
    for prob in (rober_prob, hires_prob), ODEAlg in (FBDF, KenCarp4)
        ref = reference(prob)
        sol = solve(
            prob,
            ODEAlg(nlsolve = NonlinearSolveAlg(NewtonRaphson(; autodiff = AutoForwardDiff())));
            reltol = 1.0e-6, abstol = 1.0e-9
        )
        @test SciMLBase.successful_retcode(sol)
        @test relerr(sol, ref) < 1.0e-4
    end
end

# With a mass matrix `residual_within_tolerance` does not judge the residual.
@testset "a residual of $bad is never a solved stage, $(iip ? "in-place" : "out-of-place"), $(nameof(typeof(mass_matrix)))" for iip in (true, false),
        bad in (NaN, Inf), mass_matrix in (I, Diagonal([2.0, 1.0]))

    f(u, p, t) = [t > 0.5 ? bad : -u[1], -u[2]]
    f(du, u, p, t) = (du .= f(u, p, t); nothing)
    prob = ODEProblem{iip}(ODEFunction{iip}(f; mass_matrix), [1.0, 1.0], (0.0, 1.0))
    sol = solve(
        prob, TRBDF2(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoFiniteDiff())));
        maxiters = 300
    )
    @test !SciMLBase.successful_retcode(sol)
    @test sol.t[end] <= 0.5
end

# The norms that detect a withheld step read the residual at an iterate that needs no other
# evaluation. After full Newton steps that would be a call to `f` that `NLNewton` does not make.
@testset "full Newton steps cost no extra residual" begin
    function hires!(du, u, p, t)
        du[1] = -1.71u[1] + 0.43u[2] + 8.32u[3] + 0.0007
        du[2] = 1.71u[1] - 8.75u[2]
        du[3] = -10.03u[3] + 0.43u[4] + 0.035u[5]
        du[4] = 8.32u[2] + 1.71u[3] - 1.12u[4]
        du[5] = -1.745u[5] + 0.43u[6] + 0.43u[7]
        du[6] = -280u[6] * u[8] + 0.69u[4] + 1.71u[5] - 0.43u[6] + 0.69u[7]
        du[7] = 280u[6] * u[8] - 1.81u[7]
        du[8] = -du[7]
        return nothing
    end
    prob = ODEProblem(hires!, [1.0; zeros(6); 0.0057], (0.0, 321.8122))
    ref, sol = map((NLNewton(), NonlinearSolveAlg(NewtonRaphson()))) do nlsolve
        solve(prob, FBDF(; nlsolve); reltol = 1.0e-11, abstol = 1.0e-14)
    end
    @test sol.stats.nf <= 1.02 * ref.stats.nf
end

@testset "a step that can be withheld is still judged, $name" for (name, nlsolve) in (
        ("trust region", NonlinearSolveAlg(TrustRegion())),
        ("line search", NonlinearSolveAlg(NewtonRaphson(linesearch = BackTracking()))),
        (
            "postcondition",
            NonlinearSolveAlg(NewtonRaphson(); postcondition = (u, uprev, p, c) -> nothing),
        ),
    )

    prob = ODEProblem((du, u, p, t) -> (du .= -u; nothing), [1.0], (0.0, 1.0))
    nlsolver = init(prob, TRBDF2(; nlsolve)).cache.nlsolver
    @test OrdinaryDiffEqNonlinearSolve.residual_norm_for_stall(nlsolver) isa Float64
end

struct StructInternalNorm end
(::StructInternalNorm)(x, t) = abs(x)
(::StructInternalNorm)(x::AbstractArray, t) = maximum(abs, x)

@testset "unmoved residual check handles callable struct internalnorm" begin
    prob = ODEProblem((u, p, t) -> [1.0 - u[1]], [1.0], (0.0, 1.0))
    sol = solve(
        prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
        dt = 0.5, adaptive = false, internalnorm = StructInternalNorm()
    )
    @test sol.retcode === ReturnCode.Success
    @test sol.u[end] == [1.0]
end


@testset "mixed Float32 state with Float64 time at roundoff" begin
    f_eq!(du, u, p, t) = (du .= one(eltype(u)) .- u; nothing)
    prob_eq = ODEProblem(f_eq!, Float32[1.0, 1.0], (0.0, 1.0))
    sol_eq = solve(
        prob_eq, ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(); max_iter = 1));
        dt = 0.5, adaptive = false, internalnorm = StructInternalNorm()
    )
    @test sol_eq.retcode == ReturnCode.Success

    function f_mix!(du, u, p, t)
        du[1] = 1.0f0 - 4.0f0 * (u[1] - 1.0f0) + eps(1.0f0)
        return nothing
    end
    pred = (out, u, p, t, dt) -> (out[1] = 1.0f0; nothing)
    sol_mix = solve(
        ODEProblem(f_mix!, Float32[0.0], (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(); predictor = pred));
        dt = 1.0, adaptive = false, abstol = 1.0f-9, reltol = 1.0f-9
    )
    @test sol_mix.retcode == ReturnCode.Success
    @test sol_mix.stats.nnonliniter == 1
end

@testset "a small residual cannot certify an unmoved non-root" begin
    cubic(x) = 1 + x * (1.0e6 + x * (1.0e12 - 1.0e6 * x))
    bounded(x, c, b, k, m) = c + b * sin(k * x) - m * x

    # These are bounds on the displacement from the predictor to any root.
    for (z, residual, atol, rtol, lower, upper) in (
                (1.0e12, cubic, 200.0, 1.0e-8, 1.0e6, 1.0e6 + 1),
                (
                    1.0e6, x -> bounded(x, 1.0e-6, 5.0e-7, 1.0e12, 2.0e-7),
                    1.0e-3, 1.0e-8, 2.5, 7.5,
                ),
                (
                    1.0f4, x -> bounded(x, 1.0f-2, 5.0f-3, 1.0f7, 2.0f-3),
                    0.1f0, 1.0f-4, 2.5f0, 7.5f0,
                ),
            ), iip in (true, false)
        f(u, p, t) = u + residual(u - z)
        f(du, u, p, t) = (du[1] = f(u[1], p, t); nothing)
        predictor = iip ? (out, u, p, t, dt) -> (out[1] = z; nothing) :
            (u, p, t, dt) -> z
        prob = ODEProblem{iip}(f, iip ? [zero(z)] : zero(z), (zero(z), one(z)))
        inner = NewtonRaphson(autodiff = AutoForwardDiff())
        alg = ImplicitEuler(nlsolve = NonlinearSolveAlg(inner; predictor))
        sol = solve(prob, alg; dt = one(z), adaptive = false, abstol = atol, reltol = rtol)

        displacement = (iip ? only(sol.u[end]) : sol.u[end]) - z
        @test !SciMLBase.successful_retcode(sol) || lower <= displacement <= upper
    end
end

@testset "roundoff check rejects tolerance violations, coupled non-roots, and handles matrix states" begin
    # 1. Scalar residual below 8*eps*|z| but above user tolerance must not be accepted.
    z_sc = 1.0f4
    f_sc(u, p, t) = u + (2.0f0^-8 + 2.0f0^-9 * (tanh(1.0f6 * (u - z_sc)) - (u - z_sc)))
    sol_sc = solve(
        ODEProblem(f_sc, 0.0f0, (0.0f0, 1.0f0)),
        ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff());
                predictor = (u, p, t, dt) -> z_sc,
            )
        );
        dt = 1.0f0, adaptive = false, abstol = 1.0f-8, reltol = 1.0f-7,
    )
    @test sol_sc.retcode == ReturnCode.ConvergenceFailure

    # 2. Coupled Float32 system where individual rows cross zero without a common root.
    function f_cp(u, p, t)
        x, y = u[1] - z_sc, u[2] - z_sc
        r1 = 0.125f0 + 1.0f6 * x
        r2 = 0.25f0 + 1.0f6 * x + 0.03125f0 * (tanh(1.0f6 * y) - y)
        return u + SVector(r1, r2)
    end
    sol_cp = solve(
        ODEProblem(f_cp, SVector(0.0f0, 0.0f0), (0.0f0, 1.0f0)),
        ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff());
                predictor = (u, p, t, dt) -> SVector(z_sc, z_sc),
            )
        );
        dt = 1.0f0, adaptive = false, abstol = 1.0f-8, reltol = 1.0f-7,
    )
    @test sol_cp.retcode == ReturnCode.ConvergenceFailure
end

@testset "Roundoff probe catches DomainError and rejects inconsistent coupled residual" begin
    function domain_rhs(u, p, t)
        val = hasproperty(u, :value) ? u.value : u
        val > 1 && throw(DomainError(val, "outside stage domain"))
        return u > 0.75 ? 1 + 2.0^-26 - 2.0^30 * (u - 1) : zero(u)
    end
    domain_predictor(u, p, t, dt) = dt == 1 ? 1.0 : 0.0
    sol_dom = solve(
        ODEProblem(domain_rhs, 0.0, (0.0, 1.0)),
        ImplicitEuler(;
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff()); predictor = domain_predictor
            ),
        );
        dt = 1.0,
    )
    @test sol_dom.retcode == ReturnCode.Success
    @test sol_dom.t[end] == 1.0
    @test sol_dom.u[end] == 0.0

    function coupled_inconsistent(u, p, t)
        x, y = u .- 1
        r = 0.125 + 1.0e16 * x
        return u + [r, r + 1.0e-7 + 1.0e-8 * tanh(1.0e18 * y)]
    end
    sol_incons = solve(
        ODEProblem(coupled_inconsistent, zeros(2), (0.0, 1.0)),
        ImplicitEuler(;
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff());
                predictor = (u, p, t, dt) -> ones(2),
            ),
        );
        dt = 1.0, adaptive = false, reltol = 1.0e-8, abstol = 1.0e-10,
    )
    @test sol_incons.retcode == ReturnCode.ConvergenceFailure
end

@testset "Coupled roundoff probe handles structured Jacobian prototypes" begin
    function no_common_root(u, p, t)
        x, y = (u .- 1) .* 2.0^50
        a = 1 + x
        gap = 0.1 + 0.05 * tanh(4 * (y - x))
        return t .* ((u .- 1) .+ [a, a + gap])
    end
    no_common_root!(du, u, p, t) = (du .= no_common_root(u, p, t); nothing)
    for iip in (false, true)
        prob = ODEProblem{iip}(iip ? no_common_root! : no_common_root, [1.0, 1.0], (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                TrustRegion(autodiff = AutoForwardDiff(), initial_trust_radius = 1.0e-30);
                max_iter = 1,
            )
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false)
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end

    function subulp_nonroot(u, p, t)
        x = (u[1] - 1.0) * 2.0^50
        y = (u[2] - 1.0) * 2.0^50
        return t .* ((u .- 1.0) .+ [0.5 + x, 0.01 + 0.005 * tanh(400 * y)])
    end
    subulp_nonroot!(du, u, p, t) = (du .= subulp_nonroot(u, p, t); nothing)
    for iip in (false, true)
        prob = ODEProblem{iip}(
            iip ? subulp_nonroot! : subulp_nonroot, [1.0, 1.0], (0.0, 1.0)
        )
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                TrustRegion(autodiff = AutoForwardDiff(), initial_trust_radius = 1.0e-30);
                max_iter = 1,
            )
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false)
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end

    function steep_coupled(u, p, t)
        x, y = (u .- 1) .* 2.0^50
        a = 1 + x
        gap = 0.1 + 0.05 * tanh(100 * (y - x))
        return t .* ((u .- 1) .+ [a, a + gap])
    end
    steep_coupled!(du, u, p, t) = (du .= steep_coupled(u, p, t); nothing)
    function steep_coupled_subulp(u, p, t)
        x, y = (u .- 1) .* 2.0^50
        a = 0.1 + x
        gap = 0.01 + 0.005 * tanh(100 * (y - x))
        return t .* ((u .- 1) .+ [a, a + gap])
    end
    steep_coupled_subulp!(du, u, p, t) = (du .= steep_coupled_subulp(u, p, t); nothing)
    for fn in ((steep_coupled, steep_coupled!), (steep_coupled_subulp, steep_coupled_subulp!)),
            iip in (false, true)
        prob = ODEProblem{iip}(iip ? fn[2] : fn[1], [1.0, 1.0], (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                TrustRegion(autodiff = AutoForwardDiff(), initial_trust_radius = 1.0e-30);
                max_iter = 1,
            )
        )
        sol = solve(prob, alg; dt = 1.0, adaptive = false)
        @test sol.retcode == ReturnCode.ConvergenceFailure
    end

    function argerror_rhs(u, p, t)
        u < 1 && throw(ArgumentError("u must be >= 1"))
        q = 2.0^57 * (u - 1)
        return t > 0.9 ? 1 + q / (1 + q * q) : 1.0
    end
    sol_ae = solve(
        ODEProblem(argerror_rhs, 1.0, (0.0, 1.0)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(TrustRegion()));
        dt = 1.0, adaptive = true,
    )
    @test sol_ae.retcode == ReturnCode.Success
    @test sol_ae.t[end] == 1.0
    @test sol_ae.u[end] ≈ 2.0
end

@testset "undamped Newton judges roundoff-sized moves" begin
    f_round(u, p, t) = min(2.0, u + 0.5 + max(0.0, 0.5 - u)) -
        2.0^50 * clamp(u, -eps(), eps())
    prob_round = ODEProblem(f_round, 0.0, (0.0, 1.0))
    alg_round = ImplicitEuler(
        predictor = OrdinaryDiffEqSDIRK.Predictor.Linear,
        nlsolve = NonlinearSolveAlg(NewtonRaphson(); max_iter = 4)
    )
    sol_round = solve(prob_round, alg_round; dt = 1.0, adaptive = false)
    @test !SciMLBase.successful_retcode(sol_round)
    @test sol_round.t[end] == 0.0
end

@testset "Scalar roundoff probe rejects discontinuous no-root stages" begin
    z = 1.0e4
    function run(residual)
        f(u, p, t) = u + residual(u - z)
        prob = ODEProblem(f, 0.0, (0.0, 1.0))
        alg = ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff());
                predictor = (u, p, t, dt) -> z,
            )
        )
        return solve(prob, alg; dt = 1.0, adaptive = false, abstol = 1.0e-8, reltol = 1.0e-8)
    end
    smooth = run(x -> 1.0 - 2.0e12 * x)
    discontinuous = run(x -> abs(x) < 1.0e-13 ? 1.0 - 2.0e12 * x : -1.0)
    @test smooth.retcode == ReturnCode.Success
    @test smooth.u[end] ≈ z rtol = 1.0e-8
    @test discontinuous.retcode == ReturnCode.ConvergenceFailure
    @test discontinuous.t[end] == 0.0
end

@testset "2D stiff linear operator at fixed steps stays converged at roundoff" begin
    a(t) = [-1.0 - 1000t^2 0.5; 0.0 -1.0 - 50t]
    f!(du, u, p, t) = (mul!(du, a(t), u); nothing)
    prob = ODEProblem(f!, [1.0, 1.0], (0.0, 2.0))
    alg = ImplicitEuler(; nlsolve = NonlinearSolveAlg())
    sol = solve(prob, alg; dt = 0.02, adaptive = false)
    @test sol.retcode == ReturnCode.Success
    @test sol.t[end] == 2.0
    @test all(x -> abs(x) < 1.0e-10, sol.u[end])
end

@testset "Componentwise roundoff probe and zero seminorm guard" begin
    function coupled_no_root(u, p, t)
        x, y = u .- 1
        return u + [1.0e-6 - 1.0e12 * x, 1.0e-8 - 5.0e-9 * tanh(2.0e18 * y)]
    end
    sol_coupled = solve(
        ODEProblem(coupled_no_root, zeros(2), (0.0, 1.0)),
        ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff());
                predictor = (u, p, t, dt) -> ones(2)
            )
        );
        dt = 1.0, adaptive = false, abstol = 1.0e-3, reltol = 1.0e-3
    )
    @test sol_coupled.retcode == ReturnCode.ConvergenceFailure
    @test sol_coupled.t[end] == 0.0

    tiny_pos(u, p, t) = u + (2eps(1.0) + eps(1.0) * tanh(2.0^57 * (u - 1)))
    sol_tiny = solve(
        ODEProblem(tiny_pos, 0.0, (0.0, 1.0)),
        ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff());
                predictor = (u, p, t, dt) -> 1.0
            )
        );
        dt = 1.0, adaptive = false
    )
    @test sol_tiny.retcode == ReturnCode.ConvergenceFailure
    @test sol_tiny.t[end] == 0.0

    tiny_pos_mv(u, p, t) = u .+ (2eps(1.0) + eps(1.0) * tanh(2.0^57 * (u[1] - 1)))
    sol_tiny_mv = solve(
        ODEProblem(tiny_pos_mv, MVector(0.0), (0.0, 1.0)),
        ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff());
                predictor = (u, p, t, dt) -> MVector(1.0)
            )
        );
        dt = 1.0, adaptive = false
    )
    @test sol_tiny_mv.retcode == ReturnCode.ConvergenceFailure
    @test sol_tiny_mv.t[end] == 0.0

    function seminorm_rhs(u, p, t)
        z = u[2] - 1
        return [0.0, -0.25 - 17z^2 - 72z^3 - 80z^4]
    end
    onlyfirst(x, t) = abs(x)
    onlyfirst(x::AbstractArray, t) = abs(first(x))
    sol_semi = solve(
        ODEProblem(seminorm_rhs, [1.0, 1.0], (0.0, 1.0)),
        ImplicitEuler(
            nlsolve = NonlinearSolveAlg(
                NewtonRaphson(autodiff = AutoForwardDiff());
                predictor = (u, p, t, dt) -> u
            )
        );
        dt = 1.0, adaptive = false, internalnorm = onlyfirst
    )
    @test sol_semi.retcode == ReturnCode.Success
    @test sol_semi.u[end] ≈ [1.0, 0.5]
end
