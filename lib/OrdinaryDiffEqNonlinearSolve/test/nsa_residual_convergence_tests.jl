using OrdinaryDiffEqBDF, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg
using NonlinearSolve: DFSane, NewtonRaphson, Broyden, TrustRegion
using LineSearch: BackTracking
using LinearSolve: KrylovJL_GMRES, KLUFactorization
using ADTypes, JLArrays, LinearAlgebra, SciMLBase, StaticArrays
using Test, SparseArrays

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
    @test sol.stats.nnonlinconvfail <= 20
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


@testset "mixed Float32 state with Float64 time in residual_within_tolerance" begin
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

@testset "Equilibrium step allocations" begin
    function equilibrium!(du, u, p, t)
        @. du = 1 - u
        return nothing
    end
    function jac!(J, u, p, t)
        return nothing
    end
    n = 128
    f = ODEFunction(equilibrium!; jac = jac!, jac_prototype = spdiagm(0 => -ones(n)))
    prob = ODEProblem(f, ones(n), (0.0, 1.0))
    for tol in (1.0e-6, fill(1.0e-6, n))
        task = Task() do
            integrator = init(
                prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(; linsolve = KLUFactorization())));
                dt = 0.01, adaptive = false, save_everystep = false, abstol = tol, reltol = tol
            )
            for _ in 1:3
                step!(integrator)
            end
            bytes = @allocated step!(integrator)
            return bytes, copy(integrator.u)
        end
        schedule(task)
        bytes, u = fetch(task)
        @test bytes == 0
        @test u == ones(n)
    end
end

@testset "Tuple tolerances in residual_within_tolerance" begin
    function coupled!(du, u, p, t)
        du[1] = -u[1] + 0.1 * u[2]
        du[2] = -2.0 * u[2]
        return nothing
    end
    prob = ODEProblem(coupled!, [1.0, 2.0], (0.0, 0.2))
    for (abstol, reltol) in (
            ((1.0e-6, 1.0e-8), 1.0e-6),
            ((1.0e-6,), (1.0e-6, 1.0e-8)),
            ((1.0e-6, 1.0e-8), (1.0e-6, 1.0e-8)),
        )
        sol_nsa = solve(
            prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
            abstol, reltol
        )
        sol_nl = solve(
            prob, ImplicitEuler();
            abstol, reltol
        )
        @test sol_nsa.retcode == ReturnCode.Success
        @test sol_nl.retcode == ReturnCode.Success
        @test sol_nsa.u[end] ≈ sol_nl.u[end] rtol = 1.0e-5 atol = 1.0e-6
    end
    sol_vec = solve(
        prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
        abstol = [1.0e-6, 1.0e-8], reltol = [1.0e-6, 1.0e-8]
    )
    sol_tup = solve(
        prob, ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
        abstol = (1.0e-6, 1.0e-8), reltol = (1.0e-6, 1.0e-8)
    )
    @test sol_tup.retcode == ReturnCode.Success
    @test sol_tup.u[end] == sol_vec.u[end]
end
