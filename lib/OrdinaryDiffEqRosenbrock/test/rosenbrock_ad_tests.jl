using OrdinaryDiffEqRosenbrock, Test
using SciMLBase: ODEProblem, ODEFunction, ContinuousCallback, DiscreteCallback, successful_retcode, terminate!
using ForwardDiff
using LinearAlgebra: Diagonal

# Regression test for issue #3486 — nested ForwardDiff (hessian /
# gradient-of-gradient) through a Rosenbrock solve used to error with:
#
#   MethodError: no method matching Float64(::ForwardDiff.Dual{...})
#     @ setproperty!(::JacReuseState{Float64}, ::Symbol, ::Dual)
#
# The Jacobian-reuse state was allocated via
# `zero(constvalue(uBottomEltypeNoUnits))`, which unconditionally strips
# ForwardDiff.Dual layers and pins the dtgamma field type to Float64. Under
# `ForwardDiff.hessian`, dtgamma is a nested `Dual{Outer,Dual{Inner,Float64}}`
# and can't be stored into a Float64 field. The fix seeds the state from
# `zero(dt)` instead, so the field type matches dtgamma's true solve-time type.
#
# Cover both OOP and IIP code paths, and both styles of constant/mutable
# cache:
#   * Rosenbrock23 / Rosenbrock32: their own constant- and mutable-cache types
#     (Rosenbrock23ConstantCache / Rosenbrock23Cache etc.).
#   * RodasTableauAlgorithms: shared RosenbrockCombinedConstantCache (OOP) and
#     RosenbrockCache (IIP).
# Spot-check across several RodasTableau methods so different stage counts /
# interp_order branches get exercised.

# Analytic reference for u' = -p₁*u², u(0)=1, integrated to t=p₂:
#   u(t) = 1 / (1 + p₁*t)
#   ∂u/∂p₁ = -t / (1 + p₁*t)²                               # at p₁=p₂=1 → -1/4
#   ∂u/∂p₂ = -p₁ / (1 + p₁*t)²                              # at p₁=p₂=1 → -1/4
#   ∂²u/∂p₁² = 2t² / (1 + p₁*t)³                            # at p₁=p₂=1 →  1/4
#   ∂²u/∂p₂² = 2p₁² / (1 + p₁*t)³                           # at p₁=p₂=1 →  1/4
#   ∂²u/∂p₁∂p₂ = (2p₁*t - 1 - p₁*t) / (1 + p₁*t)³ (mixed)   # at p₁=p₂=1 →  0
# So at p = [1,1], gradient ≈ [-1/4, -1/4] and hessian ≈ [1/4 0; 0 1/4].
rhs_oop_simple(u, p, t) = [-p[1] * u[1] * u[1]]
function rhs_iip_simple!(du, u, p, t)
    du[1] = -p[1] * u[1] * u[1]
    return nothing
end

# Tight tolerances so the lower-order methods (Rosenbrock23 etc.) land close
# enough to the analytic values that this test reads as "did AD actually
# propagate through correctly" rather than "did the integrator's default
# tolerance happen to be tight enough".
function make_loss(alg, ::Val{iip}) where {iip}
    if iip
        # u0 must be promoted to eltype(p) so the in-place writes don't blow up
        # on a Float64 buffer when p (and hence du) is Dual.
        return p -> begin
            u0 = [one(eltype(p))]
            prob = ODEProblem{true}(rhs_iip_simple!, u0, (zero(eltype(p)), p[2]), p)
            sol = solve(prob, alg; abstol = 1.0e-10, reltol = 1.0e-10)
            only(last(sol.u))
        end
    else
        return p -> begin
            prob = ODEProblem{false}(rhs_oop_simple, [1.0], (0.0, p[2]), p)
            sol = solve(prob, alg; abstol = 1.0e-10, reltol = 1.0e-10)
            only(last(sol.u))
        end
    end
end

const ROSENBROCK_ALGS_TO_TEST = (
    # Rosenbrock23 / Rosenbrock32 each have their own ConstantCache type.
    Rosenbrock23(),
    Rosenbrock32(),
    # RodasTableauAlgorithms all share RosenbrockCombinedConstantCache —
    # sample a spread (2nd-, 3rd-, 4th-, 5th-order; W-method vs strict;
    # stiffly-accurate vs not). Leave out the ROSnnPWX family here because
    # several of them hit dtmin on this simple non-stiff problem under
    # nested ForwardDiff and that failure mode is not what we're testing.
    Rodas3(),
    Rodas3d(),
    Rodas23W(),
    ROS3P(),
    Rodas4(),
    Rodas5P(),
)

@testset "Nested ForwardDiff through solve (issue #3486) — $(nameof(typeof(alg))) iip=$iip" for alg in
        ROSENBROCK_ALGS_TO_TEST,
        iip in (false, true)

    loss = make_loss(alg, Val(iip))

    # First-order differentiation already worked before the fix — included as
    # a correctness anchor.
    g = ForwardDiff.gradient(loss, [1.0, 1.0])
    @test all(isfinite, g)
    @test g ≈ [-0.25, -0.25] atol = 1.0e-4

    # Second-order differentiation is the one that used to throw.
    H = ForwardDiff.hessian(loss, [1.0, 1.0])
    @test all(isfinite, H)
    @test H ≈ [0.25 0.0; 0.0 0.25] atol = 1.0e-4
end

@testset "dt kwarg with a continuous callback under ForwardDiff (issue #4399)" begin
    function rhs_massmatrix!(du, u, p, t)
        du[1] = -p[1] * u[1]
        du[2] = u[1] + u[2] - one(eltype(u))
        return nothing
    end
    F = ODEFunction{true}(rhs_massmatrix!, mass_matrix = Diagonal([1.0, 0.0]))
    cb = ContinuousCallback((u, t, i) -> u[1] - 1.0e-10, terminate!)

    function loss_dt(k)
        prob = ODEProblem(F, [1.0, 0.0], (0.0, 1.0), [k]; dt = 0.1, callback = cb)
        return solve(prob, Rodas5P(); abstol = 1.0e-8, reltol = 1.0e-8).u[end][2]
    end

    @test ForwardDiff.derivative(loss_dt, 2.0) ≈ exp(-2.0) rtol = 1.0e-6
end

@testset "Adaptive rejection of a singular step on a ForwardDiff clock" begin
    start = 1.0f6
    stop = start + 0.5f0
    one_ulp = eps(start)
    alg = Rosenbrock23()
    equilibrium = ODEFunction(
        (u, p, t) -> p[1] * (u - p[2]);
        jac = (u, p, t) -> p[1], tgrad = (u, p, t) -> zero(u),
    )
    seed = init(
        ODEProblem(equilibrium, 1.0f0, (start, stop), (1.0f0, 1.0f0)),
        alg; dt = one_ulp,
    )

    function equilibrium_at_stop(q, dt)
        start_time = start + zero(q)
        stop_time = stop + zero(q)
        callback_count = Ref(0)
        callback = DiscreteCallback(
            (u, t, integrator) -> t == stop_time,
            integrator -> (callback_count[] += 1),
        )
        rate = inv(dt * seed.cache.d)
        prob = ODEProblem(equilibrium, q, (start_time, stop_time), (rate, q))
        sol = solve(prob, alg; dt, callback)
        @test successful_retcode(sol)
        @test ForwardDiff.value(last(sol.t)) == stop
        @test ForwardDiff.value(last(sol.u)) == ForwardDiff.value(q)
        @test callback_count[] == 1
        return last(sol.u)
    end

    for dt in (one_ulp, 4one_ulp)
        @test ForwardDiff.derivative(q -> equilibrium_at_stop(q, dt), 1.0f0) == 1.0f0
    end
end

if isempty(VERSION.prerelease)
    using Enzyme: Active, Const, Duplicated, EnzymeRules, Reverse,
        autodiff, guess_activity, make_zero, set_runtime_activity

    @testset "Enzyme inactive_type for Rosenbrock tableaus" begin
        for T in (
                OrdinaryDiffEqRosenbrock.Rosenbrock23Tableau{Float64},
                OrdinaryDiffEqRosenbrock.Rosenbrock32Tableau{Float64},
                OrdinaryDiffEqRosenbrock.Tsit5DATableau{Float64, Float32},
            )
            @test EnzymeRules.inactive_type(T)
            @test guess_activity(T, Reverse) === Const{T}
        end

        rhs(u, p, t) = -p[1] .* u
        tgrad(u, p, t) = zero(u)
        p = Float32[0.7]
        ts = range(0.0f0, 1.5f0; length = 30)
        prob = ODEProblem(
            ODEFunction{false}(rhs; tgrad), [2.0, 0.0], (first(ts), last(ts)), p
        )
        sol = solve(prob, Tsit5DA(); saveat = ts, reltol = 1.0e-7, abstol = 1.0e-9)
        @test successful_retcode(sol)
        @test guess_activity(typeof(sol), Reverse) === Duplicated{typeof(sol)}

        loss(s) = sum(abs2, Array(deepcopy(s)))
        dsol = make_zero(sol)
        autodiff(set_runtime_activity(Reverse), loss, Active, Duplicated(sol, dsol))
        @test first.(dsol.u) ≈ [4 * exp(-only(p) * Float64(t)) for t in ts] rtol = 1.0e-6
        @test all(iszero ∘ last, dsol.u)
    end
end
