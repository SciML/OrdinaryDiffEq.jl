using OrdinaryDiffEqBDF, LinearAlgebra, Test
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit, ShampineCollocationInit
using ADTypes: AutoForwardDiff, AutoFiniteDiff
using SciMLBase: AutoDespecialize, AutoSpecialize, DAEFunction, DAEProblem,
    NonlinearProblem, NoInit, NullParameters, OverrideInit, OverrideInitData,
    set_proposed_dt!, successful_retcode
using DiffEqBase: ODE_DEFAULT_NORM
using RecursiveArrayTools: ArrayPartition
using ForwardDiff
import DifferentiationInterface as DI

afd_cs3 = AutoForwardDiff(chunksize = 3)

struct DespecializedDAEResidual{ID} end

function (::DespecializedDAEResidual)(resid, du, u, p, t)
    resid[1] = du[1] + p.rate * u[1]
    return nothing
end

function despecialized_dae_problem(model, p)
    f = DAEFunction{true, AutoDespecialize}(model)
    return DAEProblem(f, [-p.rate], [1.0], (0.0, 0.1), p)
end

@testset "AutoDespecialize reuses DAE solver caches" begin
    problems = (
        despecialized_dae_problem(
            DespecializedDAEResidual{1}(), (rate = 0.5,)
        ),
        despecialized_dae_problem(
            DespecializedDAEResidual{2}(), (rate = 0.5, unused = 1)
        ),
    )

    for Alg in (DFBDF, DNordsieckBDF)
        for autodiff in (AutoForwardDiff(), AutoFiniteDiff())
            alg = Alg(; autodiff)
            integrators = map(prob -> init(prob, alg), problems)
            @test typeof(integrators[1].sol.prob) === typeof(integrators[2].sol.prob)
            @test typeof(integrators[1].cache) === typeof(integrators[2].cache)

            for prob in problems
                sol = solve(prob, alg)
                @test successful_retcode(sol)
                @test sol.u[end][1] ≈ exp(-0.05) rtol = 1.0e-3
            end
        end
    end
end

dae_rate(::NullParameters) = 1.0
dae_rate(p::Vector) = only(p)

struct SpecializedDAEResidual{Rate} end

function (::SpecializedDAEResidual{Rate})(out, du, u, p, t) where {Rate}
    out[1] = du[1] + Rate * dae_rate(p) * u[1]
    out[2] = u[2] - u[1]
    return nothing
end

function autospecialized_dae_integrator(::Val{Rate}, p, alg) where {Rate}
    f = DAEFunction{true, AutoSpecialize}(SpecializedDAEResidual{Rate}())
    prob = DAEProblem(
        f, [-Rate * dae_rate(p), 0.0], [1.0, 1.0], (0.0, 0.1), p;
        differential_vars = [true, false]
    )
    return init(prob, alg; dt = 0.001, abstol = 1.0e-8, reltol = 1.0e-8)
end

@testset "AutoSpecialize reuses DAE solver types" begin
    for p in (NullParameters(), [0.5]),
            Alg in (DFBDF, DABDF2, DImplicitEuler, DNordsieckBDF)
        alg = Alg()
        integrators = map((Val(1), Val(2))) do rate
            autospecialized_dae_integrator(rate, p, alg)
        end
        a, b = integrators
        @test typeof(a.sol.prob) === typeof(b.sol.prob)
        @test typeof(a) === typeof(b)
        @test typeof(a.cache) === typeof(b.cache)
        sols = map(solve!, integrators)
        @test typeof(sols[1]) === typeof(sols[2])
        for (rate, sol) in enumerate(sols)
            @test successful_retcode(sol)
            @test sol.u[end] ≈ fill(exp(-0.1 * rate * dae_rate(p)), 2) rtol = 1.0e-3
        end
    end
end

@testset "Wrapped DAE residual with inconsistent initial conditions" begin
    function residual!(out, du, u, p, t)
        out[1] = du[1] + u[1]
        out[2] = u[2] - u[1]
        out[3] = u[3] - 2u[1]
        return nothing
    end
    prob = DAEProblem(
        residual!, [-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], (0.0, 0.1);
        differential_vars = [true, false, false]
    )
    dtmax = 0.1
    for initializealg in (BrownFullBasicInit(), ShampineCollocationInit()),
            autodiff in (afd_cs3, AutoFiniteDiff())
        sol = solve(prob, DFBDF(; autodiff); initializealg, dtmax, abstol = 1.0e-8, reltol = 1.0e-8)
        @test successful_retcode(sol)
        # Collocation solves (u - u0) / dt + u = 0 at dtmax / 10.
        x0 = initializealg isa ShampineCollocationInit ? inv(1 + dtmax / 10) : 1.0
        exact_start = x0 .* [1.0, 1.0, 2.0]
        @test sol.u[1] ≈ exact_start
        @test sol.u[end] ≈ exp(-0.1) .* exact_start rtol = 1.0e-6
    end

    initprob = NonlinearProblem((y, p) -> y .- [1.0, 1.0, 2.0], zeros(3))
    initialization_data = OverrideInitData(initprob, nothing, nl_sol -> nl_sol.u, nothing)
    dae = DAEFunction{true, AutoSpecialize}(residual!; initialization_data)
    override_prob = DAEProblem(dae, prob.du0, prob.u0, prob.tspan)
    sol = solve(override_prob, DFBDF(); initializealg = OverrideInit())
    @test successful_retcode(sol)
    @test sol.u[1] ≈ [1.0, 1.0, 2.0]
    @test sol.u[end] ≈ exp(-0.1) .* [1.0, 1.0, 2.0] rtol = 1.0e-3
end

function f(out, du, u, p, t)
    out[1] = -p[1] * u[1] + p[3] * u[2] * u[3] - du[1]
    out[2] = +p[1] * u[1] - p[2] * u[2]^2 - p[3] * u[2] * u[3] - du[2]
    out[3] = u[1] + u[2] + u[3] - 1.0
    return
end
function f(du, u, p, t)
    return [
        -p[1] * u[1] + p[3] * u[2] * u[3] - du[1],
        +p[1] * u[1] - p[2] * u[2]^2 - p[3] * u[2] * u[3] - du[2],
        u[1] + u[2] + u[3] - 1.0,
    ]
end
function f_ode(du, u, p, t)
    du .= [
        -p[1] * u[1] + p[3] * u[2] * u[3],
        +p[1] * u[1] - p[2] * u[2]^2 - p[3] * u[2] * u[3],
        u[1] + u[2] + u[3] - 1.0,
    ]
    return
end
function f_ode(u, p, t)
    return [
        -p[1] * u[1] + p[3] * u[2] * u[3],
        +p[1] * u[1] - p[2] * u[2]^2 - p[3] * u[2] * u[3],
        u[1] + u[2] + u[3] - 1.0,
    ]
end
p = [0.04, 3.0e7, 1.0e4]
u₀ = [1.0, 0, 0]
du₀ = [-0.04, 0.04, 0.0]
tspan = (0.0, 100000.0)
differential_vars = [true, true, false]
M = Diagonal([1.0, 1.0, 0.0])
prob = DAEProblem(f, du₀, u₀, tspan, p; differential_vars)
prob_oop = DAEProblem{false}(f, du₀, u₀, tspan, p; differential_vars)
f_mm = ODEFunction{true}(f_ode, mass_matrix = M)
prob_mm = ODEProblem(f_mm, u₀, tspan, p)
f_mm_oop = ODEFunction{false}(f_ode, mass_matrix = M)
prob_mm_oop = ODEProblem(f_mm_oop, u₀, tspan, p)
if VERSION >= v"1.12"
    sol1 = @inferred solve(
        prob, DFBDF(autodiff = afd_cs3), dt = 1.0e-5, abstol = 1.0e-8, reltol = 1.0e-8
    )
    sol2 = @inferred solve(
        prob_oop, DFBDF(autodiff = afd_cs3), dt = 1.0e-5, abstol = 1.0e-8, reltol = 1.0e-8
    )
    sol3 = @inferred solve(
        prob_mm, FBDF(autodiff = afd_cs3), dt = 1.0e-5, abstol = 1.0e-8, reltol = 1.0e-8
    )
end

# These tests flex differentiation of the solver and through the initialization
# To only test the solver part and isolate potential issues, set the initialization to consistent
@testset "Inplace: $(isinplace(_prob)), DAEProblem: $(_prob isa DAEProblem), BrownBasic: $(initalg isa BrownFullBasicInit), Autodiff: $autodiff" for _prob in [
            prob, prob_oop, prob_mm, prob_mm_oop,
        ],
        initalg in [BrownFullBasicInit(), ShampineCollocationInit()],
        autodiff in [afd_cs3, AutoFiniteDiff()]

    alg = (_prob isa DAEProblem) ? DFBDF(; autodiff) : FBDF(; autodiff)
    function f_loss(p)
        sol = solve(
            remake(_prob; p), alg, abstol = 1.0e-14,
            reltol = 1.0e-14, initializealg = initalg
        )
        sum(sum, sol.u)
    end
    @test DI.gradient(f_loss, AutoForwardDiff(), [0.04, 3.0e7, 1.0e4]) ≈ [0, 0, 0] atol = 1.0e-8
end

# Semi-explicit index-1 DAE from the issue report:
#   du1 + p*u1 = 0,  u1 + u2 = 1
# so u1(t) = u0_1*exp(-p*t) and u2 = 1 - u1. The algebraic initial value does
# not appear once the constraint holds. At t = 0.25 and p = 0.5 the reported
# Jacobian, printed to four digits, is [0.8825 0 -0.2206; -0.8825 0 0.2206].
# `atol` is half a unit in that last digit. `e/4` is `0.25*exp(-p*t)`.
@testset "DFBDF ForwardDiff Jacobian on an index-1 DAE" begin
    e = exp(-0.125)
    J_ref = [e 0.0 -e / 4; -e 0.0 e / 4]
    endpoint = [e, 1 - e]

    function residual!(res, du, u, p, t)
        res[1] = du[1] + p[1] * u[1]
        res[2] = u[1] + u[2] - 1
        return nothing
    end
    function residual(du, u, p, t)
        res = similar(u, promote_type(eltype(du), eltype(u), typeof(t)))
        residual!(res, du, u, p, t)
        return res
    end

    # The report also fails for a nonzero algebraic start. The same closed
    # form gives u1(t) = u0_1*exp(-p*t), so the p-column scales with u0_1.
    cases = (
        (
            label = "zero algebraic start", du0 = [-0.5, 0.0], u0 = [1.0, 0.0],
            J_ref = J_ref, endpoint = endpoint,
        ),
        (
            label = "nonzero algebraic start", du0 = [-0.25, 0.0], u0 = [0.5, 0.5],
            J_ref = [e 0.0 -e / 8; -e 0.0 e / 8],
            endpoint = [0.5 * e, 1 - 0.5 * e],
        ),
    )
    for (label, f) in (("iip", residual!), ("oop", residual)), case in cases
        @testset "$label, $(case.label)" begin
            prob = DAEProblem(
                f, case.du0, case.u0, (0.0, 0.25), [0.5];
                differential_vars = [true, false], initializealg = NoInit(),
                abstol = 1.0e-10, reltol = 1.0e-10,
            )
            x0 = [case.u0[1], case.u0[2], 0.5]
            final(x) = solve(
                prob, DFBDF(); u0 = x[1:2], p = x[3:3], save_everystep = false
            ).u[end]
            J = ForwardDiff.jacobian(final, x0)
            @test J ≈ case.J_ref atol = 5.0e-5
            sol = solve(prob, DFBDF())
            @test successful_retcode(sol)
            @test sol.u[end] ≈ case.endpoint atol = 1.0e-8
        end
    end
end

@testset "DFBDF dense output preserves algebraic sensitivities" begin
    function residual!(out, du, u, p, t)
        out[1] = du[1] + u[1]
        out[2] = u[2] - p[1] * sin(60t)^2
        return nothing
    end
    function residual(du, u, p, t)
        return [du[1] + u[1], u[2] - p[1] * sin(60t)^2]
    end

    for (label, f) in (("iip", residual!), ("oop", residual))
        @testset "$label" begin
            prob = DAEProblem(
                f, [-1.0, 0.0], [1.0, 0.0], (0.0, 1.0), [0.0];
                differential_vars = [true, false], initializealg = NoInit(),
            )
            sol = solve(prob, DFBDF(); p = [0.0], abstol = 1.0e-9, reltol = 1.0e-9)
            @test successful_retcode(sol)
            for t in (0.123, 0.257, 0.377, 0.623, 0.899)
                value(p) = solve(
                    prob, DFBDF(); p = [p], abstol = 1.0e-9, reltol = 1.0e-9
                )(t)[2]
                @test ForwardDiff.derivative(value, 0.0) ≈ sin(60t)^2 atol = 1.0e-5
            end
        end
    end
end

@testset "DFBDF controls algebraic sensitivities after a history reset" begin
    for restart in (false, true)
        origin = restart ? 0.5 : 0.0
        sensitivity(t) = t <= origin ? zero(t) : sin(60 * (t - origin))^2
        function residual!(r, du, u, p, t)
            r[1] = du[1]
            r[2] = u[2] - p[1] * sensitivity(t)
            return nothing
        end
        residual(du, u, p, t) = [du[1], u[2] - p[1] * sensitivity(t)]
        callback = DiscreteCallback(
            (u, t, i) -> t == origin, i -> begin
                derivative_discontinuity!(i, true)
                set_proposed_dt!(i, 0.25)
            end
        )
        solver_options = restart ? (; dt = 0.1, callback, tstops = [origin]) : (; dt = 0.25)
        for (form, f) in (("iip", residual!), ("oop", residual))
            @testset "$form, restart=$restart" begin
                prob = DAEProblem(
                    f, [0.0, 0.0], [1.0, 0.0], (0.0, origin + 0.25), [0.0];
                    differential_vars = [true, false], initializealg = NoInit(),
                )
                sample_time = origin + 0.03
                derivative = ForwardDiff.derivative(0.0) do p
                    sol = solve(
                        prob, DFBDF(autodiff = AutoFiniteDiff()); p = [p],
                        abstol = 1.0e-9, reltol = 1.0e-9, solver_options...,
                    )
                    @test successful_retcode(sol)
                    sol(sample_time)[2]
                end
                @test abs(derivative - sensitivity(sample_time)) < 1.0e-5
            end
        end
    end
end

@testset "DFBDF preserves partitioned state and error norms" begin
    @testset "partition-aware norm, project=$project" for project in (false, true)
        pack(v) = ArrayPartition(v[1:1], v[2:2])
        residual(du, u, p, t) = pack([du[1] + u[1], u[2] - p[1] * t])
        partnorm(x::Union{Number, ArrayPartition}, t) = ODE_DEFAULT_NORM(x, t)
        prob = DAEProblem(
            residual, pack([-1.0, 0.0]), pack([1.0, 0.0]), (0.0, 0.25), [0.0];
            differential_vars = [true, false], initializealg = NoInit(),
        )
        derivative = ForwardDiff.derivative(0.0) do p
            u0 = pack([one(p), project ? p : zero(p)])
            sol = solve(
                prob, DFBDF(autodiff = AutoFiniteDiff()); u0, p = [p],
                abstol = 1.0e-9, reltol = 1.0e-9, internalnorm = partnorm,
            )
            @test successful_retcode(sol)
            @test sol.u[1][2] == u0[2]
            sol.u[end][2]
        end
        @test derivative ≈ 0.25
    end

    @testset "empty leading partition" begin
        function residual!(r, du, u, p, t)
            r[1] = du[1] + p[1] * u[1]
            r[2] = u[1] + u[2] - 1
            return nothing
        end
        prob = DAEProblem(
            residual!, ArrayPartition(Float64[], [-0.5, 0.0]),
            ArrayPartition(Float64[], [1.0, 0.0]), (0.0, 0.25), [0.5];
            differential_vars = [true, false], initializealg = NoInit(),
        )
        sol = solve(prob, DFBDF(); abstol = 1.0e-9, reltol = 1.0e-9)
        @test successful_retcode(sol)
        @test sol.u[end].x[2] ≈ [exp(-0.125), 1 - exp(-0.125)] atol = 1.0e-8
    end
end

@testset "DFBDF detects dual element types" begin
    dual = ForwardDiff.Dual(1.0, 1.0)
    nested_dual = ForwardDiff.Dual(dual, one(dual))
    @test !OrdinaryDiffEqBDF._dfbdf_has_dual_type(Float64)
    @test OrdinaryDiffEqBDF._dfbdf_has_dual_type(typeof(dual))
    @test OrdinaryDiffEqBDF._dfbdf_has_dual_type(typeof(nested_dual))
end

@testset "DFBDF projects tangents with the finite-difference backend" begin
    function residual!(r, du, u, p, t)
        r[1] = du[1] + 0.5u[1]
        r[2] = u[1] + u[2] - 1
        return nothing
    end
    prob = DAEProblem(
        residual!, [ForwardDiff.Dual(-0.5, 0.0), ForwardDiff.Dual(0.0, 0.0)],
        [ForwardDiff.Dual(1.0, 1.0), ForwardDiff.Dual(0.0, -1.0)], (0.0, 0.25);
        differential_vars = [true, false], initializealg = NoInit(),
    )
    sol = solve(prob, DFBDF(autodiff = AutoFiniteDiff()); abstol = 1.0e-9, reltol = 1.0e-9)
    @test successful_retcode(sol)
    @test ForwardDiff.partials(sol.u[end][2], 1) ≈ -exp(-0.125) atol = 1.0e-7
end
