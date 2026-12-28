using OrdinaryDiffEqBDF, LinearAlgebra, Test
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit, ShampineCollocationInit
using ADTypes: ADTypes, AutoEnzyme, AutoFiniteDiff, AutoForwardDiff, AutoSparse
using Enzyme
using SciMLBase: AutoDespecialize, AutoSpecialize, DAEFunction, DAEProblem,
    FullSpecialize, NonlinearProblem, NoInit, NullParameters, OverrideInit, OverrideInitData,
    successful_retcode
using ForwardDiff
using LinearSolve: PureKLUFactorization
using SparseArrays: sparse
using SparseMatrixColorings: GreedyColoringAlgorithm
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
# `atol` is half a unit in that last digit. The endpoint is printed to six
# digits, so its `atol` is half a unit in that digit. `e/4` is `0.25*exp(-p*t)`.
@testset "DABDF2 ForwardDiff Jacobian on an index-1 DAE" begin
    e = exp(-0.125)
    J_ref = [e 0.0 -e / 4; -e 0.0 e / 4]
    endpoint = [e, 1 - e]

    function dabdf2_residual!(res, du, u, p, t)
        res[1] = du[1] + p[1] * u[1]
        res[2] = u[1] + u[2] - 1
        return nothing
    end
    function dabdf2_residual(du, u, p, t)
        res = similar(u, promote_type(eltype(du), eltype(u), typeof(t)))
        dabdf2_residual!(res, du, u, p, t)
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
    swapped(du, u, p, t) = reverse(dabdf2_residual(du, u, p, t))
    for (label, f) in (
                ("iip", dabdf2_residual!), ("oop", dabdf2_residual), ("swapped", swapped),
            ), case in cases
        @testset "$label, $(case.label)" begin
            prob = DAEProblem(
                f, case.du0, case.u0, (0.0, 0.25), [0.5];
                differential_vars = [true, false], initializealg = NoInit(),
                abstol = 1.0e-10, reltol = 1.0e-10,
            )
            x0 = [case.u0[1], case.u0[2], 0.5]
            function final(x)
                sol = solve(
                    prob, DABDF2(); u0 = x[1:2], p = x[3:3], save_everystep = false
                )
                @test successful_retcode(sol)
                return sol.u[end]
            end
            J = ForwardDiff.jacobian(final, x0)
            @test J ≈ case.J_ref atol = 5.0e-5
            sol = solve(prob, DABDF2())
            @test successful_retcode(sol)
            @test sol.u[end] ≈ case.endpoint atol = 5.0e-7
        end
    end
end

function dabdf2_correction_alloc(integrator, est, ρ, b0)
    return @allocated OrdinaryDiffEqBDF._dabdf2_correct_seed_error!(
        integrator, integrator.cache, est, ρ, b0
    )
end

function dabdf2_step_alloc(integrator)
    step!(integrator)
    return @allocated step!(integrator)
end

@testset "DABDF2 startup correction allocates nothing" begin
    function dabdf2_residual!(res, du, u, p, t)
        res[1] = du[1] + p[1] * u[1]
        res[2] = u[1] + u[2] - 1
        return nothing
    end
    function dabdf2_jac!(J, du, u, p, gamma, t)
        J[1, 1] = gamma + p[1]
        J[1, 2] = 0.0
        J[2, 1] = 1.0
        J[2, 2] = 1.0
        return nothing
    end
    prob = DAEProblem(
        DAEFunction{true, FullSpecialize}(dabdf2_residual!; jac = dabdf2_jac!),
        [-0.5, 0.0], [1.0, 0.0],
        (0.0, 0.25), [0.5];
        differential_vars = [true, false], initializealg = NoInit(),
        abstol = 1.0e-10, reltol = 1.0e-10,
    )
    x0 = [1.0, 0.0, 0.5]
    x = [ForwardDiff.Dual(x0[i], ntuple(j -> i == j ? 1.0 : 0.0, 3)) for i in 1:3]
    integrator = init(prob, DABDF2(); u0 = x[1:2], p = x[3:3], save_everystep = false)
    step!(integrator)
    cache = integrator.cache
    est = cache.atmp
    sample = 3 * x[1] + x[3]
    correction = cache.seed_history.correction
    @test ForwardDiff.partials(correction[2]) == ForwardDiff.partials(-x[1] - x[2])
    ρ = 1.0
    b0 = cache.dtₙ₋₁
    dabdf2_correction_alloc(integrator, est, ρ, b0)
    est .= sample
    @test dabdf2_correction_alloc(integrator, est, ρ, b0) == 0
    @test est[1] == sample
    @test ForwardDiff.value(est[2]) == ForwardDiff.value(sample)
    @test ForwardDiff.partials(est[2]) ≈ ForwardDiff.partials(2 * x[1] - x[2] + x[3])

    for _ in 1:20
        step!(integrator)
    end
    est .= sample
    @test dabdf2_correction_alloc(integrator, est, ρ, b0) == 0
    @test est[2] == sample
    @test dabdf2_step_alloc(integrator) == 0
end

@testset "DABDF2 dense algebraic sensitivities" begin
    function forced!(res, du, u, p, t)
        res[1] = du[1]
        res[2] = u[2] - 1 - p * sin(5t)^3
        return nothing
    end
    forced(du, u, p, t) = [du[1], u[2] - 1 - p * sin(5t)^3]
    p = ForwardDiff.Dual{typeof(ForwardDiff.Tag(forced, Float64))}(0.0, 1.0)
    for f in (forced!, forced)
        prob = DAEProblem(
            f, zeros(2), ones(2), (0.0, 2.0), p;
            differential_vars = [true, false], initializealg = NoInit()
        )
        sol = solve(prob, DABDF2(); dt = 1.0e-4, abstol = 1.0e-8, reltol = 1.0e-8)
        @test successful_retcode(sol)
        err = maximum(0.0:0.01:2.0) do t
            abs(ForwardDiff.partials(sol(t)[2], 1) - sin(5t)^3)
        end
        @test err < 1.0e-3
    end
end

@testset "DABDF2 dense sensitivities with consistent algebraic seeds" begin
    function rounded(du, u, p, t)
        a = u[2] - 1 - p * sin(5t)^3 + ((p * 0.1 + p * 0.2) - p * 0.3)
        return [du[1], a]
    end
    function coupled(du, u, p, t)
        d = du[1] - p
        a = u[2] - 1 - p * sin(5t)^3
        return [d + a, d - a]
    end
    p = ForwardDiff.Dual{typeof(ForwardDiff.Tag(rounded, Float64))}(0.0, 1.0)
    for residual in (rounded, coupled)
        in_place!(out, du, u, p, t) = (out .= residual(du, u, p, t); nothing)
        for f in (residual, in_place!), tf in (0.1, 2.0)
            @testset "$residual, in-place = $(f === in_place!), tf = $tf" begin
                prob = DAEProblem(
                    f, zeros(2), ones(2), (0.0, tf), p;
                    differential_vars = [true, false], initializealg = NoInit()
                )
                sol = solve(prob, DABDF2(); dt = 1.0e-3, abstol = 1.0e-8, reltol = 1.0e-8)
                @test successful_retcode(sol)
                err = maximum(range(0.0, tf; length = 101)) do t
                    abs(ForwardDiff.partials(sol(t)[2], 1) - sin(5t)^3)
                end
                @test err < 1.0e-3
            end
        end
    end
end

@testset "DABDF2 nested ForwardDiff preserves consistent algebraic seeds" begin
    function residual(du, u, p, t)
        d = du[1] - p[1]
        return [d, p[1] * d + u[2] - 1]
    end
    jac(du, u, p, cj, t) = [cj 0; p[1] * cj 1]
    prob = DAEProblem(
        DAEFunction(residual; jac), zeros(2), ones(2), (0.0, 0.25), [0.0];
        differential_vars = [true, false], initializealg = NoInit()
    )
    function final(p)
        sol = solve(
            prob, DABDF2(); p, dt = 0.001, abstol = 1.0e-9, reltol = 1.0e-9
        )
        @test successful_retcode(sol)
        @test sol.t[end] == 0.25
        return sol.u[end][2]
    end
    @test only(ForwardDiff.hessian(final, [0.0])) ≈ 0.0 atol = 1.0e-9
end

@testset "DABDF2 structured startup Jacobians" begin
    function structured_problem(n, sparse_jac, consistent)
        coupling = sparse_jac ? 1.0 : 0.0
        function residual!(r, du, u, p, t)
            r .= du .- p
            r[end] = u[end] - 1 - p + coupling * r[1]
            return nothing
        end
        function residual(du, u, p, t)
            r = similar(u)
            residual!(r, du, u, p, t)
            return r
        end
        function jac!(J, du, u, p, cj, t)
            for i in 1:(n - 1)
                J[i, i] = cj
            end
            J[n, n] = one(cj)
            J[n, 1] = cj
            return nothing
        end
        jac(du, u, p, cj, t) = Diagonal([fill(cj, n - 1); one(cj)])
        p = ForwardDiff.Dual{typeof(ForwardDiff.Tag(residual, Float64))}(0.0, 1.0)
        u0 = fill(zero(p), n)
        u0[end] = 1 + (consistent ? p : zero(p))
        f = if sparse_jac
            prototype = sparse(Diagonal(ones(n))) + sparse([n], [1], [1.0], n, n)
            DAEFunction{true, FullSpecialize}(residual!; jac = jac!, jac_prototype = prototype)
        else
            DAEFunction(residual; jac, jac_prototype = Diagonal(ones(n)))
        end
        return DAEProblem(
            f, zeros(n), u0, (0.0, 0.01), p;
            differential_vars = [trues(n - 1); false], initializealg = NoInit(),
            dt = 1.0e-4, abstol = 1.0e-8, reltol = 1.0e-8
        )
    end

    function init_alloc(prob, alg)
        init(prob, alg)
        return @allocated init(prob, alg)
    end
    for sparse_jac in (false, true), consistent in (true, false)
        @testset "sparse = $sparse_jac, consistent seeds = $consistent" begin
            small = structured_problem(512, sparse_jac, consistent)
            large = structured_problem(1024, sparse_jac, consistent)
            alg = DABDF2(; linsolve = sparse_jac ? PureKLUFactorization() : nothing)
            small_alloc, large_alloc = fetch(@async (init_alloc(small, alg), init_alloc(large, alg)))
            @test large_alloc < 3 * small_alloc

            sol = solve(small, alg)
            @test successful_retcode(sol)
            @test sol.t[end] == 0.01
            @test ForwardDiff.partials(sol.u[end][1], 1) ≈ 0.01 atol = 1.0e-8
            @test ForwardDiff.partials(sol.u[end][end], 1) ≈ 1.0 atol = 1.0e-8
        end
    end
end

@testset "DABDF2 ForwardDiff parameter with AutoEnzyme" begin
    function enz_res!(r, du, u, p, t)
        r[1] = du[1] - p
        r[2] = u[2] - 1 - p
        return nothing
    end
    enz_res(du, u, p, t) = [du[1] - p, u[2] - 1 - p]
    p = ForwardDiff.Dual{typeof(ForwardDiff.Tag(enz_res, Float64))}(0.0, 1.0)
    for f in (enz_res!, enz_res), consistent in (true, false)
        @testset "in-place = $(f === enz_res!), consistent = $consistent" begin
            u0 = [one(p), consistent ? 1 + p : one(p)]
            prob = DAEProblem(
                f, zeros(2), u0, (0.0, 0.02), p;
                differential_vars = [true, false], initializealg = NoInit()
            )
            sol = solve(
                prob, DABDF2(; autodiff = AutoEnzyme(; mode = Enzyme.Forward));
                dt = 0.001, abstol = 1.0e-8, reltol = 1.0e-8
            )
            @test successful_retcode(sol)
            @test sol.t[end] == 0.02
            @test ForwardDiff.partials(sol.u[end][1], 1) ≈ 0.02 atol = 1.0e-7
            @test ForwardDiff.partials(sol.u[end][2], 1) ≈ 1.0 atol = 1.0e-7
        end
    end
end

@testset "DABDF2 AutoSparse startup Jacobians" begin
    function autosparse_problem(n, consistent, explicit_autosparse)
        function r!(res, du, u, p, t)
            @inbounds for i in 1:(n - 2)
                res[i] = du[i] - p + u[i] - u[i + 1]
            end
            res[n - 1] = du[n - 1] - p
            res[n] = u[n] - 1 - p
            return nothing
        end
        pat = sparse(vcat(1:n, 1:(n - 2)), vcat(1:n, 2:(n - 1)), ones(2n - 2), n, n)
        p = ForwardDiff.Dual{typeof(ForwardDiff.Tag(r!, Float64))}(0.0, 1.0)
        u0 = fill(zero(p), n)
        u0[end] = 1 + (consistent ? p : zero(p))
        f = DAEFunction{true, FullSpecialize}(r!; jac_prototype = pat)
        prob = DAEProblem(
            f, zeros(n), u0, (0.0, 0.01), p;
            differential_vars = [trues(n - 1); false], initializealg = NoInit(),
            dt = 1.0e-4, abstol = 1.0e-8, reltol = 1.0e-8
        )
        alg = if explicit_autosparse
            ad = AutoSparse(
                AutoForwardDiff();
                sparsity_detector = ADTypes.KnownJacobianSparsityDetector(pat),
                coloring_algorithm = GreedyColoringAlgorithm()
            )
            DABDF2(; autodiff = ad, linsolve = PureKLUFactorization())
        else
            DABDF2(; linsolve = PureKLUFactorization())
        end
        return prob, alg
    end

    function init_alloc(prob, alg)
        init(prob, alg)
        return @allocated init(prob, alg)
    end

    cases = ((true, true), (false, true), (true, false))
    for (consistent, explicit_autosparse) in cases
        @testset "consistent = $consistent, explicit_autosparse = $explicit_autosparse" begin
            small, alg_small = autosparse_problem(512, consistent, explicit_autosparse)
            large, alg_large = autosparse_problem(1024, consistent, explicit_autosparse)
            small_alloc, large_alloc = fetch(
                @async (init_alloc(small, alg_small), init_alloc(large, alg_large))
            )
            @test small_alloc < 10_000_000
            @test large_alloc < 3 * small_alloc

            sol = solve(small, alg_small)
            @test successful_retcode(sol)
            @test sol.t[end] == 0.01
            @test ForwardDiff.partials(sol.u[end][1], 1) ≈ 0.01 atol = 1.0e-7
            @test ForwardDiff.partials(sol.u[end][end], 1) ≈ 1.0 atol = 1.0e-7
        end
    end
end
