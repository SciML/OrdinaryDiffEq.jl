using DiffEqBase
using ForwardDiff
using InteractiveUtils: @which
using LinearAlgebra: Diagonal
using SciMLBase
using SciMLOperators: AbstractSciMLOperator
using SymbolicIndexingInterface: SymbolCache
using Test

struct DynamicP
    rate::Float64
end

struct OtherDynamicP
    rate::Float64
    unused::Int
end

struct DynamicSDEParameters
    rate::Float64
    sigma::Float64
end

struct DynamicDAEResidual{ID} end
struct DynamicInitializationResidual{ID} end

function (::DynamicDAEResidual)(resid, du, u, p, t)
    seen_dae_parameter[] = typeof(p)
    resid[1] = du[1] + p.rate * u[1]
    return nothing
end

function (::DynamicInitializationResidual)(resid, u, p)
    resid[1] = u[1]
    return nothing
end

function dynamic_initialization_data(::Val{ID}, p) where {ID}
    initprob = NonlinearProblem{true}(DynamicInitializationResidual{ID}(), [0.0], p)
    return SciMLBase.OverrideInitData(initprob, nothing, nothing, nothing)
end

const seen_rhs_parameter = Ref{DataType}()
const seen_jac_parameter = Ref{DataType}()
const seen_tgrad_parameter = Ref{DataType}()
const seen_dae_parameter = Ref{DataType}()
const seen_dde_parameter = Ref{DataType}()
const seen_sde_drift_parameter = Ref{DataType}()
const seen_sde_noise_parameter = Ref{DataType}()
const seen_sdde_drift_parameter = Ref{DataType}()
const seen_sdde_noise_parameter = Ref{DataType}()

function dynamic_rhs!(du, u, p, t)
    seen_rhs_parameter[] = typeof(p)
    du[1] = -p.rate * u[1]
    return nothing
end

function dynamic_jac!(J, u, p, t)
    seen_jac_parameter[] = typeof(p)
    J[1, 1] = -p.rate
    return nothing
end

function dynamic_tgrad!(dT, u, p, t)
    seen_tgrad_parameter[] = typeof(p)
    dT[1] = 0
    return nothing
end

function dynamic_sde_drift!(du, u, p, t)
    seen_sde_drift_parameter[] = typeof(p)
    du[1] = -p.rate * u[1]
    return nothing
end

function dynamic_sde_noise!(du, u, p, t)
    seen_sde_noise_parameter[] = typeof(p)
    du[1] = p.sigma * u[1]
    return nothing
end

function dynamic_sdde_drift!(du, u, h, p, t)
    seen_sdde_drift_parameter[] = typeof(p)
    du[1] = -p.rate * u[1]
    return nothing
end

function dynamic_sdde_noise!(du, u, h, p, t)
    seen_sdde_noise_parameter[] = typeof(p)
    du[1] = p.sigma * u[1]
    return nothing
end

function dynamic_problem(p; kwargs...)
    f = ODEFunction{true, SciMLBase.AutoDespecialize}(
        dynamic_rhs!; jac = dynamic_jac!, tgrad = dynamic_tgrad!, kwargs...
    )
    return ODEProblem(f, [1.0], (0.0, 1.0), p)
end

concretize(prob, alg = nothing) = DiffEqBase.get_concrete_problem(prob, true; alg)

# Julia 1.10 and 1.11 infer `Any`.
inferred_concretize(prob) =
    VERSION >= v"1.12" ? (@inferred concretize(prob)) : concretize(prob)

@testset "AutoDespecialize uses the dynamic parameter barrier" begin
    first_prob = inferred_concretize(dynamic_problem(DynamicP(0.5)))
    second_prob = concretize(dynamic_problem(OtherDynamicP(1.5, 1)))

    @test first_prob.p isa SciMLBase.DespecializedParameters
    @test SciMLBase.unwrap_parameters(first_prob.p) isa DynamicP
    @test SciMLBase.unwrap_parameters(second_prob.p) isa OtherDynamicP
    @test typeof(first_prob.p) === typeof(second_prob.p)
    @test typeof(first_prob.f) === typeof(second_prob.f)
    @test typeof(first_prob) === typeof(second_prob)
    @test SciMLBase.unwrapped_f(first_prob.f).f === dynamic_rhs!

    du = zeros(1)
    first_prob.f(du, first_prob.u0, first_prob.p, 0.0)
    @test du == [-0.5]
    @test seen_rhs_parameter[] === DynamicP

    J = zeros(1, 1)
    first_prob.f.jac(J, first_prob.u0, first_prob.p, 0.0)
    @test J == [-0.5;;]
    @test seen_jac_parameter[] === DynamicP

    dT = zeros(1)
    first_prob.f.tgrad(dT, first_prob.u0, first_prob.p, 0.0)
    @test dT == [0.0]
    @test seen_tgrad_parameter[] === DynamicP

    remade = concretize(first_prob)
    @test typeof(remade) === typeof(first_prob)
    @test remade.p === first_prob.p
end

@testset "a sparsity pattern wraps the Jacobian for both matrix types" begin
    prob = inferred_concretize(dynamic_problem(DynamicP(0.5); sparsity = Diagonal([1.0])))
    for J in (zeros(1, 1), Diagonal([0.0]))
        prob.f.jac(J, prob.u0, prob.p, 0.0)
        @test J == [-0.5;;]
    end
end

struct DecayOperator <: AbstractSciMLOperator{Float64} end

struct LinearRHS end
(::LinearRHS)(du, u, p, t) = dynamic_rhs!(du, u, p, t)
SciMLBase.islinear(::LinearRHS) = true

struct BufferedRHS
    buffer::Vector{Float64}
end
(f::BufferedRHS)(du, u, p, t) = dynamic_rhs!(du, copyto!(f.buffer, u), p, t)

@testset "operators, linear functions and functions with data keep their type" begin
    # `promote_f` does not wrap the functions for a view as the state.
    function concrete_function(rhs!; kwargs...)
        f = ODEFunction{true, SciMLBase.AutoDespecialize}(rhs!; kwargs...)
        return concretize(ODEProblem(f, view([1.0], :), (0.0, 1.0), DynamicP(0.5))).f
    end
    buffered! = BufferedRHS([0.0])
    for rhs! in (DecayOperator(), LinearRHS(), buffered!)
        @test concrete_function(rhs!).f === rhs!
    end
    @test concrete_function(dynamic_rhs!; jac = buffered!).jac === buffered!
    @test concrete_function(buffered!; jac = dynamic_jac!).jac === dynamic_jac!
end

@testset "other specialization policies are unchanged" begin
    p = DynamicP(0.5)
    auto = ODEProblem{true, SciMLBase.AutoSpecialize}(
        dynamic_rhs!, [1.0], (0.0, 1.0), p
    )
    respecialized = ODEProblem{true, SciMLBase.AutoRespecialize}(
        dynamic_rhs!, [1.0], (0.0, 1.0), p
    )
    full = ODEProblem{true, SciMLBase.FullSpecialize}(
        dynamic_rhs!, [1.0], (0.0, 1.0), p
    )
    @test concretize(auto).p === p
    @test respecialized.p === p
    @test concretize(full).p === p
end

@testset "symbolic systems retain the dynamic path" begin
    sys = SymbolCache([:x], [:rate], :t)
    prob = concretize(dynamic_problem(DynamicP(0.5); sys))
    @test prob.p isa SciMLBase.DespecializedParameters
    du = zeros(1)
    seen_rhs_parameter[] = Nothing
    prob.f(du, prob.u0, prob.p, 0.0)
    @test du == [-0.5]
    @test seen_rhs_parameter[] === DynamicP
end

@testset "other differential equation functions use the dynamic path" begin
    p = DynamicP(0.5)

    dae_initdata = dynamic_initialization_data(Val(1), p)
    dae_f = DAEFunction{true, SciMLBase.AutoDespecialize}(
        DynamicDAEResidual{1}(); initialization_data = dae_initdata
    )
    dae_prob = DAEProblem(dae_f, [0.0], [1.0], (0.0, 1.0), p)
    dae_concrete = concretize(dae_prob)
    other_p = OtherDynamicP(1.5, 1)
    other_dae_initdata = dynamic_initialization_data(Val(2), other_p)
    other_dae_f = DAEFunction{true, SciMLBase.AutoDespecialize}(
        DynamicDAEResidual{2}(); initialization_data = other_dae_initdata
    )
    other_dae_prob = DAEProblem(
        other_dae_f, [0.0], [1.0], (0.0, 1.0), other_p
    )
    other_dae_concrete = concretize(other_dae_prob)
    @test dae_concrete.p isa SciMLBase.DespecializedParameters
    @test typeof(dae_concrete.f) === typeof(other_dae_concrete.f)
    @test typeof(dae_concrete) === typeof(other_dae_concrete)
    @test dae_concrete.f.initialization_data === dae_initdata
    @test other_dae_concrete.f.initialization_data === other_dae_initdata
    @test SciMLBase.unwrapped_f(dae_concrete.f.f) isa DynamicDAEResidual{1}
    resid = zeros(1)
    dae_concrete.f(resid, [0.0], [1.0], dae_concrete.p, 0.0)
    @test resid == [0.5]
    @test seen_dae_parameter[] === DynamicP

    function dde_rhs!(du, u, h, p, t)
        seen_dde_parameter[] = typeof(p)
        du[1] = -p.rate * u[1]
        return nothing
    end
    history(p, t) = [1.0]
    dde_f = DDEFunction{true, SciMLBase.AutoDespecialize}(dde_rhs!)
    dde_prob = DDEProblem(dde_f, [1.0], history, (0.0, 1.0), p)
    dde_concrete = concretize(dde_prob)
    @test dde_concrete.p isa SciMLBase.DespecializedParameters
    du = zeros(1)
    dde_concrete.f(du, [1.0], history, dde_concrete.p, 0.0)
    @test du == [-0.5]
    @test seen_dde_parameter[] === DynamicP

    sde_p = DynamicSDEParameters(0.5, 0.1)
    sde_f = SDEFunction{true, SciMLBase.AutoDespecialize}(
        dynamic_sde_drift!, dynamic_sde_noise!
    )
    sde_prob = SDEProblem(sde_f, [1.0], (0.0, 1.0), sde_p)
    sde_concrete = concretize(sde_prob)
    @test sde_concrete.p isa SciMLBase.DespecializedParameters
    @test SciMLBase.specialization(sde_concrete.f) === SciMLBase.AutoDespecialize
    sde_reconcrete = concretize(sde_concrete)
    @test typeof(sde_reconcrete.f) === typeof(sde_concrete.f)
    @test typeof(sde_reconcrete) === typeof(sde_concrete)
    sde_concrete.f(du, [1.0], sde_concrete.p, 0.0)
    @test du == [-0.5]
    @test seen_sde_drift_parameter[] === DynamicSDEParameters
    sde_concrete.f.g(du, [1.0], sde_concrete.p, 0.0)
    @test du == [0.1]
    @test seen_sde_noise_parameter[] === DynamicSDEParameters
    @test SciMLBase.unwrapped_f(sde_concrete.f).g === dynamic_sde_noise!

    sdde_f = SDDEFunction{true, SciMLBase.AutoDespecialize}(
        dynamic_sdde_drift!, dynamic_sdde_noise!
    )
    sdde_prob = SDDEProblem(sdde_f, dynamic_sde_noise!, [1.0], history, (0.0, 1.0), sde_p)
    sdde_concrete = concretize(sdde_prob)
    @test sdde_concrete.p isa SciMLBase.DespecializedParameters
    sdde_concrete.f(du, [1.0], history, sdde_concrete.p, 0.0)
    @test du == [-0.5]
    @test seen_sdde_drift_parameter[] === DynamicSDEParameters
    sdde_concrete.f.g(du, [1.0], history, sdde_concrete.p, 0.0)
    @test du == [0.1]
    @test seen_sdde_noise_parameter[] === DynamicSDEParameters
    @test SciMLBase.unwrapped_f(sdde_concrete.f.g) === dynamic_sdde_noise!
end

@testset "the barrier accepts already-unwrapped parameters" begin
    p = DynamicP(0.5)
    collect_args(args...) = args

    wrapped = SciMLBase.DespecializedParameters(p)
    @test DiffEqBase._invoke_parameter_despecialization(collect_args, (1, wrapped, 2)) ==
        (1, p, 2)

    @test DiffEqBase._invoke_parameter_despecialization(collect_args, (1, p, 2)) == (1, p, 2)

    @test_throws "at most one parameter wrapper" DiffEqBase._invoke_parameter_despecialization(
        collect_args, (wrapped, wrapped)
    )
end

@testset "repeated DAE promotion preserves widened metadata" begin
    specialize = Val(SciMLBase.AutoDespecialize)
    p = DynamicP(0.5)
    initdata = dynamic_initialization_data(Val(1), p)
    f = DAEFunction{true, SciMLBase.AutoDespecialize}(
        DynamicDAEResidual{1}(); jac_prototype = zeros(Float32, 1, 1),
        initialization_data = initdata
    )
    u = [1.0]
    du = [0.25]
    t = 0.0
    for forwarddiff in (Val(false), Val(true))
        @testset "ForwardDiff promotion = $forwarddiff" begin
            once, p_once = DiffEqBase.promote_f(f, specialize, u, p, t, forwarddiff)
            twice, p_twice = DiffEqBase.promote_f(
                once, specialize, u, p_once, t, forwarddiff
            )
            @test once.f isa DiffEqBase.FunctionWrappersWrappers.FunctionWrappersWrapper
            @test fieldtype(typeof(once), :initialization_data) === Any
            @test typeof(twice) === typeof(once)
            @test twice.f === once.f
            @test twice.initialization_data === initdata
            @test twice.jac_prototype isa Matrix{Float64}

            for (promoted_f, promoted_p) in ((once, p_once), (twice, p_twice))
                resid = similar(u)
                promoted_f(resid, du, u, promoted_p, t)
                @test resid == [0.75]

                if forwarddiff === Val(true)
                    Dual = ForwardDiff.Dual{ForwardDiff.Tag{DiffEqBase.OrdinaryDiffEqTag, Float64}}
                    dual_u = [Dual(1.0, 2.0)]
                    dual_du = [Dual(0.25, 3.0)]
                    dual_resid = similar(dual_u)
                    promoted_f(dual_resid, dual_du, dual_u, promoted_p, t)
                    @test ForwardDiff.value(only(dual_resid)) == 0.75
                    @test ForwardDiff.partials(only(dual_resid))[1] == 4.0
                end
            end
        end
    end
end

# An algorithm that does not use ForwardDiff selects the single-signature wrapping path
# of `promote_f`, the only path that wraps an `SDEFunction`.
struct NonForwardDiffAlgorithm <: SciMLBase.AbstractSDEAlgorithm end

# The `promote_f` call of `get_concrete_problem`, without the `remake` that follows it.
# SciMLBase's `remake` can restore the narrowed types of a re-widened function, which
# would hide a non-idempotent `promote_f` from the problem-level checks.
function promote_again(prob, alg)
    f, _ = DiffEqBase._promote_f(
        prob, prob.f, Val(SciMLBase.specialization(prob.f)), prob.u0, prob.p,
        prob.tspan[1], Val(DiffEqBase._uses_forwarddiff(alg)),
        DiffEqBase._forwarddiff_chunksize(alg)
    )
    return f
end

@testset "concretizing a concretized problem is idempotent" begin
    p = DynamicP(0.5)
    # Without `jac`/`tgrad` no `@set` in `promote_f` touches the function, so this
    # covers the idempotency of the wrapping step on its own.
    plain = ODEProblem(
        ODEFunction{true, SciMLBase.AutoDespecialize}(dynamic_rhs!), [1.0], (0.0, 1.0), p
    )
    for alg in (nothing, NonForwardDiffAlgorithm())
        once = concretize(plain, alg)
        twice = concretize(once, alg)
        @test SciMLBase.specialization(twice.f) === SciMLBase.AutoDespecialize
        @test typeof(twice) === typeof(once)
        @test typeof(promote_again(once, alg)) === typeof(once.f)
    end

    sde_p = DynamicSDEParameters(0.5, 0.1)
    sde_f = SDEFunction{true, SciMLBase.AutoDespecialize}(
        dynamic_sde_drift!, dynamic_sde_noise!
    )
    sde_prob = SDEProblem(sde_f, [1.0], (0.0, 1.0), sde_p)
    once = concretize(sde_prob, NonForwardDiffAlgorithm())
    @test once.f.f isa DiffEqBase.FunctionWrappersWrappers.FunctionWrappersWrapper
    @test once.f.g isa DiffEqBase.FunctionWrappersWrappers.FunctionWrappersWrapper
    twice = concretize(once, NonForwardDiffAlgorithm())
    @test typeof(twice.f) === typeof(once.f)
    @test typeof(twice) === typeof(once)
    @test typeof(promote_again(once, NonForwardDiffAlgorithm())) === typeof(once.f)
    du = zeros(1)
    twice.f(du, [1.0], twice.p, 0.0)
    @test du == [-0.5]
    @test seen_sde_drift_parameter[] === DynamicSDEParameters

    # Function types without an `f` field go through the same guard.
    dynamical_f = DynamicalODEFunction{true, SciMLBase.AutoDespecialize}(
        (dv, v, x, p, t) -> (dv .= -p.rate .* x; nothing),
        (dx, v, x, p, t) -> (dx .= v; nothing)
    )
    dynamical = DynamicalODEProblem(dynamical_f, [0.0], [1.0], (0.0, 1.0), p)
    for alg in (nothing, NonForwardDiffAlgorithm())
        once = concretize(dynamical, alg)
        @test once.p isa SciMLBase.DespecializedParameters
        @test typeof(concretize(once, alg)) === typeof(once)
    end
end

growth_rhs!(du, u, p, t) = (du[1] = p.rate * u[1]; nothing)
growth_jac!(J, u, p, t) = (J[1, 1] = p.rate; nothing)
growth_tgrad!(dT, u, p, t) = (dT[1] = 0; nothing)

@testset "another function does not compile the concretization again" begin
    p = DynamicP(0.5)
    function problem(id, rhs!, jac, tgrad)
        f = ODEFunction{true, SciMLBase.AutoDespecialize}(
            rhs!; jac, tgrad, initialization_data = dynamic_initialization_data(id, p)
        )
        return ODEProblem(f, [1.0], (0.0, 1.0), p)
    end
    concretization = @which DiffEqBase.get_concrete_problem(nothing, true; alg = nothing)
    compiled() = count(!isnothing, Base.specializations(concretization))
    for alg in (nothing, NonForwardDiffAlgorithm())
        decay = concretize(problem(Val(1), dynamic_rhs!, dynamic_jac!, dynamic_tgrad!), alg)
        before = compiled()
        growth = concretize(problem(Val(2), growth_rhs!, growth_jac!, growth_tgrad!), alg)
        @test compiled() == before
        @test typeof(growth) === typeof(decay)
        du = zeros(1)
        growth.f(du, [1.0], growth.p, 0.0)
        @test du == [0.5]
    end
end

struct DynamicSubfunction{Field, ID} end

function (::DynamicSubfunction{Field})(out, v, u, p::DynamicP, t) where {Field}
    out[1] = Field === :vjp_p ? -u[1] * v[1] : -p.rate * v[1]
    return nothing
end

function (::DynamicSubfunction{Field})(W, u, p::DynamicP, dtgamma, t) where {Field}
    W[1, 1] = -p.rate - inv(dtgamma)
    return nothing
end

(::DynamicSubfunction{:paramjac})(J, u, p::DynamicP, t) = (J[1, 1] = -u[1]; nothing)
(::DynamicSubfunction{:analytic})(u0, p::DynamicP, t) = u0 .* exp(-p.rate * t)

@testset "another supplied subfunction reuses concretization" begin
    p = DynamicP(0.5)
    alg = NonForwardDiffAlgorithm()
    concretization = @which DiffEqBase.get_concrete_problem(nothing, true; alg = nothing)
    compiled() = count(!isnothing, Base.specializations(concretization))
    fields = (:jvp, :vjp, :vjp_p, :Wfact, :Wfact_t, :paramjac, :analytic)
    problem(field, id) = dynamic_problem(p; field => DynamicSubfunction{field, id}())
    for field in fields
        @testset "$field" begin
            first = concretize(problem(field, 1), alg)
            before = compiled()
            second = concretize(problem(field, 2), alg)
            @test typeof(first) === typeof(second)
            @test compiled() == before
        end
    end

    functions = NamedTuple{fields}(map(field -> DynamicSubfunction{field, 1}(), fields))
    prob = concretize(dynamic_problem(p; functions...), alg)
    f, u, wrapped_p = prob.f, prob.u0, prob.p
    @test wrapped_p isa SciMLBase.DespecializedParameters
    @test all(field -> SciMLBase.unwrapped_f(getproperty(f, field)) === functions[field], fields)
    @test f.analytic(u, wrapped_p, 2.0) == [exp(-1.0)]
    for (product, expected) in ((f.jvp, -1.5), (f.vjp, -1.5), (f.vjp_p, -3.0))
        out = zeros(1)
        @test (product(out, [3.0], u, wrapped_p, 0.0); out == [expected])
    end
    for factor! in (f.Wfact, f.Wfact_t)
        W = zeros(1, 1)
        @test (factor!(W, u, wrapped_p, 2.0, 0.0); W == [-1.0;;])
    end
    J = zeros(1, 1)
    @test (f.paramjac(J, u, wrapped_p, 0.0); J == [-1.0;;])
    @test typeof(concretize(prob, alg)) === typeof(prob)
    @test remake(prob; f = growth_rhs!).f.jvp === f.jvp
end

@testset "a call of a hidden function only boxes the time" begin
    # With `jac` given, `promote_f` does not wrap `f` for this algorithm.
    prob = concretize(dynamic_problem(DynamicP(0.5)), NonForwardDiffAlgorithm())
    call_bytes(f, du, u, p, t) = (f(du, u, p, t); @allocated f(du, u, p, t))
    @test call_bytes(prob.f, [0.0], prob.u0, prob.p, 0.0) <= 16
end

@testset "a new function in a concretized problem keeps the derivatives" begin
    for alg in (nothing, NonForwardDiffAlgorithm())
        decay = concretize(dynamic_problem(DynamicP(0.5)), alg)
        growth = concretize(remake(decay; f = growth_rhs!), alg)
        @test growth.f.jac === decay.f.jac
        @test growth.f.tgrad === decay.f.tgrad
        du = zeros(1)
        growth.f(du, [1.0], growth.p, 0.0)
        @test du == [0.5]
    end
end
