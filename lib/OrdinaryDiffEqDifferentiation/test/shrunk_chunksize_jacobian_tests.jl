using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqRosenbrock, SciMLBase, ADTypes, Test
using LinearSolve: LUFactorization
import OrdinaryDiffEqDifferentiation as ODD

# Whenever the state is shorter than the chunk size of the cached ForwardDiff config
# (from `init` on, e.g. `AutoForwardDiff(chunksize = 4)` with 2 states, or after a
# `deleteat!`), `_jacobian!` differentiates every Jacobian with a temporary chunk-1
# backend, at `length(u)` right-hand-side calls per Jacobian. That backend and its
# preparation must be concretely typed, so that `_jacobian!` stays statically
# dispatched (needed for `juliac --trim`).

function callee_value(callee)
    callee isa GlobalRef && return getglobal(callee.mod, callee.name)
    # From Julia 1.14 the optimizer resolves global reads to binding partitions.
    if isdefined(Core, :BindingPartition) && callee isa Core.BindingPartition
        return Base.partition_restriction(callee)
    end
    return callee
end

function dynamic_calls(ci)
    return filter(ci.code) do st
        Meta.isexpr(st, :call) || return false
        return !(callee_value(st.args[1]) isa Core.Builtin)
    end
end

# Signatures of the statically resolved calls to `f` in `ci`.
function invoked_signatures(ci, f)
    sigs = []
    for st in ci.code
        Meta.isexpr(st, :invoke) || continue
        mi = st.args[1]
        mi isa Core.CodeInstance && (mi = mi.def)
        mi.specTypes.parameters[1] === typeof(f) && push!(sigs, mi.specTypes)
    end
    return sigs
end

@testset "_jacobian! has no dynamic calls (FullSpecialize)" begin
    f!(du, u, p, t) = (du .= -u .+ cos(t); nothing)
    prob = ODEProblem{true, SciMLBase.FullSpecialize}(f!, [0.0], (0.0, 1.0))
    alg = Rodas5P(autodiff = AutoForwardDiff(chunksize = 1), linsolve = LUFactorization())
    integ = init(prob, alg)
    c = integ.cache
    args = (ODD.unwrap_alg(integ, true), integ, c.J, c.uf, integ.u, c.du1, c.jac_config)
    ci, _ = only(code_typed(ODD._jacobian!, typeof.(args); optimize = true))
    @test isempty(dynamic_calls(ci))
    # Both the ordinary and the smaller-chunk `evaluate_jacobian!` calls are resolved
    # statically, with a concrete preparation (5th signature parameter).
    sigs = invoked_signatures(ci, ODD.evaluate_jacobian!)
    @test length(sigs) == 2
    @test all(Base.isdispatchtuple, sigs)
    @test all(sig -> isconcretetype(sig.parameters[5]), sigs)
end

# Chunk size of the cached ForwardDiff config.
chunk_of(c) = ODD._unwrap_val(ODD.get_chunksize(c.jac_config[1].config))

function coupled!(du, u, p, t)
    n = length(u)
    for i in 1:n
        du[i] = -u[i]^2 + u[i] * u[mod1(i + 1, n)]
    end
    return nothing
end

@testset "Jacobian with a chunk larger than the state from the start" begin
    prob = ODEProblem(coupled!, [1.0, 0.5], (0.0, 1.0))
    integ = init(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4)))
    c = integ.cache
    @test chunk_of(c) == 4
    step!(integ)
    u1, u2 = integ.u
    J = zeros(2, 2)
    ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
    @test J ≈ [(u2 - 2u1) u1; u2 (u1 - 2u2)]
    @test SciMLBase.successful_retcode(solve!(integ))
end

@testset "Jacobian after shrinking below the chunk size" begin
    # 4 -> 1: a single state left.
    square!(du, u, p, t) = (du .= -u .^ 2; nothing)
    prob = ODEProblem(square!, ones(4), (0.0, 1.0))
    integ = init(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4)))
    step!(integ)
    deleteat!(integ, 2:4)
    c = integ.cache
    @test length(integ.u) == 1
    @test chunk_of(c) == 4
    J = zeros(1, 1)
    ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
    @test J ≈ [-2 * integ.u[1];;]

    # 4 -> 2 with a coupled right-hand side, so chunk 1 needs several sweeps.
    prob = ODEProblem(coupled!, [1.0, 0.5, 0.25, 0.125], (0.0, 1.0))
    integ = init(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4)))
    step!(integ)
    deleteat!(integ, 3:4)
    c = integ.cache
    @test length(integ.u) == 2
    @test chunk_of(c) == 4
    u1, u2 = integ.u
    J = zeros(2, 2)
    ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
    @test J ≈ [(u2 - 2u1) u1; u2 (u1 - 2u2)]

    # The shrunk integrator still solves to the end.
    sol = solve!(integ)
    @test SciMLBase.successful_retcode(sol)
end
