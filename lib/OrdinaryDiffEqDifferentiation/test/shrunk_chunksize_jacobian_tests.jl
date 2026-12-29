using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqRosenbrock, SciMLBase, ADTypes, Test
using LinearAlgebra: Diagonal
import OrdinaryDiffEqDifferentiation as ODD

const Dual = ODD.ForwardDiff.Dual
dual_width(::Type{<:Dual{T, V, N}}) where {T, V, N} = N

f!(du, u, p, t) = (du[1] = u[1] * u[2]; du[2] = -u[2]^2; nothing)
restricted!(du::Vector{Float64}, u::Vector{Float64}, p, t) = f!(du, u, p, t)
restricted!(du::Vector{Dual{T, Float64, 2}}, u::Vector{Dual{T, Float64, 2}}, p, t) where {T} = f!(du, u, p, t)
restricted!(du::Vector{Dual{T, Float64, 4}}, u::Vector{Dual{T, Float64, 4}}, p, t) where {T} = f!(du, u, p, t)

module RestrictedCallable
    import ..restricted!
    struct RHS end
    (f::RHS)(du, u, p, t) = restricted!(du, u, p, t)
end

# A chunk larger than the state must use the width of the state, as without the selector.
@testset "RHS with methods only for some Dual widths" begin
    for rhs! in (restricted!, RestrictedCallable.RHS())
        # An explicit time gradient avoids Dual width 1 in the RHS.
        f = ODEFunction{true, SciMLBase.FullSpecialize}(rhs!; tgrad = (g, u, p, t) -> (g .= 0; nothing))
        prob = ODEProblem(f, [1.0, 0.5], (0.0, 1.0))
        integ = init(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4)))
        c = integ.cache
        J = zeros(2, 2)
        ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
        @test J ≈ [0.5 1.0; 0.0 -1.0]
        sol = solve(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4)))
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ [1.5, 1 / 3] rtol = 1.0e-5
    end
end

# `juliac --trim` needs every call in `_jacobian!` to be statically dispatched.
function dynamic_calls(ci)
    return filter(ci.code) do st
        Meta.isexpr(st, :call) || return false
        callee = st.args[1]
        callee isa GlobalRef && (callee = getglobal(callee.mod, callee.name))
        if isdefined(Core, :BindingPartition) && callee isa Core.BindingPartition
            callee = Base.partition_restriction(callee)
        end
        return !(callee isa Core.Builtin || callee isa Core.IntrinsicFunction)
    end
end

@testset "Static dispatch with an explicit chunk" begin
    for chunk in (1, 4, 8, 16)
        prob = ODEProblem{true, SciMLBase.FullSpecialize}(f!, [1.0, 0.5], (0.0, 1.0))
        integ = init(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = chunk)))
        c = integ.cache
        args = (ODD.unwrap_alg(integ, true), integ, zeros(2, 2), c.uf, integ.u, c.du1, c.jac_config)
        ci, _ = only(code_typed(ODD._jacobian!, typeof.(args)))
        @test isempty(dynamic_calls(ci))
        # The selector is not inlined, so check the callee as well.
        alg, integ, J, uf, u, du, cfg = args
        sargs = (
            ODD.get_chunksize(alg), ODD.get_chunksize(cfg[1].config), integ, uf, du, J,
            AutoForwardDiff(chunksize = chunk), u, 1,
        )
        ci, _ = only(code_typed(ODD.shrunk_jacobian!, typeof.(sargs)))
        @test isempty(dynamic_calls(ci))
    end
end

# Resize through every width, shrinking and growing back, counting the real sweeps.
@testset "Jacobian, Dual width and nf for chunk = $chunk, default = $(chunk == 0)" for chunk in (0, 4, 8, 16)
    calls = Ref(0)
    widths = Int[]
    function square!(du, u, p, t)
        calls[] += 1
        eltype(u) <: Dual && push!(widths, dual_width(eltype(u)))
        du .= -u .^ 2
        return nothing
    end
    n0 = chunk == 0 ? 8 : chunk
    ad = chunk == 0 ? AutoForwardDiff() : AutoForwardDiff(chunksize = chunk)
    integ = init(ODEProblem(square!, ones(n0), (0.0, 1.0)), Rodas5P(autodiff = ad))
    for n in [collect(n0:-1:1); collect(2:(n0 + 1)); n0; 2]
        resize!(integ, n)
        integ.u .= collect(1:n) ./ n
        c = integ.cache
        J = zeros(n, n)
        calls[] = 0
        empty!(widths)
        nf = integ.stats.nf
        ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
        @test J ≈ Diagonal(-2 .* integ.u)
        chunk == 0 && continue
        width = n < chunk ? min(n, 12) : chunk
        @test all(==(width), widths)
        @test calls[] == cld(n, width)
        @test integ.stats.nf - nf == calls[]
    end
end

@testset "User colour vector" begin
    n = 14
    calls = Ref(0)
    rhs!(du, u, p, t) = (calls[] += 1; du .= -u .^ 2; nothing)
    f = ODEFunction(rhs!; colorvec = ones(Int, n))
    integ = init(ODEProblem(f, ones(n), (0.0, 1.0)), Rodas5P(autodiff = AutoForwardDiff(chunksize = 16)))
    c = integ.cache
    calls[] = 0
    nf = integ.stats.nf
    ODD.jacobian!(zeros(n, n), c.uf, integ.u, c.du1, integ, c.jac_config)
    @test calls[] == 2 # two sweeps at width 12
    @test integ.stats.nf - nf == 2
end
