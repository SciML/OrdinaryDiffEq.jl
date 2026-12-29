using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqRosenbrock, SciMLBase, ADTypes, Test
using LinearAlgebra: Diagonal
import OrdinaryDiffEqDifferentiation as ODD

# The configured chunk (4) is larger than the state (2).
f!(du, u, p, t) = (du[1] = u[1] * u[2]; du[2] = -u[2]^2; nothing)
prob = ODEProblem{true, SciMLBase.FullSpecialize}(f!, [1.0, 0.5], (0.0, 1.0))
integ = init(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4)))
c = integ.cache

J = zeros(2, 2)
ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
@test J ≈ [0.5 1.0; 0.0 -1.0]

# `juliac --trim` needs the ordinary call and every branch of the width selector
# to be statically dispatched, including widths other than the current length.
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

args = (ODD.unwrap_alg(integ, true), integ, J, c.uf, integ.u, c.du1, c.jac_config)
ci, _ = only(code_typed(ODD._jacobian!, typeof.(args)))
@test isempty(dynamic_calls(ci))

@testset "Static width selection" begin
    for chunk in (1, 8)
        other = init(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = chunk)))
        cache = other.cache
        args = (ODD.unwrap_alg(other, true), other, J, cache.uf, other.u, cache.du1, cache.jac_config)
        ci, _ = only(code_typed(ODD._jacobian!, typeof.(args)))
        @test isempty(dynamic_calls(ci))
    end
    for high in 1:4, low in 1:high
        args = (c.uf, c.du1, J, AutoForwardDiff(chunksize = 4), integ.u, integ.iter, Val(low), Val(high))
        ci, _ = only(code_typed(ODD.resized_jacobian!, typeof.(args)))
        @test isempty(dynamic_calls(ci))
    end
end

const Dual = ODD.ForwardDiff.Dual
dual_width(::Type{<:Dual{T, V, N}}) where {T, V, N} = N
restricted!(du::Vector{Float64}, u::Vector{Float64}, p, t) = f!(du, u, p, t)
restricted!(du::Vector{Dual{T, Float64, 2}}, u::Vector{Dual{T, Float64, 2}}, p, t) where {T} = f!(du, u, p, t)
restricted!(du::Vector{Dual{T, Float64, 4}}, u::Vector{Dual{T, Float64, 4}}, p, t) where {T} = f!(du, u, p, t)

module RestrictedCallable
    import ..restricted!
    struct RHS end
    (f::RHS)(du, u, p, t) = restricted!(du, u, p, t)
end

@testset "Width-specialized RHS" begin
    for rhs! in (restricted!, RestrictedCallable.RHS())
        tgrad!(g, u, p, t) = (g .= 0; nothing)
        f = ODEFunction{true, SciMLBase.FullSpecialize}(rhs!; tgrad = tgrad!)
        integ = init(ODEProblem(f, [1.0, 0.5], (0.0, 1.0)), Rodas5P(autodiff = AutoForwardDiff(chunksize = 4)))
        c = integ.cache
        J = zeros(2, 2)
        ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
        @test J ≈ [0.5 1.0; 0.0 -1.0]
        sol = solve!(integ)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ [1.5, 1 / 3] rtol = 1.0e-5
    end
end

@testset "One sweep with shrinking and growing states" begin
    for chunk in (4, 8)
        calls = Ref(0)
        widths = Int[]
        function square!(du, u, p, t)
            calls[] += 1
            eltype(u) <: Dual && push!(widths, dual_width(eltype(u)))
            du .= -u .^ 2
            return nothing
        end
        integ = init(ODEProblem(square!, ones(chunk), (0.0, 1.0)), Rodas5P(autodiff = AutoForwardDiff(chunksize = chunk)))
        # Exercise every width, including non-powers of two, and return to the
        # original preparation after both shrinking and growing beyond its width.
        for n in [collect(chunk:-1:1); collect(2:(chunk + 1)); chunk; 2]
            resize!(integ, n)
            integ.u .= collect(1:n) ./ n
            c = integ.cache
            J = zeros(n, n)
            before = calls[]
            empty!(widths)
            nf = integ.stats.nf
            ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
            @test J ≈ Diagonal(-2 .* integ.u)
            @test calls[] - before == cld(n, chunk)
            @test all(==(min(n, chunk)), widths)
            @test integ.stats.nf - nf == calls[] - before
        end
    end
end

@testset "RHS counts with an oversized chunk" begin
    for n in (2, 4)
        calls = Ref(0)
        jacobian_calls = Ref(0)
        function counted!(du, u, p, t)
            calls[] += 1
            jacobian_calls[] += eltype(u) <: Dual
            du .= -u .^ 2
            return nothing
        end
        prob = ODEProblem(counted!, ones(n), (0.0, 1.0))
        cb = DiscreteCallback(
            (u, t, integrator) -> t == 0.5 && length(u) == 4,
            integrator -> deleteat!(integrator, 3:4)
        )
        sol = solve(
            prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = 4));
            callback = cb, tstops = [0.5]
        )
        @test SciMLBase.successful_retcode(sol)
        @test length(sol.u[end]) == 2
        @test sol.stats.nf == calls[]
        @test jacobian_calls[] == sol.stats.njacs
    end
end
