using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqRosenbrock, SciMLBase, ADTypes, Test
using LinearAlgebra: Diagonal, I
import OrdinaryDiffEqDifferentiation as ODD

const Dual = ODD.ForwardDiff.Dual
dual_width(::Type{<:Dual{T, V, N}}) where {T, V, N} = N

const WIDTHS = Int[]
function body!(du, u)
    eltype(u) <: Dual && push!(WIDTHS, dual_width(eltype(u)))
    du .= -u .^ 2
    return nothing
end

# RHS methods only for Float64 and the listed Dual widths: any other width is a MethodError.
for (name, widths) in ((:restricted2!, (2, 4)), (:restricted13!, (13, 14)))
    @eval $name(du::Vector{Float64}, u::Vector{Float64}, p, t) = body!(du, u)
    for N in widths
        @eval $name(du::Vector{Dual{T, Float64, $N}}, u::Vector{Dual{T, Float64, $N}}, p, t) where {T} = body!(du, u)
    end
end
struct Callable{F}
    f::F
end
(c::Callable)(du, u, p, t) = c.f(du, u, p, t)

@testset "RHS with methods only for some Dual widths" begin
    for (rhs, n, chunk, width) in ((restricted2!, 2, 4, 2), (restricted13!, 13, 14, 13))
        for g in (rhs, Callable(rhs))
            f = ODEFunction{true, SciMLBase.FullSpecialize}(g; tgrad = (g, u, p, t) -> (g .= 0; nothing))
            prob = ODEProblem(f, ones(n), (0.0, 1.0))
            alg = Rodas5P(autodiff = AutoForwardDiff(chunksize = chunk))
            integ = init(prob, alg)
            c = integ.cache
            J = zeros(n, n)
            empty!(WIDTHS)
            nf = integ.stats.nf
            ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
            @test J ≈ -2I
            @test WIDTHS == [width]
            @test integ.stats.nf - nf == 1
            sol = solve(prob, alg)
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] ≈ fill(0.5, n) rtol = 1.0e-5
        end
    end
end

# `juliac --trim` needs every call to be statically dispatched.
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

@testset "Static dispatch with an explicit chunk of at most 12" begin
    for chunk in (1, 4, 8, 12)
        prob = ODEProblem{true, SciMLBase.FullSpecialize}(restricted2!, [1.0, 0.5], (0.0, 1.0))
        integ = init(prob, Rodas5P(autodiff = AutoForwardDiff(chunksize = chunk)))
        c = integ.cache
        args = (ODD.unwrap_alg(integ, true), integ, zeros(2, 2), c.uf, integ.u, c.du1, c.jac_config)
        ci, _ = only(code_typed(ODD._jacobian!, typeof.(args)))
        @test isempty(dynamic_calls(ci))
        # The callees are not inlined, so check each of them as well.
        alg, integ, J, uf, u, du, cfg = args
        backend = AutoForwardDiff(chunksize = chunk)
        rest = (uf, du, J, backend, u, 1)
        callees = (
            ODD.shrunk_jacobian! => (ODD.get_chunksize(alg), ODD.get_chunksize(cfg[1].config), rest...),
            ODD.selected_width_jacobian! => (rest..., Val(chunk)),
            ODD.width_jacobian! => (rest..., Val(max(chunk - 1, 1))),
        )
        for (callee, cargs) in callees
            ci, _ = only(code_typed(callee, typeof.(cargs)))
            @test isempty(dynamic_calls(ci))
        end
    end
end

# Resize through every width, shrinking and growing back.
@testset "Jacobian, Dual width and nf, chunk = $chunk" for chunk in (0, 4, 8, 16)
    calls = Ref(0)
    function square!(du, u, p, t)
        calls[] += 1
        return body!(du, u)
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
        empty!(WIDTHS)
        nf = integ.stats.nf
        ODD.jacobian!(J, c.uf, integ.u, c.du1, integ, c.jac_config)
        @test J ≈ Diagonal(-2 .* integ.u)
        chunk == 0 && continue
        @test all(==(min(n, chunk)), WIDTHS)
        @test calls[] == cld(n, chunk)
        @test integ.stats.nf - nf == calls[]
    end
end

@testset "User colour vector" begin
    n = 6
    calls = Ref(0)
    rhs!(du, u, p, t) = (calls[] += 1; body!(du, u))
    f = ODEFunction(rhs!; colorvec = repeat([1, 2], 3))
    integ = init(ODEProblem(f, ones(n), (0.0, 1.0)), Rodas5P(autodiff = AutoForwardDiff(chunksize = 8)))
    c = integ.cache
    calls[] = 0
    nf = integ.stats.nf
    ODD.jacobian!(zeros(n, n), c.uf, integ.u, c.du1, integ, c.jac_config)
    @test calls[] == 1
    @test integ.stats.nf - nf == 1
end
