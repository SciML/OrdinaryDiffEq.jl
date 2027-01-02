using OrdinaryDiffEq, JLArrays, LinearAlgebra, Test, ADTypes
using OrdinaryDiffEqSDIRK, OrdinaryDiffEqTsit5
using ComponentArrays, ForwardDiff
using DiffEqBase: DiffEqBase
using RecursiveArrayTools: ArrayPartition

# Skip if another test file in this session already defined these methods.
which(lu!, (JLMatrix{Float64}, RowMaximum)).module === LinearAlgebra &&
    include("jlarray_factorizations.jl")

@testset "GPU AutoDiff with JLArrays" begin
    # The matrix lives on the same device as `u`
    neg_ones(u) = fill!(similar(u, Float64, 3, 3), -1)
    f(u, p, t) = neg_ones(u) * u
    f!(du, u, p, t) = mul!(du, neg_ones(u), u)

    # Different initial states, so that a mixed-up problem gives a wrong answer
    u0 = [1.0; 0.0; 0.0]
    u02 = [0.0; 2.0; 0.0]
    tspan = (0.0f0, 100.0f0)
    prob = ODEProblem{false}(f, jl(u0), tspan)
    prob2 = ODEProblem(f!, jl(u02), tspan)

    @testset "$name, $(nameof(typeof(alg)))" for (name, prob_d, u0_cpu) in (
                ("out-of-place", prob, u0), ("in-place", prob2, u02),
            ), alg in (TRBDF2(), Rodas5P())
        sol_d = solve(prob_d, alg)
        sol_cpu = solve(remake(prob_d; u0 = u0_cpu), alg)
        @test sol_d.retcode == SciMLBase.ReturnCode.Success
        @test Array(sol_d.u[end]) ≈ sol_cpu.u[end]
    end
end

# Custom norm that supports only specific arrays. It is defined at top level since the closure of
# a recursive local function is not isbits, and hence not supported in GPU kernels.
jl_maxnorm(x::JLVector, t) = maximum(abs, x)
jl_maxnorm(x::ArrayPartition, t) = maximum(y -> jl_maxnorm(y, t), x.x)
jl_maxnorm(x::ComponentVector, t) = max(jl_maxnorm(x.x, t), jl_maxnorm(x.y, t))
jl_maxnorm(x::SubArray{<:Any, 1, <:JLVector}, t) = maximum(abs, x)
jl_maxnorm(x::Number, t) = abs(x)

# Step size control evaluates the norm on the values and partials of the duals, which must not
# index GPU arrays elementwise.
@testset "Dual states on JLArrays" begin
    dual(x, dx) = ForwardDiff.Dual{Nothing}(x, dx)
    # u' = -a * u, with the derivative with respect to `a` at `a = 1`
    a = dual(1.0, 1.0)
    f(u, p, t) = -p .* u
    f!(du, u, p, t) = (du .= .-p .* u; nothing)
    components(x::ForwardDiff.Dual) = (ForwardDiff.value(x), ForwardDiff.partials(x, 1))
    function components(x::Complex)
        (re, dre), (im, dim) = map(components, reim(x))
        return complex(re, im), complex(dre, dim)
    end

    cpu(x) = Array(ComponentArrays.getdata(x))
    cpu(x::ArrayPartition) = mapreduce(vec ∘ cpu, vcat, x.x)

    real_u0 = [dual(1.0, 0.0), dual(2.0, 0.0)]
    complex_u0 = [complex(dual(1.0, 0.0), dual(2.0, 0.0)), complex(dual(-1.0, 0.0), dual(0.5, 0.0))]
    @testset "$name, iip = $iip" for (name, u0) in (
                "real" => jl(real_u0),
                "complex" => jl(complex_u0),
                "real ComponentArray" => ComponentArray(jl(real_u0), Axis(x = 1, y = 2)),
                "complex ComponentArray" => ComponentArray(jl(complex_u0), Axis(x = 1, y = 2)),
                "real ArrayPartition" => ArrayPartition(jl(real_u0), jl(reshape(real_u0, 1, 2))),
                "complex ArrayPartition" => ArrayPartition(jl(complex_u0), jl(complex_u0)),
                "nested ArrayPartition" => ArrayPartition(
                    ComponentArray(jl(real_u0), Axis(x = 1, y = 2)), ArrayPartition(jl(real_u0)),
                ),
            ), iip in (true, false)

        prob = ODEProblem{iip}(iip ? f! : f, u0, (0.0, 1.0), a)
        values0 = first.(components.(cpu(u0)))
        # custom norms are called with a `JLVector` for every state or partition
        @testset "$norm" for norm in (DiffEqBase.ODE_DEFAULT_NORM, jl_maxnorm)
            sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10, internalnorm = norm)
            @test SciMLBase.successful_retcode(sol)
            u = components.(cpu(sol.u[end]))
            @test first.(u) ≈ exp(-1) .* values0 rtol = 1.0e-8
            @test last.(u) ≈ -exp(-1) .* values0 rtol = 1.0e-8
        end
    end
end
