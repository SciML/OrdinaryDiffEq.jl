using LinearAlgebra: I, issuccess, ldiv!, lu!
using OrdinaryDiffEqCore: OrdinaryDiffEqCore
using OrdinaryDiffEqRosenbrock: ODEFunction, ODEProblem, ReturnCode, Rodas5P, solve
using Test

struct MinimumCoreBatchLU end

function (::MinimumCoreBatchLU)(::Val{:init}, W)
    n = size(W, 1)
    return [lu!(Matrix{eltype(W)}(I, n, n)) for _ in axes(W, 3)]
end

function (::MinimumCoreBatchLU)(::Val{:factor}, factors, W, active, failed)
    for i in eachindex(active)
        if active[i]
            factors[i] = lu!(W[:, :, i]; check = false)
            failed[i] = !issuccess(factors[i])
        end
    end
    return nothing
end

function (::MinimumCoreBatchLU)(::Val{:solve}, factors, dest, W, rhs, active, failed)
    for i in eachindex(active)
        x = @view dest[:, i]
        if active[i] && !failed[i]
            ldiv!(x, factors[i], @view(rhs[:, i]))
        else
            fill!(x, zero(eltype(x)))
        end
    end
    return nothing
end

function unit_rhs!(du, u, p, t)
    fill!(du, 1)
    return nothing
end

zero_derivative!(dest, u, p, t) = fill!(dest, 0)

@testset "Rodas5P with minimum Core" begin
    @test pkgversion(OrdinaryDiffEqCore) == VersionNumber(only(ARGS))

    scalar = solve(ODEProblem(unit_rhs!, [0.0], (0.0, 1.0)), Rodas5P())
    @test scalar.retcode == ReturnCode.Success
    @test last(scalar.u) ≈ [1.0]

    t0, tf = [0.0, 1.0], [1.0, 0.0]
    rhs = ODEFunction(unit_rhs!; jac = zero_derivative!, tgrad = zero_derivative!)
    batch = solve(
        ODEProblem(rhs, zeros(1, 2), (t0, tf)), Rodas5P(; linsolve = MinimumCoreBatchLU()); dt = 0.25
    )
    @test batch.retcode == ReturnCode.Success
    @test last(batch.t) == tf
    @test last(batch.u) ≈ [1.0 -1.0]
end
