using OrdinaryDiffEqStabilizedIRK
using OrdinaryDiffEqCore
using SciMLBase: FullSpecialize, SplitFunction, ODEFunction
using AllocCheck
import ArrayInterface
using LinearAlgebra
using LinearSolve: KrylovJL_GMRES
using GPUArraysCore: allowscalar
using JLArrays: JLArray
using Test

mutable struct TrackedMassMatrix{T, A <: AbstractMatrix{T}} <: AbstractMatrix{T}
    device::A
    host_copies::Int
end

Base.size(A::TrackedMassMatrix) = size(A.device)
Base.getindex(A::TrackedMassMatrix, i::Int, j::Int) = A.device[i, j]
Base.all(f::Function, A::TrackedMassMatrix; kwargs...) = all(f, A.device; kwargs...)
Base.:-(A::TrackedMassMatrix) = -A.device
LinearAlgebra.isdiag(A::TrackedMassMatrix) = isdiag(A.device)
LinearAlgebra.diag(A::TrackedMassMatrix) = diag(A.device)
LinearAlgebra.mul!(y::AbstractVector, A::TrackedMassMatrix, x::AbstractVector) =
    mul!(y, A.device, x)
ArrayInterface.fast_scalar_indexing(::Type{<:TrackedMassMatrix}) = false

function Base.Matrix(A::TrackedMassMatrix)
    A.host_copies += 1
    return Matrix(A.device)
end

@testset "IRKC with a dense device-backed identity mass matrix" begin
    allowscalar(false)
    n = 32
    mass_matrix = TrackedMassMatrix(JLArray(Matrix{Float64}(I, n, n)), 0)
    f1!(du, u, p, t) = (du .= -2 .* u; nothing)
    f2!(du, u, p, t) = (fill!(du, 0); nothing)
    f = SplitFunction(f1!, f2!; mass_matrix)
    prob = SplitODEProblem(f, JLArray(ones(n)), (0.0, 0.03))
    alg = IRKC(
        linsolve = KrylovJL_GMRES(), concrete_jac = false,
        eigen_est = integrator -> (integrator.eigen_est = 1.0)
    )
    integrator = init(prob, alg; dt = 0.01, save_everystep = false)
    tracked_mass_matrix = integrator.f.mass_matrix
    copies_after_init = tracked_mass_matrix.host_copies
    sol = solve!(integrator)
    @test tracked_mass_matrix.host_copies == copies_after_init
    @test SciMLBase.successful_retcode(sol)
    @test maximum(abs, sol.u[end] .- exp(-0.06)) < 1.0e-5
end

@testset "StabilizedIRK Allocation Tests" begin
    A = [-10.0 0.5; 0.0 -2.0]
    function f1!(du, u, p, t)
        mul!(du, A, u)
    end
    function f2!(du, u, p, t)
        du[1] = 0.0
        du[2] = 0.0
    end

    ff = SplitFunction{true}(
        ODEFunction{true, FullSpecialize}(f1!),
        ODEFunction{true, FullSpecialize}(f2!)
    )
    prob = SplitODEProblem(ff, [1.0, 1.0], (0.0, 1.0))

    @testset "IRKC perform_step! Static Analysis" begin
        integrator = init(
            prob, IRKC(), dt = 0.1, save_everystep = false,
            abstol = 1.0e-6, reltol = 1.0e-6
        )
        step!(integrator)

        cache = integrator.cache
        allocs = check_allocs(
            OrdinaryDiffEqCore.perform_step!,
            (typeof(integrator), typeof(cache))
        )

        @test length(allocs) == 0 broken = true

        if length(allocs) > 0
            println(
                "AllocCheck found $(length(allocs)) allocation sites in IRKC perform_step!"
            )
        else
            println("IRKC perform_step! appears allocation-free with AllocCheck")
        end
    end
end
