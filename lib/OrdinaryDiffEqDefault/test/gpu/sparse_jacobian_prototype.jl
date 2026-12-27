using OrdinaryDiffEqDefault, LinearAlgebra, SparseArrays, Test
using CUDA: CuArray, allowscalar

allowscalar(false)

@testset "Default solver with a CPU CSC Jacobian prototype" begin
    n = 501
    tf = 0.02
    decay!(du, u, p, t) = (@. du = -50 * u; nothing)
    jac!(J, u, p, t) = (fill!(nonzeros(J), -50); nothing)
    pattern = spdiagm(0 => ones(n))

    @testset "$storage, analytic Jacobian = $(jac !== nothing), implicit default = $(!isempty(args))" for (storage, slot) in
            ((CuArray, 6), (Vector, 5)), jac in (nothing, jac!), args in ((), (DefaultImplicitODEAlgorithm(),))
        f = ODEFunction(decay!; jac_prototype = copy(pattern), mass_matrix = 2I, jac)
        prob = ODEProblem(f, storage(ones(n)), (0.0, tf))
        sol = solve(prob, args...; reltol = 1.0e-6, abstol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == tf
        @test all(==(slot), sol.alg_choice)
        @test slot == 6 ? sol.stats.njacs == 0 : sol.stats.njacs > 0
        @test maximum(abs, Array(sol.u[end]) .- exp(-50 * tf / 2)) < 1.0e-6
    end

    @testset "Out-of-place selection" begin
        decay(u, p, t) = -50 .* u
        jac(u, p, t) = -50 * pattern
        f = ODEFunction(decay; jac_prototype = copy(pattern), mass_matrix = 2I, jac)
        prob = ODEProblem(f, CuArray(ones(n)), (0.0, tf))
        integrator = init(prob, DefaultImplicitODEAlgorithm(); dt = tf / 10)
        @test integrator.cache.current == 6
    end
end
