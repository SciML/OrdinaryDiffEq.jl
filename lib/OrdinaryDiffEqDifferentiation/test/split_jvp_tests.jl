using OrdinaryDiffEqDifferentiation: build_J_W
using OrdinaryDiffEqSDIRK: KenCarp4
using LinearSolve: KrylovJL_GMRES
using SciMLOperators: update_coefficients!
using SciMLBase: SplitFunction, SplitODEProblem, init, resize!, solve, successful_retcode
using LinearAlgebra: Diagonal, mul!
using Test

@testset "build_J_W uses implicit RHS for split JVPCache and preserves mass matrix" begin
    u0 = [1.0, 2.0]
    f1!(du, u, p, t) = (du .= -4 .* u; nothing)
    f2!(du, u, p, t) = (du .= 4 .* u; nothing)
    M = Diagonal([0.25, 0.5])
    f = SplitFunction{true}(f1!, f2!; mass_matrix = M)
    dtgamma = 0.1
    v = [3.0, -2.0]
    y = similar(v)
    expected = -4 .* v .- (M * v) ./ dtgamma

    _, W_mf = build_J_W(
        KenCarp4(; linsolve = KrylovJL_GMRES()),
        copy(u0), copy(u0), nothing, 0.0, dtgamma, f, nothing, Float64, Val(true)
    )
    @test W_mf.J.f === f.f1
    @test W_mf.jacvec.f === f.f1
    @test W_mf.mass_matrix === M
    update_coefficients!(W_mf, u0, nothing, 0.0; gamma = dtgamma)
    mul!(y, W_mf, v)
    @test y ≈ expected

    _, W_cj = build_J_W(
        KenCarp4(; linsolve = KrylovJL_GMRES(), concrete_jac = true),
        copy(u0), copy(u0), nothing, 0.0, dtgamma, f, nothing, Float64, Val(true)
    )
    @test W_cj.jacvec.f === f.f1
    @test W_cj.mass_matrix === M
    update_coefficients!(W_cj, u0, nothing, 0.0; gamma = dtgamma)
    mul!(y, W_cj, v)
    @test y ≈ expected
end

@testset "Matrix-free GMRES split solve and resize! preserve implicit RHS and mass matrix" begin
    u0 = [1.0, 2.0]
    cancel_f1!(du, u, p, t) = (du .= 1 .- 100 .* (u .- u0 .- t); nothing)
    cancel_f2!(du, u, p, t) = (du .= 100 .* (u .- u0 .- t); nothing)
    prob = SplitODEProblem(cancel_f1!, cancel_f2!, copy(u0), (0.0, 0.2))
    alg = KenCarp4(; linsolve = KrylovJL_GMRES())
    sol = solve(
        prob, alg;
        adaptive = false, dt = 0.1, maxiters = 15, reltol = 1.0e-8, abstol = 1.0e-10
    )
    @test successful_retcode(sol)
    @test sol.u[end] ≈ [1.2, 2.2] atol = 1.0e-8

    resize_f1!(du, u, p, t) = (du .= -4 .* u; nothing)
    resize_f2!(du, u, p, t) = (du .= .-u; nothing)
    resize_prob = SplitODEProblem(resize_f1!, resize_f2!, copy(u0), (0.0, 0.2))
    integ = init(resize_prob, alg; adaptive = false, dt = 0.1)
    resize!(integ, 3)
    W = integ.cache.nlsolver.cache.W
    @test W.J.f === resize_prob.f.f1
    @test W.jacvec.f === resize_prob.f.f1
    @test W.mass_matrix === resize_prob.f.mass_matrix
end
