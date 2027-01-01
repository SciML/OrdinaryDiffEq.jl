using OrdinaryDiffEqDifferentiation, OrdinaryDiffEqBDF, ADTypes, LinearSolve,
    SparseArrays, Test
using OrdinaryDiffEqDifferentiation: _default_matrixfree_W, build_J_W, build_jac_config,
    build_uf, JVPCache
using SciMLBase: ODEFunction
using SciMLOperators: WOperator

decay!(du, u, p, t) = (@. du = -50.0 * u; nothing)
decay_jac!(J, u, p, t) = (fill!(J, 0.0); nothing)

@testset "Default matrix-free W above size threshold" begin
    alg_default = FBDF(; autodiff = AutoFiniteDiff())
    f_plain = ODEFunction(decay!)
    f_sparse = ODEFunction(decay!; jac_prototype = spdiagm(0 => ones(501)))
    f_jac = ODEFunction(decay!; jac = decay_jac!)

    @test _default_matrixfree_W(alg_default, f_plain, ones(501))
    @test !_default_matrixfree_W(alg_default, f_plain, ones(100))
    @test !_default_matrixfree_W(alg_default, f_sparse, ones(501))
    @test !_default_matrixfree_W(alg_default, f_jac, ones(501))
    @test !_default_matrixfree_W(
        FBDF(; autodiff = AutoFiniteDiff(), concrete_jac = true), f_plain, ones(501)
    )
    @test !_default_matrixfree_W(
        FBDF(; autodiff = AutoFiniteDiff(), linsolve = LUFactorization()), f_plain, ones(501)
    )

    u = ones(501)
    du1 = zero(u)
    uf = build_uf(alg_default, f_plain, 0.0, nothing, Val(true))
    jc = build_jac_config(alg_default, f_plain, uf, du1, copy(u), u, copy(u), copy(u))
    @test jc === (nothing, nothing)
    J, W = build_J_W(alg_default, u, copy(u), nothing, 0.0, 0.01, f_plain, jc, Float64, Val(true))
    @test J isa JVPCache
    @test W isa WOperator

    u_small = ones(100)
    du_small = zero(u_small)
    uf_small = build_uf(alg_default, f_plain, 0.0, nothing, Val(true))
    jc_small = build_jac_config(
        alg_default, f_plain, uf_small, du_small, copy(u_small), u_small, copy(u_small), copy(u_small)
    )
    @test jc_small !== (nothing, nothing)
    J_small, W_small = build_J_W(
        alg_default, u_small, copy(u_small), nothing, 0.0, 0.01, f_plain, jc_small, Float64, Val(true)
    )
    @test J_small isa Matrix
    @test W_small isa Matrix
end
