using ModelingToolkitBase, OrdinaryDiffEq, ForwardDiff, Test
using ModelingToolkitBase: t_nounits as t, D_nounits as D

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/4989
@testset "SymbolicTstops with ForwardDiff" begin
    @parameters k ts
    @variables x(t)
    @mtkcompile sys = System([D(x) ~ -k * x], t, [x], [k, ts]; tstops = [[ts]])
    prob = ODEProblem(sys, [x => 1.0, k => 0.5, ts => 1.0], (0.0, 2.0))

    f(ts_val) = solve(remake(prob; p = [ts => ts_val]), Tsit5())[x][end]
    g(ts_val) = solve(
        remake(prob; p = [ts => ts_val], tspan = (zero(ts_val), 2 + zero(ts_val))), Tsit5()
    )[x][end]
    @test ForwardDiff.derivative(f, 1.0) ≈ ForwardDiff.derivative(g, 1.0)

    h(k_val) = solve(remake(prob; p = [k => k_val]), Tsit5())[x][end]
    gk(k_val) = solve(
        remake(prob; p = [k => k_val], tspan = (zero(k_val), 2 + zero(k_val))), Tsit5()
    )[x][end]
    @test ForwardDiff.derivative(h, 0.5) ≈ ForwardDiff.derivative(gk, 0.5)
    @test ForwardDiff.derivative(h, 0.5) ≈ -2.0 * exp(-1.0) rtol = 1.0e-5

    sol_out = solve(remake(prob; p = [ts => ForwardDiff.Dual(3.0, 1.0)]), Tsit5())
    @test eltype(sol_out.t) === Float64
end
