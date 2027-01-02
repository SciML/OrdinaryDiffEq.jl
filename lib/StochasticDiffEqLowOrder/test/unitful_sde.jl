using DiffEqNoiseProcess: NoiseFunction
using SciMLBase: SDEProblem, solve, successful_retcode
using StochasticDiffEqLowOrder: EM
using Test, Unitful

@testset "EM with unitful time and prescribed noise" begin
    time_unit = 1.0u"ns"
    f(u, p, t) = zero(u) / time_unit
    g(u, p, t) = 0.5u / sqrt(time_unit)
    noise = NoiseFunction(0.0u"ns", (u, p, t) -> t / sqrt(time_unit))
    prob = SDEProblem(f, g, 1.0u"m", (0.0u"ns", time_unit); noise)
    sol = solve(prob, EM(); dt = time_unit / 2)
    @test successful_retcode(sol)
    @test sol.t[end] == time_unit
    @test sol.u[end] == 1.5625u"m"
end
