using OrdinaryDiffEq, OrdinaryDiffEqCore
using OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqRosenbrock
function lorenz!(du, u, p, t)
    du[1] = 10.0(u[2] - u[1])
    du[2] = u[1] * (28.0 - u[3]) - u[2]
    du[3] = u[1] * u[2] - (8 / 3) * u[3]
    return
end
u0 = [1.0; 0.0; 0.0]
tspan = (0.0, 100.0)
prob = ODEProblem(lorenz!, u0, tspan)

out = zeros(3)

for alg in [
        Rosenbrock23(), Rodas4(), Rodas5P(), Tsit5(), DP5(),
        BS5(), OwrenZen3(), OwrenZen4(), OwrenZen5(),
        Vern6(), Vern7(), Vern8(), Vern9(), BS3(),
    ]
    @show alg
    sol = solve(prob, alg)
    @test_throws OrdinaryDiffEqCore.DerivativeOrderNotPossibleError sol(0.5, Val{10})
    @test_throws OrdinaryDiffEqCore.DerivativeOrderNotPossibleError sol(out, 0.5, Val{10})
end

sol = solve(prob, Rosenbrock23())
err = try
    sol(0.5, Val{10})
catch e
    e
end
@test sprint(showerror, err) == OrdinaryDiffEqCore.DERIVATIVE_ORDER_NOT_POSSIBLE_MESSAGE
