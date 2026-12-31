using OrdinaryDiffEq, OrdinaryDiffEqCore, Test
using OrdinaryDiffEqBDF, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqSDIRK
function lorenz!(du, u, p, t)
    du[1] = 10.0(u[2] - u[1])
    du[2] = u[1] * (28.0 - u[3]) - u[2]
    du[3] = u[1] * u[2] - (8 / 3) * u[3]
    return
end
u0 = [1.0; 0.0; 0.0]
tspan = (0.0, 3.0)
condition(u, t, integrator) = t == 0.2
cache = zeros(3)
affect!(integrator) = cache .= get_du(integrator)
dusave = DiscreteCallback(condition, affect!)
affect2!(integrator) = get_du!(cache, integrator)
dusave_inplace = DiscreteCallback(condition, affect2!)

prob = ODEProblem(lorenz!, u0, tspan)
sol = solve(
    prob, Tsit5(), tstops = [0.2], callback = dusave, abstol = 1.0e-12, reltol = 1.0e-12
)
res = copy(cache)

for alg in [
        Vern6(), Vern7(), Vern8(), Vern9(), Rodas4(), Rodas4P(),
        Rodas5(), Rodas5P(), TRBDF2(), KenCarp4(), FBDF(), QNDF(),
        # A CompositeAlgorithm must report the derivative of whichever
        # sub-algorithm is currently active, not of the wrapper.
        AutoTsit5(Rosenbrock23()), AutoTsit5(Rodas5P()),
        AutoVern7(Rodas4()), AutoVern9(Rodas4()), AutoVern9(Rodas5P()),
    ]
    sol = solve(
        prob, alg, tstops = [0.2], callback = dusave, abstol = 1.0e-12, reltol = 1.0e-12
    )
    @test res ≈ cache rtol = 1.0e-5

    sol = solve(
        prob, alg, tstops = [0.2], callback = dusave_inplace,
        abstol = 1.0e-12, reltol = 1.0e-12
    )
    @test res ≈ cache rtol = 1.0e-5
end

@testset "Tsit5 get_du! into a view at a continuous event" begin
    function rhs!(du::Vector{Float64}, u, p, t)
        du[1] = t
        du[2] = 0
        return nothing
    end

    @testset "$specialize" for specialize in (SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize)
        storage = [1.0, NaN, NaN, 2.0]
        du = view(storage, 2:3)
        function affect!(integrator)
            get_du!(du, integrator)
            @test du ≈ [0.5, 0.0]
            @test (first(storage), last(storage)) == (1.0, 2.0)
            integrator.u[2] = du[1]
            return nothing
        end
        callback = ContinuousCallback((u, t, integrator) -> t - 0.5, affect!)
        f = ODEFunction{true, specialize}(rhs!)
        prob = ODEProblem(f, zeros(2), (0.0, 1.0))
        sol = solve(prob, Tsit5(); dt = 1.0, adaptive = false, callback)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end][2] ≈ 0.5
    end
end
