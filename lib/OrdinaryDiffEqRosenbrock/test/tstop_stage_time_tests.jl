using OrdinaryDiffEqRosenbrock, LinearAlgebra, Test

# `-1 + (td - -1)` and `1 + (td - 1)` need not equal `td`. The stage that ends a step on
# a tstop has to be evaluated at the tstop itself, otherwise an algebraic equation that
# jumps there is solved on the wrong side of the jump (#5253).
function solve_across_jump(alg, iip, td, t0, tf, h; kw...)
    stage_times = Float64[]
    function f(u, p, t)
        t isa Float64 && push!(stage_times, t)  # skip the `Dual` of a time gradient
        return [0.0, u[2] - h(t)]
    end
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    fun = ODEFunction{iip}(iip ? f! : f; mass_matrix = Diagonal([1.0, 0.0]))
    prob = ODEProblem(fun, [0.0, h(t0)], (t0, tf))
    sol = solve(prob, alg; dt = abs(td - t0), tstops = [td], kw...)
    return sol, stage_times
end

# (td, t0, tf, h): the first three round below `td`, the last one above it.
cases = [
    (0.2, -1.0, 1.0, t -> t >= 0.2 ? 1.0 : 0.0),
    (0.2, 1.0, -1.0, t -> t >= 0.2 ? 1.0 : 0.0),
    (0.2, -1.0, 1.0, t -> t > 0.2 ? 1.0 : 0.0),
    (0.1, -1.0, 1.0, t -> t > 0.1 ? 1.0 : 0.0),
]

@testset "Stage times on a tstop: $(nameof(typeof(alg))), iip = $iip" for alg in [
            Rodas4(), Rodas5P(), Rodas6P(),
        ], iip in (false, true)
    for (td, t0, tf, h) in cases
        @test t0 + (td - t0) != td
        sol, stage_times = solve_across_jump(alg, iip, td, t0, tf, h; adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[findfirst(==(td), sol.t)][2] ≈ h(td) atol = 1.0e-12
        @test td in stage_times
        @test !any(t -> 0 < abs(t - td) < 1.0e-12, stage_times)
    end
end

# Rosenbrock23 advances the solution with its first two stages, so it does not impose the
# algebraic equation at the end of a step; only its stage times are checked.
@testset "Stage times on a tstop: Rosenbrock23, iip = $iip" for iip in (false, true)
    for (td, t0, tf, h) in cases
        sol, stage_times = solve_across_jump(Rosenbrock23(), iip, td, t0, tf, h; adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        @test td in stage_times
        @test !any(t -> 0 < abs(t - td) < 1.0e-12, stage_times)
    end
end

@testset "Adaptive solve across an algebraic jump, iip = $iip" for iip in (false, true)
    for alg in (Rodas5P(),)
        h(t) = t >= 0.2 ? 1.0 : 0.0
        sol, _ = solve_across_jump(alg, iip, 0.2, -1.0, 1.0, h)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[findfirst(==(0.2), sol.t)][2] ≈ 1.0 atol = 1.0e-12
    end
end
