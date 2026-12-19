using OrdinaryDiffEqMultirateImplicit, SciMLBase, Test

# `t0 + (td - t0)` need not equal `td`. A step that lands on the tstop `td` has to evaluate
# its end at `td` itself, otherwise `f` is taken from the wrong side of a jump there.
# The first two cases round below `td`, the last one above it.
cases = [(0.2, -1.0, 1.0), (0.2, 1.0, -1.0), (0.1, -1.0, 1.0)]

# The shared nonlinear solver computes its own stage times in OrdinaryDiffEqNonlinearSolve.
# Only the evaluations made by this package are recorded here.
function from_nonlinear_solver()
    return any(fr -> occursin("OrdinaryDiffEqNonlinearSolve", String(fr.file)), stacktrace())
end

# Fixed steps onto `td`; returns the times at which the two parts of `f` were evaluated.
function own_stage_times(alg, iip, td, t0, tf)
    times = Float64[]
    function f(u, p, t)
        t isa Float64 && !from_nonlinear_solver() && push!(times, t)
        return -u ./ 4
    end
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    prob = SplitODEProblem{iip}(iip ? f! : f, iip ? f! : f, [1.0], (t0, tf))
    sol = solve(prob, alg; dt = abs(td - t0), tstops = [td], adaptive = false)
    return sol, times
end

@testset "Stage times on a tstop: $(nameof(typeof(alg))), iip = $iip" for alg in [
            MREIL(m = 4), MRIGARKIRK21a(m = 4), MRIGARKESDIRK34a(m = 4),
            MRIGARKESDIRK46a(m = 4),
        ], iip in (false, true)
    for (td, t0, tf) in cases
        @test t0 + (td - t0) != td
        sol, times = own_stage_times(alg, iip, td, t0, tf)
        @test SciMLBase.successful_retcode(sol)
        @test td in times
        @test !any(t -> 0 < abs(t - td) < 1.0e-12, times)
    end
end
