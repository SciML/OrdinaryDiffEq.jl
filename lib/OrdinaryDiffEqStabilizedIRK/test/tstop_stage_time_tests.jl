using OrdinaryDiffEqStabilizedIRK, SciMLBase, Test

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
            IRKC(),
        ], iip in (false, true)
    for (td, t0, tf) in cases
        @test t0 + (td - t0) != td
        sol, times = own_stage_times(alg, iip, td, t0, tf)
        @test SciMLBase.successful_retcode(sol)
        @test td in times
        @test !any(t -> 0 < abs(t - td) < 1.0e-12, times)
    end
end

# The last stage of IRKC is solved at the end of the step. Its node comes out of a floating
# point recurrence, and the nonlinear solver only takes the tstop for a node of exactly one.
@testset "IRKC end node, iip = $iip" for iip in (false, true)
    f(u, p, t) = -u ./ 4
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    prob = SplitODEProblem{iip}(iip ? f! : f, iip ? f! : f, [1.0], (-1.0, 1.0))
    for dt in (0.1, 0.5, 1.2, 2.0)
        integrator = init(prob, IRKC(); dt, adaptive = false)
        step!(integrator)
        @test integrator.cache.nlsolver.c == 1
    end
end
