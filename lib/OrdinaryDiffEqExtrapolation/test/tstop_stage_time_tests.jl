using OrdinaryDiffEqExtrapolation, SciMLBase, Test

# `t0 + (td - t0)` need not equal `td`. A step that lands on the tstop `td` has to evaluate
# its end at `td` itself, otherwise `f` is taken from the wrong side of a jump there.
# The first two cases round below `td`, the last one above it.
cases = [(0.2, -1.0, 1.0), (0.2, 1.0, -1.0), (0.1, -1.0, 1.0)]

# These methods do not use the shared nonlinear solver, so every evaluation is their own.
function stage_times(alg, iip, td, t0, tf; kw...)
    times = Float64[]
    function f(u, p, t)
        t isa Float64 && push!(times, t)
        return -u ./ 4
    end
    f!(du, u, p, t) = (du .= f(u, p, t); nothing)
    prob = ODEProblem{iip}(iip ? f! : f, [1.0], (t0, tf))
    sol = solve(prob, alg; dt = abs(td - t0), tstops = [td], kw...)
    return sol, times
end

@testset "Stage times on a tstop: $(nameof(Alg)), threading = $threading, iip = $iip" for Alg in [
            ImplicitEulerExtrapolation, ImplicitDeuflhardExtrapolation,
            ImplicitHairerWannerExtrapolation, ImplicitEulerBarycentricExtrapolation,
        ], threading in (false, true), iip in (false, true)
    for (td, t0, tf) in cases, adaptive in (false, true)
        @test t0 + (td - t0) != td
        sol, times = stage_times(Alg(; threading), iip, td, t0, tf; adaptive)
        @test SciMLBase.successful_retcode(sol)
        @test td in times
        @test !any(t -> 0 < abs(t - td) < 1.0e-12, times)
    end
end
