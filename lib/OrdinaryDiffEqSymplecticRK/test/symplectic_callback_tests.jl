using Test
using OrdinaryDiffEqSymplecticRK

const ALGOS = (
    SymplecticEuler, VelocityVerlet, VerletLeapfrog, LeapfrogDriftKickDrift,
    PseudoVerletLeapfrog, McAte2, Ruth3, McAte3, CandyRoz4, McAte4, CalvoSanz4,
    McAte42, McAte5, Yoshida6, KahanLi6, McAte8, KahanLi8, SofSpa10,
)

# forced pendulum; `f2` returns a copy so that out of place the stored velocity
# derivative does not alias the state the callback mutates
f1(v, u, p, t) = -sin.(u) .+ cos(t)
f2(v, u, p, t) = copy(v)
f1(dv, v, u, p, t) = (dv .= -sin.(u) .+ cos(t))
f2(du, v, u, p, t) = (du .= v)

prob(iip, v0, u0, tspan) = DynamicalODEProblem{iip}(f1, f2, v0, u0, tspan)

# A callback at a step time must be indistinguishable from stopping there, making
# the same change by hand and solving again. `i` selects `v` (1) or `u` (2).
@testset "callback versus restart" begin
    @testset "$Alg, iip = $iip, changing x[$i]" for Alg in ALGOS, iip in (true, false), i in (1, 2)
        change!(x) = (x.x[i] .+= 0.1)
        cb = DiscreteCallback((u, t, integ) -> t == 0.5, integ -> change!(integ.u))
        sol = solve(prob(iip, [0.3], [1.0], (0.0, 1.0)), Alg(); dt = 0.25, callback = cb)

        part = solve(prob(iip, [0.3], [1.0], (0.0, 0.5)), Alg(); dt = 0.25)
        x = copy(part.u[end])
        change!(x)
        restart = solve(prob(iip, x.x[1], x.x[2], (0.5, 1.0)), Alg(); dt = 0.25)

        @test sol.u[end] == restart.u[end]
        # dense output of the first step after the change; the in-place `SymplecticEuler`
        # does not fill the `v` derivative at the start of a solve
        if !(Alg === SymplecticEuler && iip)
            @test sol(0.625) == restart(0.625)
        end
    end
end
