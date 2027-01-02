using OrdinaryDiffEqCore, OrdinaryDiffEqTsit5, Test

# Interpolating at a vector of times must not dynamically dispatch on the
# derivative order, which allocates on every time point.
function decay!(du, u, p, t)
    du[1] = -u[1]
    du[2] = -2 * u[2]
    return
end

interp_allocations(sol, ts, deriv) = @allocations sol(ts, deriv; idxs = 1)

@testset "vector-of-times interpolation allocations" begin
    sol = solve(ODEProblem(decay!, [1.0, 2.0], (0.0, 1.0)), Tsit5())
    ts = collect(range(0.0, 1.0, length = 1000))
    @testset "$deriv" for deriv in (Val{0}, Val{1})
        interp_allocations(sol, ts, deriv)
        @test interp_allocations(sol, ts, deriv) < 100
    end
end
