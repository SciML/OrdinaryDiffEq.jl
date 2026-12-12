using OrdinaryDiffEqCore: OrdinaryDiffEqAdaptiveAlgorithm, OrdinaryDiffEqConstantCache,
    CompositeAlgorithm, increment_nf!, set_EEst!
import OrdinaryDiffEqCore: alg_cache, alg_order, initialize!, perform_step!,
    needs_step_limiter_interpolation_refresh
using SciMLBase: ODEProblem, solve
using Test

# Explicit Euler with cubic Hermite dense output
struct HermiteEuler{Refresh} <: OrdinaryDiffEqAdaptiveAlgorithm end
struct HermiteEulerCache <: OrdinaryDiffEqConstantCache end

needs_step_limiter_interpolation_refresh(::HermiteEuler{true}) = true
alg_order(::HermiteEuler) = 1
function alg_cache(
        ::HermiteEuler, u, rate_prototype, ::Type, ::Type, ::Type, uprev, uprev2, f, t,
        dt, reltol, p, calck, ::Val{false}, verbose
    )
    return HermiteEulerCache()
end

function initialize!(integrator, ::HermiteEulerCache)
    integrator.kshortsize = 2
    integrator.k = typeof(integrator.k)(undef, 2)
    integrator.fsalfirst = integrator.f(integrator.uprev, integrator.p, integrator.t)
    increment_nf!(integrator.stats)
    integrator.fsallast = zero(integrator.fsalfirst)
    integrator.k[1] = integrator.fsalfirst
    return integrator.k[2] = integrator.fsallast
end

function perform_step!(integrator, ::HermiteEulerCache, repeat_step = false)
    (; t, dt, uprev, f, p) = integrator
    u = uprev + dt * integrator.fsalfirst
    integrator.fsallast = f(u, p, t + dt)
    increment_nf!(integrator.stats)
    set_EEst!(integrator, 2 * abs(dt))
    integrator.k[1] = integrator.fsalfirst
    integrator.k[2] = integrator.fsallast
    return integrator.u = u
end

halve!(u, integrator, p, t) = (u .*= 0.5; nothing)

# One step of u' = u from 1.0: Euler gives 2.0 and the limiter halves it to 1.0.
# The Hermite midpoint is 1 + (k[1] - k[2]) / 8, so it is 1.0 when k[2] is
# rebuilt from the limited state and 0.875 when it keeps f(2.0).
@testset "step limiter dense-output refresh" begin
    prob = ODEProblem((u, p, t) -> copy(u), [1.0], (0.0, 1.0))
    switched(current) = CompositeAlgorithm(
        (HermiteEuler{true}(), HermiteEuler{false}()), _ -> current
    )
    for (alg, midpoint) in (
            (HermiteEuler{true}(), 1.0), (HermiteEuler{false}(), 0.875),
            (switched(1), 1.0), (switched(2), 0.875),
        )
        sol = solve(prob, alg; adaptive = false, dt = 1.0, step_limiter = halve!)
        @test sol.u[end] == [1.0]
        @test sol(0.5) ≈ [midpoint]
    end
end

@testset "step limiter RHS evaluations" begin
    calls = Ref(0)
    function rhs(u, p, t)
        calls[] += 1
        return copy(u)
    end
    prob = ODEProblem(rhs, [1.0], (0.0, 1.0))
    alg = HermiteEuler{true}()

    fixed = solve(prob, alg; adaptive = false, dt = 1.0, step_limiter = Returns(nothing))
    @test fixed.stats.nf == calls[]
    @test fixed(0.5) ≈ [1.375]

    calls[] = 0
    adaptive = solve(prob, alg; dt = 1.0, step_limiter = (u, i, p, t) -> fill!(u, 1.0))
    @test adaptive.stats.nreject > 0
    @test adaptive.stats.nf == calls[]
    for (left, right) in zip(adaptive.t, @view(adaptive.t[2:end]))
        @test adaptive((left + right) / 2) ≈ [1.0]
    end
end
