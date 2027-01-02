using OrdinaryDiffEqLowOrderRK
using FastBroadcast: Serial, Threaded
using OhMyThreads: OhMyThreads # threads FastBroadcast 2
using Polyester: Polyester # threads FastBroadcast 1
using SciMLBase
using Test

@testset "Euler constructors" begin
    limiter(u, integrator, p, t) = nothing
    F = typeof(limiter)
    accept_algs(algs::Vector{Euler{T, T}}) where {T} = only(algs)
    for alg in (
            Euler(limiter, limiter), Euler{F, F}(limiter, limiter),
            Euler{F, F}(; stage_limiter! = limiter, step_limiter! = limiter),
            Euler(; stage_limiter! = limiter, step_limiter! = limiter),
        )
        @test alg.stage_limiter! === limiter
        @test alg.step_limiter! === limiter
        @test alg.thread isa Serial
        @test typeof(alg) === Euler{F, F}
        @test accept_algs([alg]) === alg
    end
end

@testset "Threaded Euler" begin
    without_threads_package = """
    using OrdinaryDiffEqLowOrderRK, Test
    import FastBroadcast

    f!(du, u, p, t) = fill!(du, 0.5)
    prob = ODEProblem(f!, fill(1.0, 65536), (0.0, 1.0))
    serial = init(prob, Euler(); dt = 0.125)
    step!(serial)
    @test all(==(1.0625), serial.u)
    threaded = init(prob, Euler(thread = FastBroadcast.Threaded()); dt = 0.125)
    @test_throws MethodError step!(threaded)
    """
    project = dirname(Base.active_project())
    child = `$(Base.julia_cmd()) --startup-file=no --project=$project -e $without_threads_package`
    @test success(child)

    f!(du, u, p, t) = fill!(du, 0.5)
    u0 = fill(1.0, 65536)
    prob = ODEProblem(f!, u0, (0.0, 1.0))
    @test (@inferred solve(prob, Euler(); dt = 0.125)).u[end] == u0 .+ 0.5
    serial = solve(prob, Euler(); dt = 0.125)
    integrator = init(prob, Euler(thread = Threaded()); dt = 0.125)
    @test integrator.cache.thread isa Threaded
    threaded = solve!(integrator)
    @test SciMLBase.successful_retcode(threaded)
    @test threaded.u == serial.u
    @test all(u == u0 .+ t * 0.5 for (u, t) in zip(threaded.u, threaded.t))
    @test threaded(0.0625) == u0 .+ 0.0625 * 0.5
    reinit!(integrator, 2 .* u0)
    reused = solve!(integrator)
    @test reused.u[end] == 2 .* u0 .+ 0.5

    scalar_prob = ODEProblem(f!, fill(1.0), (0.0, 1.0))
    scalar = solve(scalar_prob, Euler(thread = Threaded()); dt = 0.125)
    @test SciMLBase.successful_retcode(scalar)
    @test all(u[] == 1.0 + t / 2 for (u, t) in zip(scalar.u, scalar.t))
end

f_ssp = (u, p, t) -> begin
    sin(10t) * u * (1 - u)
end
test_problem_ssp = ODEProblem(f_ssp, 0.1, (0.0, 8.0))
test_problem_ssp_long = ODEProblem(f_ssp, 0.1, (0.0, 1.0e3))

# test SSP coefficient for explicit Euler
alg = Euler()
sol = solve(
    test_problem_ssp_long, alg, dt = OrdinaryDiffEqLowOrderRK.ssp_coefficient(alg),
    dense = false
)
@test all(sol.u .>= 0)
sol = solve(
    test_problem_ssp_long, alg, dt = OrdinaryDiffEqLowOrderRK.ssp_coefficient(alg) + 1.0e-3,
    dense = false
)
@test any(sol.u .< 0)
