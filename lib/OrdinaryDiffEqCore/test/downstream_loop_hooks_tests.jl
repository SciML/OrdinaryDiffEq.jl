using OrdinaryDiffEqCore, OrdinaryDiffEqTsit5, SciMLBase, Test
using OrdinaryDiffEqCore: ODEIntegrator

# Downstream packages specialize the one-argument forms of these internals for their own
# integrators (ProbNumDiffEq: `update_uprev!`; Ribasim: `loopheader!` and `_loopfooter!`).
struct HookLog
    calls::Dict{Symbol, Int}
    states::Vector{Tuple{Float64, Vector{Float64}}}
end
HookLog() = HookLog(Dict{Symbol, Int}(), Tuple{Float64, Vector{Float64}}[])

const HookedIntegrator = ODEIntegrator{<:Any, <:Any, <:Any, <:Any, <:Any, HookLog}
const HOOKS = (:loopheader!, :loopfooter!, :_loopfooter!, :update_uprev!, :update_fsal!)

for hook in HOOKS
    generic = hook === :loopfooter! ? ODEIntegrator : Any
    @eval function OrdinaryDiffEqCore.$hook(integrator::HookedIntegrator)
        calls = integrator.p.calls
        calls[$(QuoteNode(hook))] = get(calls, $(QuoteNode(hook)), 0) + 1
        $(hook === :update_uprev!) &&
            push!(integrator.p.states, (integrator.t, copy(integrator.u)))
        return invoke(OrdinaryDiffEqCore.$hook, Tuple{$generic}, integrator)
    end
end

decay!(du, u, p, t) = (du .= -50 .* u)

@testset "solve! reaches one-argument integrator hooks" begin
    log = HookLog()
    sol = solve(ODEProblem(decay!, [1.0], (0.0, 1.0), log), Tsit5(); dt = 1.0)
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.nreject > 0
    attempts = sol.stats.naccept + sol.stats.nreject
    for hook in (:loopheader!, :loopfooter!, :_loopfooter!)
        @test get(log.calls, hook, 0) == attempts
    end
    # every accepted step that is followed by another one
    @test log.states == collect(zip(sol.t, sol.u))[2:(end - 1)]
    @test get(log.calls, :update_fsal!, 0) == sol.stats.naccept - 1
end

@testset "update_uprev! hook runs after a clock-only advance to a tstop" begin
    stop = -1.0
    adjacent = nextfloat(stop)
    log = HookLog()
    jump = DiscreteCallback(
        (u, t, integrator) -> t == adjacent, integrator -> (integrator.u[1] += 1)
    )
    prob = ODEProblem(decay!, [1.0], (-1.25, -0.75), log)
    sol = solve(prob, Tsit5(); tstops = [stop, adjacent], callback = jump)
    @test SciMLBase.successful_retcode(sol)
    i = findlast(==(adjacent), sol.t)
    @test (adjacent, sol.u[i]) in log.states
end
