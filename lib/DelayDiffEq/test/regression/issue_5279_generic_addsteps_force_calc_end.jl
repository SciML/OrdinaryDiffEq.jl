using Test, DelayDiffEq, OrdinaryDiffEqLowStorageRK, OrdinaryDiffEqSSPRK, OrdinaryDiffEqVerner
using OrdinaryDiffEqCore: OrdinaryDiffEqCore
using OrdinaryDiffEqSDIRK
using OrdinaryDiffEqNonlinearSolve: NLNewton
using SciMLBase: ReturnCode

@testset "Generic _ode_addsteps! refreshes end slope during DDE fixed-point steps" begin
    prob_oop = DDEProblem(
        (u, h, p, t) -> -h(p, t - 0.1), 1.0, (p, t) -> 1.0, (0.0, 10.0);
        constant_lags = [0.1]
    )
    prob_iip = DDEProblem(
        (du, u, h, p, t) -> (du[1] = -h(p, t - 0.1)[1]; nothing),
        [1.0], (p, t) -> [1.0], (0.0, 10.0);
        constant_lags = [0.1]
    )
    ref = solve(prob_oop, MethodOfSteps(Vern9()); abstol = 1.0e-13, reltol = 1.0e-13)

    sol_oop = solve(prob_oop, MethodOfSteps(RDPK3Sp35()))
    @test sol_oop.retcode == ReturnCode.Success
    @test maximum(abs(sol_oop(t) - ref(t)) for t in 0:0.01:10) < 1.0e-3

    sol_iip = solve(prob_iip, MethodOfSteps(RDPK3Sp35()))
    @test sol_iip.retcode == ReturnCode.Success
    @test maximum(abs(sol_iip(t)[1] - ref(t)) for t in 0:0.01:10) < 1.0e-3

    # Exact linear solution u(t) = 1 + t with dt > lag
    prob_lin_oop = DDEProblem(
        (u, h, p, t) -> h(p, t - 0.1) - (t - 0.1), 1.0, (p, t) -> 1.0 + t, (0.0, 2.0);
        constant_lags = [0.1]
    )
    prob_lin_iip = DDEProblem(
        (du, u, h, p, t) -> (du[1] = h(p, t - 0.1)[1] - (t - 0.1); nothing),
        [1.0], (p, t) -> [1.0 + t], (0.0, 2.0);
        constant_lags = [0.1]
    )
    for alg in (RDPK3Sp35(), SSPRK53(), SSPRK104())
        sol_l_oop = solve(prob_lin_oop, MethodOfSteps(alg); dt = 0.25, adaptive = false)
        @test sol_l_oop.retcode == ReturnCode.Success
        @test maximum(abs(sol_l_oop(t) - (1.0 + t)) for t in 0:0.05:2.0) < 1.0e-10

        sol_l_iip = solve(prob_lin_iip, MethodOfSteps(alg); dt = 0.25, adaptive = false)
        @test sol_l_iip.retcode == ReturnCode.Success
        @test maximum(abs(sol_l_iip(t)[1] - (1.0 + t)) for t in 0:0.05:2.0) < 1.0e-10
    end
end

@testset "SDIRK2 MethodOfSteps keeps in-place and scalar interpolants aligned" begin
    f_ip!(du, u, h, p, t) = (du[1] = -h(p, t - 1; idxs = 1); nothing)
    f_scalar(u, h, p, t) = -h(p, t - 1)
    h_ip(p, t; idxs = 1) = 0.0
    h_scalar(p, t) = 0.0
    prob_ip = DDEProblem(f_ip!, [1.0], h_ip, (0.0, 10.0); constant_lags = [1.0])
    prob_scalar = DDEProblem(f_scalar, 1.0, h_scalar, (0.0, 10.0); constant_lags = [1.0])
    alg = MethodOfSteps(SDIRK2(nlsolve = NLNewton(fast_convergence_cutoff = 0)))
    sol_ip = solve(prob_ip, alg; dt = 0.1)
    sol_scalar = solve(prob_scalar, alg; dt = 0.1)
    ts = 0:0.1:10
    @test sol_ip.retcode == ReturnCode.Success
    @test sol_scalar.retcode == ReturnCode.Success
    @test sol_ip(ts, idxs = 1) ≈ sol_scalar(ts)
    @test sol_ip.t ≈ sol_scalar.t
    @test sol_ip[1, :] ≈ sol_scalar.u
end

struct AddstepsDispatchCache end
struct AddstepsDispatchParams end
struct AddstepsDispatchTag end

const ADDSTEPS_TAG_CALLS = Bool[]

# Specialized on the parameter type only: it shares its cache type with
# the generic fallback below.
function OrdinaryDiffEqCore._ode_addsteps!(
        k, t, uprev, u, dt, f, p::AddstepsDispatchParams,
        cache::AddstepsDispatchCache, always_calc_begin, allow_calc_end,
        force_calc_end
    )
    return nothing
end

function OrdinaryDiffEqCore._ode_addsteps!(
        k, t, uprev, u, dt, f, p::Type{AddstepsDispatchTag},
        cache::AddstepsDispatchCache, always_calc_begin, allow_calc_end,
        force_calc_end
    )
    push!(ADDSTEPS_TAG_CALLS, force_calc_end)
    return nothing
end

@testset "addsteps dispatch is classified by the full argument tuple" begin
    cache = AddstepsDispatchCache()
    # kshortsize > 1 keeps the generic fallback from forcing k[2], while a
    # specialized method must still receive force_calc_end. The result must
    # not depend on which parameter type is classified first.
    fake_integrator(p) = (
        k = [[0.0], [0.0]], t = 0.0, uprev = [0.0], u = [0.0], dt = 0.1,
        f = (du, u, p, t) -> nothing, p = p, kshortsize = 2,
    )
    generic = fake_integrator(1.0)
    specialized = fake_integrator(AddstepsDispatchParams())

    @test DelayDiffEq._force_calc_end(generic, cache) == false
    @test DelayDiffEq._force_calc_end(specialized, cache) == true
    @test DelayDiffEq._force_calc_end(specialized, cache) == true
    @test DelayDiffEq._force_calc_end(generic, cache) == false
end

@testset "type-valued parameters retain their addsteps dispatch" begin
    cache = AddstepsDispatchCache()
    f = (du, u, p, t) -> nothing
    tagged = (;
        k = [[0.0], [0.0]], t = 0.0, uprev = [0.0], u = [0.0], dt = 0.1,
        f = f, p = AddstepsDispatchTag, kshortsize = 2,
    )
    generic = (;
        k = [[0.0], [0.0]], t = 0.0, uprev = [0.0], u = [0.0], dt = 0.1,
        f = f, p = 1.0, kshortsize = 2,
    )
    ordinary = (;
        k = [[0.0], [0.0]], t = 0.0, uprev = [0.0], u = [0.0], dt = 0.1,
        f = f, p = AddstepsDispatchTag(), kshortsize = 2,
    )
    empty!(ADDSTEPS_TAG_CALLS)
    @test DelayDiffEq._force_calc_end(generic, cache) == false
    flag = DelayDiffEq._force_calc_end(tagged, cache)
    @test flag == true
    OrdinaryDiffEqCore._ode_addsteps!(
        tagged.k, tagged.t, tagged.uprev, tagged.u, tagged.dt, tagged.f,
        tagged.p, cache, false, true, flag
    )
    @test ADDSTEPS_TAG_CALLS == [true]
    @test DelayDiffEq._force_calc_end(ordinary, cache) == false
    @test DelayDiffEq._force_calc_end(tagged, cache) == true
    @test DelayDiffEq._force_calc_end(ordinary, cache) == false
    @test DelayDiffEq._force_calc_end(generic, cache) == false
end

struct AddstepsSpecializedCache end

function OrdinaryDiffEqCore._ode_addsteps!(
        k, t, uprev, u, dt, f, p, cache::AddstepsSpecializedCache,
        always_calc_begin, allow_calc_end, force_calc_end
    )
    return nothing
end

@testset "one DDE integrator reclassifies when the signature changes" begin
    rhs(u, h, p, t) = -h(p, t - 0.1)
    history(p, t) = 1.0
    prob = DDEProblem(rhs, 1.0, history, (0.0, 0.5); constant_lags = [0.1])
    integrator = init(prob, MethodOfSteps(SDIRK2()); dt = 0.1, adaptive = false)

    @test DelayDiffEq._force_calc_end(integrator, integrator.cache) == false
    @test DelayDiffEq._force_calc_end(integrator, AddstepsSpecializedCache()) == true
    @test DelayDiffEq._force_calc_end(integrator, integrator.cache) == false
end

struct AddstepsWarmTag end
struct AddstepsColdTag end

const ADDSTEPS_WARM_CALLS = Bool[]
const ADDSTEPS_COLD_CALLS = Bool[]

@testset "fresh solves see newly installed addsteps specializations" begin
    rhs(u, h, p, t) = -h(p, t - 0.1)
    history(p, t) = 1.0
    prob_warm = DDEProblem(
        rhs, 1.0, history, (0.0, 0.5), AddstepsWarmTag; constant_lags = [0.1]
    )
    alg = MethodOfSteps(SDIRK2(nlsolve = NLNewton(fast_convergence_cutoff = 0)))
    integrator = init(prob_warm, alg; dt = 0.1, adaptive = false)
    @test DelayDiffEq._force_calc_end(integrator, integrator.cache) == false
    cache_type = typeof(integrator.cache)
    solve(prob_warm, alg; dt = 0.1, adaptive = false)

    @eval OrdinaryDiffEqCore function _ode_addsteps!(
            k, t, uprev, u, dt, f, p::Type{$(AddstepsWarmTag)}, cache::$(cache_type),
            always_calc_begin, allow_calc_end, force_calc_end
        )
        push!($(ADDSTEPS_WARM_CALLS), force_calc_end)
        return nothing
    end
    @eval OrdinaryDiffEqCore function _ode_addsteps!(
            k, t, uprev, u, dt, f, p::Type{$(AddstepsColdTag)}, cache::$(cache_type),
            always_calc_begin, allow_calc_end, force_calc_end
        )
        push!($(ADDSTEPS_COLD_CALLS), force_calc_end)
        return nothing
    end

    empty!(ADDSTEPS_WARM_CALLS)
    empty!(ADDSTEPS_COLD_CALLS)
    sol_warm = solve(prob_warm, alg; dt = 0.1, adaptive = false)
    prob_cold = DDEProblem(
        rhs, 1.0, history, (0.0, 0.5), AddstepsColdTag; constant_lags = [0.1]
    )
    sol_cold = solve(prob_cold, alg; dt = 0.1, adaptive = false)
    @test sol_warm.retcode == ReturnCode.Success
    @test sol_cold.retcode == ReturnCode.Success
    @test !isempty(ADDSTEPS_WARM_CALLS)
    @test all(ADDSTEPS_WARM_CALLS)
    @test !isempty(ADDSTEPS_COLD_CALLS)
    @test all(ADDSTEPS_COLD_CALLS)

    reinit!(integrator)
    @test DelayDiffEq._force_calc_end(integrator, integrator.cache) == true
end
