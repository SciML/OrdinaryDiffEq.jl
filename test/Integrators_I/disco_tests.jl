using OrdinaryDiffEqCore, DiffEqDevTools, Test, LinearAlgebra
using OrdinaryDiffEqTsit5, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqFIRK, OrdinaryDiffEqVerner, OrdinaryDiffEqDefault

predictive_disco_controller(alg) = OrdinaryDiffEqCore.PredictiveController(alg; discontinuity_detection = true)
PI_disco_controller(alg) = OrdinaryDiffEqCore.PIController(alg; discontinuity_detection = true)

function default_affect!(integrator)
    return nothing
end

#TEST 1: SIMPLE DISCONTINUITY
#test example discontinuous at u = 1
f(u, p, t) = u[1] < 1 ? [2u[1]] : [-3u[1] + 5]
u0 = [0.1]
tspan = (0.0, 1.5)
prob = ODEProblem(f, u0, tspan)

#define callback
condition(u, t, integrator) = u[1] - 1
cb = ContinuousCallback(condition, default_affect!; maybe_discontinuity = true)

sol_disco_rosenbrock = solve(prob, Rodas5P(); callback = cb, reltol = 1.0e-6, controller = PI_disco_controller(Rodas5P()))
#  444.500 μs (15596 allocations: 547.62 KiB)
sol_no_disco_rosenbrock = solve(prob, Rodas5P(); callback = cb, reltol = 1.0e-6)
#  620.709 μs (21830 allocations: 765.77 KiB)
@test sol_disco_rosenbrock.retcode == ReturnCode.Success
@test sol_disco_rosenbrock.stats.nreject <= sol_no_disco_rosenbrock.stats.nreject

sol_disco_tsit5 = solve(prob, Tsit5(); callback = cb, reltol = 1.0e-6, controller = PI_disco_controller(Tsit5()))
#  55.625 μs (7576 allocations: 240.67 KiB)
sol_no_disco_tsit5 = solve(prob, Tsit5(); callback = cb, reltol = 1.0e-6)
#  55.083 μs (7570 allocations: 240.58 KiB)
@test sol_disco_tsit5.retcode == ReturnCode.Success
@test sol_disco_tsit5.stats.nreject <= sol_no_disco_tsit5.stats.nreject

#TEST 2: TWO DISCONTINUITIES
#two discontinuity functions
function f(u, p, t)
    return if u[1] < 1
        [2u[1]]
    elseif u[1] < 2
        [u[1] + 0.2]
    else
        [-4u[1] + 12]
    end
end

u0 = [0.1]
tspan = (0.0, 2.5)
prob = ODEProblem(f, u0, tspan)

#define callbacks
condition1(u, t, integrator) = u[1] - 1
cb1 = ContinuousCallback(condition1, default_affect!; maybe_discontinuity = true)

condition2(u, t, integrator) = u[1] - 2
cb2 = ContinuousCallback(condition2, default_affect!; maybe_discontinuity = true)
cb = CallbackSet(cb1, cb2)

sol_disco_rosenbrock = solve(prob, Rodas5P(); callback = cb, reltol = 1.0e-6, controller = PI_disco_controller(Rodas5P()))
#  1.224 ms (42698 allocations: 1.46 MiB)
sol_no_disco_rosenbrock = solve(prob, Rodas5P(); callback = cb, reltol = 1.0e-6)
#  1.551 ms (52905 allocations: 1.80 MiB)
@test sol_disco_rosenbrock.retcode == ReturnCode.Success
@test sol_disco_rosenbrock.stats.nreject <= sol_no_disco_rosenbrock.stats.nreject

sol_disco_tsit5 = solve(prob, Tsit5(); callback = cb, reltol = 1.0e-6, controller = PI_disco_controller(Tsit5()))
#  267.167 μs (34737 allocations: 1.07 MiB)
sol_no_disco_tsit5 = solve(prob, Tsit5(); callback = cb, reltol = 1.0e-6)
#  279.416 μs (39645 allocations: 1.22 MiB)
@test sol_disco_tsit5.retcode == ReturnCode.Success
@test sol_disco_tsit5.stats.nreject <= sol_no_disco_tsit5.stats.nreject

#TEST 3: EXPONENTIAL DISCONTINUITY
# multiple exponential regions with sharp transitions
function f_multi_exp!(du, u, p, t)
    return if u[1] < 0.3
        du[1] = 3 * exp(3 * u[1])
    elseif u[1] < 0.8
        du[1] = exp(u[1])
    else
        du[1] = u[1]
    end
end

u0_multi = [0.05]
tspan_multi = (0.0, 1.5)
prob_multi = ODEProblem(f_multi_exp!, u0_multi, tspan_multi)

#define callbacks
cond_multi_1(u, t, integrator) = u[1] - 0.3
cb_multi_1 = ContinuousCallback(cond_multi_1, default_affect!; maybe_discontinuity = true)

cond_multi_2(u, t, integrator) = u[1] - 0.8
cb_multi_2 = ContinuousCallback(cond_multi_2, default_affect!; maybe_discontinuity = true)

cb_multi = CallbackSet(cb_multi_1, cb_multi_2)

sol_disco_radau = solve(prob_multi, RadauIIA5(); callback = cb_multi, reltol = 1.0e-7, abstol = 1.0e-9, controller = PI_disco_controller(RadauIIA5()))
#  148.875 μs (1564 allocations: 64.56 KiB)
sol_no_disco_radau = solve(prob_multi, RadauIIA5(); callback = cb_multi, reltol = 1.0e-7, abstol = 1.0e-9)
#  129.875 μs (1073 allocations: 48.44 KiB)
@test sol_disco_radau.retcode == ReturnCode.Success
@test sol_disco_radau.stats.nreject <= sol_no_disco_radau.stats.nreject

sol_disco_rosenbrock = solve(prob_multi, Rodas5P(); callback = cb_multi, reltol = 1.0e-7, abstol = 1.0e-9, controller = PI_disco_controller(Rodas5P()))
#  209.000 μs (1474 allocations: 60.94 KiB)
sol_no_disco_rosenbrock = solve(prob_multi, Rodas5P(); callback = cb_multi, reltol = 1.0e-7, abstol = 1.0e-9)
#  237.250 μs (969 allocations: 45.44 KiB)
@test sol_disco_rosenbrock.retcode == ReturnCode.Success
@test sol_disco_rosenbrock.stats.nreject <= sol_no_disco_rosenbrock.stats.nreject

sol_disco_tsit5 = solve(prob_multi, Tsit5(); callback = cb_multi, reltol = 1.0e-7, abstol = 1.0e-9, controller = PI_disco_controller(Tsit5()))
#  105.250 μs (1592 allocations: 60.34 KiB)
sol_no_disco_tsit5 = solve(prob_multi, Tsit5(); callback = cb_multi, reltol = 1.0e-7, abstol = 1.0e-9)
#  88.000 μs (1133 allocations: 46.84 KiB)
@test sol_disco_tsit5.retcode == ReturnCode.Success
@test sol_disco_tsit5.stats.nreject <= sol_no_disco_tsit5.stats.nreject

#TEST 4: STIFF MULTI-COMPONENT DISCONTINUITY
function f_stiff_disc!(du, u, p, t)
    λ = p[1]
    return if u[1] < 0.5
        du[1] = -λ * u[1] + λ * exp(-t)
        du[2] = -λ * (u[2] - u[1])
        du[3] = -(u[3] - u[1]^2)
    else
        du[1] = u[1] - u[2]
        du[2] = -λ * (u[2] - u[1])
        du[3] = -(u[3] - u[1])
    end
end

u0_stiff = [0.1, 0.1, 0.01]
tspan_stiff = (0.0, 2.0)
prob_stiff = ODEProblem(f_stiff_disc!, u0_stiff, tspan_stiff, [500.0])

cond_stiff(u, t, integrator) = u[1] - 0.5
cb_stiff = ContinuousCallback(cond_stiff, default_affect!; maybe_discontinuity = true)

sol_disco_rosenbrock = solve(prob_stiff, Rodas5P(); callback = cb_stiff, reltol = 1.0e-9, abstol = 1.0e-11, controller = PI_disco_controller(Rodas5P()))
#  364.833 μs (2030 allocations: 85.34 KiB)
sol_no_disco_rosenbrock = solve(prob_stiff, Rodas5P(); callback = cb_stiff, reltol = 1.0e-9, abstol = 1.0e-11)
#  332.750 μs (1765 allocations: 79.78 KiB)
@test sol_disco_rosenbrock.retcode == ReturnCode.Success
@test sol_disco_rosenbrock.stats.nreject <= sol_no_disco_rosenbrock.stats.nreject

#TEST 5: DISCONTINUOUS DAE
# discontinuous DAE with mass matrix
# System: M * du/dt = f(u, p, t)
# du[1]/dt = u[2] - u[1]
# 0 = u[1] + u[2] - 1 (algebraic constraint)
function f_dae_disc!(du, u, p, t)
    return if u[1] < 0.5
        du[1] = 2 * u[2] - u[1]
        du[2] = u[1] + u[2] - 1 # algebraic constraint
    else
        du[1] = -u[1] + u[2]
        du[2] = u[1] + u[2] - 1
    end
end

u0_dae = [0.2, 0.8]
tspan_dae = (0.0, 2.0)

M_dae = [1.0 0.0; 0.0 0.0]

f_dae_func = ODEFunction(f_dae_disc!; mass_matrix = M_dae)
prob_dae = ODEProblem(f_dae_func, u0_dae, tspan_dae)

cond_dae(u, t, integrator) = u[1] - 0.5
cb_dae = ContinuousCallback(cond_dae, default_affect!; maybe_discontinuity = true)

sol_disco_rosenbrock = solve(prob_dae, Rodas5P(); callback = cb_dae, reltol = 1.0e-8, abstol = 1.0e-10, controller = PI_disco_controller(Rodas5P()))
#  127.083 μs (831 allocations: 35.53 KiB)
sol_no_disco_rosenbrock = solve(prob_dae, Rodas5P(); callback = cb_dae, reltol = 1.0e-8, abstol = 1.0e-10)
#  121.625 μs (625 allocations: 31.69 KiB)
@test sol_disco_rosenbrock.retcode == ReturnCode.Success
@test sol_disco_rosenbrock.stats.nreject <= sol_no_disco_rosenbrock.stats.nreject

#TEST 6: VECTOR CALLBACK
function f_vec_disc!(du, u, p, t)
    du[1] = u[1] < 1.5 ? 2.0 * u[1] : -u[1] + 5.25
    du[2] = u[2] < 0.5 ? 3.0 * u[2] : -2.0 * u[2] + 2.5
    du[3] = 4.0 * u[1] - u[2]
    return
end

u0_vec = [0.1, 0.05, -0.1]
tspan_vec = (0.0, 3.0)
prob_vec = ODEProblem(f_vec_disc!, u0_vec, tspan_vec)

function condition_vec!(out, u, t, integrator)
    out[1] = u[1] - 1.5
    out[2] = u[2] - 0.5
    return
end
default_affect_vec!(integrator, idx) = nothing
cb_vec = VectorContinuousCallback(condition_vec!, default_affect_vec!, 2; maybe_discontinuity = true)

sol_disco_rosenbrock = solve(prob_vec, Rodas5P(); callback = cb_vec, reltol = 1.0e-7, abstol = 1.0e-9, controller = PI_disco_controller(Rodas5P()))
#  191.250 μs (1212 allocations: 53.62 KiB)
sol_no_disco_rosenbrock = solve(prob_vec, Rodas5P(); callback = cb_vec, reltol = 1.0e-7, abstol = 1.0e-9)
#  202.000 μs (939 allocations: 49.47 KiB)
@test sol_disco_rosenbrock.retcode == ReturnCode.Success
@test sol_disco_rosenbrock.stats.nreject <= sol_no_disco_rosenbrock.stats.nreject

sol_disco_tsit5 = solve(prob_vec, Tsit5(); callback = cb_vec, reltol = 1.0e-7, abstol = 1.0e-9, controller = PI_disco_controller(Tsit5()))
#  94.459 μs (1626 allocations: 67.73 KiB)
sol_no_disco_tsit5 = solve(prob_vec, Tsit5(); callback = cb_vec, reltol = 1.0e-7, abstol = 1.0e-9)
#  93.084 μs (1356 allocations: 63.04 KiB)
@test sol_disco_tsit5.retcode == ReturnCode.Success
@test sol_disco_tsit5.stats.nreject <= sol_no_disco_tsit5.stats.nreject

#TEST 7
function f!(du, u, p, t)
    x1, x2 = u
    du[1] = x2
    return if x2 < 0.0
        du[2] = -x1 + 1.0
    else
        du[2] = -x1 - 1.0
    end
end

u = [1.5, 0.8]
tspan = (0.0, 2.0)
prob = ODEProblem(f!, u, tspan)

cond(u, t, integrator) = u[2]
cb = ContinuousCallback(cond, default_affect!; maybe_discontinuity = true)

sol_disco_rosenbrock = solve(prob, Rodas5P(); callback = cb, reltol = 1.0e-8, abstol = 1.0e-10, controller = PI_disco_controller(Rodas5P()))
#  169.208 μs (1190 allocations: 51.78 KiB)
sol_no_disco_rosenbrock = solve(prob, Rodas5P(); callback = cb, reltol = 1.0e-8, abstol = 1.0e-10)
#  184.792 μs (877 allocations: 45.72 KiB)
@test sol_disco_rosenbrock.retcode == ReturnCode.Success
@test sol_disco_rosenbrock.stats.nreject <= sol_no_disco_rosenbrock.stats.nreject

sol_disco_tsit5 = solve(prob, Tsit5(); callback = cb, reltol = 1.0e-8, abstol = 1.0e-10, controller = PI_disco_controller(Tsit5()))
#  59.625 μs (1248 allocations: 53.79 KiB)
sol_no_disco_tsit5 = solve(prob, Tsit5(); callback = cb, reltol = 1.0e-8, abstol = 1.0e-10)
#  54.041 μs (1155 allocations: 54.55 KiB)
@test sol_disco_tsit5.retcode == ReturnCode.Success
@test sol_disco_tsit5.stats.nreject <= sol_no_disco_tsit5.stats.nreject

#TEST 8: SEVERAL CROSSINGS IN ONE STEP
# Roots at t = 0.3 and t = 0.8 in a single step of length 1 from t = 0, so the earliest
# crossing is at θ = 0.3 whatever the order of the callbacks.
@testset "earliest crossing is independent of callback order" begin
    f_one!(du, u, p, t) = (du[1] = 1.0; nothing)
    prob_one = ODEProblem(f_one!, [0.0], (0.0, 2.0))
    function straddle!(integrator, dt)
        integrator.dt = dt
        integrator.u .= integrator.uprev .+ dt
        return integrator
    end
    c03(u, t, integrator) = t - 0.3
    c08(u, t, integrator) = t - 0.8
    for conds in ((c03, c08), (c08, c03))
        cbs = CallbackSet(map(c -> ContinuousCallback(c, default_affect!; maybe_discontinuity = true), conds)...)
        integ = init(prob_one, Tsit5(); callback = cbs, dt = 0.5, adaptive = false)
        straddle!(integ, 1.0)
        @test OrdinaryDiffEqCore.find_discontinuity(integ) ≈ 0.3 atol = 1.0e-8
        @test integ.is_disco_step
        straddle!(integ, 0.5)
        @test OrdinaryDiffEqCore.find_discontinuity(integ) ≈ 0.6 atol = 1.0e-8
    end
    for offsets in ((0.3, 0.8), (0.8, 0.3))
        function cond_two!(out, u, t, integrator)
            out[1] = t - offsets[1]
            out[2] = t - offsets[2]
            return
        end
        vcb = VectorContinuousCallback(cond_two!, default_affect_vec!, 2; maybe_discontinuity = true)
        integ = init(prob_one, Tsit5(); callback = vcb, dt = 0.5, adaptive = false)
        straddle!(integ, 1.0)
        @test OrdinaryDiffEqCore.find_discontinuity(integ) ≈ 0.3 atol = 1.0e-8
        @test integ.is_disco_step
    end
end

#TEST 9: COMPOSITE ALGORITHMS
# The scan of a rejected step completes the stages and interpolates with the member that took
# the step, so a composite finds the root its member finds alone. u = 1/(1 + t) crosses 0.7
# inside the first step.
@testset "composite algorithms scan with the member that took the step" begin
    f_inv!(du, u, p, t) = (du[1] = -u[1]^2; nothing)
    prob_inv = ODEProblem(f_inv!, [1.0], (0.0, 2.0))
    cb_inv = ContinuousCallback((u, t, integrator) -> u[1] - 0.7, default_affect!; maybe_discontinuity = true)
    function first_rejection(alg, controller)
        integ = init(prob_inv, alg; callback = cb_inv, controller, dt = 0.6, abstol = 1.0e-10, reltol = 1.0e-10)
        OrdinaryDiffEqCore.loopheader!(integ)
        OrdinaryDiffEqCore.perform_step!(integ, integ.cache)
        OrdinaryDiffEqCore.loopfooter!(integ)
        @test !integ.accept_step
        return OrdinaryDiffEqCore.find_discontinuity(integ), integ
    end
    scan_allocations(integ) = @allocated OrdinaryDiffEqCore.find_discontinuity(integ)
    members = (Tsit5(), Vern7(), Rodas5P())
    composite_controller = OrdinaryDiffEqCore.CompositeController(map(PI_disco_controller, members))
    for i in eachindex(members)
        θ, _ = first_rejection(members[i], PI_disco_controller(members[i]))
        @test θ < 1
        composite = OrdinaryDiffEqCore.CompositeAlgorithm(members, integrator -> i)
        @test first(first_rejection(composite, composite_controller)) ≈ θ atol = 1.0e-10
    end
    # the default algorithm holds its members in a `DefaultCache`
    default = DefaultODEAlgorithm()
    θ_default, integ_default = first_rejection(default, OrdinaryDiffEqCore.CompositeController(map(PI_disco_controller, default.algs)))
    member = default.algs[integ_default.cache.current]
    θ_member, integ_member = first_rejection(member, PI_disco_controller(member))
    @test θ_default ≈ θ_member atol = 1.0e-10
    @test scan_allocations(integ_default) == scan_allocations(integ_member)

    # The scan computes Vern7's lazy stages 11-16 for the rejected step; the saved dense output
    # must come from stages recomputed for the accepted one.
    for (alg, controller) in (
            (Vern7(), PI_disco_controller(Vern7())),
            (AutoVern7(Rodas5P()), OrdinaryDiffEqCore.CompositeController(map(PI_disco_controller, (Vern7(), Rodas5P())))),
        )
        sol = solve(prob_multi, alg; callback = cb_multi, controller, reltol = 1.0e-8, abstol = 1.0e-8)
        @test sol.stats.nreject > 0
        fresh = deepcopy(sol)
        foreach(k -> length(k) > 10 && resize!(k, 10), fresh.k)
        tmid = (sol.t[1:(end - 1)] .+ sol.t[2:end]) ./ 2
        @test maximum(abs.(first.(sol.(tmid)) .- first.(fresh.(tmid)))) < 1.0e-12
    end

    # Eager Vern7 reserves stages 11-16 and fills them only for an accepted step; u[1] = t.
    prob_lin = ODEProblem((u, p, t) -> [1.0, 4u[2]], [0.0, 1.0], (0.0, 0.8))
    cb_lin = ContinuousCallback((u, t, integrator) -> u[1] - 0.3, default_affect!)
    for alg in (Vern7(lazy = Val(false)), OrdinaryDiffEqCore.CompositeAlgorithm((Vern7(lazy = Val(false)), Tsit5()), integrator -> 1))
        controller = alg isa OrdinaryDiffEqCore.CompositeAlgorithm ?
            OrdinaryDiffEqCore.CompositeController(map(PI_disco_controller, alg.algs)) : PI_disco_controller(alg)
        integ = init(prob_lin, alg; callback = cb_lin, controller, dt = 0.6, abstol = 1.0e-10, reltol = 1.0e-10)
        OrdinaryDiffEqCore.loopheader!(integ)
        OrdinaryDiffEqCore.perform_step!(integ, integ.cache)
        OrdinaryDiffEqCore.loopfooter!(integ)
        @test !integ.accept_step
        @test 0.6 * OrdinaryDiffEqCore.find_discontinuity(integ) ≈ 0.3 atol = 1.0e-12
    end

    # The condition sees the whole state when only part of it is saved: u[2] = t exactly.
    f_two!(du, u, p, t) = (du[1] = -u[1]^2; du[2] = 1.0; nothing)
    prob_two = ODEProblem(f_two!, [1.0, 0.0], (0.0, 2.0))
    scan_calls, worst = Ref(0), Ref(0.0)
    function cond_two(u, t, integrator)
        if integrator isa OrdinaryDiffEqCore.zero_func_struct
            scan_calls[] += 1
            worst[] = max(worst[], abs(u[2] - t))
        end
        return u[1] - 0.7
    end
    for alg in (AutoTsit5(Rosenbrock23()), AutoVern7(Rodas5P()))
        scan_calls[], worst[] = 0, 0.0
        controller = OrdinaryDiffEqCore.CompositeController(map(PI_disco_controller, alg.algs))
        sol = solve(
            prob_two, alg; callback = ContinuousCallback(cond_two, default_affect!), controller,
            save_idxs = [1], dt = 0.6, abstol = 1.0e-10, reltol = 1.0e-10
        )
        @test sol.retcode == ReturnCode.Success
        @test scan_calls[] > 0
        @test worst[] < 1.0e-10
    end
end
