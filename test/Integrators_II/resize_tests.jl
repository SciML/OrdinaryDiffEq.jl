using OrdinaryDiffEq, Test, ADTypes, SparseMatrixColorings, DiffEqBase, ForwardDiff, SciMLBase, LinearSolve
using OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqCore: CompositeAlgorithm
using OrdinaryDiffEqFunctionMap: FunctionMap
using PreallocationTools: get_tmp
import OrdinaryDiffEqDifferentiation.DI

f(du, u, p, t) = du .= u
prob = ODEProblem{true, SciMLBase.FullSpecialize}(f, [1.0], (0.0, 1.0))

i = init(prob, Tsit5())
resize!(i, 5)
@test length(i.cache.u) == 5
@test length(i.cache.uprev) == 5
@test length(i.cache.k1) == 5
@test length(i.cache.k2) == 5
@test length(i.cache.k3) == 5
@test length(i.cache.k4) == 5
@test length(i.cache.k5) == 5
@test length(i.cache.k6) == 5
@test length(i.cache.k7) == 5
solve!(i)

i = init(prob, ImplicitEuler())
resize!(i, 5)
@test length(i.cache.atmp) == 5
@test length(i.cache.uprev) == 5
# nlsolver fields
@test length(i.cache.nlsolver.z) == 5
@test length(i.cache.nlsolver.ztmp) == 5
@test length(i.cache.nlsolver.tmp) == 5
# nlsolver cache fields
@test length(i.cache.nlsolver.cache.ustep) == 5
@test length(i.cache.nlsolver.cache.k) == 5
@test length(i.cache.nlsolver.cache.atmp) == 5
@test length(i.cache.nlsolver.cache.dz) == 5
@test size(i.cache.nlsolver.cache.J) == (5, 5)
@test size(i.cache.nlsolver.cache.W) == (5, 5)
@test length(i.cache.nlsolver.cache.du1) == 5
@test length(i.cache.nlsolver.cache.weight) == 5
@test all(
    size(
        DI.jacobian(
            (du, u) -> (i.f(du, u, nothing, nothing)), rand(5), i.cache.nlsolver.cache.jac_config[1],
            AutoForwardDiff(tag = ForwardDiff.Tag(DiffEqBase.OrdinaryDiffEqTag(), Float64)), rand(5)
        )
    ) .==
        5
)
solve!(i)

i = init(prob, ImplicitEuler(; autodiff = AutoFiniteDiff()))
resize!(i, 5)
@test length(i.cache.atmp) == 5
@test length(i.cache.uprev) == 5
# nlsolver fields
@test length(i.cache.nlsolver.z) == 5
@test length(i.cache.nlsolver.ztmp) == 5
@test length(i.cache.nlsolver.tmp) == 5
# nlsolver cache fields
@test length(i.cache.nlsolver.cache.ustep) == 5
@test length(i.cache.nlsolver.cache.k) == 5
@test length(i.cache.nlsolver.cache.atmp) == 5
@test length(i.cache.nlsolver.cache.dz) == 5
@test size(i.cache.nlsolver.cache.J) == (5, 5)
@test size(i.cache.nlsolver.cache.W) == (5, 5)
@test length(i.cache.nlsolver.cache.du1) == 5
@test length(i.cache.nlsolver.cache.weight) == 5
@test all(
    size(
        DI.jacobian(
            (du, u) -> (i.f(du, u, nothing, nothing)), rand(5), i.cache.nlsolver.cache.jac_config[1],
            AutoFiniteDiff(), rand(5)
        )
    ) .== 5
)
solve!(i)

i = init(prob, Rosenbrock23())
resize!(i, 5)
@test length(i.cache.u) == 5
@test length(i.cache.uprev) == 5
@test length(i.cache.k₁) == 5
@test length(i.cache.k₂) == 5
@test length(i.cache.k₃) == 5
@test length(i.cache.du1) == 5
@test length(i.cache.du2) == 5
@test length(i.cache.f₁) == 5
@test length(i.cache.fsalfirst) == 5
@test length(i.cache.fsallast) == 5
@test length(i.cache.dT) == 5
@test length(i.cache.tmp) == 5
@test size(i.cache.J) == (5, 5)
@test size(i.cache.W) == (5, 5)
@test length(i.cache.linsolve_tmp) == 5
@test all(
    size(
        DI.jacobian(
            (du, u) -> (i.f(du, u, nothing, nothing)), rand(5), i.cache.jac_config[1],
            AutoForwardDiff(tag = ForwardDiff.Tag(DiffEqBase.OrdinaryDiffEqTag(), Float64)), rand(5)
        )
    ) .==
        5
)
solve!(i)

i = init(prob, Rosenbrock23(autodiff = AutoForwardDiff(), linsolve = KrylovJL_GMRES()))
resize!(i, 5)
@test length(i.cache.u) == 5
@test length(i.cache.uprev) == 5
@test length(i.cache.k₁) == 5
@test length(i.cache.k₂) == 5
@test length(i.cache.k₃) == 5
@test length(i.cache.du1) == 5
@test length(i.cache.du2) == 5
@test length(i.cache.f₁) == 5
@test length(i.cache.fsalfirst) == 5
@test length(i.cache.fsallast) == 5
@test length(i.cache.dT) == 5
@test length(i.cache.tmp) == 5
@test size(i.cache.J) == (5, 5)
@test size(i.cache.W) == (5, 5)
@test length(i.cache.linsolve_tmp) == 5
solve!(i)

i = init(prob, Rosenbrock23(; autodiff = AutoFiniteDiff()))
resize!(i, 5)
@test length(i.cache.u) == 5
@test length(i.cache.uprev) == 5
@test length(i.cache.k₁) == 5
@test length(i.cache.k₂) == 5
@test length(i.cache.k₃) == 5
@test length(i.cache.du1) == 5
@test length(i.cache.du2) == 5
@test length(i.cache.f₁) == 5
@test length(i.cache.fsalfirst) == 5
@test length(i.cache.fsallast) == 5
@test length(i.cache.dT) == 5
@test length(i.cache.tmp) == 5
@test size(i.cache.J) == (5, 5)
@test size(i.cache.W) == (5, 5)
@test length(i.cache.linsolve_tmp) == 5
@test all(
    size(
        DI.jacobian(
            (du, u) -> (i.f(du, u, nothing, nothing)), rand(5), i.cache.jac_config[1],
            AutoFiniteDiff(), rand(5)
        )
    ) .== 5
)
solve!(i)

function f(du, u, p, t)
    du[1] = 2.0 * u[1] - 1.2 * u[1] * u[2]
    du[2] = -3 * u[2] + u[1] * u[2]
    for i in 3:length(u)
        du[i] = 0.0
    end
    return
end
function f_jac(J, u, p, t)
    J[1, 1] = 2.0 - 1.2 * u[2]
    J[1, 2] = -1.2 * u[1]
    J[2, 1] = 1 * u[2]
    J[2, 2] = -3 + u[1]
    for i in 3:length(u)
        for j in 3:length(u)
            if i == j
                J[i, j] = 1.0
            else
                J[i, j] = 0.0
            end
        end
    end
    return nothing
end
ff = ODEFunction(f; jac = f_jac, jac_prototype = [1.0 1.0; 1.0 1.0])

cb = DiscreteCallback((u, t, integ) -> true, integ -> @views(integ.u[3:5]) .= 0)
prob = ODEProblem(ff, [1.0, 1.0], (0.0, 1.0))
i = init(prob, ImplicitEuler(), callback = cb)
resize!(i, 5)
solve!(i)

function dsdt(ds, s, _, t)
    # state looks like x1,v1, x2,v2, x3,v3,...
    ds[1:2:end] .= s[2:2:end] # velocity changes position
    ds[2:2:end] .= -1.0 # (constant downward acceleration)
    return
end

function splitCheck(s, t, intgr)
    #If any of the position coordinates are negative, we need to bounce (and resize).
    if any(s[1:2:end] .< 0.0)
        return true
    else
        return false
    end
end

function splitMod!(intgr)
    s = intgr.u

    # flip the velocity sign
    for i in 1:2:length(s)
        if s[i] < 0.0
            s[i] = 0.0
            s[i + 1] = -s[i + 1]
        end
    end

    # Add a particle to the system.
    # comment out these lines and it will work with Rosenbrock32.
    resize!(intgr, length(s) + 2) # (resizes s -> intgr.u)
    s[end - 1] = rand() # new position
    s[end] = rand() # new velocity
    return
end

function runSim(method)
    s0 = rand(2)
    tspan = (0.0, 20.0)
    prob = ODEProblem(dsdt, s0, tspan)

    # callback to bounce / split system.
    cb = DiscreteCallback(splitCheck, splitMod!)

    return solve(prob, method, callback = cb, dtmax = 0.01)
    # setting dtmax here so the discrete callback doesn't miss the zero-crossing too badly.
    # ...no real reason not to use a continuous callback here, I just chose not to.
end

runSim(BS3())

runSim(Rosenbrock23())
runSim(Rosenbrock23(autodiff = AutoFiniteDiff()))

# https://github.com/SciML/OrdinaryDiffEq.jl/issues/1990
# https://github.com/SciML/OrdinaryDiffEq.jl/issues/3972
@testset "resize! with SplitODEProblem" begin
    f!(du, u, p, t) = du .= u
    ode = SplitODEProblem(f!, f!, [1.0], (0.0, 1.0))
    integrator = init(ode, Tsit5())
    @test_nowarn step!(integrator)
    @test_nowarn resize!(integrator, 2)
    # #1990: SplitFunction scratch buffer must grow with the state
    @test length(integrator.u) == 2
    @test length(get_tmp(integrator.f._func_cache, integrator.u)) == 2
    # Julia's resize! leaves new entries undefined. Tsit5's next step reads
    # uprev (and fsalfirst), so undef/NaN garbage can collapse dt and make the
    # following @test_nowarn flake. Initialize the new component (same pattern
    # as splitMod! above) and mark u modified so FSAL is recomputed.
    integrator.u[2] = 0.0
    integrator.uprev[2] = 0.0
    u_modified!(integrator, true)
    @test_nowarn step!(integrator)
    @test length(integrator.u) == 2
end

# Grown history slots must be defined; leftover Array capacity is treated as poison.
@testset "resize! initializes grown step history" begin
    fdecay!(du, u, p, t) = (du .= -p[1] .* u; nothing)
    poison = 2.4e77
    v = resize!(fill!(Vector{Float64}(undef, 10), poison), 5)
    resize!(v, 10)
    @test all(==(poison), v[6:10])

    integ = init(ODEProblem(fdecay!, ones(10), (0.0, 1.0), 50.0), ImplicitEuler())
    fill!(integ.uprev, poison)
    fill!(integ.uprev2, poison)
    resize!(integ, 5)
    resize!(integ, 10)
    @test integ.uprev[1:5] == fill(poison, 5)
    @test all(iszero, integ.uprev[6:10])
    @test all(iszero, integ.uprev2[6:10])

    function grow_and_poison!(integ; poison_uprev3 = false)
        resize!(integ, 15)
        integ.uprev[11:15] .= poison
        integ.uprev2[11:15] .= poison
        poison_uprev3 && (integ.cache.uprev3[11:15] .= poison)
        resize!(integ, 10)
        resize!(integ, 15)
        integ.u[11:15] .= 1.0
        return nothing
    end

    grew = Ref(false)
    cb = DiscreteCallback(
        (u, t, integ) -> !grew[] && t >= 0.5,
        function (integ)
            grow_and_poison!(integ)
            grew[] = true
            derivative_discontinuity!(integ, true)
        end
    )
    sol = solve(
        ODEProblem(fdecay!, ones(10), (0.0, 1.0), 50.0), ImplicitEuler();
        callback = cb, tstops = [0.5], reltol = 1.0e-4, abstol = 1.0e-6
    )
    @test sol.retcode == ReturnCode.Success

    integ = init(ODEProblem(fdecay!, ones(10), (0.0, 1.0), 50.0), Trapezoid())
    fill!(integ.cache.uprev3, poison)
    resize!(integ, 5)
    resize!(integ, 10)
    @test all(iszero, integ.cache.uprev3[6:10])

    grew[] = false
    cb3 = DiscreteCallback(
        (u, t, integ) -> !grew[] && t >= 0.5,
        function (integ)
            grow_and_poison!(integ; poison_uprev3 = true)
            grew[] = true
            derivative_discontinuity!(integ, true)
        end
    )
    sol3 = solve(
        ODEProblem(fdecay!, ones(10), (0.0, 1.0), 50.0), Trapezoid();
        callback = cb3, tstops = [0.5], reltol = 1.0e-4, abstol = 1.0e-6
    )
    @test sol3.retcode == ReturnCode.Success

    for (alg, callback) in ((ImplicitEuler(), cb), (Trapezoid(), cb3))
        grew[] = false
        decay = solve(
            ODEProblem(fdecay!, ones(10), (0.0, 1.0), 1.0), alg;
            callback, tstops = [0.5], dtmax = 0.01, reltol = 1.0e-8, abstol = 1.0e-10
        )
        @test decay.retcode == ReturnCode.Success
        expected = vcat(fill(exp(-1.0), 10), fill(exp(-0.5), 5))
        hmax = maximum(diff(decay.t))
        # Stability-factor bounds include 1e-8 for floating-point and nonlinear-solve error.
        bound = if alg isa ImplicitEuler
            expm1(hmax / 2) + 1.0e-8
        else
            expm1(hmax^2 / (12 * (1 - hmax^2 / 4))) + 1.0e-8
        end
        @test maximum(abs.(decay.u[end] .- expected)) <= bound
    end
end

@enum Health Susceptible Infected Recovered

@testset "resize! with enum-valued FunctionMap" begin
    function recover!(next, u, p, t)
        next .= ifelse.(u .== Infected, Recovered, u)
        return nothing
    end
    callback = DiscreteCallback(
        (u, t, integrator) -> t == 1,
        function (integrator)
            resize!(integrator, 3)
            integrator.u[3] = Infected
            return nothing
        end
    )
    prob = DiscreteProblem(recover!, Health[Susceptible, Infected], (0, 2))
    for alg in (
            FunctionMap(),
            CompositeAlgorithm((FunctionMap(), FunctionMap()), _ -> 1),
            CompositeAlgorithm(ntuple(_ -> FunctionMap(), 3), _ -> 1),
            CompositeAlgorithm(ntuple(_ -> FunctionMap(), 6), _ -> 1),
        )
        sol = solve(prob, alg; callback, dt = 1)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] == Health[Susceptible, Recovered, Recovered]
    end
end
