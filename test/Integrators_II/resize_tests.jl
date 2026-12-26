using OrdinaryDiffEq, Test, Unitful, ADTypes, SparseMatrixColorings, DiffEqBase, ForwardDiff, SciMLBase, LinearSolve
using OrdinaryDiffEqLowOrderRK, OrdinaryDiffEqSDIRK, OrdinaryDiffEqRosenbrock
using OrdinaryDiffEqFunctionMap: FunctionMap
using OrdinaryDiffEqLowStorageRK: CarpenterKennedy2N54
using OrdinaryDiffEqNonlinearSolve: NLNewton, NonlinearSolveAlg
using NonlinearSolve: NewtonRaphson
using PreallocationTools: get_tmp
using RecursiveArrayTools: VectorOfArray
using LinearAlgebra: I
using SciMLOperators: FunctionOperator
using SparseConnectivityTracer: TracerLocalSparsityDetector
using OrdinaryDiffEqCore: CompositeAlgorithm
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

@testset "resize! with composite members on different AD backends" begin
    f!(du, u, p, t) = (du .= -1000 .* (u .- 0.5); nothing)
    prob = ODEProblem(f!, [1.0], (0.0, 0.1))
    fd = Rosenbrock23(autodiff = AutoFiniteDiff())
    fdk = Rosenbrock23(autodiff = AutoFiniteDiff(), linsolve = KrylovJL_GMRES())
    adk = Rosenbrock23(linsolve = KrylovJL_GMRES())
    for algs in ((fd, Rosenbrock23()), (Rosenbrock23(), fd), (fdk, adk), (adk, fdk))
        integ = init(prob, CompositeAlgorithm(algs, i -> length(i.u)))
        step!(integ)
        resize!(integ, 2)
        integ.u[2] = 1.0
        integ.uprev[2] = 1.0
        u_modified!(integ, true)
        step!(integ)
        @test integ.cache.current == 2
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.u ≈ [0.5, 0.5]
    end
end

@testset "same-size resize! with a MatrixOperator jac_prototype" begin
    f!(du, u, p, t) = (du .= -u; nothing)
    jac!(J, u, p, t) = (J[1, 1] = -1; nothing)
    f = ODEFunction(f!; jac = jac!, jac_prototype = MatrixOperator(fill(-1.0, 1, 1)))
    prob = ODEProblem(f, [1.0], (0.0, 0.5))
    integ = init(prob, Rosenbrock23(); reltol = 1.0e-8, abstol = 1.0e-10)
    step!(integ)
    resize!(integ, 1)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u[1] ≈ exp(-0.5) rtol = 1.0e-6

    integ = init(prob, Rosenbrock23(); reltol = 1.0e-8, abstol = 1.0e-10)
    step!(integ)
    @test_throws ArgumentError resize!(integ, 2)
end

@testset "resize! of a composite with a fixed-size operator Jacobian" begin
    f!(du, u, p, t) = (du .= -u; nothing)
    jac!(J, u, p, t) = (foreach(k -> J[k, k] = -1, axes(J, 1)); nothing)
    operator_problem(n) = ODEProblem(
        ODEFunction(f!; jac = jac!, jac_prototype = MatrixOperator(Matrix(-1.0I, n, n))),
        ones(n), (0.0, 0.5)
    )

    alg = CompositeAlgorithm((Tsit5(), Rosenbrock23()), i -> length(i.u) == 1 ? 2 : 1)
    integ = init(operator_problem(1), alg; reltol = 1.0e-8, abstol = 1.0e-10)
    step!(integ)
    t1 = integ.t
    resize!(integ, 2)
    integ.u[2] = 0.375
    integ.uprev[2] = 0.375
    u_modified!(integ, true)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u ≈ [exp(-0.5), 0.375 * exp(-(0.5 - t1))] rtol = 1.0e-6

    @testset "Default solver with an unused fixed-size Jacobian" for op in (:resize, :delete, :append, :append_value)
        integ = init(operator_problem(4); reltol = 1.0e-9, abstol = 1.0e-10)
        step!(integ)
        t1 = integ.t
        if op === :delete
            deleteat!(integ, 4)
        elseif op === :append_value
            addat!(integ, 5:5, 0.375)
        else
            op === :resize ? resize!(integ, 5) : addat!(integ, 5:5)
            integ.u[5] = integ.uprev[5] = 0.375
            u_modified!(integ, true)
        end
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test all(k -> integ.sol.alg.algs[k] isa Vern7, integ.sol.alg_choice)
        expected = op === :delete ? fill(exp(-0.5), 3) :
            [fill(exp(-0.5), 4); 0.375 * exp(-(0.5 - t1))]
        @test integ.u ≈ expected rtol = 1.0e-8
    end

    integ = init(operator_problem(4), DefaultODEAlgorithm(stiffalgfirst = true))
    step!(integ)
    addat!(integ, 5:5, 0.375)
    @test_throws DimensionMismatch step!(integ)

    for (n, m) in ((1, 2), (2, 1))
        integ = init(operator_problem(n), CompositeAlgorithm((Tsit5(), Rosenbrock23()), _ -> 2))
        step!(integ)
        resize!(integ, m)
        integ.u .= 1
        integ.uprev .= 1
        u_modified!(integ, true)
        @test_throws DimensionMismatch step!(integ)
    end
end

@testset "resize! with a resizable operator Jacobian" begin
    f!(du, u, p, t) = (du .= -u; nothing)
    jv!(w, v, u, p, t) = (w .= .-v; nothing)
    J = FunctionOperator(
        jv!, [1.0], [1.0]; u = [1.0], p = SciMLBase.NullParameters(), t = 0.0,
        islinear = true, isconstant = true
    )
    prob = ODEProblem(ODEFunction(f!; jac_prototype = J), [1.0], (0.0, 0.5))
    alg = Rosenbrock23(linsolve = KrylovJL_GMRES())
    integ = init(prob, alg; reltol = 1.0e-8, abstol = 1.0e-10)
    step!(integ)
    t1 = integ.t
    resize!(integ, 2)
    integ.u[2] = 0.375
    integ.uprev[2] = 0.375
    u_modified!(integ, true)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u ≈ [exp(-0.5), 0.375 * exp(-(0.5 - t1))] rtol = 1.0e-5
end

@testset "Default solver defers sparse Jacobian preparation ($op)" for op in (:resize, :delete, :roundtrip)
    calls = Ref(0)
    function sparse_decay!(du, u, p, t)
        calls[] += 1
        du .= -p .* u
        p[2] > 1 && (du[1] += u[2])
        return nothing
    end
    ad = AutoSparse(
        AutoForwardDiff(); sparsity_detector = TracerLocalSparsityDetector(),
        coloring_algorithm = GreedyColoringAlgorithm()
    )
    n = op === :roundtrip ? 2 : 3
    rates = ones(n)
    tf = 0.5
    integ = init(
        ODEProblem(sparse_decay!, ones(n), (0.0, tf), rates),
        DefaultODEAlgorithm(autodiff = ad); reltol = 1.0e-8, abstol = 1.0e-10
    )
    DiffEqBase.full_cache(integ)
    before = calls[]
    if op === :roundtrip
        resize!(integ, 1)
        resize!(integ, 2)
        integ.u[2] = integ.uprev[2] = 1.0
    elseif op === :delete
        deleteat!(integ, 3)
    else
        resize!(integ, 2)
    end
    @test calls[] == before
    resize!(rates, 2)
    rates[2] = 2000.0
    u_modified!(integ, true)
    solve!(integ)
    slow, fast = exp(-tf), exp(-rates[2] * tf)
    @test integ.sol.retcode == ReturnCode.Success
    @test 4 in integ.sol.alg_choice
    @test integ.cache.cache4.J[1, 2] ≈ 1.0
    @test integ.u ≈ [slow + (slow - fast) / (rates[2] - 1), fast] rtol = 1.0e-7 atol = 1.0e-9
end

@testset "batched operator Jacobian on a matrix state" begin
    f!(du, u, p, t) = (du .= -u; nothing)
    jv!(w, v, u, p, t) = (w .= .-v; nothing)
    u0 = [1.0 2.0 3.0; 4.0 5.0 6.0]
    J = FunctionOperator(
        jv!, u0, u0; u = u0, p = SciMLBase.NullParameters(), t = 0.0,
        islinear = true, isconstant = true
    )
    prob = ODEProblem(ODEFunction(f!; jac_prototype = J), u0, (0.0, 0.5))
    sol = solve(prob, Rosenbrock23(linsolve = KrylovJL_GMRES()); reltol = 1.0e-8, abstol = 1.0e-10)
    @test sol.retcode == ReturnCode.Success
    @test sol.u[end] ≈ exp(-0.5) * u0 rtol = 1.0e-5
end

@testset "resize! with a Krylov linsolve and concrete_jac" begin
    f!(du, u, p, t) = (du .= -u; nothing)
    prob = ODEProblem(f!, [1.0], (0.0, 0.5))
    alg = Rosenbrock23(linsolve = KrylovJL_GMRES(), concrete_jac = true)
    integ = init(prob, alg; reltol = 1.0e-8, abstol = 1.0e-10)
    step!(integ)
    t1 = integ.t
    resize!(integ, 2)
    integ.u[2] = 1.0
    integ.uprev[2] = 1.0
    u_modified!(integ, true)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u ≈ [exp(-0.5), exp(-(0.5 - t1))] rtol = 1.0e-5

    # `BigFloat` entries of a freshly allocated matrix are undefined references.
    big_prob = ODEProblem(f!, BigFloat[1], (big"0.0", big"0.5"))
    for n in (1, 2)
        integ = init(big_prob, alg; reltol = 1.0e-8, abstol = 1.0e-10)
        step!(integ)
        t1 = integ.t
        resize!(integ, n)
        integ.u[2:n] .= 1
        integ.uprev[2:n] .= 1
        u_modified!(integ, true)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.u ≈ [exp(-0.5), exp(-(0.5 - t1))][1:n] rtol = 1.0e-5
    end
end

@testset "grown step history does not keep old memory" begin
    decay!(du, u, p, t) = (du .= -u; nothing)
    # Only `Trapezoid` has an `uprev3`.
    history(integ) = filter(!isnothing, (integ.uprev, integ.uprev2, integ.cache.uprev3))

    # A `Vector` that shrinks and grows again gets its old entries back.
    function grow(alg, leftover)
        t_grown = Ref(NaN)
        affect! = function (integ)
            t_grown[] = integ.t
            resize!(integ, 3)
            foreach(v -> v[3] = leftover, history(integ))
            resize!(integ, 2)
            resize!(integ, 3)
            @test all(v -> length(v) == 3 && iszero(v[3]), history(integ))
            integ.u[3] = 1.0
        end
        callback = DiscreteCallback((u, t, integ) -> isnan(t_grown[]) && t >= 0.5, affect!)
        prob = ODEProblem(decay!, [1.0, 2.0], (0.0, 1.0))
        sol = solve(prob, alg; callback, reltol = 1.0e-6, abstol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] ≈ [exp(-1), 2exp(-1), exp(t_grown[] - 1)] rtol = 1.0e-2
        return sol.u[end]
    end

    nlsolves = (NLNewton(), NonlinearSolveAlg(NewtonRaphson()))
    @testset "$(nameof(A)), $(nameof(typeof(nlsolve)))" for A in (ImplicitEuler, Trapezoid),
            nlsolve in nlsolves

        @test grow(A(; nlsolve), 1.0e77) == grow(A(; nlsolve), NaN)
    end
end

@testset "resize! keeps a state that is its own history" begin
    # Without dense output this solver uses one array for `u` and `uprev`.
    integ = init(
        ODEProblem(f, [3.0, 4.0, 5.0], (0.0, 1.0)), CarpenterKennedy2N54();
        dt = 0.125, save_everystep = false, calck = false
    )
    @test integ.uprev === integ.u
    resize!(integ, 2)
    resize!(integ, 3)
    @test integ.u == [3.0, 4.0, 5.0]
end

# On Julia 1.10, `zero` of a `Vector{Vector{Float64}}` throws, so the outer type defines its own.
struct Blocks <: AbstractVector{Vector{Float64}}
    data::Vector{Vector{Float64}}
end
Base.size(u::Blocks) = size(u.data)
Base.getindex(u::Blocks, i::Int) = u.data[i]
Base.setindex!(u::Blocks, x, i::Int) = (u.data[i] = x)
Base.similar(::Blocks, ::Type{Vector{Float64}}, dims::Dims{1}) =
    Blocks(Vector{Vector{Float64}}(undef, dims))
Base.zero(u::Blocks) = Blocks(map(zero, u.data))
Base.resize!(u::Blocks, n::Integer) = (resize!(u.data, n); u)

@testset "resize! with a state of vectors" begin
    ones!(du, u, p, t) = (foreach(j -> du[j] = ones(length(u[j])), eachindex(u)); nothing)
    integ = init(
        ODEProblem(ones!, Blocks([[1.0, 2.0], [3.0, 4.0]]), (0.0, 1.0)), Euler();
        dt = 0.125, save_everystep = false, internalnorm = (x, t) -> maximum(maximum, x)
    )
    step!(integ)
    resize!(integ, 3)
    for c in SciMLBase.full_cache(integ)
        c isa Blocks && !isassigned(c.data, 3) && (c[3] = zeros(3))
    end
    integ.u[3] = [5.0, 6.0, 7.0]
    u_modified!(integ, true)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u == [[2.0, 3.0], [4.0, 5.0], [5.875, 6.875, 7.875]]
end

@testset "resize! with a VectorOfArray state" begin
    # `length` counts the numbers, and `resize!` sets the number of inner vectors.
    decay!(du, u, p, t) = (foreach(j -> du.u[j] .= .-u.u[j], eachindex(u.u)); nothing)
    prob = ODEProblem(decay!, VectorOfArray([[1.0], [2.0]]), (0.0, 1.0))
    @testset "$(nameof(typeof(alg)))" for alg in (Euler(), Tsit5(), CarpenterKennedy2N54())
        integ = init(prob, alg; dt = 0.125, adaptive = false, save_everystep = false)
        step!(integ)
        resize!(integ, 3)
        for c in SciMLBase.full_cache(integ)
            c isa VectorOfArray && !isassigned(c.u, 3) && (c.u[3] = [0.0])
        end
        integ.u.u[3] = [2.0]
        u_modified!(integ, true)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test only(integ.u.u[3]) ≈ 2exp(-0.875) rtol = (alg isa Euler ? 0.1 : 1.0e-3)
    end
end

@enum Health healthy infected recovered

@testset "resize! with an enum state" begin
    heal!(unew, u, p, t) = (unew .= ifelse.(u .== infected, recovered, u); nothing)
    alg = FunctionMap()
    @testset "$(nameof(typeof(a)))" for a in
        (alg, CompositeAlgorithm((alg, alg), _ -> 1), CompositeAlgorithm(ntuple(_ -> alg, 6), _ -> 1))

        integ = init(DiscreteProblem(heal!, [healthy, infected], (0, 3)), a; dt = 1)
        step!(integ)
        resize!(integ, 3)
        integ.u[3] = infected
        u_modified!(integ, true)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.u == [healthy, recovered, recovered]
    end
end

@testset "resize! with mixed-unit states" begin
    f!(du, u, p, t) = (
        for j in eachindex(u)
            du[j] = -u[j] / 1.0u"s"
        end; nothing
    )
    integ = init(
        ODEProblem(f!, Quantity{Float64}[1.0u"m", 2.0u"kg"], (0.0u"s", 1.0u"s")),
        Tsit5(); dt = 0.125u"s", adaptive = false
    )
    step!(integ)
    resize!(integ, 3)
    integ.u[3] = 1.0u"m"
    u_modified!(integ, true)
    solve!(integ)
    @test integ.sol.retcode == ReturnCode.Success
    @test integ.u[1] ≈ 1.0u"m" * exp(-1.0) rtol = 1.0e-3
    @test integ.u[2] ≈ 2.0u"kg" * exp(-1.0) rtol = 1.0e-3
    @test integ.u[3] ≈ 1.0u"m" * exp(-0.875) rtol = 1.0e-3
end

@testset "resize! twice on a VectorOfArray state" begin
    decay!(du, u, p, t) = (foreach(j -> du.u[j] .= .-u.u[j], eachindex(u.u)); nothing)
    integ = init(
        ODEProblem(decay!, VectorOfArray([[1.0], [2.0]]), (0.0, 1.0)),
        Tsit5(); dt = 0.125, adaptive = false
    )
    step!(integ)
    resize!(integ, 3)
    resize!(integ, 2)
    @test length(integ.u.u) == 2
    resize!(integ, 3)
    resize!(integ, 4)
    @test length(integ.u.u) == 4
end


@testset "resize! with a 1D VectorOfArray of 0-D arrays" begin
    decay_voa!(du, u, p, t) = (foreach(j -> du.u[j][] = -u.u[j][], eachindex(u.u)); nothing)
    for alg in (Euler(), Tsit5(), CarpenterKennedy2N54())
        u0 = VectorOfArray([fill(1.0), fill(2.0)])
        integ = init(
            ODEProblem(decay_voa!, u0, (0.0, 1.0)), alg;
            dt = 0.125, adaptive = false, save_everystep = false, calck = false
        )
        step!(integ)
        resize!(integ, 3)
        for c in SciMLBase.full_cache(integ)
            c isa VectorOfArray && !isassigned(c.u, 3) && (c.u[3] = fill(0.0))
        end
        integ.u.u[3] = fill(2.0)
        u_modified!(integ, true)
        solve!(integ)
        @test integ.sol.retcode == ReturnCode.Success
        @test integ.u.u[3][] ≈ 2exp(-0.875) rtol = (alg isa Euler ? 0.1 : 1.0e-3)
    end
end
