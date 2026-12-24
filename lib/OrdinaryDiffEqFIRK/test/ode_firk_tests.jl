using OrdinaryDiffEqFIRK, DiffEqDevTools, Test, LinearAlgebra
using RecursiveArrayTools: ArrayPartition
using SparseArrays
import LinearSolve
using LinearSolve: LUFactorization
using OrdinaryDiffEqTsit5: AutoTsit5
using ADTypes: AutoFiniteDiff
import ODEProblemLibrary: prob_ode_linear, prob_ode_2Dlinear, prob_ode_vanderpol, prob_ode_rober

testTol = 0.5

@testset "Sparse FIRK stage matrix assembly" begin
    J = sparse([1, 1, 2], [1, 2, 3], [2.0, 0.0, 4.0], 3, 3)
    for (mass_matrix, scale) in (
            (sparse([3, 2], [1, 2], [5.0, 0.0], 3, 3), -2.5),
            (I, -2.5), (I, -2.5 - 0.4im),
            (Diagonal([1.2, 0.5, 0.8]), -2.5),
            (Diagonal([1.2, 0.5, 0.8]), -2.5 - 0.4im),
        )
        T = scale isa Complex ? ComplexF64 : Float64
        W = similar(J, T)
        expected = similar(J, T)
        OrdinaryDiffEqFIRK.firk_W!(W, J, mass_matrix, scale)
        @inbounds for II in CartesianIndices(J)
            expected[II] = muladd(scale, mass_matrix[Tuple(II)...], J[II])
        end

        if scale isa Complex
            # Complex muladd can round differently in the two loops.
            @test W ≈ expected rtol = 2eps(Float64)
        else
            @test W == expected
            # entrywise setindex! densifies the pattern with signed zeros on
            # complex scales; on real scales the merged pattern is identical
            @test all(c -> nzrange(W, c) == nzrange(expected, c), axes(W, 2))
            @test rowvals(W) == rowvals(expected)
        end
    end
end

@testset "Sparse FIRK stages with moving Jacobian entries" begin
    dt = 1 / 8
    entry(t) = t < dt ? (4, 2) : (1, 3)
    function jacobian(t)
        J = spdiagm(-1 => zeros(3), 0 => zeros(4))
        J[entry(t)...] = 8
        return J
    end
    before, after = jacobian(0), jacobian(dt)
    positions(A) = findnz(A)[1:2]
    @test nonzeros(before) == nonzeros(after)
    @test positions(before) != positions(after)

    function f!(du, u, p, t)
        row, col = entry(t)
        fill!(du, 1)
        du[row] += 8 * (u[col] - t)
        return nothing
    end
    jac!(J, u, p, t) = copyto!(J, t < dt ? before : after)
    prototype = copy(before)
    fill!(nonzeros(prototype), 0)
    prob = ODEProblem(
        ODEFunction(f!; jac = jac!, jac_prototype = prototype), zeros(4), (0.0, 2dt)
    )
    for alg in (RadauIIA3(), RadauIIA5())
        integ = init(prob, alg; dt, adaptive = false, maxiters = 4)
        cache = integ.cache
        W = alg isa RadauIIA3 ? cache.W1 : cache.W2
        @test positions(W) == positions(prototype)
        @test all(iszero, nonzeros(W))
        step!(integ)
        @test positions(W) == positions(before)
        sol = solve!(integ)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 2dt
        @test sol.u[end] ≈ fill(2dt, 4) rtol = 100eps(Float64)
        @test positions(W) == positions(after)

        tab = cache.tab
        z = complex(tab.α, tab.β) / dt
        stages = alg isa RadauIIA3 ? ((cache.linsolve, z),) :
            ((cache.linsolve1, tab.γ / dt), (cache.linsolve2, z))
        for (linsolve, shift) in stages
            A = Matrix(after) - shift * I
            b = collect(eltype(linsolve.b), 1:4)
            linsolve.b = b
            result = LinearSolve.solve!(linsolve)
            @test result.retcode == ReturnCode.Success
            x = result.u
            scale = opnorm(A, Inf) * norm(x, Inf) + norm(b, Inf)
            @test norm(A * x - b, Inf) <= 50eps(Float64) * scale
        end
    end
end

@testset "Sparse FIRK solves vs dense jac_prototype" begin
    n = 50
    function firk_test_lin!(du, u, p, t)
        @inbounds for i in 1:n
            du[i] = -100u[i] + (i > 1 ? 10u[i - 1] : 0) + (i < n ? 10u[i + 1] : 0)
        end
    end
    J = spdiagm(
        -1 => fill(10.0, n - 1), 0 => fill(-100.0, n), 1 => fill(10.0, n - 1)
    )
    mass_matrix = spdiagm(0 => collect(range(0.8, 1.2; length = n)))
    u0 = ones(n)
    tspan = (0.0, 0.1)
    ts = [0.01, 0.05, 0.1]
    for (mm_sparse, mm_dense) in (
                (I, I), (mass_matrix, Matrix(mass_matrix)),
            ), alg in (
                RadauIIA3(), RadauIIA5(), RadauIIA9(),
                AdaptiveRadau(), AdaptiveRadau(threading = true),
            )
        prob_sparse = ODEProblem(
            ODEFunction(firk_test_lin!; jac_prototype = J, mass_matrix = mm_sparse),
            u0, tspan
        )
        prob_dense = ODEProblem(
            ODEFunction(
                firk_test_lin!;
                jac_prototype = Matrix(J), mass_matrix = mm_dense
            ),
            u0, tspan
        )
        sol_sparse = solve(
            prob_sparse, alg; abstol = 1.0e-8, reltol = 1.0e-8,
            save_everystep = true, dense = true
        )
        sol_dense = solve(
            prob_dense, alg; abstol = 1.0e-8, reltol = 1.0e-8,
            save_everystep = true, dense = true
        )
        @test sol_sparse.retcode == ReturnCode.Success
        @test sol_sparse.u[end] ≈ sol_dense.u[end] atol = 1.0e-6
        # Dense-output interpolation can differ between the sparse and dense LU
        # paths by more than the solver tolerance (≈2e-5 for AdaptiveRadau here).
        for t in ts
            @test all(isapprox.(sol_sparse(t), sol_dense(t); atol = 1.0e-4))
        end
    end
end

@testset "AdaptiveRadau rebuilds stage matrices at an order change" begin
    n = 50
    J = spdiagm(
        -1 => fill(10.0, n - 1), 0 => fill(-100.0, n), 1 => fill(10.0, n - 1)
    )
    linear!(du, u, p, t) = mul!(du, J, u)
    for threading in (false, true)
        f = ODEFunction(linear!; jac_prototype = copy(J))
        prob = ODEProblem(f, ones(n), (0.0, 0.1))
        integ = init(prob, AdaptiveRadau(; threading); abstol = 1.0e-8, reltol = 1.0e-8)
        for _ in 1:15
            step!(integ)
            integ.cache.num_stages == 5 && break
        end
        @test integ.cache.num_stages == 5
        failed_newton = integ.stats.nnonlinconvfail
        t_before, u_before = integ.t, copy(integ.u)
        step!(integ)
        @test integ.stats.nnonlinconvfail == failed_newton
        exact = exp(Matrix(J) * (integ.t - t_before)) * u_before
        @test all(isapprox.(integ.u, exact; atol = 1.0e-8))
    end
end

for prob in [prob_ode_linear, prob_ode_2Dlinear]
    sim21 = test_convergence(1 .// 2 .^ (6:-1:3), prob, RadauIIA5(), dense_errors = true)
    @test sim21.𝒪est[:final] ≈ 5 atol = testTol
    @test sim21.𝒪est[:L2] ≈ 4 atol = testTol
end

sim21 = test_convergence(1 ./ 2 .^ (2.5:-1:0.5), prob_ode_linear, RadauIIA9(), dense_errors = true)
@test sim21.𝒪est[:final] ≈ 8 atol = testTol
@test sim21.𝒪est[:L2] ≈ 6 atol = testTol

sim21 = test_convergence(1 ./ 2 .^ (2.5:-1:0.5), prob_ode_2Dlinear, RadauIIA9(), dense_errors = true)
@test sim21.𝒪est[:final] ≈ 8 atol = testTol
@test sim21.𝒪est[:L2] ≈ 6 atol = testTol

using GenericSchur

prob_ode_linear_big = remake(
    prob_ode_linear, u0 = big.(prob_ode_linear.u0), tspan = big.(prob_ode_linear.tspan)
)
prob_ode_2Dlinear_big = remake(
    prob_ode_2Dlinear, u0 = big.(prob_ode_2Dlinear.u0),
    tspan = big.(prob_ode_2Dlinear.tspan)
)

#non-threaded tests
for i in [5, 9, 13, 17, 21, 25], prob in [prob_ode_linear_big, prob_ode_2Dlinear_big]
    dts = 1 ./ 2 .^ (4.25:-1:0.25)
    local sim21 = test_convergence(dts, prob, AdaptiveRadau(min_order = i, max_order = i), dense_errors = true)
    @test sim21.𝒪est[:final] ≈ i atol = testTol
    @test sim21.𝒪est[:L2] ≈ ((i + 3) ÷ 2) atol = testTol
end

#threaded tests
using OrdinaryDiffEqCore
for i in [5, 9, 13, 17, 21, 25], prob in [prob_ode_linear_big, prob_ode_2Dlinear_big]

    dts = 1 ./ 2 .^ (4.25:-1:0.25)
    local sim21 = test_convergence(
        dts,
        prob,
        AdaptiveRadau(min_order = i, max_order = i, threading = OrdinaryDiffEqCore.BaseThreads()), dense_errors = true
    )
    @test sim21.𝒪est[:final] ≈ i atol = testTol
    @test sim21.𝒪est[:L2] ≈ ((i + 3) ÷ 2) atol = testTol
end

# Create Van der Pol stiff problem using the same ordering as ODEProblemLibrary
# New implementation: u[1] = x, u[2] = y, p[1] = μ
# Initial conditions: [x, y] = [sqrt(3), 0] (matching original [sys.x => sqrt(3), sys.y => 0])
function vanderpol_firk(du, u, p, t)
    x, y = u[1], u[2]
    μ = p[1]
    du[1] = y                           # dx/dt = y
    du[2] = μ * ((1 - x^2) * y - x)     # dy/dt = μ * ((1 - x^2) * y - x)
    return
end

function vanderpol_firk(u, p, t)
    x, y = u[1], u[2]
    μ = p[1]
    return [
        y,                           # dx/dt = y
        μ * ((1 - x^2) * y - x),
    ]     # dy/dt = μ * ((1 - x^2) * y - x)
end

# test adaptivity
for iip in (true, false)
    vanstiff = ODEProblem{iip}(vanderpol_firk, [sqrt(3), 0.0], (0.0, 1.0), [1.0e6])
    sol = solve(vanstiff, RadauIIA5())
    if iip
        @test sol.stats.naccept + sol.stats.nreject > sol.stats.njacs # J reuse
        @test sol.stats.njacs < sol.stats.nw # W reuse
    end
    @test length(sol.t) < 150
    @test SciMLBase.successful_retcode(sol)
    sol_temp = solve(remake(vanstiff, p = [1.0e7]), RadauIIA5())
    @test length(sol_temp.t) < 150
    @test SciMLBase.successful_retcode(sol_temp)
    sol_temp2 = solve(remake(vanstiff, p = [1.0e7]), reltol = [1.0e-6, 1.0e-4], RadauIIA5())
    @test length(sol_temp2.t) < 180
    @test SciMLBase.successful_retcode(sol_temp2)
    sol_temp3 = solve(
        remake(vanstiff, p = [1.0e7]), RadauIIA5(), reltol = 1.0e-9,
        abstol = 1.0e-9
    )
    @test length(sol_temp3.t) < 970
    @test SciMLBase.successful_retcode(sol_temp3)
    sol_temp4 = solve(remake(vanstiff, p = [1.0e9]), RadauIIA5())
    @test length(sol_temp4.t) < 170
    @test SciMLBase.successful_retcode(sol_temp4)
    sol_temp5 = solve(remake(vanstiff, p = [1.0e10]), RadauIIA5())
    @test length(sol_temp5.t) < 190
    @test SciMLBase.successful_retcode(sol_temp5)
end

##Tests for RadauIIA3
for prob in [prob_ode_linear, prob_ode_2Dlinear]
    dts = 1 ./ 2 .^ (8:-1:1)
    sim = test_convergence(dts, prob, RadauIIA3(), dense_errors = true)
    @test sim.𝒪est[:final] ≈ 3 atol = 0.25
    @test sim.𝒪est[:L2] ≈ 3 atol = 0.25
end

# GL4 on the convergence tests
for prob in [prob_ode_linear, prob_ode_2Dlinear]
    dts = Float64.(1 ./ 2 .^ (5:-1:2))
    sim = test_convergence(
        dts,
        prob,
        GaussLegendre(num_stages = 2; maxiters = 100);
        dense_errors = false,
        abstol = 1.0e-12,
        reltol = 1.0e-12,
    )
    @test sim.𝒪est[:final] ≈ 4 atol = testTol
end

# GL6 on the 2D linear problem only due to scalar log–log slope being noisier at high order
dts = Float64.(1 ./ 2 .^ (5:-1:2))
sim_gl3 = test_convergence(
    dts,
    prob_ode_2Dlinear,
    GaussLegendre(num_stages = 3; maxiters = 100);
    dense_errors = false,
    abstol = 1.0e-12,
    reltol = 1.0e-12,
)
@test sim_gl3.𝒪est[:final] ≈ 6 atol = testTol

@testset "GaussLegendre with one stage is fixed-step" begin
    @test !SciMLBase.isadaptive(GaussLegendre(num_stages = 1))
    @test SciMLBase.isadaptive(GaussLegendre(num_stages = 2))
    sol = solve(prob_ode_linear, GaussLegendre(num_stages = 1); dt = 1 // 64)
    @test SciMLBase.successful_retcode(sol)
end

# GaussLegendre: fixed-step accuracy at s = 4 (order 8)
@testset "GaussLegendre fixed-dt accuracy (s = 4)" begin
    s = 4
    alg = GaussLegendre(num_stages = s; maxiters = 100)
    sol = solve(
        prob_ode_linear, alg; adaptive = false, dt = 1 // 256,
        abstol = 1.0e-14, reltol = 1.0e-14
    )
    @test SciMLBase.successful_retcode(sol)
    exact = prob_ode_linear.u0 * exp(1.01 * (sol.t[end] - sol.t[1]))
    @test isapprox(sol.u[end], exact; rtol = 1.0e-9, atol = 1.0e-12)
end

# GaussLegendre: adaptive stepping hits requested tolerance on scalar linear prob
@testset "GaussLegendre adaptive matches tolerance" begin
    for s in 2:4
        reltol = 1.0e-6
        abstol = 1.0e-9
        sol = solve(
            prob_ode_linear, GaussLegendre(num_stages = s);
            reltol, abstol
        )
        @test SciMLBase.successful_retcode(sol)
        exact = prob_ode_linear.u0 * exp(1.01 * (sol.t[end] - sol.t[1]))
        @test isapprox(sol.u[end], exact; rtol = 1.0e-3, atol = 1.0e-6)
    end
end

@testset "GaussLegendre adaptive tightens step count when tol tightens" begin
    s = 3
    sol_loose = solve(
        prob_ode_linear, GaussLegendre(num_stages = s);
        reltol = 1.0e-3, abstol = 1.0e-6
    )
    sol_tight = solve(
        prob_ode_linear, GaussLegendre(num_stages = s);
        reltol = 1.0e-8, abstol = 1.0e-10
    )
    @test length(sol_tight.t) >= length(sol_loose.t)
end

sol_gl_2d = solve(
    prob_ode_2Dlinear, GaussLegendre(num_stages = 3); reltol = 1.0e-5, abstol = 1.0e-8
)
@test SciMLBase.successful_retcode(sol_gl_2d)

# test adaptivity
for iip in (true, false)
    vanstiff = ODEProblem{iip}(vanderpol_firk, [sqrt(3), 0], (0.0, 1.0), [1.0e6])
    sol = solve(vanstiff, RadauIIA3())
    if iip
        @test sol.stats.naccept + sol.stats.nreject > sol.stats.njacs # J reuse
        @test sol.stats.njacs < sol.stats.nw # W reuse
    end
    @test length(sol.t) < 5000 # the error estimate is not very good
    @test SciMLBase.successful_retcode(sol)
end

@testset "RadauIIA3 in place and out of place transform the tolerance alike" begin
    vdp!(du, u, p, t) = (du[1] = u[2]; du[2] = 10 * ((1 - u[1]^2) * u[2] - u[1]); nothing)
    vdp(u, p, t) = [u[2], 10 * ((1 - u[1]^2) * u[2] - u[1])]
    kw = (; reltol = 1.0e-4, abstol = 1.0e-4)
    iip = solve(ODEProblem(vdp!, [2.0, 0.0], (0.0, 10.0)), RadauIIA3(); kw...)
    oop = solve(ODEProblem(vdp, [2.0, 0.0], (0.0, 10.0)), RadauIIA3(); kw...)
    @test SciMLBase.successful_retcode(iip)
    @test SciMLBase.successful_retcode(oop)
    @test iip.t[end] == oop.t[end] == 10.0
    @test abs(iip.stats.naccept - oop.stats.naccept) < 0.05 * oop.stats.naccept
end

@testset "AdaptiveRadau initializes every stage-value slot" begin
    # `integrator.k[3:end]` holds one stage value per possible stage; the extrapolated
    # initial guess reads all `num_stages` of them, so the slots above the starting stage
    # count are read as soon as the controller raises the order. Leave dirty blocks in the
    # allocator's free lists first, or an uninitialized slot can come back zeroed by luck.
    poison() = sum(sum, [fill(NaN, 2) for _ in 1:50_000])
    @test isnan(poison())
    GC.gc(false)
    vanstiff = ODEProblem(vanderpol_firk, [sqrt(3), 0.0], (0.0, 1.0), [1.0e6])
    integ = init(vanstiff, AdaptiveRadau())
    @test all(x -> all(iszero, x), integ.k[3:(integ.kshortsize)])
end

@testset "AdaptiveRadau as a composite member (#4367)" begin
    f_comp = (du, u, p, t) -> (du[1] = -1000u[1] + u[2]; du[2] = u[1] - 2u[2]; nothing)
    prob_comp = ODEProblem(f_comp, [1.0, 1.0], (0.0, 1.0))

    integ = init(prob_comp, AutoTsit5(AdaptiveRadau(); stiffalgfirst = true))
    @test integ isa SciMLBase.DEIntegrator

    bare = init(prob_comp, AdaptiveRadau())
    @test integ.kshortsize == bare.kshortsize
end

@testset "AdaptiveRadau dense output across stage-count changes" begin
    f!(du, u, p, t) = (du .= cos(t) .* u; nothing)
    f(u, p, t) = cos(t) .* u
    exact(t) = exp(sin(t)) .* [1.0, 2.0]
    for prob in (ODEProblem(f!, [1.0, 2.0], (0.0, 4.0)), ODEProblem(f, [1.0, 2.0], (0.0, 4.0)))
        sol = solve(prob, AdaptiveRadau(); reltol = 1.0e-8, abstol = 1.0e-10)
        @test maximum(maximum(abs.(sol(t) - exact(t))) for t in 0:0.01:4) < 1.0e-5
        @test sol.stats.naccept < 40
    end
end

@testset "AdaptiveRadau dense output for mass-matrix DAEs (#5027)" begin
    # x' = -x + z, 0 = x - 2z  =>  x(t) = exp(-t/2), z(t) = x(t) / 2
    M = [1.0 0.0; 0.0 0.0]
    fiip = ODEFunction((du, u, p, t) -> (du[1] = -u[1] + u[2]; du[2] = u[1] - 2u[2]; nothing); mass_matrix = M)
    foop = ODEFunction((u, p, t) -> [-u[1] + u[2], u[1] - 2u[2]]; mass_matrix = M)
    for f in (fiip, foop)
        prob = ODEProblem(f, [1.0, 0.5], (0.0, 5.0))
        sol = solve(prob, AdaptiveRadau(); reltol = 1.0e-8, abstol = 1.0e-8)
        @test maximum(abs(sol(t)[1] - exp(-t / 2)) for t in 0:0.01:5) < 1.0e-6
        @test maximum(abs(sol(t)[2] - exp(-t / 2) / 2) for t in 0:0.01:5) < 1.0e-6
    end
end

@testset "AdaptiveRadau Newton tolerance follows the stage count" begin
    prob = prob_ode_rober
    ref = solve(prob, RadauIIA5(); abstol = 1.0e-12, reltol = 1.0e-12, save_everystep = false)
    for alg in (AdaptiveRadau(), AdaptiveRadau(; min_order = 13, max_order = 13))
        sol = solve(prob, alg; abstol = 1.0e-8, reltol = 1.0e-8, save_everystep = false)
        @test sol.retcode == ReturnCode.Success
        @test sol.stats.naccept < 500
        @test sol.u[end][3] ≈ ref.u[end][3] rtol = 1.0e-7
        @test abs(sum(sol.u[end]) - 1) < 1.0e-8
    end
    vdp!(du, u, p, t) = (du[1] = u[2]; du[2] = 100 * ((1 - u[1]^2) * u[2] - u[1]); nothing)
    vdp = ODEProblem(vdp!, [2.0, 0.0], (0.0, 2.0))
    scalar = solve(vdp, AdaptiveRadau(); reltol = 1.0e-6, abstol = 1.0e-7)
    @test solve(vdp, AdaptiveRadau(); reltol = [1.0e-6, 1.0e-6], abstol = [1.0e-7, 1.0e-7]).u == scalar.u
end

@testset "FIRK stiff member of an AutoSwitch composite (#4364)" begin
    function rober_firk!(du, u, p, t)
        y1, y2, y3 = u
        du[1] = -0.04 * y1 + 1.0e4 * y2 * y3
        du[2] = 0.04 * y1 - 1.0e4 * y2 * y3 - 3.0e7 * y2^2
        du[3] = 3.0e7 * y2^2
        return nothing
    end
    prob_rober = ODEProblem(rober_firk!, [1.0, 0.0, 0.0], (0.0, 1.0e5))
    reference = solve(prob_rober, RadauIIA5(); abstol = 1.0e-10, reltol = 1.0e-10).u[end]

    for stiffalg in (
            RadauIIA3(autodiff = AutoFiniteDiff()),
            RadauIIA5(autodiff = AutoFiniteDiff()),
            AdaptiveRadau(autodiff = AutoFiniteDiff()),
        )
        sol = solve(prob_rober, AutoTsit5(stiffalg); abstol = 1.0e-8, reltol = 1.0e-8)
        @test sol.retcode == ReturnCode.Success
        @test count(==(2), sol.alg_choice) > 0
        @test sol.u[end] ≈ reference rtol = 1.0e-4
    end

    integ = init(
        prob_rober, AutoTsit5(AdaptiveRadau(autodiff = AutoFiniteDiff()); stiffalgfirst = true)
    )
    @test @inferred(OrdinaryDiffEqCore.get_current_adaptive_order(integ.alg.algs[2], integ.cache)) isa Int
end

@testset "In-place solve with a vector abstol" begin
    f!(du, u, p, t) = (du .= -u; nothing)
    prob = ODEProblem(f!, [1.0, 2.0], (0.0, 1.0))
    for alg in (RadauIIA3(), RadauIIA5(), RadauIIA9(), AdaptiveRadau(), GaussLegendre()),
            reltol in (1.0e-6, [1.0e-6, 1.0e-6])

        sol = solve(prob, alg; abstol = [1.0e-8, 1.0e-6], reltol)
        @test sol.retcode == ReturnCode.Success
        @test sol.u[end] ≈ exp(-1) .* [1.0, 2.0] rtol = 1.0e-5
    end
    vdp!(du, u, p, t) = (du[1] = u[2]; du[2] = 100 * ((1 - u[1]^2) * u[2] - u[1]); nothing)
    prob = ODEProblem(vdp!, [2.0, 0.0], (0.0, 2.0))
    for alg in (RadauIIA3(), RadauIIA5(), RadauIIA9(), AdaptiveRadau(), GaussLegendre())
        scalar = solve(prob, alg; reltol = 1.0e-6, abstol = 1.0e-7)
        for reltol in (1.0e-6, [1.0e-6, 1.0e-6])
            @test solve(prob, alg; reltol, abstol = [1.0e-7, 1.0e-7]).u == scalar.u
        end
    end
    noop!(du, u, p, t) = nothing
    prob = ODEProblem(noop!, Float64[], (0.0, 1.0))
    for alg in (RadauIIA3(), RadauIIA5(), RadauIIA9(), AdaptiveRadau(), GaussLegendre()),
            adaptive in (false, true)

        @test solve(prob, alg; dt = 0.1, adaptive).retcode == ReturnCode.Success
    end
end

@testset "Structured state with scalar tolerances" begin
    f = ODEFunction((du, u, p, t) -> (du .= -u; nothing); jac = (J, u, p, t) -> (J .= -I(4); nothing))
    prob = ODEProblem(f, Diagonal([1.0, 2.0]), (0.0, 1.0))
    for alg in (RadauIIA3(), RadauIIA5(), RadauIIA9(), AdaptiveRadau(), GaussLegendre()),
            adaptive in (false, true)

        sol = solve(prob, alg; dt = 0.01, adaptive, reltol = 1.0e-8, abstol = 1.0e-10)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end] ≈ exp(-1) * Diagonal([1.0, 2.0]) atol = 1.0e-6
    end
end

@testset "Partitioned structured state with scalar tolerances" begin
    f = ODEFunction((du, u, p, t) -> (du .= -u; nothing); jac = (J, u, p, t) -> (J .= -I(length(u)); nothing))
    u0 = ArrayPartition([3.0], Diagonal([1.0, 2.0]))
    prob = ODEProblem(f, u0, (0.0, 1.0))
    for alg in (RadauIIA3(), RadauIIA5(), RadauIIA9(), AdaptiveRadau(), GaussLegendre()),
            adaptive in (false, true)

        sol = solve(prob, alg; dt = 0.01, adaptive, reltol = 1.0e-8, abstol = 1.0e-10)
        @test sol.retcode == ReturnCode.Success
        @test sol.t[end] == 1.0
        @test sol.u[end][1] ≈ exp(-1) * 3.0 atol = 1.0e-6
        @test sol.u[end][2] ≈ exp(-1) * 1.0 atol = 1.0e-6
        @test sol.u[end][3] ≈ exp(-1) * 2.0 atol = 1.0e-6
    end
end

@testset "AdaptiveRadau stage recomputation with cached tolerances" begin
    prob = ODEProblem((du, u, p, t) -> (du .= -u; nothing), [1.0, 2.0], (0.0, 1.0))
    for reltol in (1.0e-6, [1.0e-6, 1.0e-6]), abstol in (1.0e-7, [1.0e-7, 1.0e-7])
        integ = init(prob, AdaptiveRadau(); dt = 0.1, adaptive = true, reltol, abstol)
        step!(integ)
        OrdinaryDiffEqCore._ode_addsteps!(integ, integ.cache)
        @test integ.t > 0
        @test all(isfinite, integ.u)
    end
end

@testset "Dense output with extrapolant = :constant" begin
    f!(du, u, p, t) = (du .= cos(t) .* u; nothing)
    f(u, p, t) = cos(t) .* u
    exact(t) = exp(sin(t)) .* [1.0, 2.0]
    for prob in (ODEProblem(f!, [1.0, 2.0], (0.0, 4.0)), ODEProblem(f, [1.0, 2.0], (0.0, 4.0))),
            alg in (RadauIIA3, RadauIIA5, RadauIIA9, AdaptiveRadau, GaussLegendre)

        sol = solve(prob, alg(extrapolant = :constant); reltol = 1.0e-8, abstol = 1.0e-10, saveat = 0.01)
        @test maximum(maximum(abs.(u .- exact(t))) for (t, u) in zip(sol.t, sol.u)) < 1.0e-5
    end
end

@testset "Dense output of a step the error test rejects" begin
    # discontinuity searches interpolate the rejected step
    f!(du, u, p, t) = (du .= cos(t) .* u; nothing)
    f(u, p, t) = cos(t) .* u
    exact(t) = exp(sin(t))
    for fun in (f!, f), alg in (RadauIIA3(), RadauIIA5(), RadauIIA9(), AdaptiveRadau())
        integ = init(ODEProblem(fun, [1.0], (0.0, 4.0)), alg; dt = 0.01, reltol = 1.0e-10, abstol = 1.0e-10)
        @test all(i -> isassigned(integ.k, i), eachindex(integ.k))
        for _ in 1:3
            step!(integ)
        end
        set_proposed_dt!(integ, 0.4)
        OrdinaryDiffEqCore.loopheader!(integ)
        OrdinaryDiffEqCore.perform_step!(integ, integ.cache)
        @test !integ.force_stepfail
        @test OrdinaryDiffEqCore.get_EEst(integ) > 1
        (; t, dt, uprev, u, k, cache) = integ
        interp(θ) = OrdinaryDiffEqCore.ode_interpolant(θ, dt, uprev, u, k, cache, nothing, Val{0}, nothing)
        @test interp(1.0) == u
        @test maximum(abs(interp(θ)[1] - exact(t + θ * dt)) for θ in 0.1:0.1:0.9) < 1.0e-2
        if cache isa OrdinaryDiffEqFIRK.RadauIIA5Cache
            @test interp(cache.tab.c1) ≈ uprev + cache.z1
            @test interp(cache.tab.c2) ≈ uprev + cache.z2
        end

        # PIDController accepts this step with EEst > 1
        ctrl = OrdinaryDiffEqCore.PIDController(1.0, 0.0; limiter = _ -> 1.25)
        integ = init(ODEProblem(fun, [1.0], (0.0, 4.0)), alg; dt = 0.01, reltol = 1.0e-8, abstol = 1.0e-8, controller = ctrl)
        while OrdinaryDiffEqCore.get_EEst(integ) <= 1 && integ.t < 4
            step!(integ)
        end
        @test OrdinaryDiffEqCore.get_EEst(integ) > 1
        @test integ(integ.t) ≈ integ.u
    end
end

@testset "Out-of-place AdaptiveRadau with a mass matrix" begin
    M = Diagonal([2.0, 0.5])
    fiip = ODEFunction((du, u, p, t) -> (du .= [-u[1] + cos(t), -u[2] + u[1]]; nothing); mass_matrix = M)
    foop = ODEFunction((u, p, t) -> [-u[1] + cos(t), -u[2] + u[1]]; mass_matrix = M)
    iip = solve(ODEProblem(fiip, [1.0, 0.0], (0.0, 2.0)), AdaptiveRadau(); reltol = 1.0e-8, abstol = 1.0e-10)
    oop = solve(ODEProblem(foop, [1.0, 0.0], (0.0, 2.0)), AdaptiveRadau(); reltol = 1.0e-8, abstol = 1.0e-10)
    @test oop.retcode == ReturnCode.Success
    @test oop.u[end] ≈ iip.u[end] rtol = 1.0e-8
end

# Solves with `\` and reports `Failure` on call number `fail_at`
struct FailNthLdiv <: LinearSolve.SciMLLinearSolveAlgorithm
    calls::Threads.Atomic{Int}
    fail_at::Int
    singular_at::Int
end
FailNthLdiv(fail_at; singular_at = 0) = FailNthLdiv(Threads.Atomic{Int}(0), fail_at, singular_at)
LinearSolve.needs_concrete_A(::FailNthLdiv) = true
function LinearSolve.SciMLBase.solve!(
        cache::LinearSolve.LinearCache, alg::FailNthLdiv, args...; kwargs...
    )
    n = Threads.atomic_add!(alg.calls, 1) + 1
    cache.u .= cache.A \ cache.b
    retcode = if n == alg.fail_at
        ReturnCode.Failure
    elseif n == alg.singular_at
        ReturnCode.Singular
    else
        ReturnCode.Success
    end
    return LinearSolve.SciMLBase.build_linear_solution(alg, cache.u, nothing, cache; retcode)
end

@testset "In-place FIRK rejects the step when the linear solve fails (#4997)" begin
    # ∂w'/∂c = -Inf at c = 0, so W is non-finite and LU reports a failed factorization
    function f!(du, u, p, t)
        d, c, w = u
        du[1] = -d
        du[2] = d - c
        du[3] = -(c < 0 ? NaN : c^0.1) - w
        return nothing
    end
    prob = ODEProblem(f!, [1.0, 0.0, 0.0], (0.0, 10.0))
    algs = (
        RadauIIA3(linsolve = LUFactorization()), RadauIIA5(linsolve = LUFactorization()),
        RadauIIA9(linsolve = LUFactorization()), AdaptiveRadau(linsolve = LUFactorization()),
        AdaptiveRadau(linsolve = LUFactorization(), threading = true),
    )
    for alg in algs, kw in ((;), (; adaptive = false, dt = 1.0e-3))
        sol = solve(prob, alg; kw...)
        @test sol.retcode != ReturnCode.Success || isapprox(sol.u[end][1], exp(-10); rtol = 1.0e-2)
    end

    # nsolve counts every solve that ran, including the failed one and its siblings
    linprob = ODEProblem((du, u, p, t) -> (du .= -u), [1.0, 2.0], (0.0, 1.0))
    for mkalg in (
            a -> RadauIIA3(linsolve = a), a -> RadauIIA5(linsolve = a),
            a -> RadauIIA9(linsolve = a), a -> GaussLegendre(linsolve = a),
            a -> AdaptiveRadau(linsolve = a, min_order = 9, max_order = 9),
            a -> AdaptiveRadau(linsolve = a, min_order = 9, max_order = 9, threading = true),
        )
        linalg = FailNthLdiv(2)
        sol = solve(linprob, mkalg(linalg))
        @test sol.retcode == ReturnCode.Success
        @test sol.stats.nsolve == linalg.calls[]
    end
end

@testset "FIRK reports a singular solve after an earlier stage fails" begin
    decay!(du, u, p, t) = (du .= .-u; nothing)
    prob = ODEProblem(decay!, [1.0, 2.0], (0.0, 1.0))
    for (solver, stage) in ((RadauIIA5, 2), (RadauIIA9, 2), (RadauIIA9, 3))
        linsolve = FailNthLdiv(1; singular_at = stage)
        sol = solve(prob, solver(; linsolve); adaptive = false, dt = 0.1)
        @test sol.retcode === ReturnCode.Singular
        @test sol.stats.nsolve == linsolve.calls[]
    end
end

@testset "FIRK stage recomputation reports a singular solve" begin
    decay!(du, u, p, t) = (du .= .-u; nothing)
    prob = ODEProblem(decay!, [1.0, 2.0], (0.0, 1.0))
    for (solver, stage, options) in (
            (RadauIIA3, 1, (;)),
            (RadauIIA5, 2, (;)),
            (RadauIIA9, 3, (;)),
            (AdaptiveRadau, 2, (; min_order = 5, max_order = 5)),
            (AdaptiveRadau, 2, (; min_order = 5, max_order = 5, threading = OrdinaryDiffEqCore.BaseThreads())),
        )
        linsolve = FailNthLdiv(0; singular_at = 100)
        integrator = init(prob, solver(; linsolve, options...); adaptive = false, dt = 0.1)
        step!(integrator)
        @test !integrator.force_stepfail
        @test !integrator.singular_stepfail

        linsolve.calls[] = linsolve.singular_at - stage
        OrdinaryDiffEqCore._ode_addsteps!(integrator, integrator.cache)
        @test integrator.force_stepfail
        @test integrator.singular_stepfail
    end
end

@testset "Singular mass-matrix DAE surfaces ReturnCode.Singular in FIRK" begin
    M_sing = Diagonal([1.0, 0.0])
    sing_iip!(du, u, p, t) = (du[1] = u[1]; du[2] = u[1] - 1.0; nothing)
    sing_oop(u, p, t) = [u[1], u[1] - 1.0]

    prob_iip = ODEProblem(ODEFunction{true}(sing_iip!; mass_matrix = M_sing), [0.0, 0.0], (0.0, 1.0))
    prob_oop = ODEProblem(ODEFunction{false}(sing_oop; mass_matrix = M_sing), [0.0, 0.0], (0.0, 1.0))

    for prob in (prob_iip, prob_oop),
            alg in (
                RadauIIA3(; linsolve = LUFactorization()),
                RadauIIA5(; linsolve = LUFactorization()),
                RadauIIA9(; linsolve = LUFactorization()),
                AdaptiveRadau(; linsolve = LUFactorization()),
                AdaptiveRadau(; linsolve = LUFactorization(), threading = true),
            ),
            kw in ((;), (; adaptive = false, dt = 0.1))
        sol = solve(prob, alg; initializealg = SciMLBase.NoInit(), kw...)
        @test sol.retcode === ReturnCode.Singular
    end

    for solver in (RadauIIA3, RadauIIA5, RadauIIA9, AdaptiveRadau)
        integrator = init(prob_oop, solver(); dt = 0.1, adaptive = false, initializealg = SciMLBase.NoInit())
        OrdinaryDiffEqCore._ode_addsteps!(integrator, integrator.cache)
        @test integrator.force_stepfail
        @test integrator.singular_stepfail
    end

    @testset "AdaptiveRadau retries respect the stored scale precision" begin
        prob = SciMLBase.remake(prob_iip; tspan = (Float16(0), Float16(1)))
        integrator = init(
            prob, AdaptiveRadau(); dt = Float16(0.125), dtmin = Float16(0),
            initializealg = SciMLBase.NoInit()
        )
        integrator.accept_step = false
        OrdinaryDiffEqCore.mark_singular_stepfail!(integrator)
        integrator.dt = floatmin(Float16)
        @test SciMLBase.check_error(integrator) === ReturnCode.Success
        integrator.dt /= 2
        @test isfinite(inv(integrator.dt))
        @test SciMLBase.check_error(integrator) === ReturnCode.Singular
        integrator.dt = Float16(NaN)
        @test SciMLBase.check_error(integrator) === ReturnCode.DtNaN
    end
end
