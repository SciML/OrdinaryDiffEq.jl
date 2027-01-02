using OrdinaryDiffEqFIRK, Test
using ForwardDiff: derivative
using LinearAlgebra: Diagonal, I, mul!
using SciMLBase: successful_retcode
using SparseArrays: nonzeros, spdiagm

@testset "FIRK Newton convergence with a stale contraction estimate" begin
    function switched!(du, u, p, t)
        e = exp(-t)
        for i in eachindex(u)
            du[i] = -10i * (u[i] - e) - e
            if t > 0.2 && i < length(u)
                du[i] += 3 * (u[i + 1] - e)
            end
        end
    end
    function switched(u, p, t)
        du = similar(u)
        switched!(du, u, p, t)
        return du
    end

    stationary!(du, u, p, t) = fill!(du, 0)
    stationary(u, p, t) = zero(u)

    for alg in (
                RadauIIA3(), RadauIIA5(), RadauIIA9(),
                AdaptiveRadau(min_order = 9, max_order = 9),
                GaussLegendre(num_stages = 3),
            ), (f, steady) in ((switched!, stationary!), (switched, stationary))
        @testset "$(nameof(typeof(alg))) in-place=$(f === switched!)" begin
            prob = ODEProblem(f, ones(8), (0.0, 0.5))
            integrator = init(
                prob, alg; reltol = 1.0e-10, abstol = 1.0e-12,
                dt = 0.01, tstops = [0.2]
            )
            while integrator.t < 0.2
                step!(integrator)
            end
            if alg isa GaussLegendre
                integrator.cache.ηold = eps(Float64)
            else
                integrator.cache.θ_meas = eps(Float64)
                integrator.cache.dt_meas = integrator.dt
                integrator.cache.nomeas = OrdinaryDiffEqFIRK.FIRK_MEASURE_EVERY
            end
            step!(integrator)
            @test integrator.cache.iter >= 2
            solve!(integrator)
            @test successful_retcode(integrator.sol)
            @test maximum(abs.(integrator.u .- exp(-0.5))) < 1.0e-8

            equilibrium = init(ODEProblem(steady, ones(8), (0.0, 0.5)), alg; dt = 0.01)
            step!(equilibrium)
            @test equilibrium.cache.iter == 1
            @test equilibrium.u == ones(8)
        end
    end
end

@testset "GaussLegendre constant drift at roundoff" begin
    for T in (Float32, Float64), inplace in (false, true)
        f = if inplace
            (du, u, p, t) -> (fill!(du, p); nothing)
        else
            (u, p, t) -> fill(p, length(u))
        end
        for scale in (T(1.0e-12), one(T), T(1.0e12)), initial in (T(-0.5), zero(T), one(T))
            @testset "$T inplace=$inplace scale=$scale initial=$initial" begin
                prob = ODEProblem(f, T[scale * initial], (zero(T), one(T)), scale)
                sol = solve(
                    prob, GaussLegendre(num_stages = 3);
                    dt = T(0.01), adaptive = false, save_everystep = false
                )
                @test successful_retcode(sol)
                @test sol.t[end] == one(T)
                @test isapprox(
                    sol.u[end][1], scale * (initial + one(T));
                    rtol = 200 * eps(T), atol = 200 * eps(T) * abs(scale)
                )
            end
        end
    end
end

@testset "GaussLegendre fixed steps near a nonzero equilibrium" begin
    f!(du, u, p, t) = (du[1] = -100 * (u[1] - 1); nothing)
    f(u, p, t) = [-100 * (u[1] - 1)]
    for fun in (f!, f), T in (Float32, Float64)
        @testset "$T in-place=$(fun === f!)" begin
            u0 = T(1.01)
            prob = ODEProblem(fun, [u0], (zero(T), one(T)))
            sol = solve(
                prob, GaussLegendre(num_stages = 3);
                dt = T(0.01), adaptive = false
            )
            @test successful_retcode(sol)
            @test sol.t[end] == one(T)
            # The [3/3] Padé factor at -1 gives a peak discretization error below 4e-8.
            @test maximum(
                abs(u[1] - (1 + (u0 - 1) * exp(-100t))) for (t, u) in zip(sol.t, sol.u)
            ) <= 1.0e-7 + 4eps(T)
        end
    end
end

@testset "GaussLegendre roundoff with a sparse Jacobian" begin
    n = 64
    dt = 0.01
    diagonal = fill(-132.0, n)
    diagonal[[1, n]] .+= 16
    off_diagonal = fill(16.0, n - 1)
    J = spdiagm(-1 => off_diagonal, 0 => diagonal, 1 => off_diagonal)
    f!(du, u, p, t) = (mul!(du, p, u .- 1); nothing)
    jac!(j, u, p, t) = (copyto!(nonzeros(j), nonzeros(p)); nothing)
    f(u, p, t) = p * (u .- 1)
    jac(u, p, t) = p

    # The all-ones vector is an eigenvector with eigenvalue -100.
    # Three-stage GaussLegendre advances that mode by the [3/3] Padé factor at -1.
    expected = 1 + 0.01 * (1 - 1 / 2 + 1 / 10 - 1 / 120) / (1 + 1 / 2 + 1 / 10 + 1 / 120)
    for fun in (ODEFunction(f!; jac = jac!, jac_prototype = J), ODEFunction(f; jac, jac_prototype = J))
        sol = solve(
            ODEProblem(fun, fill(1.01, n), (0.0, dt), J),
            GaussLegendre(num_stages = 3, extrapolant = :constant);
            dt, adaptive = false
        )
        @test successful_retcode(sol)
        @test sol.t[end] == dt
        @test maximum(abs.(sol.u[end] .- expected)) <= 4eps(expected)
        @test sol.stats.nsolve == 2
    end
end

@testset "GaussLegendre convergence finite/overflow/underflow/domain edge cases" begin
    @test OrdinaryDiffEqFIRK._gausslegendre_roundoff_factor(Float16, 600) == zero(Float16)
    @test OrdinaryDiffEqFIRK._gausslegendre_roundoff_factor(Float64, 3) > 0
    for bad in (Inf, -Inf, NaN)
        @test !OrdinaryDiffEqFIRK._within_roundoff_bound(bad, 1.0, 1.0, 1.0)
        @test !OrdinaryDiffEqFIRK._within_roundoff_bound(0.0, bad, 1.0, 1.0)
        @test !OrdinaryDiffEqFIRK._within_roundoff_bound(0.0, 1.0, bad, 1.0)
    end
    @test !OrdinaryDiffEqFIRK._within_roundoff_bound(1.0e307, 1.0e308, 1.0e308, 1.0e-15)
    @test OrdinaryDiffEqFIRK._within_roundoff_bound(1.0e293, 1.0e308, 1.0e308, 1.0e-15)
    @test OrdinaryDiffEqFIRK._within_roundoff_bound(0.0, 1.0e-315, 1.0e-315, 1.0e-15)
    @test !OrdinaryDiffEqFIRK._within_roundoff_bound(1.0e-320, 1.0e-315, 1.0e-315, 1.0e-15)

    alg = GaussLegendre(num_stages = 3)
    for inplace in (false, true)
        f_drift = if inplace
            (du, u, p, t) -> (fill!(du, p); nothing)
        else
            (u, p, t) -> fill(p, length(u))
        end
        for scale in (1.0e300, 1.0e-300)
            sol_extreme = solve(
                ODEProblem(f_drift, [scale], (0.0, 1.0), scale), alg;
                dt = 0.01, adaptive = false, save_everystep = false
            )
            @test successful_retcode(sol_extreme)
            @test isapprox(sol_extreme.u[end][1], 2.0 * scale; rtol = 200 * eps(Float64))
        end

        f_steady = inplace ? ((du, u, p, t) -> (fill!(du, 0.0); nothing)) : ((u, p, t) -> zero(u))
        for bad in (NaN, Inf)
            integ_eta = init(ODEProblem(f_steady, [1.0], (0.0, 0.5)), alg; dt = 0.01)
            integ_eta.cache.ηold = bad
            step!(integ_eta)
            @test integ_eta.cache.iter == 1
            @test isfinite(integ_eta.cache.ηold)
            @test integ_eta.u == [1.0]
        end

        f_bad_rhs = if inplace
            (du, u, p, t) -> (du[1] = u[1] <= 0.0 ? p : -40.0 * u[1]; nothing)
        else
            (u, p, t) -> u[1] <= 0.0 ? [p] : [-40.0 * u[1]]
        end
        for bad in (Inf, NaN)
            sol_fail = solve(
                ODEProblem(f_bad_rhs, [1.0], (0.0, 0.2), bad), alg;
                dt = 0.2, adaptive = false
            )
            @test sol_fail.retcode == SciMLBase.ReturnCode.ConvergenceFailure

            sol_recover = solve(
                ODEProblem(f_bad_rhs, [1.0], (0.0, 0.5), bad), alg;
                dt = 0.4, tstops = [0.2], reltol = 1.0e-8, abstol = 1.0e-10
            )
            @test successful_retcode(sol_recover)
            @test sol_recover.stats.nnonlinconvfail > 0
            @test 0.2 in sol_recover.t
            @test isapprox(sol_recover.u[end][1], exp(-20.0); rtol = 1.0e-6, atol = 1.0e-9)
        end

        f_decay = if inplace
            (du, u, p, t) -> (du[1] = -20.0 * u[1]; nothing)
        else
            (u, p, t) -> [-20.0 * u[1]]
        end
        sol_dom = solve(
            ODEProblem(f_decay, [1.0], (0.0, 0.5)), alg;
            dt = 0.5, tstops = [0.2], reltol = 1.0e-8, abstol = 1.0e-10,
            isoutofdomain = (u, p, t) -> u[1] <= 0.0
        )
        @test successful_retcode(sol_dom)
        @test sol_dom.stats.nreject > 0
        @test 0.2 in sol_dom.t
        @test isapprox(sol_dom.u[end][1], exp(-10.0); rtol = 1.0e-6, atol = 1.0e-9)
    end
end

@testset "ForwardDiff stage sensitivity" begin
    h = 0.1
    q = sqrt(3) / 6
    A = [1 / 4 1 / 4 - q; 1 / 4 + q 1 / 4]
    a = 1 .+ 2h .* [1 / 2 - q, 1 / 2 + q]
    stages = (I - h * A * Diagonal(a)) \ (h * A * ones(2))
    expected = h * sum(a .* stages .+ 1) / 2

    rhs(u, p, t) = (1 + 2t) * (u - 1) + p
    f!(du, u, p, t) = (du[1] = rhs(u[1], p, t); nothing)
    f(u, p, t) = [rhs(u[1], p, t)]
    for fun in (f!, f)
        @testset "in-place=$(fun === f!)" begin
            sensitivity = derivative(0.0) do p
                sol = solve(
                    ODEProblem(fun, [1.0], (0.0, h), p), GaussLegendre(num_stages = 2);
                    dt = h, adaptive = false, reltol = 1.0e-8, abstol = 1.0e-10
                )
                @test successful_retcode(sol)
                @test sol.t[end] == h
                return sol.u[end][1]
            end
            @test abs(sensitivity - expected) < 2.0e-9
        end
    end
end

@testset "Float16 scaled correction norm overflow" begin
    f!(du, u, p, t) = (fill!(du, p); nothing)
    f(u, p, t) = fill(p, length(u))
    for fun in (f!, f)
        @testset "in-place=$(fun === f!)" begin
            sol = solve(
                ODEProblem(fun, Float16[1, 1], (Float16(0), Float16(1)), Float16(4)),
                GaussLegendre(num_stages = 1);
                dt = Float16(1), adaptive = false,
                reltol = Float16(1.0e-3), abstol = Float16(1.0e-6)
            )
            @test successful_retcode(sol)
            @test sol.t[end] == Float16(1)
            @test sol.u[end] == Float16[5, 5]
        end
    end
end

@testset "GaussLegendre rational states" begin
    rate = big(1) // 4
    f!(du, u, p, t) = (fill!(du, p); nothing)
    f(u, p, t) = fill(p, length(u))
    jac!(J, u, p, t) = (fill!(J, 0); nothing)
    jac(u, p, t) = zeros(eltype(u), length(u), length(u))
    for (fun, u0) in (
            (ODEFunction(f!; jac = jac!), Rational{BigInt}[1, 2]),
            (ODEFunction(f; jac), Rational{BigInt}[1, 2]),
            (ODEFunction(f; jac), Rational{Int}[1, 2]),
        )
        sol = solve(
            ODEProblem(fun, u0, (0.0, 0.5), eltype(u0)(rate)),
            GaussLegendre(num_stages = 1, extrapolant = :constant);
            dt = 0.125, adaptive = false, dense = false, reltol = 1.0e-6, abstol = 1.0e-8
        )
        @test successful_retcode(sol)
        @test sol.u[end] == [9 // 8, 17 // 8]
    end
end
