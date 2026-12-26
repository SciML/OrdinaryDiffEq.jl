using StochasticDiffEqImplicit
using OrdinaryDiffEqCore: get_EEst
using SciMLBase: SDEFunction, SplitSDEFunction, SplitSDEProblem, init, solve, step!,
    successful_retcode
using ADTypes: AutoFiniteDiff
using LinearAlgebra: Diagonal
using LinearSolve: KrylovJL_GMRES
using Test

no_noise(u, p, t) = zero(u)
no_noise!(du, u, p, t) = (du .= zero(eltype(u)); nothing)

# These methods step `f1 + f2`. A supplied `jac` or `jvp` is that of `f1` only, so the
# drift estimate `dt^2 / 2 * J * f(uprev)` must still include the action of `f2`.
@testset "Split drift estimate includes f2 when jac is supplied" begin
    f1(u, p, t) = [100 * (1 - u[1]), zero(u[2])]
    f2(u, p, t) = [zero(u[1]), -5u[2]]
    jac(u, p, t) = [-100.0 0.0; 0.0 0.0]
    f1!(du, u, p, t) = (du .= f1(u, p, t); nothing)
    f2!(du, u, p, t) = (du .= f2(u, p, t); nothing)
    jac!(J, u, p, t) = (J .= jac(u, p, t); nothing)
    u0 = ones(2)
    # J of f1 + f2 is diag(-100, -5). At u0 the drift is [0, -5], so J * f = [0, 25].
    Jf = [0.0, 25.0]

    @testset "$(nameof(Alg)), iip = $iip" for Alg in (ISSEM, ImplicitEM, ImplicitRKMil),
            iip in (false, true)

        f = if iip
            SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jac = jac!), f2!, no_noise!)
        else
            SplitSDEFunction{false}(f1, f2, no_noise; jac)
        end
        autodiff = iip ? AutoFiniteDiff() : nothing
        alg = autodiff === nothing ? Alg() : Alg(; autodiff)
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 0.1)), alg;
            dt = 0.1, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test integrator.stats.nreject > 0
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
        sol = solve!(integrator)
        @test successful_retcode(sol)
        @test sol.u[end][2] ≈ exp(-0.5) rtol = 1.0e-2
    end
end

@testset "A split drift with a supplied jac need not accept dual numbers" begin
    f1(u::Vector{Float64}, p, t) = -2u
    f1(du::Vector{Float64}, u::Vector{Float64}, p, t) = (du .= -2 .* u; nothing)
    f2(u::Vector{Float64}, p, t) = u ./ 4
    f2(du::Vector{Float64}, u::Vector{Float64}, p, t) = (du .= u ./ 4; nothing)
    jac(u, p, t) = [-2.0 0.0; 0.0 -2.0]
    jac!(J, u, p, t) = (J .= jac(u, p, t); nothing)
    u0 = ones(2)
    # Full drift is -1.75 u, Jacobian -1.75 I, so J * f at u0 is 3.0625 * ones(2).
    Jf = fill(3.0625, 2)

    @testset "$(nameof(Alg)), iip = $iip" for Alg in (ISSEM, ImplicitEM), iip in (false, true)
        f = if iip
            SplitSDEFunction{true}(SDEFunction{true}(f1, no_noise!; jac = jac!), f2, no_noise!)
        else
            SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise)
        end
        autodiff = iip ? AutoFiniteDiff() : nothing
        alg = autodiff === nothing ? Alg() : Alg(; autodiff)
        integrator = init(
            SplitSDEProblem(f, u0, (0.0, 0.1)), alg;
            dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test integrator.t == 0.01
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-3
        @test successful_retcode(solve!(integrator))
    end
end

@testset "Split jac estimate keeps a small f2 component" begin
    a = 1.0e-10
    f1(u, p, t) = [zero(u[1]), -p * tanh(u[2] / p)]
    f2(u, p, t) = [-0.5 * (u[1] - 1), zero(u[2])]
    jac(u, p, t) = [0.0 0.0; 0.0 -sech(u[2] / p)^2]
    u0 = [1.0, a]
    integrator = init(
        SplitSDEProblem(SplitSDEFunction{false}(f1, f2, no_noise; jac), u0, (0.0, 0.1), a),
        ISSEM(); dt = 0.1, reltol = 1.0e-4, abstol = a * 1.0e-6
    )
    step!(integrator)
    # f2 does not act on the second component, so J * f = [0.5, a * tanh(1) * sech(1)^2]
    # and the scaled second component dominates at this tolerance.
    Ed = integrator.opts.delta * integrator.t^2 / 2 * a * tanh(1) * sech(1)^2
    @test integrator.stats.nreject > 0
    @test get_EEst(integrator) ≈ Ed / (integrator.opts.abstol + a * integrator.opts.reltol) /
        sqrt(2) rtol = 1.0e-2
end

@testset "Split jac estimate keeps a mixed-scale f2 product" begin
    a = 1.0e-12
    f1(u, p, t) = [one(u[1]), 1 + a]
    # ∂f2₂/∂u₂ = -1/a, so a directional product that drops the small f₂ component
    # loses an O(1) contribution. A shared FD step set by ||f|| leaves u₂ unmoved.
    f2(u, p, t) = [zero(u[1]), -(u[2] - 1) / a - 1]
    f2_f64(u::Vector{Float64}, p, t) = [0.0, -(u[2] - 1) / a - 1]
    jac(u, p, t) = zero(u) * zero(u)'
    u0 = ones(2)
    Jf = [0.0, -1.0]

    @testset "$label" for (label, f2use) in (("generic f2", f2), ("Float64 f2", f2_f64))
        integrator = init(
            SplitSDEProblem(SplitSDEFunction{false}(f1, f2use, no_noise; jac), u0, (0.0, 0.01)),
            ISSEM(); dt = 0.01, abstol = 1.0e-6, reltol = 1.0e-3
        )
        step!(integrator)
        (; delta, abstol, reltol) = integrator.opts
        Ed = delta * integrator.t^2 / 2 .* Jf
        scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
        @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
    end
end

@testset "Split drift estimate includes f2 when jvp is supplied" begin
    f1!(du, u, p, t) = (du[1] = 100 * (1 - u[1]); du[2] = 0; nothing)
    f2!(du, u, p, t) = (du[1] = 0; du[2] = -5u[2]; nothing)
    function jvp!(Jv, v, u, p, t)
        Jv[1] = -100 * v[1]
        Jv[2] = 0
        return nothing
    end
    u0 = ones(2)
    # The matrix-free product uses the jvp of f1, so J * f at u0 is [0, 0] unless
    # the estimator adds Df2 * f = [0, 25].
    Jf = [0.0, 25.0]
    f = SplitSDEFunction{true}(SDEFunction{true}(f1!, no_noise!; jvp = jvp!), f2!, no_noise!)
    integrator = init(
        SplitSDEProblem(f, u0, (0.0, 0.1)),
        ImplicitEM(; linsolve = KrylovJL_GMRES(), autodiff = AutoFiniteDiff());
        dt = 0.1, abstol = 1.0e-6, reltol = 1.0e-3
    )
    step!(integrator)
    (; delta, abstol, reltol) = integrator.opts
    Ed = delta * integrator.t^2 / 2 .* Jf
    scale = abstol .+ max.(abs.(u0), abs.(integrator.u)) .* reltol
    @test integrator.stats.nreject > 0
    @test get_EEst(integrator) ≈ sqrt(sum(abs2, Ed ./ scale) / 2) rtol = 1.0e-2
    sol = solve!(integrator)
    @test successful_retcode(sol)
    @test sol.u[end][2] ≈ exp(-0.5) rtol = 1.0e-2
end

@testset "Diagonal split jac does not form a dense f2 Jacobian" begin
    f1(u, p, t) = -2 .* u
    f2(u, p, t) = u ./ 4
    jac(u, p, t) = Diagonal(fill(-2.0, length(u)))
    function step_cost(n)
        f = SplitSDEFunction{false}(SDEFunction{false}(f1, no_noise; jac), f2, no_noise)
        integrator = init(
            SplitSDEProblem(f, ones(n), (0.0, 1.0)), ISSEM();
            dt = 0.01, dtmax = 0.01, abstol = 1.0e-3, reltol = 0.1, save_everystep = false
        )
        step!(integrator)
        step!(integrator)
        nf = integrator.stats.nf
        return @allocated(step!(integrator)), integrator.stats.nf - nf
    end
    step_cost(8)
    (bytes, nf), (bytes2, nf2) = step_cost(512), step_cost(1024)
    @test bytes2 < 2.5 * bytes
    @test nf2 == nf
end
