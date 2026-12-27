using OrdinaryDiffEqBDF, OrdinaryDiffEqCore, OrdinaryDiffEqSDIRK
using LinearAlgebra: Diagonal
using OrdinaryDiffEqNonlinearSolve
using OrdinaryDiffEqNonlinearSolve: NonlinearSolveAlg, NLNewton
using NonlinearSolve: BackTracking, LevenbergMarquardt, NewtonRaphson, TrustRegion
using LinearSolve: KrylovJL_GMRES, LUFactorization
using OrdinaryDiffEqDifferentiation
using ADTypes, LinearAlgebra, SciMLBase, StaticArrays
using SciMLBase.SciMLOperators: ScalarOperator
using Test

# `NonlinearSolveAlg(NewtonRaphson())` takes the same Newton iteration as `NLNewton`, so under
# one Jacobian/`W` reuse policy the two do the same work on the same problem.
newton(; kwargs...) = NonlinearSolveAlg(
    NewtonRaphson(; autodiff = AutoForwardDiff()); kwargs...
)

rober(u, p, t) = SVector(
    -0.04u[1] + 1.0e4 * u[2] * u[3],
    0.04u[1] - 1.0e4 * u[2] * u[3] - 3.0e7 * u[2]^2,
    3.0e7 * u[2]^2
)
vdp(u, p, t) = SVector(u[2], 1.0e6 * ((1 - u[1]^2) * u[2] - u[1]))
scalar(u, p, t) = -50u + u^2 + sin(t)
inplace(f) = (du, u, p, t) -> (du .= f(u, p, t); nothing)
vector(f) = (u, p, t) -> Vector(f(u, p, t))

dae_residual(du, u) = [rober(u, nothing, 0)[1:2] .- du[1:2]; sum(u) - 1]
dae_jacobian(u, cj) = [
    -0.04 1.0e4u[3] 1.0e4u[2]
    0.04 (-1.0e4u[3] - 6.0e7u[2]) -1.0e4u[2]
    1.0 1.0 1.0
] - cj * Diagonal([1.0, 1.0, 0.0])

const ROBER = (SVector(1.0, 0.0, 0.0), (0.0, 1.0e5))
const VDP = (SVector(2.0, 0.0), (0.0, 6.3))

function same_work(prob, alg; rtol = 0.1)
    ref = solve(prob, alg(NLNewton()); reltol = 1.0e-6, abstol = 1.0e-9)
    sol = solve(prob, alg(newton()); reltol = 1.0e-6, abstol = 1.0e-9)
    @test SciMLBase.successful_retcode(ref)
    @test SciMLBase.successful_retcode(sol)
    for stat in (:naccept, :njacs, :nw, :nnonliniter)
        # `atol`: a DAE takes so few Jacobians that one more is over 10%
        @test getfield(sol.stats, stat) ≈ getfield(ref.stats, stat) rtol = rtol atol = 1
    end
    return nothing
end

@testset "same work as NLNewton: $name, $(nameof(alg))" for (name, prob) in (
            ("SVector Robertson", ODEProblem(rober, ROBER...)),
            ("SVector Van der Pol", ODEProblem(vdp, VDP...)),
            ("Vector Robertson", ODEProblem(vector(rober), Vector(ROBER[1]), ROBER[2])),
            ("scalar", ODEProblem(scalar, 1.0, (0.0, 10.0))),
            ("in-place Van der Pol", ODEProblem(inplace(vdp), Vector(VDP[1]), VDP[2])),
        ), alg in (FBDF, TRBDF2, KenCarp4)

    same_work(prob, nlsolve -> alg(; nlsolve))
end

# Whether `W` is shared decides the type of the cache, so it has to be known from the types.
@testset "init is inferred, $name" for (name, nlsolve) in (
        ("default", NonlinearSolveAlg()), ("Newton", newton()),
        ("trust region", NonlinearSolveAlg(TrustRegion())),
    )

    prob = ODEProblem{false}(rober, ROBER...)
    integ = @inferred init(prob, TRBDF2(; nlsolve))
    @test (integ.cache.nlsolver.cache.W === nothing) == (name == "trust region")
end

# The shared Jacobian uses the inner solver's backend: this `f` cannot take dual numbers.
@testset "out-of-place f for finite differences only, $name" for (name, nlsolve) in (
        ("default", NonlinearSolveAlg()),
        ("explicit", NonlinearSolveAlg(NewtonRaphson(autodiff = AutoFiniteDiff()))),
    )
    f(u::Vector{Float64}, p, t) = -u
    prob = ODEProblem(f, [1.0, 2.0], (0.0, 1.0))
    ref = solve(prob, TRBDF2(autodiff = AutoFiniteDiff()); reltol = 1.0e-6, abstol = 1.0e-9)
    sol = solve(prob, TRBDF2(; nlsolve); reltol = 1.0e-6, abstol = 1.0e-9)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ exp(-1) * [1.0, 2.0] rtol = 1.0e-3
    for stat in (:naccept, :njacs, :nw, :nnonliniter)
        @test getfield(sol.stats, stat) == getfield(ref.stats, stat)
    end
end

# ForwardDiff cannot differentiate a complex state, so NonlinearSolve picks another backend.
@testset "a complex state, $(nameof(typeof(u0)))" for u0 in ([1.0 + 1im, 2.0], 1.0 + 1im)
    prob = ODEProblem((u, p, t) -> -50 .* u, u0, (0.0, 0.1))
    ref, sol = map((NLNewton(), newton())) do nlsolve
        solve(prob, TRBDF2(; autodiff = AutoFiniteDiff(), nlsolve))
    end
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ ref.u[end]
end

# `Wfact_t` rewrites `W` in place, so the solver has to factorize it again.
@testset "jac and Wfact_t, $(nameof(typeof(nlsolve)))" for nlsolve in (NLNewton(), newton())
    jac!(J, u, p, t) = (J .= [0.0 1.0; -1.0e6 * (2u[1] * u[2] + 1) 1.0e6 * (1 - u[1]^2)]; nothing)
    Wfact_t!(W, u, p, γ, t) = (jac!(W, u, p, t); W[1, 1] -= inv(γ); W[2, 2] -= inv(γ); nothing)
    ref, sol = map(((; jac = jac!), (; jac = jac!, Wfact_t = Wfact_t!))) do kwargs
        prob = ODEProblem(ODEFunction(inplace(vdp); kwargs...), [2.0, 0.0], VDP[2])
        solve(
            prob, TRBDF2(; nlsolve, linsolve = LUFactorization()); reltol = 1.0e-6,
            abstol = 1.0e-9, maxiters = 20000
        )
    end
    @test SciMLBase.successful_retcode(sol)
    @test sol.stats.naccept <= ref.stats.naccept
    @test sol.stats.nnonliniter <= ref.stats.nnonliniter
end

# These judge their step by the Jacobian, so they keep taking their own.
@testset "$(nameof(typeof(u0))) states with $name" for u0 in (ROBER[1], Vector(ROBER[1])),
        (name, inner) in (
            ("TrustRegion", TrustRegion()), ("LevenbergMarquardt", LevenbergMarquardt()),
            ("a line search", NewtonRaphson(linesearch = BackTracking())),
        )

    prob = ODEProblem(u0 isa SVector ? rober : vector(rober), u0, (0.0, 1.0e3))
    ref = solve(prob, FBDF(); reltol = 1.0e-9, abstol = 1.0e-12)
    sol = solve(
        prob, FBDF(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-6, abstol = 1.0e-10
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-2
    @test sol.stats.naccept < 300
end

# A DAE builds `W` from a stored `dF/du` and `dF/d(du)`, so a new `dt` needs no new Jacobian.
@testset "same work as NLNewton: DAE, $name, $(nameof(alg))" for (name, f) in (
            ("in-place", (r, du, u, p, t) -> (r .= dae_residual(du, u); nothing)),
            ("out-of-place", (du, u, p, t) -> dae_residual(du, u)),
            ("SVector", (du, u, p, t) -> SVector{3}(dae_residual(du, u))),
            (
                "in-place, user Jacobian", DAEFunction(
                    (r, du, u, p, t) -> (r .= dae_residual(du, u); nothing);
                    jac = (J, du, u, p, cj, t) -> (J .= dae_jacobian(u, cj); nothing)
                ),
            ),
        ), alg in (DFBDF, DImplicitEuler)

    u0 = ROBER[1]
    du0 = SVector(-0.04, 0.04, 0.0)
    init = name == "SVector" ? (du0, u0) : (Vector(du0), Vector(u0))
    prob = DAEProblem(f, init..., (0.0, 100.0); differential_vars = [true, true, false])
    same_work(prob, nlsolve -> alg(; nlsolve))
end

@testset "DAE with $(inner.name), $name" for (name, f, wrap) in (
            ("in-place", (r, du, u, p, t) -> (r .= dae_residual(du, u); nothing), Vector),
            ("out-of-place", (du, u, p, t) -> dae_residual(du, u), Vector),
            ("SVector", (du, u, p, t) -> SVector{3}(dae_residual(du, u)), identity),
        ), inner in (TrustRegion(), LevenbergMarquardt())

    prob = DAEProblem(
        f, wrap(SVector(-0.04, 0.04, 0.0)), wrap(ROBER[1]), (0.0, 100.0);
        differential_vars = [true, true, false]
    )
    ref = solve(prob, DFBDF(); reltol = 1.0e-6, abstol = 1.0e-9)
    sol = solve(
        prob, DFBDF(nlsolve = NonlinearSolveAlg(inner)); reltol = 1.0e-6, abstol = 1.0e-9
    )
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[end] ≈ ref.u[end] rtol = 1.0e-3
end

@testset "out-of-place complex ODEs with default NewtonRaphson()" begin
    for u0 in ([1.0 + 1.0im, 2.0], 1.0 + 1.0im, SVector(1.0 + 1.0im, 2.0 + 0.0im))
        prob = ODEProblem((u, p, t) -> -50 .* u, u0, (0.0, 0.1))
        for ALG in (TRBDF2, FBDF, ImplicitEuler)
            sol = solve(
                prob, ALG(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
                reltol = 1.0e-6, abstol = 1.0e-8
            )
            @test SciMLBase.successful_retcode(sol)
            @test sol.u[end] ≈ u0 .* exp(-5.0) rtol = 2.0e-2
        end
    end
end

@testset "out-of-place ScalarOperator mass matrix and update_linsolve_W!" begin
    M = ScalarOperator(2.0)
    f = ODEFunction{false}(
        (u, p, t) -> [-2.0 * u[1] + 0.5 * u[2], 0.5 * u[1] - 3.0 * u[2]];
        mass_matrix = M
    )
    prob = ODEProblem(f, [1.0, 2.0], (0.0, 1.0))
    ref_prob = ODEProblem(
        ODEFunction{false}(f.f; mass_matrix = 2.0 * I), [1.0, 2.0], (0.0, 1.0)
    )
    for ALG in (TRBDF2, FBDF, ImplicitEuler)
        ref = solve(ref_prob, ALG(); reltol = 1.0e-6, abstol = 1.0e-8)
        sol = solve(
            prob, ALG(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
            reltol = 1.0e-6, abstol = 1.0e-8
        )
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end] ≈ ref.u[end] rtol = 2.0e-3
    end

    oprob = ODEProblem{false}(
        (u, p, t) -> [-2.0u[1] + 0.5u[2], 0.5u[1] - 3.0u[2]], [1.0, 2.0], (0.0, 1.0)
    )
    integ = init(oprob, TRBDF2(nlsolve = NonlinearSolveAlg(NewtonRaphson())); dt = 0.1)
    step!(integ)
    @test OrdinaryDiffEqNonlinearSolve.update_linsolve_W!(integ.cache.nlsolver) === nothing
end

@testset "always_new Wfact_t, OOP split composite, and unset inner AD" begin
    times = Float64[]
    f!(du, u, p, t) = (du .= (-4 + 6t) .* u; nothing)
    jac!(J, u, p, t) = (J[1, 1] = -4 + 6t; nothing)
    function Wfact_t(W, u, p, γdt, t)
        push!(times, t)
        W[1, 1] = -4 + 6t - inv(γdt)
        return nothing
    end
    sol_w = solve(
        ODEProblem(ODEFunction(f!; jac = jac!, Wfact_t), [1.0], (0.0, 1.0)),
        ImplicitMidpoint(;
            nlsolve = NonlinearSolveAlg(NewtonRaphson(); always_new = true),
            linsolve = LUFactorization(),
        );
        dt = 1.0, adaptive = false,
    )
    @test SciMLBase.successful_retcode(sol_w)
    @test sol_w.t[end] == 1.0
    @test sol_w.u[end] ≈ [1 / 3]
    @test all(==(0.5), times)

    sol_sp = solve(
        SciMLBase.SplitODEProblem((u, p, t) -> -u, (u, p, t) -> zero(u), [1.0], (0.0, 1.0)),
        OrdinaryDiffEqCore.CompositeAlgorithm(
            (KenCarp4(nlsolve = NonlinearSolveAlg()), ImplicitEuler()), _ -> 1
        );
        dt = 0.25, adaptive = false,
    )
    @test SciMLBase.successful_retcode(sol_sp)
    @test sol_sp.t[end] == 1.0
    @test sol_sp.u[end] ≈ [exp(-1)] rtol = 1.0e-3

    f_real(u::Vector{<:Real}, p, t) = -u
    sol_ad = solve(
        ODEProblem(f_real, [1.0, 2.0], (0.0, 1.0)),
        ImplicitEuler(;
            autodiff = AutoFiniteDiff(fdtype = Val(:complex)),
            nlsolve = NonlinearSolveAlg(NewtonRaphson()),
        );
        dt = 0.25, adaptive = false,
    )
    @test SciMLBase.successful_retcode(sol_ad)
    @test sol_ad.u[end] ≈ (0.8)^4 .* [1.0, 2.0]
end

@testset "OOP changing Jacobian return type and matrix-free W.gamma sync" begin
    rate(t) = t == 0 ? -2 : -2.5
    of = ODEFunction((u, p, t) -> rate(t) * u; jac = (u, p, t) -> rate(t))
    sol_rt = solve(
        ODEProblem(of, 1.0, (0.0, 0.2)),
        ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson()));
        dt = 0.1, adaptive = false,
    )
    @test SciMLBase.successful_retcode(sol_rt)
    @test sol_rt.u[end] ≈ 0.64 atol = 1.0e-5

    g!(du, u, p, t) = (du .= -2 .* u; nothing)
    alg_g = ImplicitEuler(
        nlsolve = NonlinearSolveAlg(NewtonRaphson()), linsolve = KrylovJL_GMRES()
    )
    integ_g = init(ODEProblem(g!, [1.0, 2.0], (0.0, 10.0)), alg_g; dt = 0.01, adaptive = true)
    step!(integ_g)
    step!(integ_g)
    nl_g = integ_g.cache.nlsolver
    integ_g.dt = 0.9 * nl_g.cache.W_γdt
    OrdinaryDiffEqCore.set_EEst!(integ_g, 0.0)
    OrdinaryDiffEqDifferentiation.update_W!(nl_g, integ_g, integ_g.cache, integ_g.dt, false)
    OrdinaryDiffEqNonlinearSolve.initialize!(nl_g, integ_g)
    @test !nl_g.cache.new_W
    @test nl_g.cache.W.gamma == nl_g.cache.W_γdt
end


@testset "analytic OOP jac widening, calc_J next_step contract, and always_new singular start" begin
    nl_ad = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff()))

    rhs_w(u, p, t) = [-u[1] + t * u[2], -2u[2]]
    jac_w(u, p, t) = iszero(t) ? Diagonal([-1.0, -2.0]) : [-1.0 t; 0.0 -2.0]
    sol_w = solve(
        ODEProblem(ODEFunction(rhs_w; jac = jac_w), [1.0, 1.0], (0.0, 0.2)),
        ImplicitEuler(nlsolve = nl_ad); dt = 0.1, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol_w)
    @test sol_w.u[end] ≈ [0.8459595959595959, 0.6944444444444444] atol = 1.0e-12

    f_mid = ODEFunction((u, p, t) -> -t * u; jac = (u, p, t) -> -t)
    integ_mid = init(
        ODEProblem(f_mid, 1.0, (0.0, 1.0)), ImplicitMidpoint(); dt = 0.25, adaptive = false
    )
    @test OrdinaryDiffEqDifferentiation.calc_J(integ_mid, integ_mid.cache.nlsolver.cache, true) == -0.25

    f_sing(u, p, t) = (1 - t) * u + 2t
    f_sing!(du, u, p, t) = (du[1] = f_sing(u[1], p, t); nothing)
    alg_an = ImplicitEuler(
        nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff()); always_new = true)
    )
    for (rhs, u0, expected) in ((f_sing, 0.0, 2.0), (f_sing!, [0.0], [2.0]))
        sol_s = solve(ODEProblem(rhs, u0, (0.0, 1.0)), alg_an; dt = 1.0, adaptive = false)
        @test SciMLBase.successful_retcode(sol_s)
        @test sol_s.t[end] == 1.0
        @test sol_s.u[end] ≈ expected atol = 1.0e-12
    end
end


@testset "real-to-complex widening analytic Jacobian" begin
    a(t) = iszero(t) ? -2.0 : -2.0 + t * im
    f_c = ODEFunction((u, p, t) -> a(t) * u; jac = (u, p, t) -> a(t))
    alg_c = ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())))
    sol_c = solve(ODEProblem(f_c, 1.0 + 0im, (0.0, 0.2)), alg_c; dt = 0.1, adaptive = false)
    @test SciMLBase.successful_retcode(sol_c)
    @test sol_c.u[end] ≈ 0.6941069710727955 + 0.017355084705251173im atol = 1.0e-6
end


@testset "do_newJW accounts for α on COEFFICIENT_MULTISTEP stages" begin
    import OrdinaryDiffEqCore
    import OrdinaryDiffEqDifferentiation as D

    integ_q = init(
        ODEProblem((du, u, p, t) -> (du .= -u; nothing), [1.0], (0.0, 2.0)),
        QBDF(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())));
        dt = 0.01
    )
    for _ in 1:3
        step!(integ_q)
    end
    nl = integ_q.cache.nlsolver
    integ_q.dt = nl.cache.W_γdt
    nl.γ = 1.0
    nl.α = 2.0
    nl.method = OrdinaryDiffEqCore.COEFFICIENT_MULTISTEP
    OrdinaryDiffEqCore.set_EEst!(integ_q, 0.0)
    OrdinaryDiffEqNonlinearSolve.markfirststage!(nl)
    _, new_W = D.do_newJW(integ_q, integ_q.alg, nl, false)
    @test new_W
end

@testset "static-to-dense analytical OOP Jacobian preserves StaticWOperator type" begin
    rhs_sd(u, p, t) = SVector(-u[1] + t * u[2], -2u[2])
    jac_sd(u, p, t) = iszero(t) ? SMatrix{2, 2}(-1.0, 0.0, 0.0, -2.0) :
        [-1.0 t; 0.0 -2.0]
    prob_sd = ODEProblem(ODEFunction(rhs_sd; jac = jac_sd), SVector(1.0, 1.0), (0.0, 0.25))
    sol_sd = solve(
        prob_sd,
        ImplicitEuler(nlsolve = NonlinearSolveAlg(NewtonRaphson(autodiff = AutoForwardDiff())));
        dt = 0.125, adaptive = false
    )
    @test SciMLBase.successful_retcode(sol_sd)
    @test sol_sd.u[end] ≈ [0.8177777777777778, 0.64]
end
